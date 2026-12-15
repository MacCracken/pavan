//! Vortex Lattice Method (VLM) for 3D finite wings.
//!
//! Models a wing as a lattice of horseshoe vortices, solving for circulation
//! distribution via Biot-Savart influence coefficients. Produces span loading,
//! lift coefficient, induced drag, and Oswald efficiency factor.

use std::f64::consts::{FRAC_PI_2, PI};

use hisab::DVec3;
use serde::{Deserialize, Serialize};

use crate::error::{PavanError, Result};

/// Relative vortex core cutoff for Biot-Savart: a point whose perpendicular
/// distance h from a vortex line is at most `√VORTEX_CORE_EPS` (= 1e-4) times
/// its distance to the nearest end of the vortex is treated as on the line
/// and induces nothing. Relative (not in m), so solutions do not depend on
/// the wing's physical scale, and it also absorbs round-off for points that
/// are collinear with a segment.
const VORTEX_CORE_EPS: f64 = 1e-8;

/// Minimum number of panels for a meaningful solve.
const MIN_VLM_PANELS: usize = 2;

/// Most panels [`solve`] and [`solve_multi`] accept (e.g. 2 × 64 strips ×
/// 32 chordwise). The solve holds two dense n × n matrices (the system and
/// its LU factors), ≈ 270 MB at this limit.
pub const MAX_VLM_PANELS: usize = 4096;

/// Wing planform definition for VLM analysis.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct WingGeometry {
    /// Full wingspan (m), tip to tip.
    pub span: f64,
    /// Root chord length (m).
    pub root_chord: f64,
    /// Tip chord length (m). Equal to root_chord for rectangular wings.
    pub tip_chord: f64,
    /// Leading edge sweep angle (rad). 0 for unswept.
    pub sweep_le_rad: f64,
    /// Dihedral angle (rad), |Γ| < 90°. 0 for flat wing. `span` stays the
    /// projected (y) span, so a tip sits (span/2)·tan Γ above the root.
    pub dihedral_rad: f64,
    /// Geometric twist at tip relative to root (rad). Negative = washout.
    pub twist_tip_rad: f64,
    /// Spanwise panels per semi-span.
    pub n_span: usize,
    /// Chordwise panels.
    pub n_chord: usize,
}

impl WingGeometry {
    /// Rectangular wing (no taper, no sweep, no twist).
    #[must_use]
    #[inline]
    pub fn rectangular(span: f64, chord: f64, n_span: usize, n_chord: usize) -> Self {
        Self {
            span,
            root_chord: chord,
            tip_chord: chord,
            sweep_le_rad: 0.0,
            dihedral_rad: 0.0,
            twist_tip_rad: 0.0,
            n_span,
            n_chord,
        }
    }

    /// Tapered wing (no sweep, no twist).
    #[must_use]
    #[inline]
    pub fn tapered(
        span: f64,
        root_chord: f64,
        tip_chord: f64,
        n_span: usize,
        n_chord: usize,
    ) -> Self {
        Self {
            span,
            root_chord,
            tip_chord,
            sweep_le_rad: 0.0,
            dihedral_rad: 0.0,
            twist_tip_rad: 0.0,
            n_span,
            n_chord,
        }
    }

    /// Wing reference area: S = span × (root + tip) / 2.
    #[must_use]
    #[inline]
    pub fn reference_area(&self) -> f64 {
        self.span * (self.root_chord + self.tip_chord) * 0.5
    }

    /// Aspect ratio: AR = span² / S.
    #[must_use]
    #[inline]
    pub fn aspect_ratio(&self) -> f64 {
        let s = self.reference_area();
        if s <= 0.0 {
            return 0.0;
        }
        self.span * self.span / s
    }

    /// Mean aerodynamic chord of the linearly tapered planform (m):
    /// MAC = ⅔ · c_root · (1 + λ + λ²) / (1 + λ), λ = c_tip / c_root.
    ///
    /// Equals the chord for a rectangular wing. Returns 0.0 for a
    /// non-positive root chord.
    #[must_use]
    #[inline]
    fn mean_aerodynamic_chord(&self) -> f64 {
        let (cr, ct) = (self.root_chord, self.tip_chord);
        if cr <= 0.0 || cr + ct <= 0.0 {
            return 0.0;
        }
        (2.0 / 3.0) * (cr * cr + cr * ct + ct * ct) / (cr + ct)
    }

    /// Total number of panels (both semi-spans × chordwise).
    ///
    /// Saturates at `usize::MAX` instead of overflowing.
    #[must_use]
    #[inline]
    pub fn total_panels(&self) -> usize {
        self.n_span.saturating_mul(self.n_chord).saturating_mul(2)
    }

    /// Check that the planform can be solved: finite, positive span and
    /// root chord, non-negative tip chord, finite angles, and a panel count
    /// that matches `panel_count`.
    fn validate(&self, panel_count: usize) -> Result<()> {
        let finite = [
            self.span,
            self.root_chord,
            self.tip_chord,
            self.sweep_le_rad,
            self.dihedral_rad,
            self.twist_tip_rad,
        ]
        .iter()
        .all(|v| v.is_finite());
        if !finite {
            return Err(PavanError::InvalidGeometry(
                "wing geometry contains a non-finite value".into(),
            ));
        }
        if self.sweep_le_rad.abs() >= FRAC_PI_2 || self.dihedral_rad.abs() >= FRAC_PI_2 {
            return Err(PavanError::InvalidGeometry(format!(
                "sweep and dihedral must be within ±90° (sweep={}, dihedral={})",
                self.sweep_le_rad, self.dihedral_rad
            )));
        }
        if self.span <= 0.0 || self.root_chord <= 0.0 || self.tip_chord < 0.0 {
            return Err(PavanError::InvalidGeometry(format!(
                "wing needs span > 0, root chord > 0 and tip chord >= 0 \
                 (span={}, root={}, tip={})",
                self.span, self.root_chord, self.tip_chord
            )));
        }
        let expected = self.total_panels();
        if panel_count != expected {
            return Err(PavanError::InvalidGeometry(format!(
                "panel count {panel_count} does not match wing lattice \
                 2 × {} × {} = {expected}; generate panels from this wing",
                self.n_span, self.n_chord
            )));
        }
        Ok(())
    }
}

/// A single VLM panel with horseshoe vortex.
#[derive(Debug, Clone)]
pub struct VlmPanel {
    /// Panel corners: [LE-left, LE-right, TE-right, TE-left].
    pub corners: [DVec3; 4],
    /// Bound vortex endpoints (at 1/4 chord): [left, right].
    pub bound: [DVec3; 2],
    /// Control point at 3/4 chord, mid-span.
    pub control_point: DVec3,
    /// Outward unit normal.
    pub normal: DVec3,
    /// Panel area (m²).
    pub area: f64,
    /// Local chord length (m).
    pub chord: f64,
    /// Spanwise width (m).
    pub dy: f64,
}

/// Result of a VLM solve.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct VlmSolution {
    /// Total lift coefficient.
    pub cl: f64,
    /// Induced drag coefficient.
    pub cdi: f64,
    /// Pitching moment coefficient about the root leading edge (x = 0),
    /// nose-up positive, referenced to the mean aerodynamic chord.
    pub cm: f64,
    /// Sectional lift coefficient per spanwise strip.
    pub span_cl: Vec<f64>,
    /// Circulation strength per panel (m²/s).
    pub circulation: Vec<f64>,
    /// Oswald span efficiency factor (1.0 = elliptic loading).
    pub oswald_efficiency: f64,
}

/// Generate VLM panels from wing planform geometry.
///
/// Creates a lattice of panels across both semi-spans, with bound vortices
/// at 1/4 chord and control points at 3/4 chord (Pistolesi's theorem).
/// Strips are evenly spaced, and the lattice is inset a quarter of a strip
/// width from each tip (Hough's rule), which makes CL and span efficiency
/// converge with few strips (within ~0.2% at 10 strips per semi-span).
///
/// Returns no panels if the lattice size overflows or cannot be allocated.
#[must_use]
pub fn generate_panels(wing: &WingGeometry) -> Vec<VlmPanel> {
    let n_chord = wing.n_chord;
    let Some((n_span_total, n_total)) = wing
        .n_span
        .checked_mul(2)
        .and_then(|ns| ns.checked_mul(n_chord).map(|nt| (ns, nt)))
    else {
        tracing::warn!(
            "VLM lattice {} × {} overflows usize; no panels generated",
            wing.n_span,
            n_chord
        );
        return Vec::new();
    };
    let mut panels = Vec::new();
    if panels.try_reserve_exact(n_total).is_err() {
        tracing::warn!("cannot allocate {n_total} VLM panels; no panels generated");
        return panels;
    }

    let half_span = wing.span * 0.5;
    // Hough's quarter-panel tip inset: the lattice stops a quarter of a
    // strip width inboard of each tip, L = (b/2)/(1 + 1/(2N)).
    let lattice_half_span = half_span / (1.0 + 0.5 / n_span_total.max(1) as f64);
    // Dihedral raises the panels over the projected span
    let tan_dihedral = wing.dihedral_rad.tan();

    for i_span in 0..n_span_total {
        // Spanwise position: -lattice_half_span to +lattice_half_span
        let eta_left = (i_span as f64 / n_span_total as f64) * 2.0 - 1.0;
        let eta_right = ((i_span + 1) as f64 / n_span_total as f64) * 2.0 - 1.0;
        let y_left = eta_left * lattice_half_span;
        let y_right = eta_right * lattice_half_span;

        // Interpolate chord and twist at each spanwise station
        let frac_left = y_left.abs() / half_span;
        let frac_right = y_right.abs() / half_span;
        let chord_left = wing.root_chord + (wing.tip_chord - wing.root_chord) * frac_left;
        let chord_right = wing.root_chord + (wing.tip_chord - wing.root_chord) * frac_right;

        // Leading edge x-offset from sweep
        let x_le_left = frac_left * half_span * wing.sweep_le_rad.tan();
        let x_le_right = frac_right * half_span * wing.sweep_le_rad.tan();

        // Dihedral z-offset
        let z_left = y_left.abs() * tan_dihedral;
        let z_right = y_right.abs() * tan_dihedral;

        // Twist (linear from root to tip)
        let twist_left = wing.twist_tip_rad * frac_left;
        let twist_right = wing.twist_tip_rad * frac_right;

        for i_chord in 0..n_chord {
            let xi_le = i_chord as f64 / n_chord as f64;
            let xi_te = (i_chord + 1) as f64 / n_chord as f64;

            // Panel corners (x downstream, y spanwise, z up)
            let le_left = DVec3::new(
                x_le_left + xi_le * chord_left,
                y_left,
                z_left - xi_le * chord_left * twist_left.sin(),
            );
            let le_right = DVec3::new(
                x_le_right + xi_le * chord_right,
                y_right,
                z_right - xi_le * chord_right * twist_right.sin(),
            );
            let te_right = DVec3::new(
                x_le_right + xi_te * chord_right,
                y_right,
                z_right - xi_te * chord_right * twist_right.sin(),
            );
            let te_left = DVec3::new(
                x_le_left + xi_te * chord_left,
                y_left,
                z_left - xi_te * chord_left * twist_left.sin(),
            );

            // Bound vortex at 1/4 chord of this panel
            let quarter = 0.25;
            let bound_frac = xi_le + quarter * (xi_te - xi_le);
            let bound_left = DVec3::new(
                x_le_left + bound_frac * chord_left,
                y_left,
                z_left - bound_frac * chord_left * twist_left.sin(),
            );
            let bound_right = DVec3::new(
                x_le_right + bound_frac * chord_right,
                y_right,
                z_right - bound_frac * chord_right * twist_right.sin(),
            );

            // Control point at 3/4 chord, mid-span
            let three_quarter = 0.75;
            let cp_frac = xi_le + three_quarter * (xi_te - xi_le);
            let y_mid = 0.5 * (y_left + y_right);
            let frac_mid = y_mid.abs() / half_span;
            let chord_mid = wing.root_chord + (wing.tip_chord - wing.root_chord) * frac_mid;
            let x_le_mid = frac_mid * half_span * wing.sweep_le_rad.tan();
            let z_mid = y_mid.abs() * tan_dihedral;
            let twist_mid = wing.twist_tip_rad * frac_mid;
            let cp = DVec3::new(
                x_le_mid + cp_frac * chord_mid,
                y_mid,
                z_mid - cp_frac * chord_mid * twist_mid.sin(),
            );

            // Normal from cross product of diagonals (order gives +Z for flat wing)
            let diag1 = te_right - le_left;
            let diag2 = te_left - le_right;
            let normal = diag2.cross(diag1);
            let normal_len = normal.length();
            let normal = if normal_len > f64::EPSILON {
                normal / normal_len
            } else {
                tracing::warn!(
                    "degenerate VLM panel at span index {i_span}, chord index {i_chord}: zero normal"
                );
                DVec3::Z
            };

            // Area = 0.5 * |diag1 × diag2|
            let area = 0.5 * normal_len;
            let local_chord = 0.5 * (chord_left + chord_right) * (xi_te - xi_le);
            let dy = (y_right - y_left).abs();

            panels.push(VlmPanel {
                corners: [le_left, le_right, te_right, te_left],
                bound: [bound_left, bound_right],
                control_point: cp,
                normal,
                area,
                chord: local_chord,
                dy,
            });
        }
    }

    panels
}

/// Velocity induced by a finite vortex segment a→b at point p (unit circulation).
///
/// Uses the Biot-Savart law with vortex core cutoff for numerical stability.
#[must_use]
#[inline]
pub fn biot_savart_segment(p: DVec3, a: DVec3, b: DVec3) -> DVec3 {
    let r1 = p - a;
    let r2 = p - b;
    let r0 = b - a;

    let r0_sq = r0.length_squared();
    if r0_sq <= 0.0 {
        // Zero-length segment induces nothing.
        return DVec3::ZERO;
    }

    let cross = r1.cross(r2);
    let cross_sq = cross.length_squared();

    // Core cutoff: avoid the singularity when p is on the vortex line.
    // |r1 × r2| = |r0|·h, so this tests h ≤ √VORTEX_CORE_EPS · min(|r1|, |r2|)
    // (scale-free). Past this test h > 0, so |r1| and |r2| are non-zero below.
    let r_min_sq = r1.length_squared().min(r2.length_squared());
    if cross_sq <= VORTEX_CORE_EPS * r0_sq * r_min_sq {
        return DVec3::ZERO;
    }

    let r1_len = r1.length();
    let r2_len = r2.length();

    // Biot-Savart: V = Γ/(4π) · (r1×r2)/|r1×r2|² · r0·(r1/|r1| - r2/|r2|)
    let dot_factor = r0.dot(r1 / r1_len - r2 / r2_len);

    (1.0 / (4.0 * PI)) * cross * (dot_factor / cross_sq)
}

/// Velocity induced at `p` by a semi-infinite vortex line (unit circulation)
/// that starts at `a` and runs to infinity along the unit vector `dir`.
///
/// V = (1/4π) · (û × r) / |û × r|² · (1 + û·r/|r|), r = p − a: the limit of
/// [`biot_savart_segment`] as the far end goes to infinity, with the same
/// relative core cutoff (h ≤ 1e-4·|r|).
#[inline]
fn semi_infinite_vortex(p: DVec3, a: DVec3, dir: DVec3) -> DVec3 {
    let r = p - a;
    let cross = dir.cross(r);
    let cross_sq = cross.length_squared();
    let r_sq = r.length_squared();
    if cross_sq <= VORTEX_CORE_EPS * r_sq {
        return DVec3::ZERO;
    }
    let cos_theta = dir.dot(r) / r_sq.sqrt();
    cross * ((1.0 + cos_theta) / (4.0 * PI * cross_sq))
}

/// Induced velocity from a horseshoe vortex (unit circulation) at a control point.
///
/// Horseshoe = bound segment + two semi-infinite trailing legs running
/// downstream (+x), evaluated exactly (no far-field truncation).
#[inline]
fn horseshoe_influence(panel: &VlmPanel, control: DVec3) -> DVec3 {
    let a = panel.bound[0]; // left end of bound vortex
    let b = panel.bound[1]; // right end of bound vortex

    // Left leg runs from +∞ in to `a`: the negative of a leg leaving `a`.
    let v_left = -semi_infinite_vortex(control, a, DVec3::X);
    // Bound segment: from left to right.
    let v_bound = biot_savart_segment(control, a, b);
    // Right leg runs from `b` out to +∞.
    let v_right = semi_infinite_vortex(control, b, DVec3::X);

    v_left + v_bound + v_right
}

/// Post-process VLM solution: compute CL, CDi, Cm, span loading, Oswald efficiency.
#[allow(clippy::needless_range_loop)]
fn vlm_post_process(
    panels: &[VlmPanel],
    gamma: Vec<f64>,
    wing: &WingGeometry,
    v_inf: f64,
) -> VlmSolution {
    let s_ref = wing.reference_area();
    let q_inf = 0.5 * v_inf * v_inf;
    let ar = wing.aspect_ratio();
    let n_span_total = 2 * wing.n_span;
    let n_chord = wing.n_chord;

    // Aggregate circulation per spanwise strip
    let mut strip_gamma = vec![0.0; n_span_total];
    for i_span in 0..n_span_total {
        for i_chord in 0..n_chord {
            strip_gamma[i_span] += gamma[i_span * n_chord + i_chord];
        }
    }

    // Lift and moment via Kutta-Joukowski
    let mut cl_total = 0.0;
    let mut cm_total = 0.0;
    let mut span_cl = Vec::with_capacity(n_span_total);
    let c_ref = wing.mean_aerodynamic_chord();

    for i_span in 0..n_span_total {
        let idx0 = i_span * n_chord;
        let dy = panels[idx0].dy;
        let local_chord: f64 = (0..n_chord).map(|ic| panels[idx0 + ic].chord).sum();

        let cl_section = if local_chord > 0.0 && q_inf > 0.0 {
            strip_gamma[i_span] * v_inf / (q_inf * local_chord)
        } else {
            0.0
        };
        span_cl.push(cl_section);

        let dcl = strip_gamma[i_span] * dy * v_inf / (q_inf * s_ref);
        cl_total += dcl;

        // Each panel's lift acts at its bound vortex (1/4 panel chord), not at
        // its control point: sum the moment panel by panel about x = 0.
        for ic in 0..n_chord {
            let panel = &panels[idx0 + ic];
            let x_bound = 0.5 * (panel.bound[0].x + panel.bound[1].x);
            let dcl_panel = gamma[idx0 + ic] * dy * v_inf / (q_inf * s_ref);
            cm_total -= x_bound * dcl_panel / c_ref;
        }
    }

    // Induced drag via Trefftz plane trailing vortex sheet
    let mut trail_gamma = Vec::with_capacity(n_span_total + 1);
    trail_gamma.push(strip_gamma[0]);
    for j in 0..n_span_total - 1 {
        trail_gamma.push(strip_gamma[j + 1] - strip_gamma[j]);
    }
    trail_gamma.push(-strip_gamma[n_span_total - 1]);

    // Trailing vortices leave the strip edges (the bound-vortex endpoints) and
    // trace a polyline in the Trefftz (y–z) plane. With dihedral that trace is
    // not flat, so each strip's normal-wash uses the full y–z distance to every
    // trailing vortex and the strip's own trace normal, and the drag integral
    // runs along the trace length. (Velocities are those at the lifting line,
    // half the far-wake values, as D = ρ·Σ Γ·(−w)·Δs.)
    let mut trail = Vec::with_capacity(n_span_total + 1);
    for i_span in 0..n_span_total {
        let a = panels[i_span * n_chord].bound[0];
        trail.push((a.y, a.z));
    }
    let tip = panels[(n_span_total - 1) * n_chord].bound[1];
    trail.push((tip.y, tip.z));

    let mut cdi_total = 0.0;
    for i_span in 0..n_span_total {
        let (y0, z0) = trail[i_span];
        let (y1, z1) = trail[i_span + 1];
        let (dy, dz) = (y1 - y0, z1 - z0);
        let ds = dy.hypot(dz);
        if ds <= 0.0 {
            continue;
        }
        let (n_y, n_z) = (-dz / ds, dy / ds);
        let (y_i, z_i) = (0.5 * (y0 + y1), 0.5 * (z0 + z1));

        let mut w_n = 0.0;
        for (j, &(y_j, z_j)) in trail.iter().enumerate() {
            let (ry, rz) = (y_i - y_j, z_i - z_j);
            let r_sq = ry * ry + rz * rz;
            if r_sq > 0.0 {
                w_n -= trail_gamma[j] * (ry * n_z - rz * n_y) / (4.0 * PI * r_sq);
            }
        }
        cdi_total -= strip_gamma[i_span] * w_n * ds / (q_inf * s_ref);
    }

    let oswald = if cdi_total.abs() > f64::EPSILON && ar > 0.0 {
        cl_total * cl_total / (PI * ar * cdi_total)
    } else {
        1.0
    };

    VlmSolution {
        cl: cl_total,
        cdi: cdi_total,
        cm: cm_total,
        span_cl,
        circulation: gamma,
        oswald_efficiency: oswald,
    }
}

/// Shared input checks for [`solve`] and [`solve_multi`].
fn validate_solve_inputs(panels: &[VlmPanel], wing: &WingGeometry, v_inf: f64) -> Result<()> {
    let n = panels.len();
    if n < MIN_VLM_PANELS {
        return Err(PavanError::InvalidGeometry(format!(
            "need at least {MIN_VLM_PANELS} VLM panels, got {n}"
        )));
    }
    if n > MAX_VLM_PANELS {
        return Err(PavanError::InvalidGeometry(format!(
            "at most {MAX_VLM_PANELS} VLM panels are supported, got {n}"
        )));
    }
    if !(v_inf.is_finite() && v_inf > 0.0) {
        return Err(PavanError::InvalidVelocity(format!(
            "freestream velocity must be positive and finite, got {v_inf}"
        )));
    }
    wing.validate(n)
}

/// Solve the VLM for a single angle of attack.
///
/// Panels should be generated from [`generate_panels`]. Freestream velocity
/// `v_inf` in m/s; angle of attack in radians.
///
/// # Errors
///
/// - [`PavanError::InvalidGeometry`] for fewer than 2 or more than
///   [`MAX_VLM_PANELS`] panels, panels that do not match `wing`, or a wing
///   with a non-finite value, a non-positive span or root chord, a negative
///   tip chord, or sweep or dihedral of ±90° or more.
/// - [`PavanError::InvalidVelocity`] for a non-positive or non-finite `v_inf`.
/// - [`PavanError::InvalidAngle`] for a non-finite angle of attack.
/// - [`PavanError::ComputationError`] if the influence system is singular.
#[allow(clippy::needless_range_loop)]
pub fn solve(
    panels: &[VlmPanel],
    wing: &WingGeometry,
    alpha_rad: f64,
    v_inf: f64,
) -> Result<VlmSolution> {
    let n = panels.len();
    validate_solve_inputs(panels, wing, v_inf)?;
    if !alpha_rad.is_finite() {
        return Err(PavanError::InvalidAngle(format!(
            "angle of attack must be finite, got {alpha_rad}"
        )));
    }

    // Freestream velocity vector
    let v_free = DVec3::new(v_inf * alpha_rad.cos(), 0.0, v_inf * alpha_rad.sin());

    // Build influence matrix: A[i][j] = V_induced_by_horseshoe_j at control_i · normal_i
    let mut matrix: Vec<Vec<f64>> = vec![vec![0.0; n]; n];
    let mut rhs: Vec<f64> = vec![0.0; n];

    for i in 0..n {
        for j in 0..n {
            let v_ind = horseshoe_influence(&panels[j], panels[i].control_point);
            matrix[i][j] = v_ind.dot(panels[i].normal);
        }
        rhs[i] = -v_free.dot(panels[i].normal);
    }

    // Solve for circulation strengths
    let (lu, pivot) = hisab::num::lu_decompose(&matrix)
        .map_err(|e| PavanError::ComputationError(format!("VLM LU decomposition failed: {e}")))?;
    let gamma = hisab::num::lu_solve(&lu, &pivot, &rhs)
        .map_err(|e| PavanError::ComputationError(format!("VLM LU solve failed: {e}")))?;

    Ok(vlm_post_process(panels, gamma, wing, v_inf))
}

/// Solve VLM for multiple angles of attack efficiently.
///
/// The influence matrix is LU-decomposed once and reused for each angle.
///
/// # Errors
///
/// As for [`solve`]; any non-finite angle fails the whole call.
#[allow(clippy::needless_range_loop)]
pub fn solve_multi(
    panels: &[VlmPanel],
    wing: &WingGeometry,
    alphas: &[f64],
    v_inf: f64,
) -> Result<Vec<VlmSolution>> {
    let n = panels.len();
    validate_solve_inputs(panels, wing, v_inf)?;
    if let Some(bad) = alphas.iter().find(|a| !a.is_finite()) {
        return Err(PavanError::InvalidAngle(format!(
            "angle of attack must be finite, got {bad}"
        )));
    }

    // Build influence matrix (angle-independent)
    let mut matrix: Vec<Vec<f64>> = vec![vec![0.0; n]; n];
    for i in 0..n {
        for j in 0..n {
            let v_ind = horseshoe_influence(&panels[j], panels[i].control_point);
            matrix[i][j] = v_ind.dot(panels[i].normal);
        }
    }

    let (lu, pivot) = hisab::num::lu_decompose(&matrix)
        .map_err(|e| PavanError::ComputationError(format!("VLM LU decomposition failed: {e}")))?;

    let mut results = Vec::with_capacity(alphas.len());

    for &alpha in alphas {
        let v_free = DVec3::new(v_inf * alpha.cos(), 0.0, v_inf * alpha.sin());

        let rhs: Vec<f64> = panels.iter().map(|p| -v_free.dot(p.normal)).collect();

        let gamma = hisab::num::lu_solve(&lu, &pivot, &rhs)
            .map_err(|e| PavanError::ComputationError(format!("VLM LU solve failed: {e}")))?;

        results.push(vlm_post_process(panels, gamma, wing, v_inf));
    }

    Ok(results)
}

/// Compute Oswald span efficiency from VLM results.
///
/// e = CL² / (π · AR · CDi). Returns 1.0 for elliptic loading.
#[must_use]
#[inline]
pub fn oswald_efficiency(cl: f64, cdi: f64, aspect_ratio: f64) -> f64 {
    if cdi.abs() < f64::EPSILON || aspect_ratio <= 0.0 {
        return 1.0;
    }
    cl * cl / (PI * aspect_ratio * cdi)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rect_wing(n_span: usize, n_chord: usize) -> (WingGeometry, Vec<VlmPanel>) {
        // AR=6 rectangular wing: span=6m, chord=1m
        let wing = WingGeometry::rectangular(6.0, 1.0, n_span, n_chord);
        let panels = generate_panels(&wing);
        (wing, panels)
    }

    // --- Panel generation ---

    #[test]
    fn panel_count_correct() {
        let wing = WingGeometry::rectangular(6.0, 1.0, 10, 4);
        let panels = generate_panels(&wing);
        assert_eq!(panels.len(), 2 * 10 * 4);
    }

    #[test]
    fn panels_have_positive_area() {
        let (_, panels) = rect_wing(10, 2);
        for (i, p) in panels.iter().enumerate() {
            assert!(p.area > 0.0, "panel {i} has non-positive area {}", p.area);
        }
    }

    #[test]
    fn panel_normals_are_unit() {
        let (_, panels) = rect_wing(10, 2);
        for (i, p) in panels.iter().enumerate() {
            let mag = p.normal.length();
            assert!(
                (mag - 1.0).abs() < 1e-10,
                "panel {i} normal not unit: {mag}"
            );
        }
    }

    #[test]
    fn panel_normals_point_upward() {
        // For a flat wing in the XY plane, normals should point +Z
        let (_, panels) = rect_wing(10, 2);
        for (i, p) in panels.iter().enumerate() {
            assert!(
                p.normal.z > 0.5,
                "panel {i} normal should point up, got z={}",
                p.normal.z
            );
        }
    }

    #[test]
    fn control_points_within_wing() {
        let (wing, panels) = rect_wing(10, 2);
        let half_span = wing.span * 0.5;
        for p in &panels {
            assert!(p.control_point.y.abs() <= half_span + 0.01);
            assert!(p.control_point.x >= -0.01);
            assert!(p.control_point.x <= wing.root_chord + 0.01);
        }
    }

    // --- Biot-Savart ---

    #[test]
    fn biot_savart_known_geometry() {
        // Point at (0.5,1,0) from segment along x-axis (0,0,0)→(1,0,0)
        // Right-hand rule: dl(+x) × r(+y) = +z
        let v = biot_savart_segment(
            DVec3::new(0.5, 1.0, 0.0),
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(1.0, 0.0, 0.0),
        );
        assert!(
            v.z > 0.0,
            "Biot-Savart should induce +z velocity, got {v:?}"
        );
        assert!(v.x.abs() < 1e-10, "x component should be ~0");
        assert!(v.y.abs() < 1e-10, "y component should be ~0");
    }

    #[test]
    fn biot_savart_point_on_line_returns_zero() {
        // Point on the vortex line itself → core cutoff returns zero
        let v = biot_savart_segment(
            DVec3::new(0.5, 0.0, 0.0),
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(1.0, 0.0, 0.0),
        );
        assert_eq!(v, DVec3::ZERO);
    }

    // --- Solve correctness ---

    #[test]
    fn rectangular_wing_ar6_at_5deg() {
        let (wing, panels) = rect_wing(10, 2);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        // Converged lattice for a flat rectangular AR 6 wing: CL_α ≈ 4.18/rad
        // (lifting-surface theory gives ≈ 4.1–4.2) → CL(5°) ≈ 0.365.
        let cl_alpha = sol.cl / 5.0_f64.to_radians();
        assert!(
            (cl_alpha - 4.18).abs() < 0.05,
            "AR=6 rectangular CL_α should be ~4.18/rad, got {cl_alpha}"
        );
    }

    #[test]
    fn positive_induced_drag() {
        let (wing, panels) = rect_wing(10, 2);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        assert!(
            sol.cdi > 0.0,
            "induced drag should be positive, got {}",
            sol.cdi
        );
    }

    #[test]
    fn symmetric_wing_zero_aoa_zero_lift() {
        let (wing, panels) = rect_wing(8, 2);
        let sol = solve(&panels, &wing, 0.0, 1.0).expect("solve");
        assert!(
            sol.cl.abs() < 0.01,
            "symmetric wing at 0° should have CL ≈ 0, got {}",
            sol.cl
        );
    }

    #[test]
    fn lift_increases_with_aoa() {
        let (wing, panels) = rect_wing(8, 2);
        let sol2 = solve(&panels, &wing, 2.0_f64.to_radians(), 1.0).expect("solve");
        let sol5 = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        let sol8 = solve(&panels, &wing, 8.0_f64.to_radians(), 1.0).expect("solve");
        assert!(sol5.cl > sol2.cl);
        assert!(sol8.cl > sol5.cl);
    }

    #[test]
    fn oswald_efficiency_reasonable() {
        let (wing, panels) = rect_wing(10, 2);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        // Rectangular AR 6 wing: span efficiency ≈ 0.985, and never above 1
        // for a planar wing (Munk).
        assert!(
            (0.975..1.0).contains(&sol.oswald_efficiency),
            "Oswald e should be ~0.985, got {}",
            sol.oswald_efficiency
        );
    }

    #[test]
    fn span_loading_has_correct_length() {
        let (wing, panels) = rect_wing(10, 2);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        assert_eq!(sol.span_cl.len(), 2 * 10);
    }

    #[test]
    fn span_efficiency_never_exceeds_one_and_converges() {
        let alpha = 5.0_f64.to_radians();
        let mut last: Option<f64> = None;
        for n_span in [5, 10, 20, 40] {
            let wing = WingGeometry::rectangular(6.0, 1.0, n_span, 1);
            let sol = solve(&generate_panels(&wing), &wing, alpha, 1.0).expect("solve");
            assert!(sol.oswald_efficiency < 1.0, "e = {}", sol.oswald_efficiency);
            if let Some(prev) = last {
                assert!(((sol.cl - prev) / prev).abs() < 0.01, "CL not converged");
            }
            last = Some(sol.cl);
        }
    }

    #[test]
    fn near_elliptic_taper_has_high_span_efficiency() {
        // Taper ratio ~0.4 is close to elliptic loading for an unswept wing
        let wing = WingGeometry::tapered(8.0, 1.43, 0.57, 20, 1);
        let sol = solve(&generate_panels(&wing), &wing, 0.08, 1.0).expect("solve");
        assert!(
            (0.985..1.0).contains(&sol.oswald_efficiency),
            "e = {}",
            sol.oswald_efficiency
        );
    }

    #[test]
    fn moment_about_root_le_is_quarter_chord_for_one_chordwise_panel() {
        let (wing, panels) = rect_wing(10, 1);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        // All lift acts on the bound vortices at c/4: Cm_LE = −CL/4
        assert!(
            (sol.cm / sol.cl + 0.25).abs() < 1e-9,
            "Cm/CL should be -0.25, got {}",
            sol.cm / sol.cl
        );
    }

    #[test]
    fn solution_is_independent_of_physical_scale() {
        let alpha = 5.0_f64.to_radians();
        let solve_at = |scale: f64| {
            let wing = WingGeometry::rectangular(6.0 * scale, 1.0 * scale, 10, 4);
            solve(&generate_panels(&wing), &wing, alpha, 30.0).expect("solve")
        };
        let base = solve_at(1.0);
        for scale in [1e-3, 1e-2, 1e2] {
            let s = solve_at(scale);
            assert!((s.cl - base.cl).abs() < 1e-9, "CL at scale {scale}");
            assert!((s.cdi - base.cdi).abs() < 1e-9, "CDi at scale {scale}");
            assert!((s.cm - base.cm).abs() < 1e-9, "Cm at scale {scale}");
        }
    }

    #[test]
    fn mismatched_or_degenerate_wing_errors_instead_of_panicking() {
        let (_, panels) = rect_wing(10, 2);
        let other = WingGeometry::rectangular(6.0, 1.0, 5, 2);
        assert!(matches!(
            solve(&panels, &other, 0.05, 1.0),
            Err(PavanError::InvalidGeometry(_))
        ));
        assert!(solve_multi(&panels, &other, &[0.05], 1.0).is_err());
        let zero_span = WingGeometry::rectangular(0.0, 1.0, 10, 2);
        assert!(solve(&panels, &zero_span, 0.05, 1.0).is_err());
        let (wing, _) = rect_wing(10, 2);
        assert!(matches!(
            solve(&panels, &wing, f64::NAN, 1.0),
            Err(PavanError::InvalidAngle(_))
        ));
        assert!(solve(&panels, &wing, 0.05, f64::NAN).is_err());
    }

    #[test]
    fn overflowing_lattice_generates_no_panels() {
        let wing = WingGeometry::rectangular(6.0, 1.0, usize::MAX, 2);
        assert!(generate_panels(&wing).is_empty());
        assert_eq!(wing.total_panels(), usize::MAX);
    }

    #[test]
    fn biot_savart_magnitude() {
        // Unit segment, point 1 m off its midpoint: V = (1/4π)·2·(0.5/√1.25)
        let v = biot_savart_segment(
            DVec3::new(0.5, 1.0, 0.0),
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(1.0, 0.0, 0.0),
        );
        let expected = (1.0 / (4.0 * PI)) * 2.0 * (0.5 / 1.25_f64.sqrt());
        assert!((v.z - expected).abs() < 1e-12, "got {}", v.z);
    }

    #[test]
    fn semi_infinite_leg_matches_long_segment() {
        let p = DVec3::new(0.3, 0.7, 0.2);
        let a = DVec3::new(0.0, 0.0, 0.0);
        let exact = semi_infinite_vortex(p, a, DVec3::X);
        let long = biot_savart_segment(p, a, DVec3::new(1e7, 0.0, 0.0));
        assert!((exact - long).length() < 1e-9, "{exact:?} vs {long:?}");
    }

    #[test]
    fn tapered_wing_positive_lift() {
        let wing = WingGeometry::tapered(6.0, 1.5, 0.5, 10, 2);
        let panels = generate_panels(&wing);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        assert!(sol.cl > 0.1, "tapered wing should produce lift");
    }

    #[test]
    fn convergence_with_panel_count() {
        let wing_lo = WingGeometry::rectangular(6.0, 1.0, 5, 1);
        let wing_hi = WingGeometry::rectangular(6.0, 1.0, 20, 2);
        let panels_lo = generate_panels(&wing_lo);
        let panels_hi = generate_panels(&wing_hi);

        let sol_lo = solve(&panels_lo, &wing_lo, 5.0_f64.to_radians(), 1.0).expect("solve");
        let sol_hi = solve(&panels_hi, &wing_hi, 5.0_f64.to_radians(), 1.0).expect("solve");

        // Both should give roughly similar CL
        let diff = (sol_lo.cl - sol_hi.cl).abs();
        assert!(
            diff < 0.15,
            "CL should converge: lo={}, hi={}, diff={}",
            sol_lo.cl,
            sol_hi.cl,
            diff
        );
    }

    // --- solve_multi ---

    #[test]
    fn solve_multi_matches_individual() {
        let (wing, panels) = rect_wing(6, 2);
        let alphas = [0.0, 3.0_f64.to_radians(), 5.0_f64.to_radians()];
        let multi = solve_multi(&panels, &wing, &alphas, 1.0).expect("solve_multi");

        for (i, &alpha) in alphas.iter().enumerate() {
            let single = solve(&panels, &wing, alpha, 1.0).expect("solve");
            assert!(
                (multi[i].cl - single.cl).abs() < 1e-10,
                "CL mismatch at alpha[{i}]"
            );
            assert!(
                (multi[i].cdi - single.cdi).abs() < 1e-10,
                "CDi mismatch at alpha[{i}]"
            );
            assert!(
                (multi[i].cm - single.cm).abs() < 1e-10,
                "Cm mismatch at alpha[{i}]"
            );
        }
    }

    #[test]
    fn solve_multi_empty_alphas() {
        let (wing, panels) = rect_wing(6, 2);
        let results = solve_multi(&panels, &wing, &[], 1.0).expect("solve_multi");
        assert!(results.is_empty());
    }

    // --- Error cases ---

    #[test]
    fn too_many_panels_errors_before_allocating() {
        // 2 × 33 × 64 = 4224 panels > MAX_VLM_PANELS; the lattice itself is cheap
        let wing = WingGeometry::rectangular(6.0, 1.0, 33, 64);
        let panels = generate_panels(&wing);
        assert_eq!(panels.len(), 4224);
        let err = solve(&panels, &wing, 0.05, 1.0);
        assert!(
            matches!(err, Err(PavanError::InvalidGeometry(_))),
            "{err:?}"
        );
        assert!(solve_multi(&panels, &wing, &[0.05], 1.0).is_err());
    }

    #[test]
    fn too_few_panels_errors() {
        let wing = WingGeometry::rectangular(6.0, 1.0, 1, 1);
        let panels = vec![]; // empty
        assert!(solve(&panels, &wing, 0.0, 1.0).is_err());
    }

    #[test]
    fn zero_velocity_errors() {
        let (wing, panels) = rect_wing(6, 2);
        assert!(solve(&panels, &wing, 0.0, 0.0).is_err());
    }

    // --- Geometry presets ---

    #[test]
    fn rectangular_reference_area() {
        let wing = WingGeometry::rectangular(6.0, 1.0, 10, 2);
        assert!((wing.reference_area() - 6.0).abs() < f64::EPSILON);
    }

    #[test]
    fn rectangular_aspect_ratio() {
        let wing = WingGeometry::rectangular(6.0, 1.0, 10, 2);
        assert!((wing.aspect_ratio() - 6.0).abs() < f64::EPSILON);
    }

    #[test]
    fn tapered_reference_area() {
        let wing = WingGeometry::tapered(10.0, 2.0, 1.0, 10, 2);
        // S = 10 × (2 + 1) / 2 = 15
        assert!((wing.reference_area() - 15.0).abs() < f64::EPSILON);
    }

    #[test]
    fn oswald_efficiency_fn() {
        // CL=0.5, CDi=0.005, AR=8 → e = 0.25/(π·8·0.005) = 0.25/0.1257 ≈ 1.99
        // That's high — just testing the formula works
        let e = oswald_efficiency(0.5, 0.0133, 6.0);
        assert!(e > 0.5 && e < 1.5, "e should be reasonable, got {e}");
    }

    // --- Guard clause coverage ---

    #[test]
    fn total_panels_count() {
        let wing = WingGeometry::rectangular(6.0, 1.0, 10, 3);
        assert_eq!(wing.total_panels(), 60);
    }

    #[test]
    fn zero_span_area_and_ar() {
        let wing = WingGeometry::rectangular(0.0, 1.0, 5, 2);
        assert_eq!(wing.reference_area(), 0.0);
        assert_eq!(wing.aspect_ratio(), 0.0);
    }

    #[test]
    fn solve_zero_velocity_errors() {
        let (wing, panels) = rect_wing(6, 2);
        assert!(solve(&panels, &wing, 0.0, 0.0).is_err());
    }

    #[test]
    fn solve_multi_zero_velocity_errors() {
        let (wing, panels) = rect_wing(6, 2);
        assert!(solve_multi(&panels, &wing, &[0.0], 0.0).is_err());
    }

    #[test]
    fn solve_multi_too_few_panels_errors() {
        let wing = WingGeometry::rectangular(6.0, 1.0, 1, 1);
        assert!(solve_multi(&[], &wing, &[0.0], 1.0).is_err());
    }

    #[test]
    fn biot_savart_coincident_endpoints() {
        // a == b → zero-length segment
        let v = biot_savart_segment(
            DVec3::new(1.0, 1.0, 0.0),
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(0.0, 0.0, 0.0),
        );
        assert_eq!(v, DVec3::ZERO);
    }

    #[test]
    fn biot_savart_point_near_endpoint() {
        let v = biot_savart_segment(
            DVec3::new(1e-15, 0.0, 0.0),
            DVec3::new(0.0, 0.0, 0.0),
            DVec3::new(1.0, 0.0, 0.0),
        );
        // Should return zero due to core cutoff
        assert_eq!(v, DVec3::ZERO);
    }

    #[test]
    fn wing_geometry_serde() {
        let wing = WingGeometry::rectangular(6.0, 1.0, 10, 2);
        let json = serde_json::to_string(&wing).expect("serialize");
        let back: WingGeometry = serde_json::from_str(&json).expect("deserialize");
        assert!((back.span - wing.span).abs() < f64::EPSILON);
    }

    // --- Dihedral ---

    fn dihedral_wing(deg: f64) -> (WingGeometry, Vec<VlmPanel>) {
        let mut wing = WingGeometry::rectangular(8.0, 1.0, 20, 1);
        wing.dihedral_rad = deg.to_radians();
        let panels = generate_panels(&wing);
        (wing, panels)
    }

    /// Near-field induced drag: Kutta–Joukowski on every bound vortex with the
    /// velocity all horseshoes induce at its midpoint.
    fn near_field_cdi(panels: &[VlmPanel], sol: &VlmSolution, wing: &WingGeometry) -> f64 {
        let mut drag = 0.0;
        for (i, p) in panels.iter().enumerate() {
            let mid = 0.5 * (p.bound[0] + p.bound[1]);
            let mut v = DVec3::ZERO;
            for (j, q) in panels.iter().enumerate() {
                v += horseshoe_influence(q, mid) * sol.circulation[j];
            }
            drag += sol.circulation[i] * v.cross(p.bound[1] - p.bound[0]).x;
        }
        drag / (0.5 * wing.reference_area())
    }

    #[test]
    fn dihedral_trefftz_drag_matches_near_field() {
        // Unswept, untwisted, one chordwise panel: the Trefftz-plane and near-field
        // drags are the same integral, so they must agree to rounding. The flat
        // Trefftz formula was 8.8% high at 30° and 34% high at 45°.
        for deg in [0.0, 10.0, 30.0, 45.0] {
            let (wing, panels) = dihedral_wing(deg);
            let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
            let near = near_field_cdi(&panels, &sol, &wing);
            assert!(
                ((sol.cdi - near) / near).abs() < 1e-9,
                "Γ {deg}°: Trefftz {} vs near field {near}",
                sol.cdi
            );
        }
    }

    #[test]
    fn dihedral_wing_known_values() {
        // AR 8, 20 strips per semi-span, α = 5°. Span efficiency is referenced to
        // the projected span, so a non-planar wing can exceed 1.
        let (wing, panels) = dihedral_wing(30.0);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        assert!((sol.cl - 0.367_039).abs() < 1e-6, "CL {}", sol.cl);
        assert!((sol.cdi - 0.005_240_6).abs() < 1e-7, "CDi {}", sol.cdi);
        assert!(
            (sol.oswald_efficiency - 1.0228).abs() < 1e-4,
            "e {}",
            sol.oswald_efficiency
        );
        // Small dihedral barely changes a flat wing
        let (flat_wing, flat_panels) = dihedral_wing(0.0);
        let flat = solve(&flat_panels, &flat_wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        let (w5, p5) = dihedral_wing(5.0);
        let five = solve(&p5, &w5, 5.0_f64.to_radians(), 1.0).expect("solve");
        assert!((five.cl / flat.cl - 1.0).abs() < 0.005);
    }

    #[test]
    fn dihedral_angle_is_measured_on_the_projected_span() {
        let deg = 30.0_f64;
        let (_, panels) = dihedral_wing(deg);
        for p in panels.iter().filter(|p| p.bound[0].y >= 0.0) {
            let d = p.bound[1] - p.bound[0];
            let angle = d.z.atan2(d.y).to_degrees();
            assert!((angle - deg).abs() < 1e-9, "strip angle {angle}°");
        }
    }

    #[test]
    fn sweep_or_dihedral_at_ninety_degrees_is_rejected() {
        for (sweep, dihedral) in [(FRAC_PI_2, 0.0), (0.0, -FRAC_PI_2), (0.0, 2.0)] {
            let mut wing = WingGeometry::rectangular(8.0, 1.0, 4, 1);
            wing.sweep_le_rad = sweep;
            wing.dihedral_rad = dihedral;
            let panels = generate_panels(&wing);
            assert!(solve(&panels, &wing, 0.05, 1.0).is_err());
        }
    }

    #[test]
    fn vlm_solution_serde() {
        let (wing, panels) = rect_wing(6, 2);
        let sol = solve(&panels, &wing, 5.0_f64.to_radians(), 1.0).expect("solve");
        let json = serde_json::to_string(&sol).expect("serialize");
        let back: VlmSolution = serde_json::from_str(&json).expect("deserialize");
        assert!((back.cl - sol.cl).abs() < f64::EPSILON);
    }
}
