use serde::{Deserialize, Serialize};

/// Surface coordinate list: Vec of (x, y) points normalized to chord = 1.
pub type SurfacePoints = Vec<(f64, f64)>;

/// NACA 4-digit thickness distribution coefficients.
const NACA_A0: f64 = 0.2969;
const NACA_A1: f64 = 0.1260;
const NACA_A2: f64 = 0.3516;
const NACA_A3: f64 = 0.2843;
const NACA_A4: f64 = 0.1015;

/// NACA 4-digit airfoil profile.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct NacaProfile {
    /// Maximum camber as fraction of chord (first digit / 100).
    pub max_camber: f64,
    /// Location of max camber as fraction of chord (second digit / 10).
    pub camber_position: f64,
    /// Maximum thickness as fraction of chord (last two digits / 100).
    pub max_thickness: f64,
}

impl NacaProfile {
    /// Create from NACA 4 digits (e.g., 2412 → camber=0.02, pos=0.4, thickness=0.12).
    ///
    /// Each argument is meant to be a single digit (0–9); larger values are
    /// accepted and scaled the same way, without overflow.
    #[must_use]
    #[inline]
    pub fn from_digits(d1: u8, d2: u8, d3: u8, d4: u8) -> Self {
        Self {
            max_camber: f64::from(d1) / 100.0,
            camber_position: f64::from(d2) / 10.0,
            max_thickness: (f64::from(d3) * 10.0 + f64::from(d4)) / 100.0,
        }
    }

    /// NACA 0012 — symmetric, 12% thickness.
    #[must_use]
    pub fn naca0012() -> Self {
        Self::from_digits(0, 0, 1, 2)
    }

    /// NACA 2412 — 2% camber at 40% chord, 12% thickness.
    #[must_use]
    pub fn naca2412() -> Self {
        Self::from_digits(2, 4, 1, 2)
    }

    /// NACA 4415 — 4% camber at 40% chord, 15% thickness.
    #[must_use]
    pub fn naca4415() -> Self {
        Self::from_digits(4, 4, 1, 5)
    }

    /// Is this a symmetric airfoil (zero camber)?
    #[must_use]
    #[inline]
    pub fn is_symmetric(&self) -> bool {
        self.max_camber.abs() < f64::EPSILON
    }

    /// Generate upper and lower surface coordinates.
    ///
    /// Returns (upper_points, lower_points), each as Vec<(x, y)> normalized to
    /// chord = 1, ordered from the leading edge (x = 0) to the trailing edge
    /// (x = 1). Stations use full-cosine spacing, x = ½(1 − cos(πi/(n−1))),
    /// which clusters points at the leading and trailing edges where the
    /// curvature is — this is what the panel method needs to converge.
    ///
    /// Returns empty vectors if `num_points` points cannot be allocated.
    #[must_use]
    pub fn surface_coordinates(&self, num_points: usize) -> (SurfacePoints, SurfacePoints) {
        let mut upper = Vec::new();
        let mut lower = Vec::new();
        if upper.try_reserve_exact(num_points).is_err()
            || lower.try_reserve_exact(num_points).is_err()
        {
            tracing::warn!("cannot allocate {num_points} airfoil surface points");
            return (Vec::new(), Vec::new());
        }
        let t = self.max_thickness;
        let last = num_points.saturating_sub(1).max(1) as f64;
        let symmetric = self.is_symmetric();

        // (cos φ, sin φ) for φ = πi/(n−1), advanced by a rotation each step
        // instead of one `cos` per point (error grows ~i·ε, ≈1e-13 at 1000).
        let (sin_d, cos_d) = (std::f64::consts::PI / last).sin_cos();
        let (mut cos_phi, mut sin_phi) = (1.0_f64, 0.0_f64);

        for i in 0..num_points {
            let x = if i + 1 == num_points && num_points > 1 {
                1.0
            } else {
                (0.5 * (1.0 - cos_phi)).clamp(0.0, 1.0)
            };
            let next_cos = cos_phi * cos_d - sin_phi * sin_d;
            sin_phi = sin_phi * cos_d + cos_phi * sin_d;
            cos_phi = next_cos;

            // Thickness distribution (NACA formula)
            let yt = 5.0
                * t
                * (NACA_A0 * x.sqrt() - NACA_A1 * x - NACA_A2 * x * x + NACA_A3 * x * x * x
                    - NACA_A4 * x * x * x * x);

            if symmetric {
                upper.push((x, yt));
                lower.push((x, -yt));
            } else {
                // θ = atan(dyc/dx): sin θ = s/√(1+s²), cos θ = 1/√(1+s²)
                let (yc, slope) = self.camber_at(x);
                let cos_t = 1.0 / (1.0 + slope * slope).sqrt();
                let sin_t = slope * cos_t;
                upper.push((x - yt * sin_t, yc + yt * cos_t));
                lower.push((x + yt * sin_t, yc - yt * cos_t));
            }
        }

        (upper, lower)
    }

    /// Camber line height and slope at position x (0–1).
    fn camber_at(&self, x: f64) -> (f64, f64) {
        let m = self.max_camber;
        let p = self.camber_position;

        if m.abs() < f64::EPSILON || p.abs() < f64::EPSILON {
            return (0.0, 0.0);
        }

        // The forward branch also covers p ≥ 1 (all of the chord ahead of the
        // max-camber point), where the aft branch would divide by (1 - p)² = 0.
        if x < p || p >= 1.0 {
            let yc = m / (p * p) * (2.0 * p * x - x * x);
            let dyc = 2.0 * m / (p * p) * (p - x);
            (yc, dyc)
        } else {
            let one_minus_p = 1.0 - p;
            let yc = m / (one_minus_p * one_minus_p) * ((1.0 - 2.0 * p) + 2.0 * p * x - x * x);
            let dyc = 2.0 * m / (one_minus_p * one_minus_p) * (p - x);
            (yc, dyc)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use serde_json;

    #[test]
    fn naca0012_is_symmetric() {
        assert!(NacaProfile::naca0012().is_symmetric());
    }

    #[test]
    fn naca2412_is_not_symmetric() {
        assert!(!NacaProfile::naca2412().is_symmetric());
    }

    #[test]
    fn naca0012_symmetric_surface() {
        let profile = NacaProfile::naca0012();
        let (upper, lower) = profile.surface_coordinates(50);
        // Symmetric: upper y = -lower y at each x
        for (u, l) in upper.iter().zip(lower.iter()) {
            assert!(
                (u.1 + l.1).abs() < 1e-10,
                "symmetric airfoil should have y_upper = -y_lower"
            );
        }
    }

    #[test]
    fn naca2412_has_camber() {
        let profile = NacaProfile::naca2412();
        let (upper, _lower) = profile.surface_coordinates(50);
        // At ~40% chord, upper surface should be above symmetric position
        let mid = &upper[20]; // ~40% of 50 points
        assert!(
            mid.1 > 0.0,
            "cambered airfoil should have positive y on upper surface"
        );
    }

    #[test]
    fn surface_starts_and_ends_near_zero() {
        let profile = NacaProfile::naca0012();
        let (upper, _) = profile.surface_coordinates(100);
        assert!(upper[0].1.abs() < 0.01, "leading edge should be near y=0");
        assert!(
            upper.last().unwrap().1.abs() < 0.01,
            "trailing edge should be near y=0"
        );
    }

    #[test]
    fn from_digits_values() {
        let p = NacaProfile::from_digits(2, 4, 1, 2);
        assert!((p.max_camber - 0.02).abs() < f64::EPSILON);
        assert!((p.camber_position - 0.4).abs() < f64::EPSILON);
        assert!((p.max_thickness - 0.12).abs() < f64::EPSILON);
    }

    #[test]
    fn max_thickness_is_twelve_percent() {
        // NACA 0012: 2·y_t peaks at 0.1200 near x = 0.30
        let profile = NacaProfile::naca0012();
        let (upper, lower) = profile.surface_coordinates(201);
        let (x_max, t_max) = upper
            .iter()
            .zip(lower.iter())
            .map(|(u, l)| (u.0, u.1 - l.1))
            .fold((0.0, 0.0), |acc, v| if v.1 > acc.1 { v } else { acc });
        assert!((t_max - 0.12).abs() < 2e-4, "max thickness {t_max}");
        assert!((x_max - 0.30).abs() < 0.02, "at x = {x_max}");
    }

    #[test]
    fn cosine_spacing_clusters_at_edges() {
        let (upper, _) = NacaProfile::naca0012().surface_coordinates(51);
        assert_eq!(upper[0].0, 0.0);
        assert!((upper[50].0 - 1.0).abs() < 1e-15);
        assert!((upper[25].0 - 0.5).abs() < 1e-12);
        // First interval near the LE is much finer than one at mid-chord
        assert!(upper[1].0 - upper[0].0 < 0.1 * (upper[26].0 - upper[25].0));
    }

    #[test]
    fn from_digits_large_values_do_not_overflow() {
        let p = NacaProfile::from_digits(0, 0, 30, 0);
        assert!((p.max_thickness - 3.0).abs() < f64::EPSILON);
    }

    #[test]
    fn camber_position_at_trailing_edge_is_finite() {
        let p = NacaProfile::from_digits(2, 10, 1, 2);
        let (upper, lower) = p.surface_coordinates(20);
        assert!(
            upper
                .iter()
                .chain(lower.iter())
                .all(|(x, y)| x.is_finite() && y.is_finite())
        );
    }

    #[test]
    fn unallocatable_point_count_returns_empty() {
        let (upper, lower) = NacaProfile::naca0012().surface_coordinates(usize::MAX);
        assert!(upper.is_empty() && lower.is_empty());
    }

    // --- Edge cases ---

    #[test]
    fn naca4415_properties() {
        let p = NacaProfile::naca4415();
        assert!((p.max_camber - 0.04).abs() < f64::EPSILON);
        assert!((p.camber_position - 0.4).abs() < f64::EPSILON);
        assert!((p.max_thickness - 0.15).abs() < f64::EPSILON);
        assert!(!p.is_symmetric());
    }

    #[test]
    fn surface_coordinates_two_points() {
        // Minimum useful: 2 points (leading + trailing edge)
        let profile = NacaProfile::naca0012();
        let (upper, lower) = profile.surface_coordinates(2);
        assert_eq!(upper.len(), 2);
        assert_eq!(lower.len(), 2);
    }

    #[test]
    fn cambered_upper_above_lower() {
        let profile = NacaProfile::naca2412();
        let (upper, lower) = profile.surface_coordinates(50);
        // Mid-chord points: upper should generally be above lower
        for i in 1..49 {
            assert!(
                upper[i].1 > lower[i].1,
                "upper surface should be above lower at point {i}"
            );
        }
    }

    #[test]
    fn naca4415_thicker_than_0012() {
        let thin = NacaProfile::naca0012();
        let thick = NacaProfile::naca4415();
        let (u_thin, l_thin) = thin.surface_coordinates(100);
        let (u_thick, l_thick) = thick.surface_coordinates(100);
        let max_t_thin: f64 = u_thin
            .iter()
            .zip(l_thin.iter())
            .map(|(u, l)| u.1 - l.1)
            .fold(0.0_f64, f64::max);
        let max_t_thick: f64 = u_thick
            .iter()
            .zip(l_thick.iter())
            .map(|(u, l)| u.1 - l.1)
            .fold(0.0_f64, f64::max);
        assert!(
            max_t_thick > max_t_thin,
            "NACA 4415 should be thicker than NACA 0012"
        );
    }

    #[test]
    fn camber_at_zero_camber_position() {
        // NacaProfile with zero camber position → camber_at returns (0,0)
        let p = NacaProfile::from_digits(2, 0, 1, 2);
        let (upper, lower) = p.surface_coordinates(10);
        // Should still produce valid coordinates
        assert!(upper.len() == 10);
        assert!(lower.len() == 10);
    }

    #[test]
    fn serde_round_trip() {
        let profile = NacaProfile::naca2412();
        let json = serde_json::to_string(&profile).expect("serialize");
        let back: NacaProfile = serde_json::from_str(&json).expect("deserialize");
        assert!((back.max_camber - profile.max_camber).abs() < f64::EPSILON);
        assert!((back.camber_position - profile.camber_position).abs() < f64::EPSILON);
        assert!((back.max_thickness - profile.max_thickness).abs() < f64::EPSILON);
    }
}
