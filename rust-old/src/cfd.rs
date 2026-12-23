//! CFD integration with pravash Navier-Stokes solver.
//!
//! Bridges pavan's aerodynamic types with pravash's grid-based fluid solver
//! for viscous flow simulation around airfoils. Feature-gated behind `cfd`.
//!
//! # Method
//!
//! Each [`AirfoilCfd::step`] runs one pravash [`FluidGrid`] step
//! (semi-Lagrangian advection, implicit diffusion, pressure projection) and
//! then three pavan stages:
//!
//! 1. **Far field.** The domain is periodic in x and y (the only pravash
//!    boundary that lets mass cross the domain). A fringe over the last 15%
//!    of the width and sponges over the top and bottom 10% relax the velocity
//!    to the freestream, so the wake is removed before it wraps round and the
//!    seams act as a freestream far field; the pressure solve holds p = p∞
//!    on the outer ring.
//! 2. **Body.** pravash's projection does not know the airfoil, so pavan
//!    zeroes the velocity in solid cells and runs a second, body-aware
//!    projection: a cut-cell Poisson problem with each face weighted by its
//!    open fraction from the true NACA surface (no flow through the body, so
//!    the section carries circulation), solved by Jacobi-preconditioned CG.
//! 3. **Forces.** Lift and pitching moment integrate the pressure in the
//!    fluid cells just outside the surface; drag comes from a control-volume
//!    momentum balance, so it includes friction and does not depend on the
//!    staircase surface.
//!
//! The automatic timestep advances the freestream one cell per step
//! (Courant number 1), where semi-Lagrangian advection is least diffusive.
//!
//! # Accuracy
//!
//! Interpolation in the semi-Lagrangian advection acts as a viscosity of
//! order V·dx, so the simulated flow is **laminar at an effective Reynolds
//! number of order 10²** (roughly 10–20 × the cells per chord, judged from
//! the boundary-layer thickness), whatever the physical
//! Reynolds number. Results are those of such a low-Re flow. For NACA 0012
//! at 5° (V∞ = 20 m/s, ~10–24 cells per chord): Cl 0.31–0.35, about half the
//! inviscid 0.60 of [`crate::panel`]; total Cd 0.11–0.22, falling with
//! resolution; Cl(0°) = 0 and Cl(−α) = −Cl(α) to < 2%; mass flux through the
//! domain within 1% of U∞·H; peak speed ≈ 1.1·V∞. Above ~25 cells per chord
//! the leading-edge flow becomes unsteady and the mean Cl drops (0.21 at
//! 32 cells). Use [`crate::panel`] / [`crate::vlm`] for inviscid design
//! numbers and this module for viscous, low-Re trends and visualization.

use serde::{Deserialize, Serialize};

use pravash::grid::{BoundaryCondition, FluidGrid, GridConfig};

use crate::airfoil::NacaProfile;
use crate::atmosphere;
use crate::error::{PavanError, Result};
use crate::forces;
use crate::panel::{Panel, PanelSolution};

/// Upper bound on [`AirfoilCfdConfig::surface_points`].
const MAX_SURFACE_POINTS: usize = 100_000;

/// Fraction of the domain width, ending at the periodic x seam, over which
/// the wake is relaxed back to the freestream (fringe region).
const FRINGE_FRACTION: f64 = 0.15;
/// Fraction of the domain height at the top and at the bottom over which the
/// velocity is relaxed to the freestream (far-field sponge).
const SPONGE_FRACTION: f64 = 0.1;
/// Relative residual at which the body-aware pressure solve stops.
const BODY_PROJECTION_TOL: f64 = 1e-6;
/// Minimum CG iteration budget for the body-aware pressure solve.
const MIN_BODY_CG_ITERATIONS: usize = 200;

/// Freestream Courant number for the automatic timestep. Semi-Lagrangian
/// advection with linear interpolation is exact at a Courant number of 1 and
/// most diffusive near 0.5, so stepping one cell per step in the freestream
/// keeps numerical viscosity lowest (it is stable for any Courant number).
const AUTO_COURANT: f64 = 1.0;

/// Automatic timestep: freestream Courant number [`AUTO_COURANT`], limited
/// by explicit-diffusion stability dx²/(4ν) for very viscous flows.
#[inline]
fn auto_timestep(dx: f64, v_inf: f64, kinematic_viscosity: f64) -> f64 {
    let mut dt = AUTO_COURANT * dx / v_inf;
    if kinematic_viscosity > 0.0 {
        dt = dt.min(dx * dx / (4.0 * kinematic_viscosity));
    }
    dt.max(1e-12)
}

/// Control volume for the drag balance: the airfoil's cell bounding box
/// grown by half a chord on each side, kept out of the fringe, the sponges
/// and the outer ring. Returns (x0, x1, y0, y1) in cells.
fn control_volume_box(
    nx: usize,
    ny: usize,
    x_offset: usize,
    y_center: usize,
    chord_cells: usize,
) -> (usize, usize, usize, usize) {
    let margin = (chord_cells / 2).max(3);
    let fringe = (nx as f64 * FRINGE_FRACTION).ceil() as usize;
    let sponge = (ny as f64 * SPONGE_FRACTION).ceil() as usize;
    let x0 = x_offset.saturating_sub(margin).max(1);
    let x1 = (x_offset + chord_cells + margin)
        .min(nx.saturating_sub(fringe + 1))
        .max(x0 + 1);
    let y0 = y_center.saturating_sub(margin).max(sponge + 1);
    let y1 = (y_center + margin)
        .min(ny.saturating_sub(sponge + 2))
        .max(y0 + 1);
    (x0, x1, y0, y1)
}

/// C¹ ramp: 0 for t ≤ 0, 1 for t ≥ 1, 3t² − 2t³ between.
#[inline]
fn smoothstep(t: f64) -> f64 {
    let t = t.clamp(0.0, 1.0);
    t * t * (3.0 - 2.0 * t)
}

/// Far-field relaxation weights for an `nx × ny` periodic domain: a fringe
/// over the last [`FRINGE_FRACTION`] of the width (reaching 1 at the seam
/// column, which also covers the wrapped inlet column 0) and sponges over
/// [`SPONGE_FRACTION`] of the height at the top and bottom.
fn far_field_weights(nx: usize, ny: usize) -> Vec<f64> {
    let fringe = ((nx as f64 * FRINGE_FRACTION).ceil()).max(3.0);
    let sponge = ((ny as f64 * SPONGE_FRACTION).ceil()).max(2.0);
    let mut relax = Vec::with_capacity(nx * ny);
    for y in 0..ny {
        let edge_dist = y.min(ny - 1 - y) as f64;
        let sy = smoothstep(1.0 - edge_dist / sponge);
        for x in 0..nx {
            let sx = if x == 0 {
                1.0
            } else {
                smoothstep(1.0 - (nx - 1 - x) as f64 / fringe)
            };
            relax.push(sx.max(sy));
        }
    }
    relax
}

/// Configuration for a 2D CFD simulation around an airfoil.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct AirfoilCfdConfig {
    /// Grid cells in x (streamwise).
    pub grid_nx: usize,
    /// Grid cells in y (crossflow).
    pub grid_ny: usize,
    /// Physical domain size (width, height) in meters. Cells are square with
    /// dx = width / `grid_nx`, so the simulated height is `grid_ny`·dx; a
    /// height that disagrees is logged as a warning and otherwise unused.
    pub domain_size: (f64, f64),
    /// Timestep in seconds. 0.0 (or negative) for the automatic timestep:
    /// a freestream Courant number of 1, recomputed each step.
    pub dt: f64,
    /// Freestream velocity (m/s).
    pub freestream_velocity: f64,
    /// Altitude (m) — used to derive density and viscosity from ISA.
    pub altitude: f64,
    /// Angle of attack (radians).
    pub angle_of_attack_rad: f64,
    /// Pressure-solve effort per step (must be ≥ 1). For pravash's
    /// body-blind projection: ⌈n/10⌉ multigrid V-cycles with
    /// `use_multigrid`, otherwise at most n conjugate-gradient iterations.
    /// The body-aware projection iterates to a 1e-6 relative residual with a
    /// budget of max(n, 200) iterations.
    pub pressure_iterations: usize,
    /// Use multigrid for pravash's pressure solve instead of conjugate
    /// gradient.
    pub use_multigrid: bool,
    /// Number of surface coordinate points per side for rasterization
    /// (3 to 100 000).
    pub surface_points: usize,
}

impl AirfoilCfdConfig {
    /// Sensible defaults for a given freestream velocity and altitude.
    ///
    /// Grid is 200×100 (20 cells per chord), domain is 10×5 chord-lengths,
    /// automatic timestep.
    #[must_use]
    pub fn default_for(velocity: f64, altitude: f64) -> Self {
        Self {
            grid_nx: 200,
            grid_ny: 100,
            domain_size: (10.0, 5.0),
            dt: 0.0,
            freestream_velocity: velocity,
            altitude,
            angle_of_attack_rad: 0.0,
            pressure_iterations: 40,
            use_multigrid: true,
            surface_points: 80,
        }
    }
}

/// Snapshot of a CFD solution at a given timestep.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct CfdSnapshot {
    /// Number of steps completed.
    pub step: usize,
    /// Simulation time (seconds).
    pub time: f64,
    /// Lift coefficient, from the surface pressure.
    pub cl: f64,
    /// Total drag coefficient (pressure + friction), from a control-volume
    /// momentum balance around the airfoil.
    pub cd: f64,
    /// Pitch moment coefficient about quarter-chord (nose-up positive), from
    /// the surface pressure.
    pub cm: f64,
    /// Maximum flow speed in the domain.
    pub max_speed: f64,
    /// Total kinetic energy in the domain.
    pub kinetic_energy: f64,
}

/// Where the airfoil sits on the grid (grid units) and its surfaces.
struct BodyLayout<'a> {
    upper: &'a [(f64, f64)],
    lower: &'a [(f64, f64)],
    x_offset: f64,
    y_center: f64,
    chord: f64,
}

/// Output of [`AirfoilCfd::rasterize_airfoil`].
struct RasterizedBody {
    solid: Vec<bool>,
    face_x: Vec<f64>,
    face_y: Vec<f64>,
    surface_cells: Vec<(usize, usize)>,
    surface_normals: Vec<(f64, f64)>,
}

impl RasterizedBody {
    fn empty(n: usize) -> Self {
        Self {
            solid: vec![false; n],
            face_x: vec![1.0; n],
            face_y: vec![1.0; n],
            surface_cells: Vec::new(),
            surface_normals: Vec::new(),
        }
    }
}

/// Sentinel for "no unknown" in [`BodySolver`] stencils.
const NO_UNKNOWN: u32 = u32::MAX;

/// Jacobi-preconditioned conjugate gradient for the cut-cell pressure system
/// Σ θ_f (φ_i − φ_n) = rhs_i over the fluid interior cells, with the stencil
/// built once from the body's face fractions. Neighbours on the outer ring
/// are Dirichlet (φ = 0): they add to the diagonal only.
struct BodySolver {
    /// Grid index of each unknown.
    cells: Vec<usize>,
    /// Σ θ over the cell's open faces.
    diag: Vec<f64>,
    /// (unknown index, θ) of the west, east, south and north neighbours.
    nbrs: Vec<[(u32, f64); 4]>,
    b: Vec<f64>,
    x: Vec<f64>,
    r: Vec<f64>,
    z: Vec<f64>,
    p: Vec<f64>,
    ap: Vec<f64>,
}

impl BodySolver {
    fn new(solid: &[bool], face_x: &[f64], face_y: &[f64], nx: usize, ny: usize) -> Self {
        let n = nx * ny;
        let mut index = vec![NO_UNKNOWN; n];
        let mut cells = Vec::with_capacity(n);
        for y in 1..ny - 1 {
            for i in y * nx + 1..y * nx + nx - 1 {
                if !solid[i] {
                    index[i] = u32::try_from(cells.len()).unwrap_or(NO_UNKNOWN);
                    cells.push(i);
                }
            }
        }
        let mut diag = Vec::with_capacity(cells.len());
        let mut nbrs = Vec::with_capacity(cells.len());
        for &i in &cells {
            let faces = [
                (i - 1, face_x[i - 1]),
                (i + 1, face_x[i]),
                (i - nx, face_y[i - nx]),
                (i + nx, face_y[i]),
            ];
            let mut d = 0.0;
            let mut row = [(NO_UNKNOWN, 0.0); 4];
            for (slot, (nb, theta)) in row.iter_mut().zip(faces) {
                if theta > 0.0 {
                    d += theta;
                    *slot = (index[nb], theta);
                }
            }
            diag.push(d);
            nbrs.push(row);
        }
        let m = cells.len();
        Self {
            cells,
            diag,
            nbrs,
            b: vec![0.0; m],
            x: vec![0.0; m],
            r: vec![0.0; m],
            z: vec![0.0; m],
            p: vec![0.0; m],
            ap: vec![0.0; m],
        }
    }

    /// `out = A·v`.
    fn apply(diag: &[f64], nbrs: &[[(u32, f64); 4]], v: &[f64], out: &mut [f64]) {
        for (k, o) in out.iter_mut().enumerate() {
            let mut acc = diag[k] * v[k];
            for &(nb, theta) in &nbrs[k] {
                if nb != NO_UNKNOWN {
                    acc -= theta * v[nb as usize];
                }
            }
            *o = acc;
        }
    }

    /// Solve for φ (grid-indexed; warm-started from and written back to
    /// `phi`) to relative residual `tol` or `max_iter` iterations. Returns
    /// (iterations, relative residual).
    fn solve(&mut self, rhs: &[f64], phi: &mut [f64], tol: f64, max_iter: usize) -> (usize, f64) {
        let dot = |a: &[f64], b: &[f64]| a.iter().zip(b).map(|(x, y)| x * y).sum::<f64>();
        for (k, &i) in self.cells.iter().enumerate() {
            self.b[k] = rhs[i];
            self.x[k] = phi[i];
        }
        let b_norm = dot(&self.b, &self.b).sqrt();
        if b_norm.is_nan() || b_norm <= 0.0 {
            return (0, 0.0);
        }
        Self::apply(&self.diag, &self.nbrs, &self.x, &mut self.ap);
        for k in 0..self.r.len() {
            self.r[k] = self.b[k] - self.ap[k];
            self.z[k] = self.r[k] / self.diag[k];
            self.p[k] = self.z[k];
        }
        let mut rz = dot(&self.r, &self.z);
        let mut iterations = 0;
        let mut residual = dot(&self.r, &self.r).sqrt() / b_norm;
        while iterations < max_iter && residual > tol {
            Self::apply(&self.diag, &self.nbrs, &self.p, &mut self.ap);
            let pap = dot(&self.p, &self.ap);
            if pap.is_nan() || pap <= 0.0 {
                break;
            }
            let alpha = rz / pap;
            for k in 0..self.x.len() {
                self.x[k] += alpha * self.p[k];
                self.r[k] -= alpha * self.ap[k];
                self.z[k] = self.r[k] / self.diag[k];
            }
            let rz_new = dot(&self.r, &self.z);
            let beta = rz_new / rz;
            rz = rz_new;
            for k in 0..self.p.len() {
                self.p[k] = self.z[k] + beta * self.p[k];
            }
            iterations += 1;
            residual = dot(&self.r, &self.r).sqrt() / b_norm;
        }
        for (k, &i) in self.cells.iter().enumerate() {
            phi[i] = self.x[k];
        }
        (iterations, residual)
    }
}

/// Manages a 2D airfoil CFD simulation wrapping [`pravash::grid::FluidGrid`].
pub struct AirfoilCfd {
    grid: FluidGrid,
    grid_config: GridConfig,
    /// Grid cells marked as solid (airfoil interior).
    solid: Vec<bool>,
    /// Surface boundary cells with outward normals for force integration.
    surface_cells: Vec<(usize, usize)>,
    surface_normals: Vec<(f64, f64)>,
    /// Freestream velocity components (vx, vy).
    freestream: (f64, f64),
    /// Dynamic pressure for coefficient normalization.
    q_inf: f64,
    /// Chord length in grid cells.
    chord_cells: usize,
    /// Grid cell size (m).
    dx: f64,
    /// ISA viscosity for auto-CFL.
    viscosity: f64,
    /// Auto-CFL mode.
    auto_dt: bool,
    /// Per-cell far-field relaxation weight σ ∈ [0, 1]: after each step the
    /// velocity is pulled toward the freestream by σ·(u∞ − u). Non-zero only
    /// in the fringe before the periodic x seam and the sponges at the
    /// top/bottom seam.
    relax: Vec<f64>,
    /// Open fraction of the face between cell i and i+1 (cut-cell weight).
    face_x: Vec<f64>,
    /// Open fraction of the face between cell i and i+nx.
    face_y: Vec<f64>,
    /// Pressure (solver units, m²/s) of the body-aware projection that pavan
    /// runs after each pravash step; warm start for the next solve.
    body_pressure: Vec<f64>,
    /// pravash pressure + `body_pressure`: the field forces are integrated on.
    pressure_total: Vec<f64>,
    /// Preconditioned CG for the cut-cell pressure system (fixed stencil).
    body_solver: BodySolver,
    /// Control volume for the drag balance, cell bounds (x0, x1, y0, y1).
    cv_box: (usize, usize, usize, usize),
    /// Velocity integral ∫u dA, ∫v dA over the control volume at the last step.
    cv_momentum: Option<(f64, f64)>,
    /// d/dt of the control-volume momentum over the last step.
    cv_momentum_rate: (f64, f64),
    /// Scratch right-hand side for the body projection.
    body_rhs: Vec<f64>,
    /// Current step count.
    steps: usize,
    /// Current simulation time.
    time: f64,
}

impl AirfoilCfd {
    /// Create a new CFD simulation for the given airfoil and configuration.
    ///
    /// # Errors
    ///
    /// - [`PavanError::InvalidVelocity`] for a non-positive or non-finite
    ///   freestream velocity.
    /// - [`PavanError::InvalidAngle`] for a non-finite angle of attack.
    /// - [`PavanError::InvalidAltitude`] for a non-finite altitude.
    /// - [`PavanError::InvalidGeometry`] for a grid smaller than 20×10 or too
    ///   large to index, a non-positive domain width, `surface_points`
    ///   outside 3..=100 000, or an airfoil that rasterizes to no cells.
    /// - [`PavanError::ComputationError`] for a non-finite timestep, zero
    ///   `pressure_iterations`, or a grid pravash rejects.
    pub fn new(profile: &NacaProfile, config: &AirfoilCfdConfig) -> Result<Self> {
        if !(config.freestream_velocity.is_finite() && config.freestream_velocity > 0.0) {
            return Err(PavanError::InvalidVelocity(
                "freestream velocity must be positive and finite".into(),
            ));
        }
        if !config.angle_of_attack_rad.is_finite() {
            return Err(PavanError::InvalidAngle(
                "angle of attack must be finite".into(),
            ));
        }
        if !config.altitude.is_finite() {
            return Err(PavanError::InvalidAltitude(
                "altitude must be finite".into(),
            ));
        }
        if !config.dt.is_finite() {
            return Err(PavanError::ComputationError(
                "timestep must be finite (0 for auto-CFL)".into(),
            ));
        }
        if config.pressure_iterations == 0 {
            return Err(PavanError::ComputationError(
                "pressure_iterations must be at least 1".into(),
            ));
        }
        if config.grid_nx < 20 || config.grid_ny < 10 {
            return Err(PavanError::InvalidGeometry(
                "grid must be at least 20×10".into(),
            ));
        }
        let Some(n_cells) = config.grid_nx.checked_mul(config.grid_ny) else {
            return Err(PavanError::InvalidGeometry(
                "grid cell count overflows".into(),
            ));
        };
        if !(3..=MAX_SURFACE_POINTS).contains(&config.surface_points) {
            return Err(PavanError::InvalidGeometry(format!(
                "surface_points must be in 3..={MAX_SURFACE_POINTS}, got {}",
                config.surface_points
            )));
        }
        let (width, height) = config.domain_size;
        if !(width.is_finite() && width > 0.0) {
            return Err(PavanError::InvalidGeometry(
                "domain width must be positive and finite".into(),
            ));
        }

        let dx = width / config.grid_nx as f64;
        let grid_height = dx * config.grid_ny as f64;
        if (grid_height - height).abs() > 1e-9 * grid_height.max(height.abs()) {
            tracing::warn!(
                "domain height {height} m differs from grid_ny·dx = {grid_height} m; \
                 cells are square, so the simulated height is {grid_height} m"
            );
        }

        // ISA properties at altitude
        let rho = atmosphere::standard_density(config.altitude);
        let temp = atmosphere::standard_temperature(config.altitude);
        let mu = forces::air_dynamic_viscosity(temp);
        let viscosity = mu / rho; // kinematic viscosity

        // Freestream components
        let cos_a = config.angle_of_attack_rad.cos();
        let sin_a = config.angle_of_attack_rad.sin();
        let vx_inf = config.freestream_velocity * cos_a;
        let vy_inf = config.freestream_velocity * sin_a;
        let q_inf = atmosphere::dynamic_pressure(rho, config.freestream_velocity);

        // Create grid
        let mut grid = FluidGrid::new(config.grid_nx, config.grid_ny, dx).map_err(|e| {
            PavanError::ComputationError(format!("failed to create fluid grid: {e}"))
        })?;

        // Initialize freestream everywhere
        for val in grid.vx.iter_mut() {
            *val = vx_inf;
        }
        for val in grid.vy.iter_mut() {
            *val = vy_inf;
        }
        for val in grid.density.iter_mut() {
            *val = rho;
        }

        // Rasterize airfoil onto grid
        let chord_cells = (config.grid_nx as f64 * 0.1).max(10.0) as usize; // 10% of grid width
        let x_offset = config.grid_nx / 4; // airfoil starts at 25% of domain
        let y_center = config.grid_ny / 2;

        let (upper, lower) = profile.surface_coordinates(config.surface_points);

        let layout = BodyLayout {
            upper: &upper,
            lower: &lower,
            x_offset: x_offset as f64,
            y_center: y_center as f64,
            chord: chord_cells as f64,
        };
        let RasterizedBody {
            solid,
            face_x,
            face_y,
            surface_cells,
            surface_normals,
        } = Self::rasterize_airfoil(&layout, config.grid_nx, config.grid_ny);

        if surface_cells.is_empty() {
            return Err(PavanError::InvalidGeometry(
                "airfoil rasterization produced no surface cells; increase grid resolution".into(),
            ));
        }

        // Zero velocity in every solid cell (interior and surface)
        for (idx, _) in solid.iter().enumerate().filter(|&(_, &is_solid)| is_solid) {
            grid.vx[idx] = 0.0;
            grid.vy[idx] = 0.0;
        }

        // Grid solver config
        let auto_dt = config.dt <= 0.0;
        let dt = if auto_dt {
            auto_timestep(dx, config.freestream_velocity, viscosity)
        } else {
            config.dt
        };

        let mut grid_config = GridConfig::default();
        grid_config.dt = dt;
        grid_config.viscosity = viscosity;
        grid_config.diffusion_iterations = 20;
        grid_config.pressure_iterations = config.pressure_iterations;
        // Periodic edges are the only pravash boundary that lets mass cross
        // the domain; the fringe and sponges turn the seams into a
        // freestream far field. The pressure solve keeps p = 0 (= p∞) on the
        // outer ring.
        grid_config.boundary = BoundaryCondition::Periodic;
        grid_config.vorticity_confinement = 0.0;
        grid_config.buoyancy_alpha = 0.0;
        grid_config.ambient_density = rho;
        grid_config.use_maccormack = false; // not available with Periodic
        grid_config.use_bfecc = false;
        grid_config.smagorinsky_cs = 0.0;
        grid_config.use_multigrid = config.use_multigrid;
        grid_config.use_cg = !config.use_multigrid;

        let body_solver = BodySolver::new(&solid, &face_x, &face_y, config.grid_nx, config.grid_ny);
        let cv_box = control_volume_box(
            config.grid_nx,
            config.grid_ny,
            x_offset,
            y_center,
            chord_cells,
        );

        Ok(Self {
            grid,
            grid_config,
            solid,
            surface_cells,
            surface_normals,
            freestream: (vx_inf, vy_inf),
            q_inf,
            chord_cells,
            dx,
            viscosity,
            auto_dt,
            relax: far_field_weights(config.grid_nx, config.grid_ny),
            face_x,
            face_y,
            body_pressure: vec![0.0; n_cells],
            pressure_total: vec![0.0; n_cells],
            body_solver,
            body_rhs: Vec::with_capacity(n_cells),
            cv_box,
            cv_momentum: None,
            cv_momentum_rate: (0.0, 0.0),
            steps: 0,
            time: 0.0,
        })
    }

    /// Advance the simulation by one timestep.
    pub fn step(&mut self) -> Result<CfdSnapshot> {
        // Auto-CFL timestep
        if self.auto_dt {
            let v_inf = self.freestream.0.hypot(self.freestream.1);
            let dt = auto_timestep(self.dx, v_inf, self.viscosity);
            self.grid_config.dt = dt;
        }

        // Step the grid solver
        self.grid
            .step(&self.grid_config)
            .map_err(|e| PavanError::ComputationError(format!("grid step failed: {e}")))?;

        // Far field, then no-penetration through the body (pravash's own
        // projection does not know the airfoil is there).
        self.enforce_boundaries();
        self.project_with_body()?;

        let momentum = self.cv_momentum_integral();
        let dt = self.grid_config.dt;
        self.cv_momentum_rate = self.cv_momentum.map_or((0.0, 0.0), |(mx, my)| {
            ((momentum.0 - mx) / dt, (momentum.1 - my) / dt)
        });
        self.cv_momentum = Some(momentum);

        self.steps += 1;
        self.time += self.grid_config.dt;

        Ok(self.snapshot())
    }

    /// Run multiple timesteps, returning a snapshot after each.
    pub fn run(&mut self, num_steps: usize) -> Result<Vec<CfdSnapshot>> {
        let mut history = Vec::with_capacity(num_steps);
        for _ in 0..num_steps {
            history.push(self.step()?);
        }
        Ok(history)
    }

    /// Current solution snapshot without advancing.
    #[must_use]
    pub fn snapshot(&self) -> CfdSnapshot {
        let (cl, _, cm) = self.integrate_surface_forces();
        let cd = self.control_volume_drag();
        CfdSnapshot {
            step: self.steps,
            time: self.time,
            cl,
            cd,
            cm,
            max_speed: self.grid.max_speed(),
            kinetic_energy: self.grid.total_kinetic_energy(),
        }
    }

    /// Access the pressure field (row-major, nx × ny), in solver units
    /// dt·Δp/ρ (m²/s): the pravash projection pressure plus pavan's
    /// body-aware correction.
    #[must_use]
    pub fn pressure_field(&self) -> &[f64] {
        &self.pressure_total
    }

    /// Access the velocity fields (vx, vy), each row-major nx × ny.
    #[must_use]
    pub fn velocity_field(&self) -> (&[f64], &[f64]) {
        (&self.grid.vx, &self.grid.vy)
    }

    /// Number of cells on the airfoil surface boundary.
    #[must_use]
    pub fn surface_cell_count(&self) -> usize {
        self.surface_cells.len()
    }

    /// Grid dimensions (nx, ny).
    #[must_use]
    pub fn grid_size(&self) -> (usize, usize) {
        (self.grid.nx, self.grid.ny)
    }

    // ── Internal ──────────────────────────────────────────────────────────

    /// Pressure projection that sees the airfoil: makes the velocity
    /// divergence-free with zero flux through solid cell faces.
    ///
    /// Solves the masked unit-stencil Poisson problem
    /// Σ_open (φ_i − φ_n) = −dx·(u_e − u_w + v_n − v_s) on fluid cells, with
    /// face velocities averaged from the two cells and set to zero on faces
    /// shared with a solid cell (no penetration), Neumann ∂φ/∂n = 0 at the
    /// body and φ = 0 on the outer ring (far field). The velocity is then
    /// corrected by −∇φ (central differences, φ mirrored into solid cells).
    fn project_with_body(&mut self) -> Result<()> {
        let nx = self.grid.nx;
        let n = nx * self.grid.ny;
        let solid = &self.solid;

        // Right-hand side: −dx²·∇·u, each face flux weighted by its open
        // fraction θ (θ = 0 on faces shared with a solid cell: no penetration).
        // Only the fluid unknowns' entries are read by the solver.
        let (vx, vy) = (&self.grid.vx, &self.grid.vy);
        let (fx, fy) = (&self.face_x, &self.face_y);
        let mut rhs = std::mem::take(&mut self.body_rhs);
        rhs.resize(n, 0.0);
        for &i in &self.body_solver.cells {
            let flux = fx[i] * 0.5 * (vx[i] + vx[i + 1]) - fx[i - 1] * 0.5 * (vx[i - 1] + vx[i])
                + fy[i] * 0.5 * (vy[i] + vy[i + nx])
                - fy[i - nx] * 0.5 * (vy[i - nx] + vy[i]);
            rhs[i] = -self.dx * flux;
        }

        let max_iter = self
            .grid_config
            .pressure_iterations
            .max(MIN_BODY_CG_ITERATIONS);
        let (iterations, residual) =
            self.body_solver
                .solve(&rhs, &mut self.body_pressure, BODY_PROJECTION_TOL, max_iter);
        tracing::trace!(iterations, residual, "body projection");
        self.body_rhs = rhs;

        // Velocity correction u −= ∇φ (central differences, φ mirrored into
        // solid neighbours).
        let phi = &self.body_pressure;
        let at = |nb: usize, i: usize| if solid[nb] { phi[i] } else { phi[nb] };
        let inv_2dx = 0.5 / self.dx;
        for &i in &self.body_solver.cells {
            self.grid.vx[i] -= (at(i + 1, i) - at(i - 1, i)) * inv_2dx;
            self.grid.vy[i] -= (at(i + nx, i) - at(i - nx, i)) * inv_2dx;
        }
        for (i, _) in self.solid.iter().enumerate().filter(|&(_, &s)| s) {
            self.grid.vx[i] = 0.0;
            self.grid.vy[i] = 0.0;
        }

        for ((t, &p), &b) in self
            .pressure_total
            .iter_mut()
            .zip(&self.grid.pressure)
            .zip(&self.body_pressure)
        {
            *t = p + b;
        }
        if self
            .grid
            .vx
            .iter()
            .chain(&self.grid.vy)
            .any(|v| !v.is_finite())
        {
            return Err(PavanError::ComputationError(
                "non-finite velocity after body projection".into(),
            ));
        }
        Ok(())
    }

    /// Relax the fringe and sponges toward the freestream, then enforce
    /// no-slip (zero velocity) in the airfoil's solid cells.
    fn enforce_boundaries(&mut self) {
        let (u_inf, v_inf) = self.freestream;
        for (i, &sigma) in self.relax.iter().enumerate() {
            if sigma > 0.0 {
                self.grid.vx[i] += sigma * (u_inf - self.grid.vx[i]);
                self.grid.vy[i] += sigma * (v_inf - self.grid.vy[i]);
            }
        }
        for (i, _) in self.solid.iter().enumerate().filter(|&(_, &s)| s) {
            self.grid.vx[i] = 0.0;
            self.grid.vy[i] = 0.0;
        }
    }

    /// ∫u dA and ∫v dA over the control volume (per unit span).
    fn cv_momentum_integral(&self) -> (f64, f64) {
        let (x0, x1, y0, y1) = self.cv_box;
        let nx = self.grid.nx;
        let area = self.dx * self.dx;
        let (mut mx, mut my) = (0.0, 0.0);
        for y in y0..=y1 {
            for x in x0..=x1 {
                mx += self.grid.vx[y * nx + x];
                my += self.grid.vy[y * nx + x];
            }
        }
        (mx * area, my * area)
    }

    /// Total drag coefficient from the momentum balance on the control volume:
    /// F = −∮ (u (u·n) + (p/ρ) n) ds − d/dt ∫ u dA (per unit density and span;
    /// viscous stresses on the far-from-body boundary are neglected). Unlike
    /// surface-pressure integration on the staircase body, this captures
    /// friction drag and is insensitive to the body's discretization.
    fn control_volume_drag(&self) -> f64 {
        let dt = self.grid_config.dt;
        let v_mag = self.freestream.0.hypot(self.freestream.1);
        let chord_m = self.chord_cells as f64 * self.dx;
        if dt <= 0.0 || v_mag <= 0.0 || chord_m <= 0.0 {
            return 0.0;
        }
        let (x0, x1, y0, y1) = self.cv_box;
        let nx = self.grid.nx;
        let (u, v, p) = (&self.grid.vx, &self.grid.vy, &self.pressure_total);
        let pk = |i: usize| p[i] / dt;
        // Trapezoid weights along each side.
        let w = |k: usize, lo: usize, hi: usize| if k == lo || k == hi { 0.5 } else { 1.0 };
        let (mut flux_x, mut flux_y) = (0.0, 0.0);
        for y in y0..=y1 {
            let (r, l) = (y * nx + x1, y * nx + x0);
            let wy = w(y, y0, y1) * self.dx;
            flux_x += (u[r] * u[r] + pk(r) - u[l] * u[l] - pk(l)) * wy;
            flux_y += (v[r] * u[r] - v[l] * u[l]) * wy;
        }
        for x in x0..=x1 {
            let (t, b) = (y1 * nx + x, y0 * nx + x);
            let wx = w(x, x0, x1) * self.dx;
            flux_x += (u[t] * v[t] - u[b] * v[b]) * wx;
            flux_y += (v[t] * v[t] + pk(t) - v[b] * v[b] - pk(b)) * wx;
        }
        let fx = -flux_x - self.cv_momentum_rate.0;
        let fy = -flux_y - self.cv_momentum_rate.1;
        // Drag is the force component along the freestream.
        let drag = (fx * self.freestream.0 + fy * self.freestream.1) / v_mag;
        drag / (0.5 * v_mag * v_mag * chord_m)
    }

    /// Integrate pressure around the airfoil surface to get Cl, Cd, Cm.
    ///
    /// Pravash stores pressure in solver units (m²/s) from the projection step.
    /// Physical pressure per density: p_phys/ρ = p_grid / dt.
    /// The force on the body is F = −∮ p·n ds (n outward), so
    /// Cf = −2/(V²·c) · Σ (p_i/dt) · n_i · ds_i, with ds_i = dx/|n_y,i| the
    /// arc length of the surface across one grid column.
    fn integrate_surface_forces(&self) -> (f64, f64, f64) {
        let dt = self.grid_config.dt;
        if self.surface_cells.is_empty() || self.q_inf <= 0.0 || dt <= 0.0 {
            return (0.0, 0.0, 0.0);
        }

        let nx = self.grid.nx;
        let x_offset = nx / 4;
        let y_center = self.grid.ny / 2;
        let v_mag = self.freestream.0.hypot(self.freestream.1).max(1e-20);
        let cos_a = self.freestream.0 / v_mag;
        let sin_a = self.freestream.1 / v_mag;

        let mut cn = 0.0; // normal to chord (body frame)
        let mut ca = 0.0; // along chord (body frame)
        let mut cm = 0.0;

        let chord_m = self.chord_cells as f64 * self.dx;
        let v_sq = v_mag * v_mag;

        for (i, &(cx, cy)) in self.surface_cells.iter().enumerate() {
            let (nx_i, ny_i) = self.surface_normals[i];
            // Sample the fluid cell just outside the surface (the solid cell
            // itself carries pressure smoothed through the body).
            let fy_cell = if ny_i > 0.0 {
                cy + 1
            } else {
                cy.saturating_sub(1)
            };
            let idx = fy_cell * nx + cx;
            // Convert solver pressure to physical pressure/ρ
            let p_phys = self.pressure_total[idx] / dt;
            let ds = self.dx / ny_i.abs().max(1e-6);

            // Pressure pushes against the outward normal (per unit density)
            let fx = -p_phys * nx_i * ds;
            let fy = -p_phys * ny_i * ds;

            cn += fy;
            ca += fx;

            // Moment about quarter-chord, nose-up positive: −(r × F)_z
            let x_body = (cx as f64 - x_offset as f64) * self.dx;
            let y_body = (cy as f64 - y_center as f64) * self.dx;
            cm -= (x_body - 0.25 * chord_m) * fy - y_body * fx;
        }

        // Normalize: Cn = 2·cn / (V²·c), same for Ca, Cm
        let norm = 0.5 * v_sq * chord_m;
        if norm <= 0.0 {
            return (0.0, 0.0, 0.0);
        }

        let cn_norm = cn / norm;
        let ca_norm = ca / norm;
        let cm_norm = cm / (norm * chord_m);

        // Rotate to wind frame
        let cl = cn_norm * cos_a - ca_norm * sin_a;
        let cd = cn_norm * sin_a + ca_norm * cos_a;

        (cl, cd, cm_norm)
    }

    /// Lower and upper surface heights (grid units) at grid abscissa `xg`,
    /// or `None` outside the chord.
    fn profile_bounds(body: &BodyLayout<'_>, xg: f64) -> Option<(f64, f64)> {
        let x_frac = (xg - body.x_offset) / body.chord;
        if !(0.0..=1.0).contains(&x_frac) {
            return None;
        }
        let yl = body.y_center + Self::interpolate_y(body.lower, x_frac) * body.chord;
        let yu = body.y_center + Self::interpolate_y(body.upper, x_frac) * body.chord;
        Some((yl.min(yu), yl.max(yu)))
    }

    /// Length of [lo, hi] ∩ [a, b] (0 when disjoint).
    #[inline]
    fn overlap(lo: f64, hi: f64, a: f64, b: f64) -> f64 {
        (hi.min(b) - lo.max(a)).max(0.0)
    }

    /// Rasterize an airfoil onto the grid.
    ///
    /// Cells fully covered by the profile, plus one cell per chord column on
    /// the mean line (so sections thinner than a cell still block the flow),
    /// are *solid*: their velocity is zeroed and they are not pressure
    /// unknowns. Partly covered cells stay fluid; instead each face gets an
    /// open fraction θ ∈ [0, 1] from the true surface, which the body-aware
    /// projection uses as a cut-cell weight. The body therefore thickens
    /// continuously rather than in one-cell steps (a staircase step near the
    /// leading edge separates the flow on grids where the section is several
    /// cells thick). Surface cells (topmost/bottommost solid cell of each
    /// chord column) and outward normals are collected for force integration.
    fn rasterize_airfoil(body: &BodyLayout<'_>, nx: usize, ny: usize) -> RasterizedBody {
        const SUB: usize = 8; // sub-samples across a cell for coverage
        let n = nx * ny;
        let mut solid = vec![false; n];
        let clamp_row = |v: f64| (v.max(1.0) as usize).min(ny - 2);
        let x_lo = body.x_offset.floor().max(1.0) as usize;
        let x_hi = ((body.x_offset + body.chord).ceil() as usize + 1).min(nx - 2);

        // Vertical extent of the profile, to bound the row scan.
        let (mut y_min, mut y_max) = (f64::INFINITY, f64::NEG_INFINITY);
        for k in 0..=(SUB * body.chord.ceil() as usize) {
            let xg = body.x_offset + body.chord * k as f64 / (SUB as f64 * body.chord.ceil());
            if let Some((yl, yu)) = Self::profile_bounds(body, xg) {
                y_min = y_min.min(yl);
                y_max = y_max.max(yu);
            }
        }
        if !(y_min.is_finite() && y_max.is_finite()) {
            return RasterizedBody::empty(n);
        }
        let y_lo = clamp_row(y_min.floor() - 1.0);
        let y_hi = clamp_row(y_max.ceil() + 1.0);

        // Surface bounds cached once per sub-column (cell coverage and
        // horizontal faces) and per vertical-face abscissa: the surface
        // interpolation is the expensive part of rasterizing.
        let col0 = x_lo.saturating_sub(1);
        let col1 = (x_hi + 1).min(nx - 2);
        let sub_x = |cx: usize, k: usize| cx as f64 - 0.5 + (k as f64 + 0.5) / SUB as f64;
        let sub_bounds: Vec<Option<(f64, f64)>> = (col0..=col1)
            .flat_map(|cx| (0..SUB).map(move |k| (cx, k)))
            .map(|(cx, k)| Self::profile_bounds(body, sub_x(cx, k)))
            .collect();
        let face_bounds: Vec<Option<(f64, f64)>> = (col0..=col1)
            .map(|cx| Self::profile_bounds(body, cx as f64 + 0.5))
            .collect();
        let subs = |cx: usize| &sub_bounds[(cx - col0) * SUB..(cx - col0 + 1) * SUB];

        // Solid: fully covered cells (averaged over sub-columns).
        for cy in y_lo..=y_hi {
            let yc = cy as f64;
            for cx in x_lo..=x_hi {
                let covered: f64 = subs(cx)
                    .iter()
                    .flatten()
                    .map(|&(yl, yu)| Self::overlap(yl, yu, yc - 0.5, yc + 0.5))
                    .sum();
                if covered / SUB as f64 >= 1.0 - 1e-9 {
                    solid[cy * nx + cx] = true;
                }
            }
        }
        // Plus one mean-line cell per chord column (thin regions).
        let chord_cols = body.chord.round() as usize;
        for gx in 0..chord_cols {
            let cx = body.x_offset as usize + gx;
            if cx >= nx - 1 {
                break;
            }
            if let Some((yl, yu)) = Self::profile_bounds(body, cx as f64) {
                solid[clamp_row((0.5 * (yl + yu)).round()) * nx + cx] = true;
            }
        }

        // Face open fractions: θ_x[i] between i and i+1, θ_y[i] between i and i+nx.
        let mut face_x = vec![1.0; n];
        let mut face_y = vec![1.0; n];
        for cy in y_lo.saturating_sub(1)..=(y_hi + 1).min(ny - 2) {
            let yc = cy as f64;
            for cx in col0..=col1 {
                let i = cy * nx + cx;
                // Vertical face at x = cx + ½ spanning [yc − ½, yc + ½].
                face_x[i] = if solid[i] || solid[i + 1] {
                    0.0
                } else {
                    face_bounds[cx - col0].map_or(1.0, |(yl, yu)| {
                        1.0 - Self::overlap(yl, yu, yc - 0.5, yc + 0.5)
                    })
                };
                // Horizontal face at y = yc + ½ spanning [cx − ½, cx + ½].
                face_y[i] = if solid[i] || solid[i + nx] {
                    0.0
                } else {
                    let blocked = subs(cx)
                        .iter()
                        .flatten()
                        .filter(|&&(yl, yu)| yl <= yc + 0.5 && yc + 0.5 <= yu)
                        .count();
                    1.0 - blocked as f64 / SUB as f64
                };
            }
        }

        // A fluid cell with every face closed is enclosed: make it solid.
        for cy in 1..ny - 1 {
            for cx in 1..nx - 1 {
                let i = cy * nx + cx;
                if !solid[i] && face_x[i] + face_x[i - 1] + face_y[i] + face_y[i - nx] < 1e-9 {
                    solid[i] = true;
                }
            }
        }

        // Surface cells: outermost solid cell of each chord column.
        let mut surface_cells = Vec::new();
        let mut surface_normals = Vec::new();
        for gx in 0..chord_cols {
            let cx = body.x_offset as usize + gx;
            if cx >= nx - 1 {
                break;
            }
            let rows: Vec<usize> = (y_lo..=y_hi).filter(|&cy| solid[cy * nx + cx]).collect();
            let (Some(&gy_lo), Some(&gy_hi)) = (rows.first(), rows.last()) else {
                continue;
            };
            let x_frac = gx as f64 / body.chord;
            let up = Self::slope(body.upper, x_frac);
            let len = (1.0 + up * up).sqrt();
            surface_cells.push((cx, gy_hi));
            surface_normals.push((-up / len, 1.0 / len));
            let lo = Self::slope(body.lower, x_frac);
            let len = (1.0 + lo * lo).sqrt();
            surface_cells.push((cx, gy_lo));
            surface_normals.push((lo / len, -1.0 / len));
        }

        RasterizedBody {
            solid,
            face_x,
            face_y,
            surface_cells,
            surface_normals,
        }
    }

    /// Interpolate y value from surface points at a given x fraction.
    fn interpolate_y(points: &[(f64, f64)], x: f64) -> f64 {
        if points.is_empty() {
            return 0.0;
        }
        if points.len() == 1 {
            return points[0].1;
        }

        // Linear search (points are sorted by x: 0→1)
        for i in 0..points.len() - 1 {
            let (x0, y0) = points[i];
            let (x1, y1) = points[i + 1];
            if x >= x0 && x <= x1 {
                if (x1 - x0).abs() < f64::EPSILON {
                    return y0;
                }
                let t = (x - x0) / (x1 - x0);
                return y0 + t * (y1 - y0);
            }
        }

        points.last().map_or(0.0, |p| p.1)
    }

    /// Approximate surface slope dy/dx at a given x fraction.
    fn slope(points: &[(f64, f64)], x: f64) -> f64 {
        let h = 0.01;
        let y1 = Self::interpolate_y(points, (x + h).min(1.0));
        let y0 = Self::interpolate_y(points, (x - h).max(0.0));
        (y1 - y0) / (2.0 * h)
    }
}

/// Seed the CFD pressure field from a panel method inviscid solution.
///
/// For each panel, the first fluid cell outward along the panel normal from
/// its centre gets the panel's pressure, converted to pravash's solver units
/// (p_grid = dt · Cp · ½V², i.e. dt·Δp/ρ). Velocity is not seeded.
///
/// It warm-starts pravash's iterative pressure solve; the body-aware
/// projection overwrites its share of the pressure on the first step.
///
/// # Errors
///
/// [`PavanError::InvalidGeometry`] if `panels` is empty.
pub fn init_from_panel(
    cfd: &mut AirfoilCfd,
    panel_sol: &PanelSolution,
    panels: &[Panel],
) -> Result<()> {
    if panels.is_empty() {
        return Err(PavanError::InvalidGeometry(
            "no panels for initialization".into(),
        ));
    }

    let nx = cfd.grid.nx;
    let ny = cfd.grid.ny;
    let x_offset = nx / 4;
    let chord = cfd.chord_cells as f64;
    let v_sq = cfd.freestream.0 * cfd.freestream.0 + cfd.freestream.1 * cfd.freestream.1;
    let to_grid = cfd.grid_config.dt * 0.5 * v_sq;
    let mut seeded = 0;

    for (panel, &cp) in panels.iter().zip(panel_sol.cp.iter()) {
        let gx0 = x_offset as f64 + panel.center.0 * chord;
        let gy0 = (ny / 2) as f64 + panel.center.1 * chord;

        // Walk outward along the normal (half-cell steps) to the first fluid cell.
        for k in 0..=8 {
            let gx = gx0 + 0.5 * k as f64 * panel.normal.0;
            let gy = gy0 + 0.5 * k as f64 * panel.normal.1;
            if !(gx >= 0.0 && gy >= 0.0) {
                break;
            }
            let (ix, iy) = (gx.round() as usize, gy.round() as usize);
            if ix >= nx || iy >= ny {
                break;
            }
            let idx = iy * nx + ix;
            if !cfd.solid[idx] {
                cfd.grid.pressure[idx] = cp * to_grid;
                seeded += 1;
                break;
            }
        }
    }

    for ((t, &p), &b) in cfd
        .pressure_total
        .iter_mut()
        .zip(&cfd.grid.pressure)
        .zip(&cfd.body_pressure)
    {
        *t = p + b;
    }
    tracing::debug!("panel warm start seeded {seeded} pressure cells");
    Ok(())
}

/// Estimate boundary layer grid spacing requirements for an airfoil CFD simulation.
///
/// Returns recommended first cell height (m) and number of BL cells based on
/// Reynolds number and desired y+ value.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[non_exhaustive]
pub struct BlMeshParams {
    /// First cell height normal to the surface (m).
    pub first_cell_height: f64,
    /// Recommended number of cells across the boundary layer.
    pub bl_cells: usize,
    /// Growth ratio between successive cells (typically 1.1-1.3).
    pub growth_ratio: f64,
    /// Estimated boundary layer thickness (m).
    pub bl_thickness: f64,
}

/// Compute boundary layer mesh parameters for a given flight condition.
///
/// Uses flat-plate estimates from `boundary.rs` to determine grid spacing.
/// `y_plus_target` is the desired y+ at the wall (1.0 for DNS, 30-50 for wall functions).
#[must_use]
pub fn bl_mesh_params(
    chord: f64,
    velocity: f64,
    altitude: f64,
    y_plus_target: f64,
    growth_ratio: f64,
) -> BlMeshParams {
    let rho = crate::atmosphere::standard_density(altitude);
    let temp = crate::atmosphere::standard_temperature(altitude);
    let mu = crate::forces::air_dynamic_viscosity(temp);
    let nu = if rho > 0.0 { mu / rho } else { 1.46e-5 };

    // Reynolds number at trailing edge
    let re = if nu > 0.0 { velocity * chord / nu } else { 1e6 };

    // Boundary layer thickness at trailing edge (turbulent for Re > 500k, else laminar)
    let bl_thickness = if re > crate::boundary::TRANSITION_REYNOLDS {
        crate::boundary::turbulent_thickness(chord, re)
    } else {
        crate::boundary::blasius_thickness(chord, re)
    };

    // Skin friction coefficient for wall shear estimate
    let cf = if re > crate::boundary::TRANSITION_REYNOLDS {
        crate::boundary::skin_friction_turbulent(re)
    } else {
        crate::boundary::skin_friction_laminar(re)
    };

    // Wall shear stress: τ_w = 0.5 × Cf × ρ × V²
    let tau_w = 0.5 * cf * rho * velocity * velocity;

    // Friction velocity: u_τ = √(τ_w/ρ)
    let u_tau = if rho > 0.0 { (tau_w / rho).sqrt() } else { 1.0 };

    // First cell height: y₁ = y⁺ × ν / u_τ
    let first_cell = if u_tau > 0.0 {
        y_plus_target * nu / u_tau
    } else {
        1e-5
    };

    // Number of cells to span BL with geometric growth
    let gr = growth_ratio.max(1.01);
    let bl_cells = if first_cell > 0.0 && bl_thickness > first_cell {
        // Sum of geometric series: h₁ × (r^n - 1)/(r - 1) = δ
        // n = ln(1 + δ(r-1)/h₁) / ln(r)
        let n = (1.0 + bl_thickness * (gr - 1.0) / first_cell).ln() / gr.ln();
        (n.ceil() as usize).max(5)
    } else {
        10
    };

    BlMeshParams {
        first_cell_height: first_cell,
        bl_cells,
        growth_ratio: gr,
        bl_thickness,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn default_config() -> AirfoilCfdConfig {
        AirfoilCfdConfig {
            grid_nx: 60,
            grid_ny: 30,
            domain_size: (6.0, 3.0),
            dt: 0.001,
            freestream_velocity: 50.0,
            altitude: 0.0,
            angle_of_attack_rad: 0.0,
            pressure_iterations: 20,
            use_multigrid: false,
            surface_points: 40,
        }
    }

    /// Run the default test configuration at `alpha_deg` with the automatic
    /// timestep for `steps` steps; returns the mean (Cl, Cd) over the last
    /// fifth (the flow is steady by then: ~4 domain flow-throughs) and the
    /// simulation.
    fn settle(alpha_deg: f64, steps: usize) -> (f64, f64, AirfoilCfd) {
        let profile = NacaProfile::naca0012();
        let mut cfg = default_config();
        cfg.dt = 0.0;
        cfg.angle_of_attack_rad = alpha_deg.to_radians();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let hist = cfd.run(steps).expect("run");
        let tail = &hist[steps - steps / 5..];
        let n = tail.len() as f64;
        let cl = tail.iter().map(|s| s.cl).sum::<f64>() / n;
        let cd = tail.iter().map(|s| s.cd).sum::<f64>() / n;
        (cl, cd, cfd)
    }

    /// Steps for [`settle`]: ~4 flow-throughs of the 60-cell domain at a
    /// freestream Courant number of 1 (60 steps per pass).
    const SETTLE_STEPS: usize = 250;

    #[test]
    fn freestream_mass_flux_passes_through_the_domain() {
        // With walls (≤ 1.1.0) the flux through a mid-domain column was
        // ~22% of U∞·H; the periodic domain with a fringe must carry it all.
        let (_, _, cfd) = settle(5.0, SETTLE_STEPS);
        let (nx, ny) = cfd.grid_size();
        let (vx, _) = cfd.velocity_field();
        let x = nx / 2; // in the wake, upstream of the fringe
        let flux: f64 = (0..ny).map(|y| vx[y * nx + x]).sum::<f64>() * cfd.dx;
        let expected = cfd.freestream.0 * ny as f64 * cfd.dx;
        assert!(
            ((flux - expected) / expected).abs() < 0.03,
            "flux {flux} vs U∞·H {expected}"
        );
        // Peak speed stays near the freestream (it reached ~19·V∞ with walls).
        let v_inf = cfd.freestream.0.hypot(cfd.freestream.1);
        assert!(cfd.snapshot().max_speed < 1.5 * v_inf);
    }

    #[test]
    fn lift_is_a_low_reynolds_fraction_of_the_inviscid_value() {
        // Semi-Lagrangian advection gives the grid an effective Reynolds
        // number of order 10² at 10 cells per chord (laminar boundary layers
        // ~3 cells thick at mid-chord). At such Reynolds numbers viscous lift
        // is roughly half the inviscid value, so Cl must be positive and
        // between 40% and 80% of the panel-method Cl for the same section.
        let (cl, cd, _) = settle(5.0, SETTLE_STEPS);
        let (upper, lower) = NacaProfile::naca0012().surface_coordinates(100);
        let panels = crate::panel::panels_from_surface(&upper, &lower);
        let cl_inviscid = crate::panel::solve(&panels, 5.0_f64.to_radians())
            .expect("panel")
            .cl;
        let ratio = cl / cl_inviscid;
        assert!(
            (0.4..0.8).contains(&ratio),
            "Cl {cl} is {ratio:.2} of inviscid {cl_inviscid}"
        );
        // Total drag at Re ~ 10²: positive, a few tenths at most.
        assert!((0.0..0.3).contains(&cd), "Cd {cd}");
    }

    #[test]
    fn symmetric_section_lift_is_odd_in_alpha_and_drag_positive() {
        let (cl_pos, cd_pos, _) = settle(5.0, SETTLE_STEPS);
        let (cl_neg, cd_neg, _) = settle(-5.0, SETTLE_STEPS);
        let (cl_zero, cd_zero, _) = settle(0.0, SETTLE_STEPS);
        assert!(cl_zero.abs() < 0.01, "Cl(0°) = {cl_zero}");
        assert!(
            (cl_pos + cl_neg).abs() < 0.02 * cl_pos.abs(),
            "Cl(±5°) = {cl_pos}, {cl_neg}"
        );
        assert!(cd_zero > 0.0, "Cd(0°) = {cd_zero} must be positive");
        assert!(((cd_pos - cd_neg) / cd_pos).abs() < 0.02, "Cd(±5°)");
        assert!(cd_pos > cd_zero, "drag grows with incidence");
    }

    #[test]
    fn default_for_produces_valid_config() {
        let cfg = AirfoilCfdConfig::default_for(60.0, 0.0);
        assert_eq!(cfg.grid_nx, 200);
        assert_eq!(cfg.grid_ny, 100);
        assert!((cfg.freestream_velocity - 60.0).abs() < f64::EPSILON);
    }

    #[test]
    fn new_creates_grid_successfully() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let cfd = AirfoilCfd::new(&profile, &cfg);
        assert!(
            cfd.is_ok(),
            "AirfoilCfd::new should succeed: {:?}",
            cfd.err()
        );
    }

    #[test]
    fn new_rejects_zero_velocity() {
        let profile = NacaProfile::naca0012();
        let mut cfg = default_config();
        cfg.freestream_velocity = 0.0;
        assert!(AirfoilCfd::new(&profile, &cfg).is_err());
    }

    #[test]
    fn new_rejects_tiny_grid() {
        let profile = NacaProfile::naca0012();
        let mut cfg = default_config();
        cfg.grid_nx = 5;
        cfg.grid_ny = 5;
        assert!(AirfoilCfd::new(&profile, &cfg).is_err());
    }

    #[test]
    fn surface_cells_are_populated() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        assert!(
            cfd.surface_cell_count() > 5,
            "should have surface cells, got {}",
            cfd.surface_cell_count()
        );
    }

    #[test]
    fn grid_size_matches_config() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        assert_eq!(cfd.grid_size(), (60, 30));
    }

    #[test]
    fn step_produces_valid_snapshot() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let snap = cfd.step().expect("step");
        assert_eq!(snap.step, 1);
        assert!(snap.time > 0.0);
        assert!(snap.cl.is_finite());
        assert!(snap.cd.is_finite());
        assert!(snap.max_speed >= 0.0);
    }

    #[test]
    fn run_returns_correct_count() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let history = cfd.run(5).expect("run");
        assert_eq!(history.len(), 5);
        assert_eq!(history[4].step, 5);
    }

    #[test]
    fn snapshot_matches_step() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let step_snap = cfd.step().expect("step");
        let snap = cfd.snapshot();
        assert!((step_snap.cl - snap.cl).abs() < f64::EPSILON);
        assert_eq!(step_snap.step, snap.step);
    }

    #[test]
    fn pressure_field_has_correct_size() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        assert_eq!(cfd.pressure_field().len(), 60 * 30);
    }

    #[test]
    fn velocity_field_has_correct_size() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let (vx, vy) = cfd.velocity_field();
        assert_eq!(vx.len(), 60 * 30);
        assert_eq!(vy.len(), 60 * 30);
    }

    #[test]
    fn freestream_at_angle() {
        let profile = NacaProfile::naca0012();
        let mut cfg = default_config();
        cfg.angle_of_attack_rad = 5.0_f64.to_radians();
        let cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let expected_vx = 50.0 * 5.0_f64.to_radians().cos();
        let expected_vy = 50.0 * 5.0_f64.to_radians().sin();
        assert!((cfd.freestream.0 - expected_vx).abs() < 0.01);
        assert!((cfd.freestream.1 - expected_vy).abs() < 0.01);
    }

    #[test]
    fn auto_cfl_timestep() {
        let profile = NacaProfile::naca0012();
        let mut cfg = default_config();
        cfg.dt = 0.0; // auto
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let snap = cfd.step().expect("step");
        assert!(snap.time > 0.0, "auto-CFL should produce positive timestep");
    }

    #[test]
    fn init_from_panel_succeeds() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");

        let (upper, lower) = profile.surface_coordinates(60);
        let panels = crate::panel::panels_from_surface(&upper, &lower);
        let sol = crate::panel::solve(&panels, 0.0).expect("panel solve");

        let result = init_from_panel(&mut cfd, &sol, &panels);
        assert!(result.is_ok());
    }

    #[test]
    fn init_from_panel_seeds_fluid_cells() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let (upper, lower) = profile.surface_coordinates(60);
        let panels = crate::panel::panels_from_surface(&upper, &lower);
        let sol = crate::panel::solve(&panels, 0.05).expect("panel solve");
        init_from_panel(&mut cfd, &sol, &panels).expect("init");
        let seeded: Vec<usize> = cfd
            .pressure_field()
            .iter()
            .enumerate()
            .filter(|&(_, &p)| p != 0.0)
            .map(|(i, _)| i)
            .collect();
        assert!(seeded.len() > 10, "only {} cells seeded", seeded.len());
        assert!(seeded.iter().all(|&i| !cfd.solid[i]), "seeded a solid cell");
    }

    #[test]
    fn pressure_on_upper_surface_pushes_down() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        let dt = cfd.grid_config.dt;
        let cells: Vec<_> = cfd.surface_cells.clone();
        for (i, &(cx, cy)) in cells.iter().enumerate() {
            if cfd.surface_normals[i].1 > 0.0 {
                // Forces read the fluid cell just above the upper surface.
                let idx = (cy + 1) * cfd.grid.nx + cx;
                cfd.pressure_total[idx] = dt; // +1 m²/s² of p/ρ on the upper side
            }
        }
        let snap = cfd.snapshot();
        assert!(
            snap.cl < 0.0,
            "overpressure on top must give negative lift, got {}",
            snap.cl
        );
    }

    #[test]
    fn new_rejects_invalid_inputs() {
        let profile = NacaProfile::naca0012();
        let cases: [fn(&mut AirfoilCfdConfig); 7] = [
            |c| c.freestream_velocity = f64::NAN,
            |c| c.angle_of_attack_rad = f64::INFINITY,
            |c| c.altitude = f64::NAN,
            |c| c.dt = f64::NAN,
            |c| c.pressure_iterations = 0,
            |c| c.surface_points = 1,
            |c| c.surface_points = usize::MAX,
        ];
        for (i, edit) in cases.iter().enumerate() {
            let mut cfg = default_config();
            edit(&mut cfg);
            assert!(
                AirfoilCfd::new(&profile, &cfg).is_err(),
                "case {i} accepted"
            );
        }
    }

    #[test]
    fn init_from_panel_rejects_empty() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");

        let sol = PanelSolution {
            cl: 0.0,
            cd: 0.0,
            cm: 0.0,
            cp: vec![],
            gamma: 0.0,
        };
        assert!(init_from_panel(&mut cfd, &sol, &[]).is_err());
    }

    #[test]
    fn serde_round_trip_snapshot() {
        let snap = CfdSnapshot {
            step: 10,
            time: 0.01,
            cl: 0.5,
            cd: 0.03,
            cm: -0.05,
            max_speed: 55.0,
            kinetic_energy: 1000.0,
        };
        let json = serde_json::to_string(&snap).expect("serialize");
        let back: CfdSnapshot = serde_json::from_str(&json).expect("deserialize");
        assert!((back.cl - snap.cl).abs() < f64::EPSILON);
        assert_eq!(back.step, snap.step);
    }

    #[test]
    fn serde_round_trip_config() {
        let cfg = AirfoilCfdConfig::default_for(60.0, 2000.0);
        let json = serde_json::to_string(&cfg).expect("serialize");
        let back: AirfoilCfdConfig = serde_json::from_str(&json).expect("deserialize");
        assert_eq!(back.grid_nx, cfg.grid_nx);
        assert!((back.altitude - cfg.altitude).abs() < f64::EPSILON);
    }

    // --- Validation tests from audit ---

    #[test]
    fn kinematic_viscosity_sea_level() {
        // ISA sea level: μ ≈ 1.79e-5 Pa·s, ρ = 1.225 kg/m³ → ν ≈ 1.46e-5 m²/s
        let rho = crate::atmosphere::standard_density(0.0);
        let temp = crate::atmosphere::standard_temperature(0.0);
        let mu = crate::forces::air_dynamic_viscosity(temp);
        let nu = mu / rho;
        assert!(
            (nu - 1.46e-5).abs() < 0.1e-5,
            "kinematic viscosity at sea level should be ~1.46e-5, got {nu}"
        );
    }

    #[test]
    fn solid_cells_have_zero_velocity_after_step() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        cfd.step().expect("step");

        for y in 0..cfd.grid.ny {
            for x in 0..cfd.grid.nx {
                let idx = y * cfd.grid.nx + x;
                if cfd.solid[idx] {
                    assert_eq!(cfd.grid.vx[idx], 0.0, "solid cell ({x},{y}) vx != 0");
                    assert_eq!(cfd.grid.vy[idx], 0.0, "solid cell ({x},{y}) vy != 0");
                }
            }
        }
    }

    #[test]
    fn inflow_remains_freestream_after_step() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let mut cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        cfd.step().expect("step");

        // Left column should be freestream
        for y in 0..cfd.grid.ny {
            let idx = y * cfd.grid.nx;
            assert!(
                (cfd.grid.vx[idx] - cfd.freestream.0).abs() < 1e-10,
                "inflow vx at y={y} should be freestream"
            );
        }
    }

    #[test]
    fn grid_idx_convention_matches() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        // Verify row-major: idx(x, y) = y * nx + x
        assert_eq!(cfd.grid.idx(5, 3), 3 * cfd.grid.nx + 5);
    }

    #[test]
    fn surface_normals_point_outward() {
        let profile = NacaProfile::naca0012();
        let cfg = default_config();
        let cfd = AirfoilCfd::new(&profile, &cfg).expect("new");
        // Surface cells come in (upper, lower) pairs per chord column; on a
        // thin section both can be the same one-cell-thick row.
        assert!(cfd.surface_cells.len() >= 2 && cfd.surface_cells.len().is_multiple_of(2));
        for (cells, normals) in cfd
            .surface_cells
            .chunks(2)
            .zip(cfd.surface_normals.chunks(2))
        {
            assert_eq!(cells[0].0, cells[1].0, "pair shares a column");
            assert!(cells[0].1 >= cells[1].1, "upper cell above lower");
            assert!(normals[0].1 > 0.0, "upper normal points up");
            assert!(normals[1].1 < 0.0, "lower normal points down");
        }
    }

    // --- BL mesh params ---

    #[test]
    fn bl_mesh_params_sea_level() {
        let params = bl_mesh_params(1.0, 50.0, 0.0, 1.0, 1.2);
        assert!(
            params.first_cell_height > 0.0,
            "first cell should be positive"
        );
        assert!(
            params.first_cell_height < 0.001,
            "first cell should be very small for y+=1"
        );
        assert!(params.bl_cells >= 5);
        assert!(params.bl_thickness > 0.0);
    }

    #[test]
    fn bl_mesh_params_wall_function() {
        // y+ = 30 → much larger first cell
        let p1 = bl_mesh_params(1.0, 50.0, 0.0, 1.0, 1.2);
        let p30 = bl_mesh_params(1.0, 50.0, 0.0, 30.0, 1.2);
        assert!(p30.first_cell_height > p1.first_cell_height * 10.0);
    }

    #[test]
    fn bl_mesh_params_higher_re_thinner_first_cell() {
        let p_slow = bl_mesh_params(1.0, 10.0, 0.0, 1.0, 1.2);
        let p_fast = bl_mesh_params(1.0, 100.0, 0.0, 1.0, 1.2);
        assert!(
            p_fast.first_cell_height < p_slow.first_cell_height,
            "higher Re should need thinner first cell"
        );
    }

    #[test]
    fn bl_mesh_params_serde() {
        let params = bl_mesh_params(1.0, 50.0, 0.0, 1.0, 1.2);
        let json = serde_json::to_string(&params).expect("serialize");
        let back: BlMeshParams = serde_json::from_str(&json).expect("deserialize");
        assert!((back.first_cell_height - params.first_cell_height).abs() < f64::EPSILON);
    }
}
