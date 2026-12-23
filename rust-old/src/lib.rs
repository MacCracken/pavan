//! # Pavan
//!
//! **Pavan** (पवन — Sanskrit for "wind, breeze") — aerodynamics engine for the AGNOS ecosystem.
//!
//! Provides the ISA / US 1976 standard atmosphere (0–84.852 km), NACA 4-digit
//! airfoils, lift/drag coefficients and forces, boundary layers, wind
//! profiles, a 2D Hess-Smith panel method, a 3D vortex lattice method,
//! compressible-flow relations (isentropic, shocks, Prandtl-Meyer, Fanno,
//! Rayleigh), longitudinal stability and trim, and propulsion models.
//! Optional features: `cfd` (pravash Navier-Stokes coupling), `soorat-compat`
//! (visualization data) and `logging` (tracing subscriber).
//! Built on [`hisab`] for math.
//!
//! # Example
//!
//! ```
//! use pavan::{airfoil::NacaProfile, atmosphere, coefficients, forces, panel};
//!
//! let rho = atmosphere::standard_density(0.0); // 1.225 kg/m³
//! let q = atmosphere::dynamic_pressure(rho, 100.0); // 6125 Pa
//! let cl = coefficients::lift_coefficient_thin_airfoil(5.0_f64.to_radians());
//! let lift = forces::lift(q, 16.0, cl); // N on a 16 m² wing
//! assert!((lift - 53_700.0).abs() < 100.0);
//!
//! // Inviscid NACA 0012 at 5°: Cl ≈ 0.60
//! let (upper, lower) = NacaProfile::naca0012().surface_coordinates(100);
//! let panels = panel::panels_from_surface(&upper, &lower);
//! let sol = panel::solve(&panels, 5.0_f64.to_radians())?;
//! assert!((sol.cl - 0.60).abs() < 0.01);
//! # Ok::<(), pavan::PavanError>(())
//! ```

pub mod airfoil;
pub mod atmosphere;
pub mod boundary;
/// Cross-crate bridges — primitive-value conversions from other AGNOS science crates.
pub mod bridge;
pub mod coefficients;
pub mod compressible;
pub mod error;
pub mod forces;
/// Integration APIs for downstream consumers (soorat rendering).
pub mod integration;
pub mod panel;
pub mod propulsion;
pub mod stability;
pub mod vehicle;
pub mod vlm;
pub mod wind;

#[cfg(feature = "cfd")]
pub mod cfd;

#[cfg(feature = "logging")]
pub mod logging;

pub use atmosphere::{
    dynamic_pressure, mach_number, speed_of_sound, standard_density, standard_pressure,
    standard_temperature,
};
pub use coefficients::{drag_coefficient, lift_coefficient_thin_airfoil};
pub use error::{PavanError, Result};
pub use forces::{AeroForce, body_to_wind, drag, lift, reynolds_number};

pub use airfoil::{NacaProfile, SurfacePoints};
pub use panel::{Panel, PanelSolution};
pub use vehicle::AeroBody;
pub use vlm::{VlmSolution, WingGeometry};
pub use wind::WindField;

#[cfg(feature = "cfd")]
pub use cfd::{AirfoilCfd, AirfoilCfdConfig, CfdSnapshot};
