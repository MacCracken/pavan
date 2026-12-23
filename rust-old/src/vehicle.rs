use crate::atmosphere;
use crate::coefficients;
use crate::forces::AeroForce;
use serde::{Deserialize, Serialize};
use std::f64::consts::PI;

/// An aerodynamic body with reference properties.
///
/// A whole-aircraft force model: lift from the finite-wing lift slope
/// ([`AeroBody::lift_curve_slope`]), drag from the parabolic polar
/// CD = CD₀ + CL² / (π·e·AR), no stall and no pitching moment.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[non_exhaustive]
pub struct AeroBody {
    /// Reference area (m²) — typically wing area for aircraft.
    pub reference_area: f64,
    /// Zero-lift drag coefficient.
    pub cd0: f64,
    /// Wing aspect ratio (span² / area). Sets the lift slope and the induced drag;
    /// a non-positive value means no finite-span correction (2D lift slope, no
    /// induced drag).
    pub aspect_ratio: f64,
    /// Oswald efficiency factor (0.7–0.85 typical).
    pub oswald_efficiency: f64,
    /// Chord length (m) — for moment computation.
    pub chord: f64,
}

impl AeroBody {
    /// Typical light aircraft (Cessna 172 class).
    #[must_use]
    #[inline]
    pub fn light_aircraft() -> Self {
        Self {
            reference_area: 16.2,
            cd0: 0.027,
            aspect_ratio: 7.5,
            oswald_efficiency: 0.8,
            chord: 1.5,
        }
    }

    /// High-performance glider.
    #[must_use]
    #[inline]
    pub fn glider() -> Self {
        Self {
            reference_area: 9.5,
            cd0: 0.01,
            aspect_ratio: 23.0,
            oswald_efficiency: 0.9,
            chord: 0.8,
        }
    }

    /// Lift-curve slope CL_α of the wing (per radian): Helmbold's finite-wing
    /// equation ([`coefficients::finite_wing_lift_slope`]) with the thin-airfoil
    /// section slope a₀ = 2π.
    ///
    /// Light aircraft (AR 7.5): 4.83/rad; glider (AR 23): 5.76/rad.
    #[must_use]
    #[inline]
    pub fn lift_curve_slope(&self) -> f64 {
        coefficients::finite_wing_lift_slope(2.0 * PI, self.aspect_ratio)
    }

    /// Compute aerodynamic forces at given conditions.
    ///
    /// Velocity in m/s, geopotential altitude in m, angle of attack in radians.
    /// CL = CL_α · sin α with CL_α from [`AeroBody::lift_curve_slope`];
    /// CD = CD₀ + CL² / (π·e·AR); the moment is zero.
    #[must_use]
    #[inline]
    pub fn compute_forces(
        &self,
        velocity: f64,
        altitude: f64,
        angle_of_attack_rad: f64,
    ) -> AeroForce {
        let rho = atmosphere::standard_density(altitude);
        let q = atmosphere::dynamic_pressure(rho, velocity);
        let cl = self.lift_curve_slope() * angle_of_attack_rad.sin();
        let cd =
            coefficients::drag_coefficient(self.cd0, cl, self.aspect_ratio, self.oswald_efficiency);

        AeroForce {
            lift: q * self.reference_area * cl,
            drag: q * self.reference_area * cd,
            moment: 0.0, // simplified: no pitch moment
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn light_aircraft_generates_lift() {
        let body = AeroBody::light_aircraft();
        let forces = body.compute_forces(60.0, 0.0, 5.0_f64.to_radians());
        assert!(forces.lift > 0.0, "should generate lift at 5° AoA");
        assert!(forces.drag > 0.0, "should have drag");
    }

    #[test]
    fn zero_aoa_no_lift() {
        let body = AeroBody::light_aircraft();
        let forces = body.compute_forces(60.0, 0.0, 0.0);
        assert!(
            forces.lift.abs() < 1.0,
            "zero AoA should produce near-zero lift"
        );
    }

    #[test]
    fn glider_better_ld_ratio() {
        let aircraft = AeroBody::light_aircraft();
        let glider = AeroBody::glider();
        let alpha = 3.0_f64.to_radians();

        let f_aircraft = aircraft.compute_forces(40.0, 0.0, alpha);
        let f_glider = glider.compute_forces(40.0, 0.0, alpha);

        let ld_aircraft = f_aircraft.lift / f_aircraft.drag;
        let ld_glider = f_glider.lift / f_glider.drag;
        assert!(
            ld_glider > ld_aircraft,
            "glider should have better L/D ratio"
        );
    }

    #[test]
    fn forces_decrease_with_altitude() {
        let body = AeroBody::light_aircraft();
        let alpha = 5.0_f64.to_radians();
        let f_low = body.compute_forces(60.0, 0.0, alpha);
        let f_high = body.compute_forces(60.0, 5000.0, alpha);
        assert!(
            f_high.lift < f_low.lift,
            "lift should decrease with altitude (lower density)"
        );
    }

    // --- Edge cases ---

    #[test]
    fn moment_is_zero_simplified() {
        let body = AeroBody::light_aircraft();
        let f = body.compute_forces(60.0, 0.0, 5.0_f64.to_radians());
        assert_eq!(
            f.moment, 0.0,
            "vehicle compute_forces should produce zero moment (simplified)"
        );
    }

    #[test]
    fn zero_velocity_zero_forces() {
        let body = AeroBody::light_aircraft();
        let f = body.compute_forces(0.0, 0.0, 5.0_f64.to_radians());
        assert_eq!(f.lift, 0.0);
        assert_eq!(f.drag, 0.0);
    }

    #[test]
    fn glider_preset_values() {
        let g = AeroBody::glider();
        assert!((g.reference_area - 9.5).abs() < f64::EPSILON);
        assert!((g.cd0 - 0.01).abs() < f64::EPSILON);
        assert!((g.aspect_ratio - 23.0).abs() < f64::EPSILON);
        assert!((g.oswald_efficiency - 0.9).abs() < f64::EPSILON);
        assert!((g.chord - 0.8).abs() < f64::EPSILON);
    }

    #[test]
    fn light_aircraft_preset_values() {
        let a = AeroBody::light_aircraft();
        assert!((a.reference_area - 16.2).abs() < f64::EPSILON);
        assert!((a.cd0 - 0.027).abs() < f64::EPSILON);
        assert!((a.aspect_ratio - 7.5).abs() < f64::EPSILON);
    }

    #[test]
    fn drag_always_positive_at_nonzero_velocity() {
        let body = AeroBody::light_aircraft();
        // Even at zero AoA, parasitic drag exists
        let f = body.compute_forces(60.0, 0.0, 0.0);
        assert!(f.drag > 0.0, "parasitic drag should exist even at zero AoA");
    }

    // --- Finite-wing lift slope ---

    #[test]
    fn preset_lift_curve_slopes() {
        // Helmbold, a₀ = 2π: AR 7.5 → 4.8272/rad, AR 23 → 5.7605/rad
        let a = AeroBody::light_aircraft().lift_curve_slope();
        assert!((a - 4.827_235).abs() < 1e-6, "light aircraft: {a}");
        let g = AeroBody::glider().lift_curve_slope();
        assert!((g - 5.760_532).abs() < 1e-6, "glider: {g}");
    }

    #[test]
    fn light_aircraft_lift_at_60ms_5deg() {
        // q = ½·1.225·60² = 2205 Pa; CL = 4.8272·sin 5° = 0.42072; L = q·16.2·CL
        let f = AeroBody::light_aircraft().compute_forces(60.0, 0.0, 5.0_f64.to_radians());
        assert!((f.lift - 15_028.6).abs() < 1.0, "lift {}", f.lift);
        // CD = 0.027 + 0.42072² / (π·0.8·7.5) = 0.036391
        let cd = f.drag / (2205.0 * 16.2);
        assert!((cd - 0.036_391).abs() < 1e-5, "cd {cd}");
    }

    #[test]
    fn lift_is_below_the_two_dimensional_value() {
        // The 2D slope 2π overstated AR 7.5 lift by 30% (induced drag by 69%)
        let body = AeroBody::light_aircraft();
        let alpha = 4.0_f64.to_radians();
        let cl = body.compute_forces(50.0, 0.0, alpha).lift
            / (atmosphere::dynamic_pressure(1.225, 50.0) * body.reference_area);
        let ratio = coefficients::lift_coefficient_thin_airfoil(alpha) / cl;
        assert!((ratio - 1.3016).abs() < 1e-3, "ratio {ratio}");
    }

    #[test]
    fn lift_curve_slope_tracks_the_vortex_lattice() {
        // Taper 0.4 is near-elliptic. At AR 7.5 the lattice gives ≈ 4.64/rad (an
        // elliptic planform ≈ 4.71) and Helmbold's equation 4.83, about 4% above.
        use crate::vlm::{WingGeometry, generate_panels, solve};
        let wing = WingGeometry::tapered(7.5, 1.43, 0.57, 20, 4);
        let alpha = 2.0_f64.to_radians();
        let vlm = solve(&generate_panels(&wing), &wing, alpha, 1.0).expect("vlm solve");
        let vlm_slope = vlm.cl / alpha;
        let body = AeroBody {
            aspect_ratio: wing.aspect_ratio(),
            ..AeroBody::light_aircraft()
        };
        let ratio = body.lift_curve_slope() / vlm_slope;
        assert!(
            (1.02..1.06).contains(&ratio),
            "VLM {vlm_slope}, ratio {ratio}"
        );
    }

    #[test]
    fn non_positive_aspect_ratio_keeps_the_section_slope() {
        let body = AeroBody {
            aspect_ratio: 0.0,
            ..AeroBody::light_aircraft()
        };
        assert_eq!(body.lift_curve_slope(), 2.0 * PI);
        let alpha = 5.0_f64.to_radians();
        let f = body.compute_forces(60.0, 0.0, alpha);
        let cl = f.lift / (2205.0 * body.reference_area);
        assert!((cl - coefficients::lift_coefficient_thin_airfoil(alpha)).abs() < 1e-6);
    }
}
