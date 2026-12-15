use std::f64::consts::PI;

/// Lift coefficient from thin airfoil theory (small angles of attack).
///
/// Cl = 2π × sin(α) ≈ 2πα for small α
#[must_use]
#[inline]
pub fn lift_coefficient_thin_airfoil(angle_of_attack_rad: f64) -> f64 {
    2.0 * PI * angle_of_attack_rad.sin()
}

/// Lift-curve slope of a finite wing (per radian), from Helmbold's equation.
///
/// CL_α = a₀ · A / (a₀/π + √(A² + (a₀/π)²))
///
/// where a₀ is the section (2D) lift slope (2π for a thin airfoil) and A the aspect
/// ratio. This is the unswept, incompressible form of the DATCOM wing lift-slope
/// relation. It tends to a₀ as A → ∞ and to the slender-wing value πA/2 as A → 0, so
/// unlike Prandtl's lifting-line result a₀ / (1 + a₀/(πA)), which is 25% too high at
/// A = 2, it holds for low-aspect-ratio wings and fins too.
///
/// With a₀ = 2π it reads 2.5–4% above lifting-surface theory for elliptic wings of
/// A = 2–7.5 and 5–7% above it for rectangular wings.
///
/// Returns a₀ unchanged when the aspect ratio is not positive (no finite-span
/// correction, as [`drag_coefficient`] drops the induced drag there). NaN propagates.
#[must_use]
#[inline]
pub fn finite_wing_lift_slope(section_lift_slope: f64, aspect_ratio: f64) -> f64 {
    if aspect_ratio <= 0.0 {
        return section_lift_slope;
    }
    // Divided through by A, so an infinite aspect ratio gives a₀ rather than ∞/∞.
    let k = section_lift_slope / (PI * aspect_ratio);
    section_lift_slope / (k + (1.0 + k * k).sqrt())
}

/// Total drag coefficient (parasitic + induced).
///
/// Cd = Cd0 + Cl² / (π × e × AR)
///
/// Where Cd0 = zero-lift drag, e = Oswald efficiency (typically 0.7-0.85), AR = aspect ratio.
#[must_use]
#[inline]
pub fn drag_coefficient(cd0: f64, cl: f64, aspect_ratio: f64, oswald_efficiency: f64) -> f64 {
    if aspect_ratio <= 0.0 || oswald_efficiency <= 0.0 {
        return cd0;
    }
    cd0 + cl * cl / (PI * oswald_efficiency * aspect_ratio)
}

/// Lift-to-drag ratio: L/D = Cl / Cd
#[must_use]
#[inline]
pub fn lift_to_drag_ratio(cl: f64, cd: f64) -> f64 {
    if cd.abs() < f64::EPSILON {
        return 0.0;
    }
    cl / cd
}

/// Maximum lift-to-drag ratio for a given configuration.
///
/// (L/D)_max = ½ × √(π × e × AR / Cd0)
///
/// Returns 0.0 when Cd0, AR or e is not positive (instead of ∞ or NaN).
#[must_use]
#[inline]
pub fn max_lift_to_drag_ratio(cd0: f64, aspect_ratio: f64, oswald_efficiency: f64) -> f64 {
    if cd0 <= 0.0 || aspect_ratio <= 0.0 || oswald_efficiency <= 0.0 {
        return 0.0;
    }
    0.5 * (PI * oswald_efficiency * aspect_ratio / cd0).sqrt()
}

/// Cl at maximum L/D.
///
/// Cl_opt = √(π × e × AR × Cd0)
///
/// Returns 0.0 when Cd0, AR or e is not positive (instead of NaN).
#[must_use]
#[inline]
pub fn cl_at_max_ld(cd0: f64, aspect_ratio: f64, oswald_efficiency: f64) -> f64 {
    if cd0 <= 0.0 || aspect_ratio <= 0.0 || oswald_efficiency <= 0.0 {
        return 0.0;
    }
    (PI * oswald_efficiency * aspect_ratio * cd0).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn thin_airfoil_at_5_degrees() {
        let alpha = 5.0_f64.to_radians();
        let cl = lift_coefficient_thin_airfoil(alpha);
        assert!(
            (cl - 0.548).abs() < 0.01,
            "Cl at 5° should be ~0.548, got {cl}"
        );
    }

    #[test]
    fn thin_airfoil_at_zero() {
        let cl = lift_coefficient_thin_airfoil(0.0);
        assert!(cl.abs() < 0.001, "Cl at 0° should be ~0");
    }

    #[test]
    fn thin_airfoil_at_10_degrees() {
        let alpha = 10.0_f64.to_radians();
        let cl = lift_coefficient_thin_airfoil(alpha);
        assert!(
            (cl - 1.09).abs() < 0.02,
            "Cl at 10° should be ~1.09, got {cl}"
        );
    }

    #[test]
    fn drag_increases_with_lift() {
        let cd_low = drag_coefficient(0.02, 0.2, 8.0, 0.8);
        let cd_high = drag_coefficient(0.02, 1.0, 8.0, 0.8);
        assert!(cd_high > cd_low, "drag should increase with lift");
    }

    #[test]
    fn drag_zero_lift_equals_parasitic() {
        let cd = drag_coefficient(0.02, 0.0, 8.0, 0.8);
        assert!(
            (cd - 0.02).abs() < f64::EPSILON,
            "zero-lift drag should equal Cd0"
        );
    }

    #[test]
    fn higher_aspect_ratio_less_induced_drag() {
        let cd_low_ar = drag_coefficient(0.02, 0.5, 4.0, 0.8);
        let cd_high_ar = drag_coefficient(0.02, 0.5, 12.0, 0.8);
        assert!(
            cd_high_ar < cd_low_ar,
            "higher AR should have less induced drag"
        );
    }

    #[test]
    fn lift_to_drag_ratio_basic() {
        let ld = lift_to_drag_ratio(1.0, 0.05);
        assert!((ld - 20.0).abs() < 0.01);
    }

    #[test]
    fn max_ld_ratio_typical_glider() {
        // Cd0=0.01, AR=20, e=0.85 → (L/D)max ≈ 36.5
        let ld_max = max_lift_to_drag_ratio(0.01, 20.0, 0.85);
        assert!(
            ld_max > 30.0 && ld_max < 40.0,
            "glider L/D max should be ~36, got {ld_max}"
        );
    }

    // --- Edge cases ---

    #[test]
    fn drag_coefficient_zero_aspect_ratio() {
        let cd = drag_coefficient(0.02, 0.5, 0.0, 0.8);
        assert!(
            (cd - 0.02).abs() < f64::EPSILON,
            "zero AR should return just Cd0"
        );
    }

    #[test]
    fn drag_coefficient_zero_oswald() {
        let cd = drag_coefficient(0.02, 0.5, 8.0, 0.0);
        assert!(
            (cd - 0.02).abs() < f64::EPSILON,
            "zero Oswald should return just Cd0"
        );
    }

    #[test]
    fn drag_coefficient_negative_ar() {
        let cd = drag_coefficient(0.02, 0.5, -5.0, 0.8);
        assert!(
            (cd - 0.02).abs() < f64::EPSILON,
            "negative AR should return just Cd0"
        );
    }

    #[test]
    fn lift_to_drag_ratio_zero_drag() {
        let ld = lift_to_drag_ratio(1.0, 0.0);
        assert_eq!(ld, 0.0, "zero drag should return 0 (guard)");
    }

    #[test]
    fn max_ld_ratio_zero_cd0() {
        let ld = max_lift_to_drag_ratio(0.0, 8.0, 0.8);
        assert_eq!(ld, 0.0, "zero Cd0 should return 0 (guard)");
    }

    #[test]
    fn cl_at_max_ld_typical() {
        // Cd0=0.02, AR=8, e=0.8 → Cl_opt = √(π×0.8×8×0.02) ≈ 0.634
        let cl = cl_at_max_ld(0.02, 8.0, 0.8);
        assert!(
            (cl - 0.634).abs() < 0.01,
            "Cl at max L/D should be ~0.634, got {cl}"
        );
    }

    #[test]
    fn cl_at_max_ld_verifies_max_ld() {
        let cd0 = 0.02;
        let ar = 8.0;
        let e = 0.8;
        let cl_opt = cl_at_max_ld(cd0, ar, e);
        let cd_opt = drag_coefficient(cd0, cl_opt, ar, e);
        let ld = lift_to_drag_ratio(cl_opt, cd_opt);
        let ld_max = max_lift_to_drag_ratio(cd0, ar, e);
        assert!(
            (ld - ld_max).abs() < 0.01,
            "L/D at Cl_opt should equal max L/D: {ld} vs {ld_max}"
        );
    }

    #[test]
    fn max_ld_and_cl_opt_guard_non_positive_inputs() {
        for (cd0, ar, e) in [(0.02, -8.0, 0.8), (0.02, 8.0, -0.8), (-0.02, 8.0, 0.8)] {
            assert_eq!(max_lift_to_drag_ratio(cd0, ar, e), 0.0);
            assert_eq!(cl_at_max_ld(cd0, ar, e), 0.0);
        }
    }

    #[test]
    fn max_ld_ratio_known_value() {
        // ½·√(π·0.85·20/0.01) = 36.54
        let ld = max_lift_to_drag_ratio(0.01, 20.0, 0.85);
        assert!((ld - 36.54).abs() < 0.01, "got {ld}");
    }

    #[test]
    fn thin_airfoil_negative_aoa() {
        let alpha = (-5.0_f64).to_radians();
        let cl = lift_coefficient_thin_airfoil(alpha);
        assert!(cl < 0.0, "negative AoA should produce negative Cl");
        assert!(
            (cl + 0.548).abs() < 0.01,
            "magnitude should match positive 5°"
        );
    }

    // --- Finite-wing lift slope ---

    const TWO_PI: f64 = 2.0 * PI;

    #[test]
    fn finite_wing_lift_slope_known_values() {
        // Helmbold, a₀ = 2π: 2π·A / (2 + √(A² + 4))
        for (ar, expected) in [(7.5, 4.827_235), (6.0, 4.528_664), (2.0, 2.602_581)] {
            let a = finite_wing_lift_slope(TWO_PI, ar);
            assert!((a - expected).abs() < 1e-6, "AR {ar}: got {a}");
        }
        // DATCOM-style κ = a₀/2π = 0.9 section, AR 6 → 4.2074
        let a = finite_wing_lift_slope(0.9 * TWO_PI, 6.0);
        assert!((a - 4.207_394).abs() < 1e-6, "got {a}");
    }

    #[test]
    fn finite_wing_lift_slope_limits() {
        // Infinite span → section slope
        assert_eq!(finite_wing_lift_slope(TWO_PI, f64::INFINITY), TWO_PI);
        // a₀ / (1 + 2/A) to first order in 1/A
        let a = finite_wing_lift_slope(TWO_PI, 1e9);
        assert!((a - TWO_PI * (1.0 - 2e-9)).abs() < 1e-12, "got {a}");
        // Slender wing → πA/2, independent of the section slope
        for a0 in [TWO_PI, 5.0] {
            let a = finite_wing_lift_slope(a0, 1e-3);
            let slender = PI * 1e-3 / 2.0;
            assert!((a / slender - 1.0).abs() < 1e-3, "a₀ {a0}: got {a}");
        }
        // Vanishing span gives zero, not NaN
        assert_eq!(finite_wing_lift_slope(TWO_PI, 1e-320), 0.0);
    }

    #[test]
    fn finite_wing_lift_slope_meets_lifting_line_only_at_high_aspect_ratio() {
        let lifting_line = |ar: f64| TWO_PI / (1.0 + TWO_PI / (PI * ar));
        let high = finite_wing_lift_slope(TWO_PI, 20.0);
        assert!(
            (high / lifting_line(20.0) - 1.0).abs() < 0.005,
            "got {high}"
        );
        // Lifting line is 25% too high at AR 2 (lifting-surface theory ≈ 2.50)
        let low = finite_wing_lift_slope(TWO_PI, 2.0);
        assert!(lifting_line(2.0) / low > 1.2, "got {low}");
        assert!((low / 2.50 - 1.0).abs() < 0.05, "got {low}");
    }

    #[test]
    fn finite_wing_lift_slope_increases_with_aspect_ratio() {
        let mut prev = 0.0;
        for ar in [0.5, 1.0, 2.0, 4.0, 8.0, 16.0, 32.0] {
            let a = finite_wing_lift_slope(TWO_PI, ar);
            assert!(a > prev && a < TWO_PI, "AR {ar}: got {a}");
            prev = a;
        }
    }

    #[test]
    fn finite_wing_lift_slope_non_positive_and_nan_aspect_ratio() {
        assert_eq!(finite_wing_lift_slope(TWO_PI, 0.0), TWO_PI);
        assert_eq!(finite_wing_lift_slope(TWO_PI, -3.0), TWO_PI);
        assert!(finite_wing_lift_slope(TWO_PI, f64::NAN).is_nan());
        assert_eq!(finite_wing_lift_slope(0.0, 7.5), 0.0);
    }
}
