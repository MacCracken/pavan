//! Propulsion models for thrust, fuel consumption, and efficiency.
//!
//! Thrust-specific fuel consumption (TSFC), propeller efficiency and
//! momentum-theory thrust limits, and jet thrust and piston power lapse with
//! altitude.

use std::f64::consts::PI;

use serde::{Deserialize, Serialize};

use crate::atmosphere;
use crate::error::{PavanError, Result};

/// Propulsion system type with performance parameters.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[non_exhaustive]
pub enum PropulsionType {
    /// Jet engine with TSFC and sea-level static thrust.
    Jet {
        /// Sea-level static thrust (N).
        thrust_sl: f64,
        /// Thrust-specific fuel consumption (kg/(N·s)).
        tsfc: f64,
    },
    /// Propeller driven by a naturally aspirated piston engine.
    Propeller {
        /// Sea-level shaft power (W); [`compute_thrust`] lapses it with
        /// density ([`piston_power_at_altitude`]).
        power: f64,
        /// Maximum propeller efficiency (typically 0.7-0.85).
        eta_max: f64,
        /// Propeller diameter (m).
        diameter: f64,
    },
}

/// Thrust available at a given flight condition.
#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[non_exhaustive]
pub struct ThrustResult {
    /// Available thrust (N).
    pub thrust: f64,
    /// Fuel flow rate (kg/s).
    pub fuel_flow: f64,
    /// Propulsive efficiency T·V/P (0–1); 0 at rest. Jets report 1.0.
    pub efficiency: f64,
}

// ── Jet Engine ───────────────────────────────────────────────────────────

/// Jet engine thrust lapse with altitude (simple density ratio model).
///
/// T = T_sl × (ρ/ρ₀)^n, where n ≈ 0.7 for turbofan, 1.0 for turbojet.
#[must_use]
#[inline]
pub fn jet_thrust_at_altitude(thrust_sl: f64, altitude: f64, lapse_exponent: f64) -> f64 {
    let rho = atmosphere::standard_density(altitude);
    let sigma = rho / atmosphere::SEA_LEVEL_DENSITY;
    if sigma <= 0.0 {
        return 0.0;
    }
    thrust_sl * sigma.powf(lapse_exponent)
}

/// Fuel flow rate for a jet engine: ṁ_f = TSFC × T.
#[must_use]
#[inline]
pub fn jet_fuel_flow(tsfc: f64, thrust: f64) -> f64 {
    tsfc * thrust
}

/// Specific range for jet aircraft: SR = V / (TSFC × T) = V × (L/D) / (TSFC × W).
///
/// Returns distance per unit fuel (m/kg).
#[must_use]
#[inline]
pub fn jet_specific_range(velocity: f64, tsfc: f64, thrust: f64) -> f64 {
    let fuel_flow = jet_fuel_flow(tsfc, thrust);
    if fuel_flow <= 0.0 {
        return 0.0;
    }
    velocity / fuel_flow
}

// ── Piston engine ────────────────────────────────────────────────────────

/// Gagg-Ferrar power ratio P/P₀ = σ − (1 − σ)/7.55, floored at zero.
#[inline]
fn gagg_ferrar_ratio(sigma: f64) -> f64 {
    let ratio = sigma - (1.0 - sigma) / 7.55;
    if ratio <= 0.0 { 0.0 } else { ratio }
}

/// Shaft power of a naturally aspirated piston engine at altitude, from the
/// Gagg-Ferrar lapse P = P_sl·(σ − (1 − σ)/7.55), σ = ρ/ρ₀ (ISA).
///
/// 70.4% of sea-level power at 3048 m (10 000 ft), the usual "about 3% per
/// 1000 ft"; zero from σ = 1/8.55 (16.9 km) up. Supercharged and
/// turbocharged engines, which hold sea-level power to a critical altitude,
/// are not modelled. NaN propagates.
#[must_use]
#[inline]
pub fn piston_power_at_altitude(power_sl: f64, altitude: f64) -> f64 {
    let sigma = atmosphere::standard_density(altitude) / atmosphere::SEA_LEVEL_DENSITY;
    power_sl * gagg_ferrar_ratio(sigma)
}

// ── Propeller ────────────────────────────────────────────────────────────

/// Propeller advance ratio J = V / (n × D).
///
/// V in m/s, rps in rev/s, diameter in m.
#[must_use]
#[inline]
pub fn advance_ratio(velocity: f64, rps: f64, diameter: f64) -> f64 {
    let nd = rps * diameter;
    if nd.abs() < f64::EPSILON {
        return 0.0;
    }
    velocity / nd
}

/// Simple propeller efficiency model: η = η_max × (1 - e^(-k·J)).
///
/// Rises from 0 at static (J=0) to η_max at cruise. k controls the sharpness
/// of the transition (typically k ≈ 4-6).
#[must_use]
#[inline]
pub fn propeller_efficiency(advance_ratio_j: f64, eta_max: f64, k: f64) -> f64 {
    if advance_ratio_j <= 0.0 {
        return 0.0;
    }
    eta_max * (1.0 - (-k * advance_ratio_j).exp())
}

/// Propeller thrust from shaft power: T = η × P / V.
///
/// Returns 0 at static (V=0) since this model doesn't cover static thrust;
/// see [`ideal_propeller_thrust`] for the momentum-theory thrust at and near
/// rest, which [`compute_thrust`] uses.
#[must_use]
#[inline]
pub fn propeller_thrust(power: f64, efficiency: f64, velocity: f64) -> f64 {
    if velocity <= 0.0 {
        return 0.0;
    }
    efficiency * power / velocity
}

/// Ideal (actuator-disc) thrust for shaft power P at airspeed V, from momentum
/// theory: P = T·(V + vᵢ) with T = 2ρA·vᵢ·(V + vᵢ).
///
/// At rest this is the static thrust (2ρA·P²)^⅓; it falls with speed towards
/// P/V. It is the upper bound for any propeller of disc area A absorbing P:
/// the propulsive efficiency T·V/P it implies is exactly the Froude efficiency
/// ([`froude_efficiency_at_density`]). Real propellers reach FM^⅔ of the static
/// value, where the figure of merit FM is about 0.5 for fixed-pitch cruise
/// propellers and 0.7–0.8 for good static designs; pass FM·P as the power to
/// model that.
///
/// Power in W, velocity in m/s, disc area in m², density in kg/m³. A negative
/// velocity is treated as rest. Returns 0.0 for non-positive power, disc area
/// or density; NaN propagates.
#[must_use]
#[inline]
pub fn ideal_propeller_thrust(power: f64, velocity: f64, disc_area: f64, density: f64) -> f64 {
    if power <= 0.0 || disc_area <= 0.0 || density <= 0.0 {
        return 0.0;
    }
    let v = if velocity < 0.0 { 0.0 } else { velocity };
    // With u = V + vᵢ the velocity through the disc: u³ − V·u² − P/(2ρA) = 0,
    // which has one real root (Cardano, discriminant > 0). Written so that no
    // term cancels: u = V/3 + ∛t₁ + ∛t₂ with t₁·t₂ = (V/3)⁶, so the second
    // cube root is (V/3)²/∛t₁.
    let third = v / 3.0;
    let a = third * third * third;
    if !a.is_finite() {
        return power / v; // V³ overflows: vᵢ is negligible
    }
    let b = power / (4.0 * density * disc_area);
    let r = (a + b + (b * (b + 2.0 * a)).sqrt()).cbrt();
    power / (third + r + third * third / r)
}

/// Ideal (Froude) propeller efficiency at ISA sea-level density:
/// η_ideal = 2 / (1 + √(1 + T/(q·A_disc))), q = ½ρ₀V².
///
/// Upper bound on propeller efficiency from momentum theory. Thrust in N,
/// velocity in m/s, disc area in m². For other densities use
/// [`froude_efficiency_at_density`].
#[must_use]
#[inline]
pub fn froude_efficiency(thrust: f64, velocity: f64, disc_area: f64) -> f64 {
    froude_efficiency_at_density(thrust, velocity, disc_area, atmosphere::SEA_LEVEL_DENSITY)
}

/// Ideal (Froude) propeller efficiency at air density ρ (kg/m³):
/// η_ideal = 2 / (1 + √(1 + T_c)), T_c = T / (½ρV²·A_disc).
///
/// Returns 0.0 for non-positive velocity, disc area or density, and for
/// negative thrust.
#[must_use]
#[inline]
pub fn froude_efficiency_at_density(
    thrust: f64,
    velocity: f64,
    disc_area: f64,
    density: f64,
) -> f64 {
    if velocity <= 0.0 || disc_area <= 0.0 || density <= 0.0 {
        return 0.0;
    }
    let q = atmosphere::dynamic_pressure(density, velocity);
    let tc = thrust / (q * disc_area);
    if tc < 0.0 {
        return 0.0;
    }
    2.0 / (1.0 + (1.0 + tc).sqrt())
}

// ── Combined ─────────────────────────────────────────────────────────────

/// Compute thrust and fuel flow for a propulsion system at given conditions.
///
/// Model assumptions:
/// - **Jet**: turbofan thrust lapse T = T_sl·σ^0.7 (σ = ρ/ρ₀), independent of
///   velocity; fuel flow = TSFC × T. `efficiency` is reported as 1.0 (not
///   modelled for jets).
/// - **Propeller**: piston shaft power at a fixed 2500 RPM; η = η_max·(1 − e^(−5J)) and T = η·P/V, capped by the
///   momentum-theory thrust [`ideal_propeller_thrust`] at the ISA density.
///   P is the sea-level shaft power lapsed with density (Gagg-Ferrar,
///   [`piston_power_at_altitude`]): naturally aspirated, zero above 16.9 km.
///   The cap sets the thrust at rest, (2ρA·P²)^⅓, and at low speed, where
///   η·P/V would exceed what any propeller of that disc can give (it tends
///   to η_max·5·P/(nD) as V → 0). The static value is the ideal one, an
///   upper bound (see [`ideal_propeller_thrust`]). A negative velocity is
///   treated as rest. Fuel flow from a piston BSFC of 8.5e-8 kg/(W·s) × P.
///
/// # Errors
///
/// [`PavanError::InvalidGeometry`] for a non-positive or non-finite
/// sea-level thrust, shaft power or propeller diameter, a negative or
/// non-finite TSFC, or η_max outside (0, 1].
/// [`PavanError::InvalidAltitude`] for a NaN altitude, and
/// [`PavanError::InvalidVelocity`] for a non-finite propeller airspeed.
pub fn compute_thrust(
    propulsion: &PropulsionType,
    velocity: f64,
    altitude: f64,
) -> Result<ThrustResult> {
    if altitude.is_nan() {
        return Err(PavanError::InvalidAltitude("altitude is NaN".into()));
    }
    match *propulsion {
        PropulsionType::Jet { thrust_sl, tsfc } => {
            if !(thrust_sl.is_finite() && thrust_sl > 0.0) {
                return Err(PavanError::InvalidGeometry(
                    "sea-level thrust must be positive".into(),
                ));
            }
            if !(tsfc.is_finite() && tsfc >= 0.0) {
                return Err(PavanError::InvalidGeometry(
                    "TSFC must be finite and non-negative".into(),
                ));
            }
            // Turbofan lapse: n=0.7
            let thrust = jet_thrust_at_altitude(thrust_sl, altitude, 0.7);
            let fuel_flow = jet_fuel_flow(tsfc, thrust);
            Ok(ThrustResult {
                thrust,
                fuel_flow,
                efficiency: 1.0, // jet efficiency tracked separately
            })
        }
        PropulsionType::Propeller {
            power,
            eta_max,
            diameter,
        } => {
            if !(power.is_finite() && power > 0.0) {
                return Err(PavanError::InvalidGeometry(
                    "shaft power must be positive".into(),
                ));
            }
            if !(diameter.is_finite() && diameter > 0.0) {
                return Err(PavanError::InvalidGeometry(
                    "propeller diameter must be positive".into(),
                ));
            }
            if !(eta_max > 0.0 && eta_max <= 1.0) {
                return Err(PavanError::InvalidGeometry(format!(
                    "propeller η_max must be in (0, 1], got {eta_max}"
                )));
            }
            if !velocity.is_finite() {
                return Err(PavanError::InvalidVelocity(format!(
                    "propeller airspeed must be finite, got {velocity}"
                )));
            }
            let rho = atmosphere::standard_density(altitude);
            let power = power * gagg_ferrar_ratio(rho / atmosphere::SEA_LEVEL_DENSITY);
            if power <= 0.0 {
                // Above the naturally aspirated engine's ceiling
                return Ok(ThrustResult {
                    thrust: 0.0,
                    fuel_flow: 0.0,
                    efficiency: 0.0,
                });
            }
            let v = velocity.max(0.0);
            // Assume constant RPM, compute J and η
            // Typical cruise RPM for small prop: ~2500 RPM = 41.7 rps
            let rps = 41.7;
            let j = advance_ratio(v, rps, diameter);
            let eta = propeller_efficiency(j, eta_max, 5.0);
            let cruise = propeller_thrust(power, eta, v);
            let disc_area = 0.25 * PI * diameter * diameter;
            // Momentum theory bounds η by the Froude efficiency, which is at
            // least 1/(1 + P/(2ρA·V³)) (vᵢ ≤ P/(2ρA·V²)); below that the
            // exact cap cannot bind and the cube root is skipped.
            let v3 = v * v * v;
            let (thrust, eta) = if v > 0.0 && eta * (v3 + power / (2.0 * rho * disc_area)) <= v3 {
                (cruise, eta)
            } else {
                let ideal = ideal_propeller_thrust(power, v, disc_area, rho);
                if v > 0.0 && cruise <= ideal {
                    (cruise, eta)
                } else {
                    (ideal, ideal * v / power)
                }
            };
            // Simple fuel model: SFC for piston ≈ 8.5e-8 kg/(W·s)
            let sfc_piston = 8.5e-8;
            let fuel_flow = sfc_piston * power;
            Ok(ThrustResult {
                thrust,
                fuel_flow,
                efficiency: eta,
            })
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // ── Jet ──

    // --- Guard clause coverage ---

    #[test]
    fn jet_thrust_extreme_altitude_zero() {
        let t = jet_thrust_at_altitude(50000.0, 100_000.0, 1.0);
        assert!(t >= 0.0);
    }

    #[test]
    fn advance_ratio_zero_diameter() {
        assert_eq!(advance_ratio(50.0, 40.0, 0.0), 0.0);
    }

    #[test]
    fn propeller_thrust_zero_eta() {
        assert_eq!(propeller_thrust(150_000.0, 0.0, 50.0), 0.0);
    }

    #[test]
    fn propeller_efficiency_negative_j() {
        assert_eq!(propeller_efficiency(-1.0, 0.85, 5.0), 0.0);
    }

    #[test]
    fn propeller_thrust_zero_velocity() {
        assert_eq!(propeller_thrust(150_000.0, 0.8, 0.0), 0.0);
    }

    #[test]
    fn froude_efficiency_zero_area() {
        assert_eq!(froude_efficiency(2400.0, 50.0, 0.0), 0.0);
    }

    #[test]
    fn jet_thrust_sea_level() {
        let t = jet_thrust_at_altitude(50000.0, 0.0, 0.7);
        assert!(
            (t - 50000.0).abs() < 1.0,
            "sea level thrust should equal T_sl"
        );
    }

    #[test]
    fn jet_thrust_decreases_with_altitude() {
        let t0 = jet_thrust_at_altitude(50000.0, 0.0, 0.7);
        let t5 = jet_thrust_at_altitude(50000.0, 5000.0, 0.7);
        let t10 = jet_thrust_at_altitude(50000.0, 10000.0, 0.7);
        assert!(t5 < t0);
        assert!(t10 < t5);
    }

    #[test]
    fn jet_fuel_flow_proportional() {
        let ff1 = jet_fuel_flow(2e-5, 40000.0);
        let ff2 = jet_fuel_flow(2e-5, 20000.0);
        assert!((ff1 / ff2 - 2.0).abs() < 1e-10);
    }

    #[test]
    fn jet_specific_range_basic() {
        // V=250m/s, TSFC=2e-5, T=40000N → SR = 250/(2e-5*40000) = 250/0.8 = 312.5 m/kg
        let sr = jet_specific_range(250.0, 2e-5, 40000.0);
        assert!((sr - 312.5).abs() < 0.1);
    }

    #[test]
    fn jet_specific_range_zero_thrust() {
        assert_eq!(jet_specific_range(250.0, 2e-5, 0.0), 0.0);
    }

    #[test]
    fn turbojet_lapse_steeper() {
        let t_fan = jet_thrust_at_altitude(50000.0, 10000.0, 0.7);
        let t_jet = jet_thrust_at_altitude(50000.0, 10000.0, 1.0);
        assert!(
            t_jet < t_fan,
            "turbojet (n=1) should lose more thrust than turbofan (n=0.7)"
        );
    }

    // ── Propeller ──

    #[test]
    fn advance_ratio_basic() {
        // V=50m/s, n=40rps, D=2m → J = 50/(40*2) = 0.625
        let j = advance_ratio(50.0, 40.0, 2.0);
        assert!((j - 0.625).abs() < 1e-10);
    }

    #[test]
    fn advance_ratio_static() {
        assert_eq!(advance_ratio(0.0, 40.0, 2.0), 0.0);
    }

    #[test]
    fn propeller_efficiency_increases_with_j() {
        let e1 = propeller_efficiency(0.2, 0.85, 5.0);
        let e2 = propeller_efficiency(0.5, 0.85, 5.0);
        let e3 = propeller_efficiency(1.0, 0.85, 5.0);
        assert!(e2 > e1);
        assert!(e3 > e2);
    }

    #[test]
    fn propeller_efficiency_static_zero() {
        assert_eq!(propeller_efficiency(0.0, 0.85, 5.0), 0.0);
    }

    #[test]
    fn propeller_efficiency_max_limit() {
        let e = propeller_efficiency(10.0, 0.85, 5.0);
        assert!(
            (e - 0.85).abs() < 0.01,
            "at high J, η should approach η_max"
        );
    }

    #[test]
    fn propeller_thrust_basic() {
        // P=150kW, η=0.8, V=50m/s → T = 0.8*150000/50 = 2400N
        let t = propeller_thrust(150_000.0, 0.8, 50.0);
        assert!((t - 2400.0).abs() < 0.1);
    }

    #[test]
    fn propeller_thrust_static_zero() {
        assert_eq!(propeller_thrust(150_000.0, 0.8, 0.0), 0.0);
    }

    #[test]
    fn froude_efficiency_basic() {
        // Upper bound on efficiency
        // T=2400 N, V=50 m/s, A=π m², ρ₀=1.225: T_c = 0.49889 → η = 0.89916
        let eta = froude_efficiency(2400.0, 50.0, std::f64::consts::PI);
        assert!(
            (eta - 0.89916).abs() < 1e-5,
            "Froude efficiency should be 0.89916, got {eta}"
        );
    }

    #[test]
    fn froude_efficiency_falls_with_density() {
        // Same thrust at 10 km (ISA ρ = 0.41271): T_c = 1.4808 → η = 0.77668
        let rho = atmosphere::standard_density(10_000.0);
        assert!((rho - 0.41271).abs() < 1e-5, "ISA ρ(10 km) = {rho}");
        let eta = froude_efficiency_at_density(2400.0, 50.0, std::f64::consts::PI, rho);
        assert!((eta - 0.77668).abs() < 1e-5, "got {eta}");
        assert_eq!(froude_efficiency_at_density(2400.0, 50.0, 1.0, 0.0), 0.0);
    }

    #[test]
    fn compute_thrust_rejects_bad_propeller_and_jet_inputs() {
        let bad_d = PropulsionType::Propeller {
            power: 150_000.0,
            eta_max: 0.8,
            diameter: 0.0,
        };
        assert!(compute_thrust(&bad_d, 50.0, 0.0).is_err());
        let bad_eta = PropulsionType::Propeller {
            power: 150_000.0,
            eta_max: 1.5,
            diameter: 2.0,
        };
        assert!(compute_thrust(&bad_eta, 50.0, 0.0).is_err());
        let bad_tsfc = PropulsionType::Jet {
            thrust_sl: 50_000.0,
            tsfc: -1e-5,
        };
        assert!(compute_thrust(&bad_tsfc, 200.0, 0.0).is_err());
    }

    #[test]
    fn froude_efficiency_static_zero() {
        assert_eq!(froude_efficiency(2400.0, 0.0, std::f64::consts::PI), 0.0);
    }

    // ── Combined ──

    #[test]
    fn compute_thrust_jet() {
        let jet = PropulsionType::Jet {
            thrust_sl: 50000.0,
            tsfc: 2e-5,
        };
        let result = compute_thrust(&jet, 250.0, 10000.0).expect("compute");
        assert!(result.thrust > 0.0 && result.thrust < 50000.0);
        assert!(result.fuel_flow > 0.0);
    }

    #[test]
    fn compute_thrust_propeller() {
        let prop = PropulsionType::Propeller {
            power: 150_000.0,
            eta_max: 0.85,
            diameter: 2.0,
        };
        let result = compute_thrust(&prop, 50.0, 0.0).expect("compute");
        assert!(result.thrust > 0.0);
        assert!(result.efficiency > 0.0 && result.efficiency <= 0.85);
    }

    #[test]
    fn compute_thrust_jet_zero_thrust_errors() {
        let jet = PropulsionType::Jet {
            thrust_sl: 0.0,
            tsfc: 2e-5,
        };
        assert!(compute_thrust(&jet, 250.0, 0.0).is_err());
    }

    #[test]
    fn compute_thrust_prop_zero_power_errors() {
        let prop = PropulsionType::Propeller {
            power: 0.0,
            eta_max: 0.85,
            diameter: 2.0,
        };
        assert!(compute_thrust(&prop, 50.0, 0.0).is_err());
    }

    // ── Momentum-theory (static) thrust ──

    const P150: f64 = 150_000.0;

    fn prop_150kw() -> PropulsionType {
        PropulsionType::Propeller {
            power: P150,
            eta_max: 0.85,
            diameter: 2.0,
        }
    }

    #[test]
    fn ideal_static_thrust_known_value() {
        // (2ρA·P²)^⅓ for 150 kW on a 2 m disc at sea level = 5573.99 N
        let t = ideal_propeller_thrust(P150, 0.0, PI, 1.225);
        assert!((t - 5_573.989_655).abs() < 1e-5, "got {t}");
        // Inverse: the ideal hover/static power T^1.5 / √(2ρA) recovers P
        let p = t.powf(1.5) / (2.0 * 1.225 * PI).sqrt();
        assert!((p - P150).abs() < 1e-6, "got {p}");
    }

    #[test]
    fn ideal_thrust_known_values_in_flight() {
        for (v, expected) in [
            (10.0, 4_887.517_574),
            (20.0, 4_227.649_735),
            (50.0, 2_670.198_059),
        ] {
            let t = ideal_propeller_thrust(P150, v, PI, 1.225);
            assert!((t - expected).abs() < 1e-5, "V {v}: got {t}");
        }
    }

    #[test]
    fn ideal_thrust_efficiency_is_the_froude_efficiency() {
        for v in [1.0, 5.0, 20.0, 50.0, 80.0, 200.0] {
            for rho in [1.225, 0.41271] {
                let t = ideal_propeller_thrust(P150, v, PI, rho);
                let froude = froude_efficiency_at_density(t, v, PI, rho);
                assert!((t * v / P150 - froude).abs() < 1e-12, "V {v}, ρ {rho}");
            }
        }
    }

    #[test]
    fn ideal_thrust_limits_and_guards() {
        // Fast flight → P/V
        let t = ideal_propeller_thrust(P150, 1e4, PI, 1.225);
        assert!((t / 15.0 - 1.0).abs() < 1e-7, "got {t}");
        assert_eq!(ideal_propeller_thrust(P150, f64::INFINITY, PI, 1.225), 0.0);
        let huge = ideal_propeller_thrust(P150, 1e200, PI, 1.225);
        assert!((huge * 1e200 / P150 - 1.0).abs() < 1e-12, "got {huge}");
        // Reverse airspeed is treated as rest
        assert_eq!(
            ideal_propeller_thrust(P150, -5.0, PI, 1.225),
            ideal_propeller_thrust(P150, 0.0, PI, 1.225)
        );
        // Static thrust scales as ρ^⅓
        let ratio = ideal_propeller_thrust(P150, 0.0, PI, 0.909_122)
            / ideal_propeller_thrust(P150, 0.0, PI, 1.225);
        assert!((ratio - 0.905_375).abs() < 1e-6, "got {ratio}");
        for (p, a, rho) in [
            (0.0, PI, 1.225),
            (-1.0, PI, 1.225),
            (P150, 0.0, 1.225),
            (P150, PI, 0.0),
        ] {
            assert_eq!(ideal_propeller_thrust(p, 10.0, a, rho), 0.0);
        }
        assert!(ideal_propeller_thrust(f64::NAN, 10.0, PI, 1.225).is_nan());
        assert!(ideal_propeller_thrust(P150, f64::NAN, PI, 1.225).is_nan());
        let tiny = ideal_propeller_thrust(1e-300, 0.0, PI, 1.225);
        assert!(tiny > 0.0 && tiny.is_finite());
    }

    #[test]
    fn propeller_has_static_thrust() {
        let r = compute_thrust(&prop_150kw(), 0.0, 0.0).expect("compute");
        // ISA ρ₀ from P/(RT) is 1.225 to 2e-8
        assert!((r.thrust - 5_573.989_655).abs() < 1e-3, "got {}", r.thrust);
        assert_eq!(r.efficiency, 0.0);
        // Continuous at rest (1.1.0 jumped from 0 N to 7644 N)
        let creep = compute_thrust(&prop_150kw(), 1e-6, 0.0).expect("compute");
        assert!(
            (creep.thrust - r.thrust).abs() < 0.01,
            "got {}",
            creep.thrust
        );
        let reverse = compute_thrust(&prop_150kw(), -3.0, 0.0).expect("compute");
        assert_eq!(reverse.thrust, r.thrust);
    }

    #[test]
    fn propeller_thrust_is_capped_at_low_speed_and_unchanged_in_cruise() {
        // Below ≈ 26.6 m/s η·P/V exceeds the momentum bound and is capped
        let slow = compute_thrust(&prop_150kw(), 20.0, 0.0).expect("compute");
        assert!(
            (slow.thrust - 4_227.649_735).abs() < 1e-3,
            "got {}",
            slow.thrust
        );
        let rho0 = atmosphere::standard_density(0.0);
        let froude = froude_efficiency_at_density(slow.thrust, 20.0, PI, rho0);
        assert!((slow.efficiency - froude).abs() < 1e-12);
        // Cruise keeps η·P/V exactly
        let cruise = compute_thrust(&prop_150kw(), 50.0, 0.0).expect("compute");
        let j = advance_ratio(50.0, 41.7, 2.0);
        let eta = propeller_efficiency(j, 0.85, 5.0);
        let p0 = piston_power_at_altitude(P150, 0.0);
        assert_eq!(cruise.thrust, propeller_thrust(p0, eta, 50.0));
        assert_eq!(cruise.efficiency, eta);
        assert!((cruise.thrust - 2_422.738_157).abs() < 1e-3);
    }

    #[test]
    fn propeller_thrust_falls_with_speed_and_respects_momentum_theory() {
        for alt in [0.0, 3_000.0, 10_000.0, 16_000.0] {
            let rho = atmosphere::standard_density(alt);
            let p = piston_power_at_altitude(P150, alt);
            let mut prev = f64::INFINITY;
            for i in 0..=100 {
                let v = f64::from(i);
                let r = compute_thrust(&prop_150kw(), v, alt).expect("compute");
                assert!(r.thrust < prev, "alt {alt}, V {v}: {} ≥ {prev}", r.thrust);
                let bound = ideal_propeller_thrust(p, v, PI, rho);
                assert!(r.thrust <= bound, "alt {alt}, V {v}");
                // The fast path agrees with the exact min(η·P/V, ideal)
                let eta = propeller_efficiency(advance_ratio(v, 41.7, 2.0), 0.85, 5.0);
                let exact = if v > 0.0 {
                    propeller_thrust(p, eta, v).min(bound)
                } else {
                    bound
                };
                assert_eq!(r.thrust, exact, "alt {alt}, V {v}");
                assert!((0.0..=0.85).contains(&r.efficiency));
                prev = r.thrust;
            }
        }
    }

    #[test]
    fn piston_power_gagg_ferrar_known_values() {
        // σ − (1 − σ)/7.55: 70.4% at 10 000 ft, 84.3% at 5 000 ft
        for (alt, ratio) in [
            (3_048.0, 0.703_841),
            (1_524.0, 0.843_349),
            (10_000.0, 0.249_076),
        ] {
            let p = piston_power_at_altitude(1.0, alt);
            assert!((p - ratio).abs() < 1e-6, "{alt} m: got {p}");
        }
        assert!((piston_power_at_altitude(1.0, 0.0) - 1.0).abs() < 1e-7);
        // More than rated below sea level; nothing left above σ = 1/8.55 (16.9 km)
        assert!(piston_power_at_altitude(1.0, -500.0) > 1.0);
        assert!(piston_power_at_altitude(1.0, 16_800.0) > 0.0);
        assert_eq!(piston_power_at_altitude(1.0, 17_000.0), 0.0);
        assert!(piston_power_at_altitude(1.0, f64::NAN).is_nan());
    }

    #[test]
    fn propeller_power_lapses_with_altitude() {
        // 3000 m: P = 0.707987·150 kW → cruise 1715.27 N (was 2422.74), rest 4008.77 N
        let p = piston_power_at_altitude(P150, 3_000.0);
        assert!((p / P150 - 0.707_987).abs() < 1e-6, "got {p}");
        let cruise = compute_thrust(&prop_150kw(), 50.0, 3_000.0).expect("compute");
        assert!(
            (cruise.thrust - 1_715.266).abs() < 1e-2,
            "got {}",
            cruise.thrust
        );
        assert_eq!(cruise.fuel_flow, 8.5e-8 * p);
        let rest = compute_thrust(&prop_150kw(), 0.0, 3_000.0).expect("compute");
        assert!(
            (rest.thrust - 4_008.774).abs() < 1e-2,
            "got {}",
            rest.thrust
        );
        // 10 km: a quarter of the power, and the cap still does not bind at 50 m/s
        let high = compute_thrust(&prop_150kw(), 50.0, 10_000.0).expect("compute");
        assert!((high.thrust - 603.445).abs() < 1e-2, "got {}", high.thrust);
        assert_eq!(high.efficiency, cruise.efficiency);
    }

    #[test]
    fn propeller_gives_nothing_above_the_engine_ceiling() {
        for alt in [17_000.0, 30_000.0, f64::INFINITY] {
            let r = compute_thrust(&prop_150kw(), 50.0, alt).expect("compute");
            assert_eq!((r.thrust, r.fuel_flow, r.efficiency), (0.0, 0.0, 0.0));
        }
    }

    #[test]
    fn compute_thrust_rejects_nan_altitude_and_non_finite_airspeed() {
        let jet = PropulsionType::Jet {
            thrust_sl: 50_000.0,
            tsfc: 2e-5,
        };
        assert!(matches!(
            compute_thrust(&jet, 200.0, f64::NAN),
            Err(PavanError::InvalidAltitude(_))
        ));
        assert!(matches!(
            compute_thrust(&prop_150kw(), 50.0, f64::NAN),
            Err(PavanError::InvalidAltitude(_))
        ));
        for v in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            assert!(matches!(
                compute_thrust(&prop_150kw(), v, 0.0),
                Err(PavanError::InvalidVelocity(_))
            ));
        }
    }

    // ── Serde ──

    #[test]
    fn serde_propulsion_type() {
        let jet = PropulsionType::Jet {
            thrust_sl: 50000.0,
            tsfc: 2e-5,
        };
        let json = serde_json::to_string(&jet).expect("serialize");
        let back: PropulsionType = serde_json::from_str(&json).expect("deserialize");
        match back {
            PropulsionType::Jet { thrust_sl, .. } => {
                assert!((thrust_sl - 50000.0).abs() < f64::EPSILON)
            }
            _ => panic!("wrong variant"),
        }
    }

    #[test]
    fn serde_thrust_result() {
        let jet = PropulsionType::Jet {
            thrust_sl: 50000.0,
            tsfc: 2e-5,
        };
        let result = compute_thrust(&jet, 250.0, 0.0).expect("compute");
        let json = serde_json::to_string(&result).expect("serialize");
        let back: ThrustResult = serde_json::from_str(&json).expect("deserialize");
        assert!((back.thrust - result.thrust).abs() < f64::EPSILON);
    }
}
