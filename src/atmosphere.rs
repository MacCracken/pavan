//! ISA / US Standard Atmosphere 1976 model (ICAO Doc 7488).
//!
//! All altitudes are **geopotential** metres, as in the standard tables.
//! Convert a geometric altitude with [`geopotential_altitude`] (0.3% lower at
//! 20 km) and back with [`geometric_altitude`].
//!
//! The model covers the seven standard layers from sea level to 84.852 km.
//! Below sea level the troposphere lapse rate is extended downward (the
//! standard tables start at −5 km); above 84.852 km the top layer is held
//! isothermal at 186.946 K. A NaN altitude yields NaN.

/// Sea level temperature (K) — ISA standard.
pub const SEA_LEVEL_TEMPERATURE: f64 = 288.15;
/// Sea level pressure (Pa) — ISA standard.
pub const SEA_LEVEL_PRESSURE: f64 = 101_325.0;
/// Sea level density (kg/m³) — ISA standard.
pub const SEA_LEVEL_DENSITY: f64 = 1.225;
/// Temperature lapse rate (K/m) — troposphere.
pub const LAPSE_RATE: f64 = 0.0065;
/// Specific gas constant for dry air (J/(kg·K)) — ICAO Doc 7488 value.
pub const GAS_CONSTANT_AIR: f64 = 287.052_87;
/// Ratio of specific heats for air (γ = cp/cv).
pub const GAMMA: f64 = 1.4;
/// Gravitational acceleration (m/s²).
pub const G: f64 = 9.80665;
/// Tropopause altitude (m).
pub const TROPOPAUSE: f64 = 11_000.0;
/// Temperature at the tropopause (K) — ISA standard.
pub const TROPOPAUSE_TEMPERATURE: f64 = 216.65;
/// Earth radius r₀ (m) that relates geometric and geopotential altitude in
/// the US Standard Atmosphere 1976.
pub const EARTH_RADIUS: f64 = 6_356_766.0;

/// One standard-atmosphere layer, with the per-layer constants of the
/// hydrostatic solution precomputed at compile time so the hot paths do no
/// divisions.
struct IsaLayer {
    /// Base geopotential altitude (m).
    base_altitude: f64,
    /// Temperature at the base (K).
    base_temperature: f64,
    /// Temperature gradient dT/dh (K/m); 0 for an isothermal layer.
    lapse: f64,
    /// Pressure at the base (Pa), from integrating the layers below with
    /// `GAS_CONSTANT_AIR` and `G` (within 1e-5 of the US 1976 tables).
    base_pressure: f64,
    /// Gradient layer: −g/(L·R), the power of T/T_b. Isothermal layer:
    /// −g/(R·T_b), the rate (1/m) of the exponential.
    exponent: f64,
    /// 1 / `exponent`.
    inv_exponent: f64,
    /// 1 / `base_temperature`.
    inv_base_temperature: f64,
    /// 1 / `base_pressure`.
    inv_base_pressure: f64,
    /// 1 / `lapse` (0 for an isothermal layer).
    inv_lapse: f64,
}

impl IsaLayer {
    const fn new(
        base_altitude: f64,
        base_temperature: f64,
        lapse: f64,
        base_pressure: f64,
    ) -> Self {
        let exponent = if lapse == 0.0 {
            -G / (GAS_CONSTANT_AIR * base_temperature)
        } else {
            -G / (lapse * GAS_CONSTANT_AIR)
        };
        Self {
            base_altitude,
            base_temperature,
            lapse,
            base_pressure,
            exponent,
            inv_exponent: 1.0 / exponent,
            inv_base_temperature: 1.0 / base_temperature,
            inv_base_pressure: 1.0 / base_pressure,
            inv_lapse: if lapse == 0.0 { 0.0 } else { 1.0 / lapse },
        }
    }
}

/// The seven ISA layers plus the 84.852 km top, which is extended isothermally.
const ISA_LAYERS: [IsaLayer; 8] = [
    IsaLayer::new(0.0, 288.15, -0.0065, 101_325.0),
    IsaLayer::new(11_000.0, 216.65, 0.0, 22_632.040_095_007_793),
    IsaLayer::new(20_000.0, 216.65, 0.001, 5_474.877_424_281_044),
    IsaLayer::new(32_000.0, 228.65, 0.0028, 868.015_776_620_215),
    IsaLayer::new(47_000.0, 270.65, 0.0, 110.905_773_367_310_09),
    IsaLayer::new(51_000.0, 270.65, -0.0028, 66.938_528_121_179_76),
    IsaLayer::new(71_000.0, 214.65, -0.002, 3.956_392_160_396_606_4),
    IsaLayer::new(84_852.0, 186.946, 0.0, 0.373_380_301_882_150_2),
];

/// The layer containing `altitude_m`. A boundary belongs to the layer below
/// it; altitudes under sea level (and NaN) use the troposphere.
#[inline]
fn isa_layer(altitude_m: f64) -> &'static IsaLayer {
    let mut i = 0;
    while i + 1 < ISA_LAYERS.len() && altitude_m > ISA_LAYERS[i + 1].base_altitude {
        i += 1;
    }
    &ISA_LAYERS[i]
}

/// Temperature and pressure at `altitude_m` within `layer`.
#[inline]
fn layer_state(layer: &IsaLayer, altitude_m: f64) -> (f64, f64) {
    let dh = altitude_m - layer.base_altitude;
    if layer.lapse == 0.0 {
        let p = layer.base_pressure * (layer.exponent * dh).exp();
        (layer.base_temperature, p)
    } else {
        let t = layer.base_temperature + layer.lapse * dh;
        let p = layer.base_pressure * (t * layer.inv_base_temperature).powf(layer.exponent);
        (t, p)
    }
}

/// ISA standard temperature at geopotential altitude (K).
///
/// Piecewise linear over the standard layers: 288.15 K at sea level,
/// −6.5 K/km to 216.65 K at 11 km, isothermal to 20 km, +1 K/km to 32 km,
/// +2.8 K/km to 47 km, isothermal to 51 km, −2.8 K/km to 71 km and
/// −2.0 K/km to 186.946 K at 84.852 km (isothermal above).
#[must_use]
#[inline]
pub fn standard_temperature(altitude_m: f64) -> f64 {
    let layer = isa_layer(altitude_m);
    layer.base_temperature + layer.lapse * (altitude_m - layer.base_altitude)
}

/// ISA standard pressure at geopotential altitude (Pa).
///
/// Gradient layers: P = P_b × (T / T_b)^(−g / (L × R)).
/// Isothermal layers: P = P_b × exp(−g (h − h_b) / (R × T_b)).
#[must_use]
#[inline]
pub fn standard_pressure(altitude_m: f64) -> f64 {
    layer_state(isa_layer(altitude_m), altitude_m).1
}

/// ISA standard density at geopotential altitude from the ideal gas law.
///
/// ρ = P / (R × T)
#[must_use]
#[inline]
pub fn standard_density(altitude_m: f64) -> f64 {
    let (t, p) = layer_state(isa_layer(altitude_m), altitude_m);
    if t <= 0.0 {
        return 0.0;
    }
    p / (GAS_CONSTANT_AIR * t)
}

/// Dynamic pressure: q = ½ρV²
#[must_use]
#[inline]
pub fn dynamic_pressure(density: f64, velocity: f64) -> f64 {
    0.5 * density * velocity * velocity
}

/// Speed of sound in air: a = √(γRT)
#[must_use]
#[inline]
pub fn speed_of_sound(temperature_k: f64) -> f64 {
    if temperature_k <= 0.0 {
        return 0.0;
    }
    (GAMMA * GAS_CONSTANT_AIR * temperature_k).sqrt()
}

/// Mach number: M = V / a
#[must_use]
#[inline]
pub fn mach_number(velocity: f64, temperature_k: f64) -> f64 {
    let a = speed_of_sound(temperature_k);
    if a <= 0.0 {
        return 0.0;
    }
    velocity / a
}

/// Pressure altitude (geopotential m) for a static pressure — the exact
/// inverse of [`standard_pressure`] over every ISA layer.
///
/// Pressures above sea-level standard give negative altitudes. Returns 0.0
/// for a non-positive (invalid) pressure.
#[must_use]
#[inline]
pub fn pressure_altitude(pressure_pa: f64) -> f64 {
    if pressure_pa <= 0.0 {
        return 0.0;
    }
    // Highest layer whose base pressure is at or above the given pressure.
    let mut i = 0;
    while i + 1 < ISA_LAYERS.len() && pressure_pa < ISA_LAYERS[i + 1].base_pressure {
        i += 1;
    }
    let layer = &ISA_LAYERS[i];
    let ratio = pressure_pa * layer.inv_base_pressure;
    if layer.lapse == 0.0 {
        layer.base_altitude + ratio.ln() * layer.inv_exponent
    } else {
        let t = layer.base_temperature * ratio.powf(layer.inv_exponent);
        layer.base_altitude + (t - layer.base_temperature) * layer.inv_lapse
    }
}

/// Geopotential altitude h (m) for a geometric altitude z (m) above mean
/// sea level: h = r₀·z / (r₀ + z), r₀ = [`EARTH_RADIUS`]. This is the
/// altitude the other functions in this module take.
///
/// US76: geometric 86 km is the model top, 84 852 m geopotential. Returns NaN
/// for z ≤ −r₀ (no altitude there) and propagates NaN.
#[must_use]
#[inline]
pub fn geopotential_altitude(geometric_m: f64) -> f64 {
    if geometric_m <= -EARTH_RADIUS {
        return f64::NAN;
    }
    EARTH_RADIUS * geometric_m / (EARTH_RADIUS + geometric_m)
}

/// Geometric altitude z (m) above mean sea level for a geopotential altitude
/// h (m): z = r₀·h / (r₀ − h), the inverse of [`geopotential_altitude`].
///
/// US76: the 11 000 m (geopotential) tropopause is at 11 019 m geometric.
/// Returns NaN for h ≥ r₀ (no finite altitude reaches it) and propagates NaN.
#[must_use]
#[inline]
pub fn geometric_altitude(geopotential_m: f64) -> f64 {
    if geopotential_m >= EARTH_RADIUS {
        return f64::NAN;
    }
    EARTH_RADIUS * geopotential_m / (EARTH_RADIUS - geopotential_m)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn geometric_geopotential_known_values() {
        // US76: Z = 86 km ↔ H = 84 852 m (model top); H = 11 km ↔ Z = 11 019.07 m
        let h = geopotential_altitude(86_000.0);
        assert!((h - 84_852.046).abs() < 1e-3, "got {h}");
        let z = geometric_altitude(11_000.0);
        assert!((z - 11_019.068).abs() < 1e-3, "got {z}");
        // 0.3% lower at 20 km
        let h20 = geopotential_altitude(20_000.0);
        assert!((h20 - 19_937.272).abs() < 1e-3, "got {h20}");
        assert_eq!(geopotential_altitude(0.0), 0.0);
        assert_eq!(geometric_altitude(0.0), 0.0);
    }

    #[test]
    fn geometric_geopotential_round_trip_and_domain() {
        for z in [-5_000.0, 0.0, 1.0, 11_019.068, 50_000.0, 86_000.0, 1e6] {
            let back = geometric_altitude(geopotential_altitude(z));
            assert!((back - z).abs() <= 1e-9 * z.abs().max(1.0), "{z} → {back}");
        }
        // Geopotential is never above geometric (and equal at sea level)
        assert!(geopotential_altitude(10_000.0) < 10_000.0);
        assert!(geopotential_altitude(-EARTH_RADIUS).is_nan());
        assert!(geometric_altitude(EARTH_RADIUS).is_nan());
        assert!(geopotential_altitude(f64::NAN).is_nan());
        assert!(geometric_altitude(f64::NAN).is_nan());
        // ISA at a geometric altitude: 86 km geometric is the top-layer base
        let t = standard_temperature(geopotential_altitude(86_000.0));
        assert!((t - 186.946).abs() < 1e-3, "got {t}");
    }

    #[test]
    fn sea_level_temperature() {
        let t = standard_temperature(0.0);
        assert!(
            (t - 288.15).abs() < 0.01,
            "sea level T should be 288.15 K, got {t}"
        );
    }

    #[test]
    fn temperature_at_11km() {
        let t = standard_temperature(11_000.0);
        assert!(
            (t - 216.65).abs() < 0.01,
            "tropopause T should be 216.65 K, got {t}"
        );
    }

    #[test]
    fn temperature_above_tropopause() {
        let t = standard_temperature(15_000.0);
        assert!(
            (t - 216.65).abs() < 0.01,
            "above tropopause T should be constant 216.65 K"
        );
    }

    #[test]
    fn sea_level_pressure_value() {
        let p = standard_pressure(0.0);
        assert!(
            (p - 101_325.0).abs() < 1.0,
            "sea level P should be 101325 Pa, got {p}"
        );
    }

    #[test]
    fn pressure_decreases_with_altitude() {
        let p0 = standard_pressure(0.0);
        let p5k = standard_pressure(5000.0);
        let p10k = standard_pressure(10_000.0);
        assert!(p5k < p0);
        assert!(p10k < p5k);
    }

    #[test]
    fn sea_level_density_value() {
        let rho = standard_density(0.0);
        assert!(
            (rho - SEA_LEVEL_DENSITY).abs() < 1e-7,
            "sea level density should be 1.225, got {rho}"
        );
    }

    #[test]
    fn dynamic_pressure_basic() {
        // 1.225 kg/m³, 100 m/s → q = 6125 Pa
        let q = dynamic_pressure(1.225, 100.0);
        assert!((q - 6125.0).abs() < 1.0, "q should be ~6125 Pa, got {q}");
    }

    #[test]
    fn speed_of_sound_sea_level() {
        let a = speed_of_sound(288.15);
        assert!(
            (a - 340.3).abs() < 0.5,
            "speed of sound at sea level should be ~340 m/s, got {a}"
        );
    }

    #[test]
    fn mach_one_at_sea_level() {
        let t = standard_temperature(0.0);
        let a = speed_of_sound(t);
        let m = mach_number(a, t);
        assert!(
            (m - 1.0).abs() < 0.001,
            "Mach should be 1.0 at speed of sound, got {m}"
        );
    }

    #[test]
    fn subsonic_mach() {
        let t = standard_temperature(0.0);
        let m = mach_number(100.0, t);
        assert!(
            m < 1.0,
            "100 m/s at sea level should be subsonic, got M={m}"
        );
    }

    #[test]
    fn pressure_altitude_roundtrip() {
        let h = 5000.0;
        let p = standard_pressure(h);
        let h_back = pressure_altitude(p);
        assert!(
            (h_back - h).abs() < 1e-6,
            "pressure altitude roundtrip should be exact, got {h_back}"
        );
    }

    // --- Edge cases ---

    #[test]
    fn density_at_tropopause() {
        let rho = standard_density(11_000.0);
        // ISA standard: 0.36392 kg/m³ at 11 km
        assert!(
            (rho - 0.36392).abs() < 1e-5,
            "tropopause density should be 0.36392, got {rho}"
        );
    }

    #[test]
    fn pressure_above_tropopause() {
        let p11 = standard_pressure(11_000.0);
        let p15 = standard_pressure(15_000.0);
        let p20 = standard_pressure(20_000.0);
        assert!(p15 < p11, "pressure should decrease above tropopause");
        assert!(p20 < p15);
    }

    #[test]
    fn density_above_tropopause() {
        let rho11 = standard_density(11_000.0);
        let rho15 = standard_density(15_000.0);
        assert!(rho15 < rho11, "density should decrease above tropopause");
        assert!(rho15 > 0.0, "density should remain positive");
    }

    #[test]
    fn speed_of_sound_at_tropopause() {
        let a = speed_of_sound(216.65);
        // ~295 m/s at tropopause
        assert!(
            (a - 295.0).abs() < 2.0,
            "speed of sound at tropopause should be ~295 m/s, got {a}"
        );
    }

    #[test]
    fn speed_of_sound_zero_temp_guard() {
        assert_eq!(speed_of_sound(0.0), 0.0);
        assert_eq!(speed_of_sound(-10.0), 0.0);
    }

    #[test]
    fn mach_number_zero_temp_guard() {
        assert_eq!(mach_number(100.0, 0.0), 0.0);
    }

    #[test]
    fn pressure_altitude_zero_pressure_guard() {
        assert_eq!(pressure_altitude(0.0), 0.0);
        assert_eq!(pressure_altitude(-1.0), 0.0);
    }

    #[test]
    fn dynamic_pressure_zero_density() {
        assert_eq!(dynamic_pressure(0.0, 100.0), 0.0);
    }

    #[test]
    fn far_above_model_top_is_isothermal_and_tiny() {
        // Above 84.852 km the top layer is extended isothermally.
        assert!((standard_temperature(1_000_000.0) - 186.946).abs() < 1e-9);
        let rho = standard_density(1_000_000.0);
        assert!((0.0..1e-30).contains(&rho), "got {rho}");
    }

    /// US Standard Atmosphere 1976 layer bases (geopotential): (h, T, P).
    const US76_BASES: [(f64, f64, f64); 8] = [
        (0.0, 288.15, 101_325.0),
        (11_000.0, 216.65, 22_632.06),
        (20_000.0, 216.65, 5_474.889),
        (32_000.0, 228.65, 868.0187),
        (47_000.0, 270.65, 110.9063),
        (51_000.0, 270.65, 66.93887),
        (71_000.0, 214.65, 3.956_420),
        (84_852.0, 186.946, 0.373_383_6),
    ];

    #[test]
    fn matches_us76_layer_bases() {
        for (h, t_ref, p_ref) in US76_BASES {
            let t = standard_temperature(h);
            let p = standard_pressure(h);
            assert!((t - t_ref).abs() < 1e-9, "T({h}) = {t}, expected {t_ref}");
            assert!(
                ((p - p_ref) / p_ref).abs() < 2e-5,
                "P({h}) = {p}, expected {p_ref}"
            );
        }
    }

    #[test]
    fn upper_stratosphere_values() {
        // US76: 32 km → 228.65 K, ρ 0.013225; 47 km → 270.65 K; 50 km ρ 0.00097752
        assert!((standard_density(32_000.0) - 0.013_225).abs() < 1e-6);
        assert!((standard_density(50_000.0) - 0.000_977_52).abs() < 2e-8);
        assert!((standard_temperature(25_000.0) - 221.65).abs() < 1e-9);
        assert!((standard_temperature(40_000.0) - 251.05).abs() < 1e-9);
        assert!((standard_temperature(60_000.0) - 245.45).abs() < 1e-9);
        // Speed of sound at 32 km: √(1.4·R·228.65) = 303.13 m/s
        assert!((speed_of_sound(standard_temperature(32_000.0)) - 303.13).abs() < 0.01);
    }

    #[test]
    fn layers_are_continuous_at_boundaries() {
        for (h, _, _) in US76_BASES.iter().skip(1) {
            let below = standard_pressure(h - 1e-6);
            let above = standard_pressure(h + 1e-6);
            assert!(((below - above) / below).abs() < 1e-9, "P jumps at {h}");
            let tb = standard_temperature(h - 1e-6);
            let ta = standard_temperature(h + 1e-6);
            assert!((tb - ta).abs() < 1e-6, "T jumps at {h}");
        }
    }

    #[test]
    fn pressure_altitude_inverts_every_layer() {
        for h in [
            -2_000.0, 0.0, 5_000.0, 11_000.0, 15_000.0, 20_000.0, 25_000.0, 32_000.0, 40_000.0,
            47_000.0, 49_000.0, 51_000.0, 60_000.0, 71_000.0, 80_000.0, 84_852.0, 90_000.0,
        ] {
            let back = pressure_altitude(standard_pressure(h));
            assert!((back - h).abs() < 1e-6, "{h} m → {back} m");
        }
    }

    #[test]
    fn nan_altitude_propagates() {
        assert!(standard_temperature(f64::NAN).is_nan());
        assert!(standard_pressure(f64::NAN).is_nan());
        assert!(standard_density(f64::NAN).is_nan());
    }

    #[test]
    fn ideal_gas_law_at_multiple_altitudes() {
        for h in [
            0.0, 1000.0, 5000.0, 10_000.0, 11_000.0, 30_000.0, 60_000.0, 80_000.0,
        ] {
            let t = standard_temperature(h);
            let p = standard_pressure(h);
            let rho = standard_density(h);
            let p_check = rho * GAS_CONSTANT_AIR * t;
            assert!(
                (p - p_check).abs() / p < 1e-6,
                "ideal gas law violated at {h}m"
            );
        }
    }

    #[test]
    fn standard_density_extreme_altitude() {
        // 100 km is above the 84.852 km model top: isothermal extension
        let rho = standard_density(100_000.0);
        assert!(rho > 0.0 && rho < standard_density(84_852.0));
    }

    #[test]
    fn mach_supersonic() {
        let t = standard_temperature(0.0);
        let m = mach_number(500.0, t);
        assert!(
            m > 1.0,
            "500 m/s at sea level should be supersonic, got M={m}"
        );
    }
}
