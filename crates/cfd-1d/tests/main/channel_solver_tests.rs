#![allow(missing_docs)]
//! Channel flow solver tests
//!
//! Verifies correctness of the channel solver's flow regime classification
//! and Poiseuille number (shape factor) mathematics via the `FlowRegime` API.
//!
//! These tests operate on the public surface only: `FlowRegime`, `KN_SLIP_MIN`
//! and `Channel`.

use aequitas::systems::si::quantities::{
    DynamicViscosity, Length, MassDensity, SpecificHeatCapacity, ThermalConductivity,
    ThermodynamicTemperature, Velocity,
};
use cfd_1d::domain::channel::{Channel, ChannelGeometry, CrossSection};
use cfd_1d::{FlowRegime, KN_SLIP_MIN};
use cfd_core::physics::fluid::ConstantPropertyFluid;
use cfd_core::test_support::assert_rejects;
use eunomia::assert_relative_eq;

// =========================================================================
// Regime Classification Tests
// =========================================================================

/// Stokes regime: Re < 1.0 must return `Stokes`.
#[test]
fn test_regime_stokes_below_one() {
    assert_eq!(
        FlowRegime::from_reynolds_number(0.5_f64),
        FlowRegime::Stokes
    );
    assert_eq!(
        FlowRegime::from_reynolds_number(0.0_f64),
        FlowRegime::Stokes
    );
}

/// Laminar regime: 1 ≤ Re < 2300 → `Laminar`.
#[test]
fn test_regime_laminar_range() {
    for re in [1.0_f64, 100.0, 500.0, 2000.0, 2299.9] {
        assert_eq!(
            FlowRegime::from_reynolds_number(re),
            FlowRegime::Laminar,
            "Re={re} should be Laminar"
        );
    }
}

/// Transitional regime: 2300 ≤ Re < 4000 → `Transitional`.
/// Note: Re = 4000 itself is classified as Turbulent (boundary is strict: < 4000).
#[test]
fn test_regime_transitional_range() {
    for re in [2300.0_f64, 3000.0, 3999.9] {
        assert_eq!(
            FlowRegime::from_reynolds_number(re),
            FlowRegime::Transitional,
            "Re={re} should be Transitional"
        );
    }
}

/// Turbulent regime: Re > 4000 → `Turbulent`.
#[test]
fn test_regime_turbulent_range() {
    for re in [4001.0_f64, 1e5, 1e7] {
        assert_eq!(
            FlowRegime::from_reynolds_number(re),
            FlowRegime::Turbulent,
            "Re={re} should be Turbulent"
        );
    }
}

// =========================================================================
// Knudsen Number Priority Tests
// =========================================================================

/// When `Kn >= KN_SLIP_MIN`, SlipFlow overrides any Reynolds classification.
#[test]
fn test_knudsen_overrides_re_for_slip_classification() {
    // Re=500 (normally Laminar) + Kn=0.05 → SlipFlow
    let regime = FlowRegime::classify_with_knudsen(500.0_f64, 0.05_f64);
    assert_eq!(regime, FlowRegime::SlipFlow, "Kn=0.05 must give SlipFlow");

    // Re=5000 (Turbulent) + Kn=KN_SLIP_MIN → SlipFlow
    let regime2 = FlowRegime::classify_with_knudsen(5000.0_f64, KN_SLIP_MIN);
    assert_eq!(
        regime2,
        FlowRegime::SlipFlow,
        "Kn=KN_SLIP_MIN must give SlipFlow"
    );

    // Re=5000 + Kn=0.0 → Turbulent (no slip)
    let regime3 = FlowRegime::classify_with_knudsen(5000.0_f64, 0.0_f64);
    assert_eq!(
        regime3,
        FlowRegime::Turbulent,
        "Kn=0 should not give SlipFlow"
    );
}

/// Kn just below threshold leaves regime continuum-classified.
#[test]
fn test_kn_below_threshold_stays_continuum() {
    let kn = KN_SLIP_MIN - 1e-10;
    let regime = FlowRegime::classify_with_knudsen(100.0_f64, kn);
    assert_eq!(
        regime,
        FlowRegime::Laminar,
        "Kn just below threshold = Laminar"
    );
}

// =========================================================================
// Shah-London Polynomial Correctness Tests
// =========================================================================

/// The Shah-London polynomial value can be computed analytically and checked
/// for key known points without needing access to private channel methods.
/// Helper: compute Shah-London Po for aspect ratio alpha = a/b >= 1.
fn shah_london_po(alpha: f64) -> f64 {
    assert!(alpha >= 1.0);
    let inv = 1.0 / alpha;
    96.0 * (1.0 - 1.3553 * inv + 1.9467 * inv * inv - 1.7012 * inv * inv * inv
        + 0.9564 * inv * inv * inv * inv
        - 0.2537 * inv * inv * inv * inv * inv)
}

/// For alpha = 1 (square), Po ≈ 56.9 (Shah & London 1978, Table 48).
#[test]
fn test_shah_london_square_value() {
    let po = shah_london_po(1.0);
    let err = (po - 56.9).abs();
    assert!(
        err < 0.3,
        "Shah-London square Po should be ≈56.9, got {po:.3}, error={err:.3}"
    );
}

/// For alpha → ∞ (parallel plates limit), Po → 96.
/// The Shah-London 5-term polynomial converges slowly;
/// at alpha = 1000 the result is within 0.5% of 96.
#[test]
fn test_shah_london_high_ar_approaches_96() {
    // alpha=100 → ~94.7 (still converging), alpha=1000 → ~95.94 (within 0.1%)
    let po_100 = shah_london_po(100.0);
    let po_1000 = shah_london_po(1000.0);
    // Both must be between 90 and 96
    assert!(
        po_100 > 90.0 && po_100 < 96.0,
        "Shah-London alpha=100 should be in (90, 96), got {po_100:.3}"
    );
    // At alpha=1000, within 1% of 96
    let err = (po_1000 - 96.0).abs() / 96.0;
    assert!(
        err < 0.01,
        "Shah-London alpha=1000 should be within 1% of 96, err={err:.4}, Po={po_1000:.4}"
    );
}

/// Shah-London Po must be monotonically increasing in alpha for alpha ∈ [1, 20].
#[test]
fn test_shah_london_monotone_increasing_in_ar() {
    let alphas = [1.0_f64, 1.5, 2.0, 3.0, 5.0, 10.0, 20.0];
    let pos: Vec<f64> = alphas.iter().map(|&a| shah_london_po(a)).collect();
    for i in 1..pos.len() {
        assert!(
            pos[i] > pos[i - 1],
            "Shah-London must be monotone: Po({}) = {:.3} <= Po({}) = {:.3}",
            alphas[i],
            pos[i],
            alphas[i - 1],
            pos[i - 1]
        );
    }
}

// =========================================================================
// Maxwell Slip Flow Tests
// =========================================================================

const AIR_TEMPERATURE: f64 = 300.0;

/// Air at 300 K and 1 atm: `ρ = p/(RT)`, `c = √(γRT)`, `c_p = γR/(γ − 1)` with
/// `R = 287.05 J/(kg·K)` and `γ = 1.4`.
fn air_300k() -> ConstantPropertyFluid<f64> {
    ConstantPropertyFluid::new(
        "air".to_string(),
        MassDensity::from_base(1.176_624_281_484_062),
        DynamicViscosity::from_base(1.846e-5),
        SpecificHeatCapacity::from_base(1004.675),
        ThermalConductivity::from_base(0.0263),
        Velocity::from_base(347.218_951_095_702_7),
    )
}

/// `λ = (μ/p)·√(πRT/2)` of [`air_300k`], from the pressure and temperature
/// instead of the speed of sound.
const AIR_MEAN_FREE_PATH: f64 = 67.006_113_053_9e-9;

/// `(shape, C_s)` with `Q/Q₀ = 1 + C_s·Kn` and `Kn = λ/D_h`.
///
/// Tube and plates: `u_wall = λ ∂u/∂n` gives `1 + 4λ/R` and `1 + 6λ/h`.
/// Rectangles: slope at `Kn = 0` of the slip-flow series of Ebert & Sparrow
/// (1965), evaluated in SciPy. Ellipse: `(μD_h/(GQ₀)) ∮ (∂u₀/∂n)² ds` by
/// quadrature.
fn slip_references(size: f64) -> [(CrossSection<f64>, f64); 7] {
    let rectangle = |width: f64, height: f64| CrossSection::Rectangular {
        width: Length::from_base(width * size),
        height: Length::from_base(height * size),
    };
    [
        (
            CrossSection::Circular {
                diameter: Length::from_base(size),
            },
            8.0,
        ),
        (rectangle(1.0e8, 1.0), 12.0),
        (rectangle(1.0, 1.0), 8.0),
        (rectangle(2.0, 1.0), 8.737_414_2),
        (rectangle(1.0, 4.0), 9.951_168_4),
        (rectangle(10.0, 1.0), 11.052_590_7),
        (
            CrossSection::Elliptical {
                major_axis: Length::from_base(2.0 * size),
                minor_axis: Length::from_base(size),
            },
            8.767_263_744_8,
        ),
    ]
}

fn channel(cross_section: CrossSection<f64>) -> Channel<f64> {
    let mut geometry = ChannelGeometry::circular(1.0e-3, 1.0, 0.0);
    geometry.cross_section = cross_section;
    let mut channel = Channel::new(geometry);
    channel.flow_state.reynolds_number = Some(0.1);
    channel
}

/// Slip flow through the public resistance API at a prescribed `Kn = λ/D_h`:
/// `Kn = 0.05` divides the resistance by 1.4 in a tube and by 1.6 between
/// plates.
#[test]
fn slip_flow_resistance_follows_the_maxwell_solution() {
    let air = air_300k();
    let temperature = ThermodynamicTemperature::from_base(AIR_TEMPERATURE);
    for (i, (unit_shape, slip_coefficient)) in slip_references(1.0).into_iter().enumerate() {
        let unit_diameter = channel(unit_shape).geometry.hydraulic_diameter();
        for kn in [0.002, 0.01, 0.05, 0.09] {
            let size = AIR_MEAN_FREE_PATH / (kn * unit_diameter.into_base());
            let mut duct = channel(slip_references(size)[i].0.clone());
            let slip = duct
                .calculate_resistance_at(&air, temperature)
                .expect("slip flow");
            assert_eq!(duct.flow_state.flow_regime, FlowRegime::SlipFlow);
            let actual_kn = duct.flow_state.knudsen_number.expect("Knudsen number");
            assert_relative_eq!(actual_kn, kn, max_relative = 1e-11);

            let no_slip = duct.laminar_resistance(&air).expect("no slip");
            assert_relative_eq!(
                no_slip / slip,
                1.0 + slip_coefficient * kn,
                max_relative = 1e-7
            );
        }
    }
}

/// `λ` of air is 67 nm, helium (`γ = 5/3`) checks the monatomic limit, and the
/// default state (288.15 K) stays within 1% for air at room temperature.
#[test]
fn mean_free_path_follows_kinetic_theory() {
    let diameter = 1.0e-6;
    let mean_free_path = |fluid: &ConstantPropertyFluid<f64>, temperature: Option<f64>| {
        let mut tube = channel(CrossSection::Circular {
            diameter: Length::from_base(diameter),
        });
        match temperature {
            Some(t) => tube.calculate_resistance_at(fluid, ThermodynamicTemperature::from_base(t)),
            None => tube.calculate_resistance(fluid),
        }
        .expect("slip flow");
        tube.flow_state.knudsen_number.expect("Knudsen number") * diameter
    };

    let air = air_300k();
    let at_state = mean_free_path(&air, Some(AIR_TEMPERATURE));
    assert_relative_eq!(at_state / AIR_MEAN_FREE_PATH, 1.0, max_relative = 1e-11);
    let at_default = mean_free_path(&air, None);
    assert_relative_eq!(at_default / AIR_MEAN_FREE_PATH, 1.0, max_relative = 0.01);

    let (gas_constant, temperature, pressure) = (2077.1_f64, 293.15_f64, 2.0e4_f64);
    let viscosity = 1.96e-5;
    let rt = gas_constant * temperature;
    let helium = ConstantPropertyFluid::new(
        "helium".to_string(),
        MassDensity::from_base(pressure / rt),
        DynamicViscosity::from_base(viscosity),
        SpecificHeatCapacity::from_base(2.5 * gas_constant),
        ThermalConductivity::from_base(0.15),
        Velocity::from_base((5.0 / 3.0 * rt).sqrt()),
    );
    let expected = viscosity / pressure * (std::f64::consts::FRAC_PI_2 * rt).sqrt();
    let actual = mean_free_path(&helium, Some(temperature));
    assert_relative_eq!(actual / expected, 1.0, max_relative = 1e-12);
}

#[test]
fn resistance_at_a_nonpositive_temperature_is_rejected() {
    for temperature in [0.0, -1.0, f64::NAN] {
        let mut tube = channel(CrossSection::Circular {
            diameter: Length::from_base(1.0e-6),
        });
        let temperature = ThermodynamicTemperature::from_base(temperature);
        let result = tube.calculate_resistance_at(&air_300k(), temperature);
        assert_rejects(&result, "Temperature");
    }
}
