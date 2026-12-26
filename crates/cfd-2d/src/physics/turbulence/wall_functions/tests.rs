use super::spalding::spalding_u_plus;
use super::*;
use crate::physics::turbulence::constants::{
    C_MU, E_WALL_FUNCTION, KAPPA, Y_PLUS_VISCOUS_SUBLAYER,
};
use aequitas::systems::si::quantities::Length;
use eunomia::assert_relative_eq;

#[test]
fn test_new_standard_wall_treatment() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    assert_relative_eq!(treatment.kappa, KAPPA, epsilon = 1e-10);
    assert_relative_eq!(treatment.e_wall, E_WALL_FUNCTION, epsilon = 1e-10);
}

#[test]
fn test_new_blended_wall_treatment() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Blended);
    assert_relative_eq!(treatment.kappa, KAPPA, epsilon = 1e-10);
}

#[test]
fn test_low_reynolds_u_plus() {
    let treatment = WallTreatment::<f64>::new(WallFunction::LowReynolds);
    assert_relative_eq!(treatment.u_plus(1.0, 0.0), 1.0, epsilon = 1e-10);
    assert_relative_eq!(treatment.u_plus(5.0, 0.0), 5.0, epsilon = 1e-10);
    assert_relative_eq!(treatment.u_plus(10.0, 0.0), 10.0, epsilon = 1e-10);
}

#[test]
fn test_standard_wall_function_viscous_sublayer() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let y_plus = 3.0;
    let u_plus = treatment.u_plus(y_plus, 0.0);
    assert_relative_eq!(u_plus, y_plus, epsilon = 1e-10);
}

#[test]
fn test_standard_wall_function_log_law() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let y_plus = 100.0;
    let u_plus = treatment.u_plus(y_plus, 0.0);
    let expected = (y_plus.ln() / KAPPA) + 5.5;
    assert_relative_eq!(u_plus, expected, epsilon = 1e-6);
}

#[test]
fn test_standard_wall_function_buffer_layer() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let y_plus = 15.0;
    let u_plus = treatment.u_plus(y_plus, 0.0);
    assert!(u_plus > 5.0);
    assert!(u_plus < (30.0_f64.ln() / KAPPA) + 5.5);
}

/// Kader (1981): `u⁺ = y⁺e^Γ + ln(E y⁺)/κ·e^{1/Γ}`, `Γ = −0.01y⁺⁴/(1 + 5y⁺)`,
/// evaluated separately with NumPy.
#[test]
fn test_blended_wall_function_matches_kader() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Blended);
    for (y_plus, expected) in [
        (0.0, 0.0),
        (1.0, 0.998_334_721_450_938_7),
        (5.0, 4.079_750_407_584_532),
        (11.0, 8.591_184_225_524_62),
        (30.0, 13.604_650_608_400_23),
        (100.0, 16.788_752_656_172_32),
        (300.0, 19.476_347_179_196_34),
        (1000.0, 22.413_215_922_174_25),
    ] {
        assert_relative_eq!(treatment.u_plus(y_plus, 0.0), expected, epsilon = 1e-12);
    }
}

#[test]
fn test_calculate_y_plus_positive() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let y_plus = treatment.calculate_y_plus(0.001, 10.0, 1.0, 1e-5);
    assert!(y_plus > 0.0);
    assert!(y_plus.is_finite());
}

#[test]
fn test_calculate_y_plus_scales_with_velocity() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let y_plus_1 = treatment.calculate_y_plus(0.001, 10.0, 1.0, 1e-5);
    let y_plus_2 = treatment.calculate_y_plus(0.001, 20.0, 1.0, 1e-5);
    assert!(y_plus_2 > y_plus_1);
}

#[test]
fn test_wall_shear_stress_positive() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let tau_w = treatment.wall_shear_stress(10.0, 0.001, 1.0, 1e-5);
    assert!(tau_w > 0.0);
    assert!(tau_w.is_finite());
}

#[test]
fn test_wall_shear_stress_scales_with_velocity() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let tau_1 = treatment.wall_shear_stress(10.0, 0.001, 1.0, 1e-5);
    let tau_2 = treatment.wall_shear_stress(20.0, 0.001, 1.0, 1e-5);
    assert!(tau_2 > tau_1);
}

#[test]
fn test_wall_k_positive() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let k = treatment.wall_k(0.5, C_MU);
    assert!(k > 0.0);
    assert!(k.is_finite());
}

#[test]
fn test_wall_k_scales_with_u_tau_squared() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let k_1 = treatment.wall_k(1.0, C_MU);
    let k_2 = treatment.wall_k(2.0, C_MU);
    assert_relative_eq!(k_2 / k_1, 4.0, epsilon = 1e-10);
}

#[test]
fn test_wall_epsilon_positive() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let epsilon = treatment.wall_epsilon(0.5, 0.001);
    assert!(epsilon > 0.0);
    assert!(epsilon.is_finite());
}

#[test]
fn test_wall_epsilon_scales_with_u_tau_cubed() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let eps_1 = treatment.wall_epsilon(1.0, 0.001);
    let eps_2 = treatment.wall_epsilon(2.0, 0.001);
    assert_relative_eq!(eps_2 / eps_1, 8.0, epsilon = 1e-10);
}

/// Menter's wall value `60ν/(β₁y²)`. The factor `1/β₁` was missing.
#[test]
fn test_wall_omega_low_reynolds() {
    let treatment = WallTreatment::<f64>::new(WallFunction::LowReynolds);
    for (viscosity, density) in [(1e-5, 1.0), (1e-2, 1000.0)] {
        // 60·1e-5 / (0.075·(1e-3)²), at any friction velocity
        for u_tau in [0.0, 1.0] {
            let omega = treatment.wall_omega(u_tau, 0.001, viscosity, density);
            assert_relative_eq!(omega, 8000.0, epsilon = 1e-8);
        }
    }
}

/// `ω = u_τ/(√C_μ κ y)` in the log layer and `6ν/(β₁y²)` in the sublayer.
#[test]
fn test_wall_omega_standard() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    // y⁺ = 486: 4.86/(0.3·0.41·1e-3), the value for U = 100 m/s in the issue.
    let log_layer = treatment.wall_omega(4.86, 0.001, 1e-5, 1.0);
    assert_relative_eq!(log_layer, 4.86 / (0.3 * 0.41 * 1e-3), epsilon = 1e-6);
    // y⁺ = 1
    let sublayer = treatment.wall_omega(0.01, 0.001, 1e-5, 1.0);
    assert_relative_eq!(sublayer, 6.0 * 1e-5 / (0.075 * 1e-6), epsilon = 1e-9);

    // The same point in millimetres gives the same rate: u_τ in mm/s, ν in mm²/s.
    let millimetres = treatment.wall_omega(4860.0, 1.0, 10.0, 1.0);
    assert_relative_eq!(millimetres / log_layer, 1.0, epsilon = 1e-14);
}

#[test]
fn test_wall_function_type_standard() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    matches!(treatment.wall_function_type(), WallFunction::Standard);
}

#[test]
fn test_wall_function_type_blended() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Blended);
    matches!(treatment.wall_function_type(), WallFunction::Blended);
}

#[test]
fn test_wall_function_type_low_reynolds() {
    let treatment = WallTreatment::<f64>::new(WallFunction::LowReynolds);
    matches!(treatment.wall_function_type(), WallFunction::LowReynolds);
}

#[test]
fn test_standard_wall_function_continuity() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let y_trans_1 = Y_PLUS_VISCOUS_SUBLAYER - 0.1;
    let y_trans_2 = Y_PLUS_VISCOUS_SUBLAYER + 0.1;
    let u_1 = treatment.u_plus(y_trans_1, 0.0);
    let u_2 = treatment.u_plus(y_trans_2, 0.0);
    assert!((u_2 - u_1).abs() < 1.0);
}

#[test]
fn test_u_plus_monotonically_increasing() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    let y_plus_values = vec![1.0, 2.0, 5.0, 10.0, 20.0, 50.0, 100.0];
    let mut prev_u_plus = 0.0;

    for &y_plus in &y_plus_values {
        let u_plus = treatment.u_plus(y_plus, 0.0);
        assert!(u_plus > prev_u_plus);
        prev_u_plus = u_plus;
    }
}

// --- Spalding's universal law of the wall tests ---

#[test]
fn test_spalding_viscous_sublayer() {
    let u_plus = spalding_u_plus(1.0);
    assert_relative_eq!(u_plus, 1.0, epsilon = 0.01);
}

#[test]
fn test_spalding_buffer_layer() {
    let u_plus = spalding_u_plus(10.0);
    let log_law_value = 10.0_f64.ln() / 0.41 + 5.0;
    assert!(u_plus > 0.0, "u+ must be positive");
    assert!(u_plus < 10.0, "u+ must be less than y+ in buffer layer");
    assert!(
        u_plus < log_law_value + 1.0,
        "u+ should be near log-law value"
    );
}

#[test]
fn test_spalding_log_law() {
    let u_plus = spalding_u_plus(100.0);
    let expected = 100.0_f64.ln() / 0.41 + 5.0;
    let rel_error = (u_plus - expected).abs() / expected;
    assert!(
        rel_error < 0.02,
        "Spalding at y+=100: u+={u_plus}, expected~{expected}, rel_error={rel_error}"
    );
}

#[test]
fn test_spalding_c1_continuity() {
    let eps = 0.01;

    for &y_plus in &[5.0, 30.0] {
        let u_minus = spalding_u_plus(y_plus - eps);
        let u_center = spalding_u_plus(y_plus);
        let u_plus_val = spalding_u_plus(y_plus + eps);

        let deriv_left = (u_center - u_minus) / eps;
        let deriv_right = (u_plus_val - u_center) / eps;

        let deriv_diff = (deriv_right - deriv_left).abs();
        assert!(
            deriv_diff < 0.01,
            "Derivative discontinuity at y+={y_plus}: left={deriv_left}, right={deriv_right}, diff={deriv_diff}"
        );
    }
}

/// Roots of Spalding's relation with κ = 0.41 and B = 5, from SciPy `brentq`.
///
/// The factor `exp(−κB)` is 0.1287. It was written as 0.1108, which is `exp(−2.2)`
/// and raised the law by 0.37 in the log layer.
#[test]
fn test_spalding_reference_values() {
    for (y_plus, expected) in [
        (1.0, 0.999_835_207_821_237_7),
        (5.0, 4.865_648_048_071_157),
        (10.0, 8.294_498_470_792_373),
        (30.0, 12.633_800_897_050_87),
        (100.0, 16.077_101_074_138_59),
        (1000.0, 21.848_234_369_251_72),
    ] {
        assert_relative_eq!(spalding_u_plus(y_plus), expected, epsilon = 1e-9);
    }
}

// --- Roughness ---

/// Nikuradse's fully rough law and the smooth law are the two limits, and the
/// transitional formula of Cebeci & Bradshaw joins them.
#[test]
fn test_roughness_function() {
    let kappa = 0.41;
    for k_s_plus in [0.0, 0.1, 1.0, 2.25] {
        assert_eq!(roughness_function(k_s_plus), 0.0);
    }
    for k_s_plus in [90.0_f64, 100.0, 500.0, 5000.0] {
        // ln(k_s⁺)/κ + B − 8.5 with B = 5.5
        let expected = k_s_plus.ln() / kappa - 3.0;
        assert_relative_eq!(roughness_function(k_s_plus), expected, epsilon = 1e-12);
    }
    for k_s_plus in [3.0_f64, 5.0, 30.0, 50.0] {
        // The published four-digit form
        let expected = (k_s_plus.ln() / kappa - 3.0) * (0.4258 * (k_s_plus.ln() - 0.811)).sin();
        assert_relative_eq!(roughness_function(k_s_plus), expected, epsilon = 3e-4);
    }
    // Continuous at both ends of the transitional regime
    for limit in [2.25, 90.0] {
        let jump = roughness_function(limit * (1.0 + 1e-9)) - roughness_function(limit);
        assert!(jump.abs() < 1e-7);
    }
}

#[test]
fn test_roughness_classification() {
    for (k_s_plus, expected) in [
        (0.0, RoughnessType::Smooth),
        (2.25, RoughnessType::Smooth),
        (2.3, RoughnessType::TransitionallyRough),
        (89.9, RoughnessType::TransitionallyRough),
        (90.0, RoughnessType::FullyRough),
        (2000.0, RoughnessType::VeryRough),
    ] {
        assert_eq!(RoughnessType::classify(k_s_plus), expected);
    }
}

#[test]
fn test_rough_wall_law() {
    let treatment = WallTreatment::<f64>::new(WallFunction::RoughWall);
    let smooth = WallTreatment::<f64>::new(WallFunction::Standard);
    let kappa = 0.41;

    // k_s⁺ = 200, y⁺ = 1000: Nikuradse gives ln(5)/κ + 8.5 = 12.43. The old law
    // gave −11.55 for the same arguments.
    assert_relative_eq!(
        treatment.u_plus(1000.0, 200.0),
        5.0_f64.ln() / kappa + 8.5,
        epsilon = 1e-12
    );
    // k_s⁺ = 0 and 5 at y⁺ = 1000: smooth, and shifted by 0.3086
    assert_eq!(treatment.u_plus(1000.0, 0.0), smooth.u_plus(1000.0, 0.0));
    assert_relative_eq!(
        smooth.u_plus(1000.0, 0.0) - treatment.u_plus(1000.0, 5.0),
        0.308_645_893_402_953_3,
        epsilon = 1e-12
    );

    for k_s_plus in [0.0, 5.0, 50.0, 500.0] {
        let mut previous = treatment.u_plus(0.01, k_s_plus);
        for step in 1..2000 {
            let y_plus = 0.01 * 10.0_f64.powf(f64::from(step) * 0.003);
            let u_plus = treatment.u_plus(y_plus, k_s_plus);
            assert!(u_plus > 0.0 && u_plus <= smooth.u_plus(y_plus, 0.0));
            assert!(u_plus >= previous && u_plus - previous < 0.1);
            previous = u_plus;
        }
    }
    // Inside the roughness the law takes its value at y = k_s.
    assert_relative_eq!(treatment.u_plus(100.0, 500.0), 8.5, epsilon = 1e-12);
}

/// Werner & Wengle (1991): the layers meet at `y⁺ = 11.81`.
#[test]
fn test_werner_wengle_law() {
    let treatment = WallTreatment::<f64>::new(WallFunction::WernerWengle);
    for y_plus in [0.0, 1.0, 5.0, 11.81] {
        assert_relative_eq!(treatment.u_plus(y_plus, 0.0), y_plus, epsilon = 1e-12);
    }
    for (y_plus, expected) in [
        (30.0, 13.492_592_822_368_94),
        (100.0, 16.024_791_149_730_98),
        (1000.0, 22.266_375_100_821_72),
    ] {
        assert_relative_eq!(treatment.u_plus(y_plus, 0.0), expected, epsilon = 1e-12);
    }
}

// --- Friction velocity ---

/// Roots of `U = u_τ f(y u_τ/ν)` from SciPy `brentq`. The one-shot laminar estimate
/// gave shear stresses 23% to 34% higher in the first, second and fourth case.
#[test]
fn test_friction_velocity_satisfies_the_wall_law() {
    let treatment = WallTreatment::<f64>::new(WallFunction::Standard);
    for (velocity, y, density, viscosity, y_plus, shear_stress) in [
        (
            10.0,
            1e-3,
            1.0,
            1e-5,
            63.934_103_186_400_77,
            0.408_756_955_024_934_1,
        ),
        (
            20.0,
            1e-3,
            1.0,
            1e-5,
            116.874_093_022_070_57,
            1.365_955_361_973_160_4,
        ),
        (
            1.0,
            1e-3,
            1000.0,
            1e-3,
            63.934_103_186_400_755,
            4.087_569_550_249_338,
        ),
        (
            5.0,
            5e-4,
            1060.0,
            3.5e-3,
            50.289_741_399_143_416,
            116.909_289_065_701_16,
        ),
        // Laminar sublayer: τ_w = μU/y
        (0.01, 1e-3, 1000.0, 1e-3, 3.162_277_660_168_379_5, 0.01),
    ] {
        for sign in [1.0, -1.0] {
            let tau = treatment.wall_shear_stress(sign * velocity, y, density, viscosity);
            assert_relative_eq!(tau / shear_stress, 1.0, epsilon = 1e-12);
            let computed = treatment.calculate_y_plus(y, sign * velocity, density, viscosity);
            assert_relative_eq!(computed / y_plus, 1.0, epsilon = 1e-12);
        }
    }
    assert_eq!(treatment.friction_velocity(0.0, 1e-3, 1.0, 1e-5), 0.0);
}

/// `k_s` is a length. The roots are from SciPy `brentq` for air at 10 m/s, 1 cm
/// from the wall. A roughness of 0.5 mm used to be treated as a smooth wall.
#[test]
fn test_roughness_height_is_a_length() {
    for (k_s, shear_stress) in [
        (0.0, 0.309_052_939_150_143_26),
        // k_s⁺ = 1.7: hydraulically smooth
        (50e-6, 0.309_052_939_150_143_26),
        // k_s⁺ = 20: transitional
        (500e-6, 0.432_349_948_851_378_9),
        // k_s⁺ = 327: fully rough
        (5e-3, 1.155_530_705_998_593_5),
    ] {
        for wall_function in [WallFunction::RoughWall, WallFunction::Automatic] {
            let treatment = WallTreatment::<f64>::with_roughness(
                wall_function,
                WallRoughness::rough(Length::from_base(k_s)),
            );
            let tau = treatment.wall_shear_stress(10.0, 1e-2, 1.2, 1.8e-5);
            assert_relative_eq!(tau / shear_stress, 1.0, epsilon = 1e-12);
        }
    }
}

/// Every wall function has a root that satisfies its own law, also where the
/// buffer layer or the roughness bends it.
#[test]
fn test_friction_velocity_for_every_wall_function() {
    let (y, density, viscosity) = (1e-3, 1000.0, 1e-3);
    for wall_function in [
        WallFunction::Standard,
        WallFunction::Blended,
        WallFunction::LowReynolds,
        WallFunction::RoughWall,
        WallFunction::WernerWengle,
        WallFunction::Automatic,
    ] {
        for k_s in [0.0, 1e-5, 1e-4, 5e-3] {
            let treatment = WallTreatment::<f64>::with_roughness(
                wall_function,
                WallRoughness::rough(Length::from_base(k_s)),
            );
            for step in 0..60 {
                let velocity = 1e-4 * 10.0_f64.powf(f64::from(step) * 0.1);
                let u_tau = treatment.friction_velocity(velocity, y, density, viscosity);
                let scale = u_tau * density / viscosity;
                let recovered = u_tau * treatment.u_plus(y * scale, k_s * scale);
                assert_relative_eq!(recovered / velocity, 1.0, epsilon = 1e-12);
            }
        }
    }
}
