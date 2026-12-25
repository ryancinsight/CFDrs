//! RANS closures against independently computed values.
//!
//! # Sources
//!
//! - SST: a NumPy evaluation of the SST-2003 equations as listed by the NASA
//!   Turbulence Modeling Resource, on the full grid. It uses no code of this crate.
//! - Homogeneous shear: the 0-D explicit Euler iteration of the same equations.
//! - SSG: table 1 of Speziale & Abid, "Reynolds stress calculations of homogeneous
//!   turbulent shear flow with bounded energy states", ICASE 92-32, NASA CR-189682
//!   (1992), for `C_ε1 = 1.44` and `C_ε2 = 1.83`.

use super::k_omega_sst::KOmegaSSTModel;
use super::k_omega_sst::blending::compute_blending_functions;
use super::reynolds_stress::{PressureStrainModel, ReynoldsStressModel};
use super::spalart_allmaras::SpalartAllmaras;
use super::traits::TurbulenceModel;
use super::{KEpsilonModel, SST_BETA_1, SST_BETA_2, SST_BETA_STAR};
use super::{SST_GAMMA_1, SST_GAMMA_2, SST_SIGMA_OMEGA1, SST_SIGMA_OMEGA2};
use aequitas::systems::si::quantities::{DynamicViscosity, KinematicViscosity, MassDensity};
use eunomia::assert_relative_eq;
use leto::geometry::Vector2;

fn viscosity(value: f64) -> KinematicViscosity<f64> {
    KinematicViscosity::from_base(value)
}

fn sample<V>(nx: usize, ny: usize, value: impl Fn(f64, f64) -> V) -> Vec<V> {
    (0..nx * ny)
        .map(|idx| value((idx % nx) as f64, (idx / nx) as f64))
        .collect()
}

// k-ω SST

/// Inactive limiter: `k/ω`. Active limiter: `a₁k/(S F₂)`. The model used to return
/// `0.31 k/ω` whether or not the limiter was active.
#[test]
fn sst_eddy_viscosity_follows_the_bradshaw_limiter() {
    let model = KOmegaSSTModel::<f64>::new(3, 3);
    let nu = viscosity(1e-6);
    let unlimited = model.turbulent_viscosity(1.0, 100.0, nu).into_base();
    assert_relative_eq!(unlimited, 0.01, epsilon = 1e-16);
    for (strain_rate, f2, expected) in [
        (50.0, 1.0, 0.31 / 50.0),
        (31.0, 1.0, 0.01),
        (30.0, 1.0, 0.01),
        (1e6, 0.0, 0.01),
    ] {
        let limited = model
            .turbulent_viscosity_with_limiter(1.0, 100.0, nu, strain_rate, f2)
            .into_base();
        assert_relative_eq!(limited, expected, epsilon = 1e-15);
    }
}

/// In the log layer `S = u_τ/(κy)`, `k = u_τ²/√β*` and `ω = u_τ/(√β* κ y)` give
/// `ν_t = κ u_τ y` and `P_k = β* k ω`, with the limiter just inactive.
#[test]
fn sst_log_layer_balances_production_and_dissipation() {
    let model = KOmegaSSTModel::<f64>::new(3, 3);
    let (kappa, u_tau, y) = (0.41, 0.05, 1e-3);
    let nu = viscosity(1e-6);
    let strain_rate = u_tau / (kappa * y);
    let k = u_tau * u_tau / SST_BETA_STAR.sqrt();
    let omega = u_tau / (SST_BETA_STAR.sqrt() * kappa * y);
    let nu_t = model.turbulent_viscosity_with_limiter(k, omega, nu, strain_rate, 1.0);
    assert_relative_eq!(nu_t.into_base(), kappa * u_tau * y, epsilon = 1e-17);
    let production = model.production_term(&[[0.0, strain_rate], [0.0, 0.0]], nu_t, k, y, nu);
    assert_relative_eq!(
        production / model.dissipation_term(k, omega),
        1.0,
        epsilon = 1e-12
    );

    // The ω equation balances for γ = β/β* − σ_ω κ²/√β*. Solved for κ, the two
    // constant sets give 0.408 and 0.410.
    for (gamma, beta, sigma) in [
        (SST_GAMMA_1, SST_BETA_1, SST_SIGMA_OMEGA1),
        (SST_GAMMA_2, SST_BETA_2, SST_SIGMA_OMEGA2),
    ] {
        let implied = ((beta / SST_BETA_STAR - gamma) * SST_BETA_STAR.sqrt() / sigma).sqrt();
        assert_relative_eq!(implied, kappa, epsilon = 2e-3);
    }
}

/// Uniform `k` and `ω` far from the wall: `CD_kω` is on its floor and `F₁` must be
/// small. The swapped minimum and maximum gave `F₁ = 1` there.
#[test]
fn sst_blending_switches_to_k_epsilon_in_the_freestream() {
    let (nx, ny) = (3, 3);
    let blend = |k: f64, omega: f64, y: f64| {
        let mut f1 = vec![0.0; 9];
        let mut f2 = vec![0.0; 9];
        compute_blending_functions(
            &mut f1,
            &mut f2,
            &[k; 9],
            &[omega; 9],
            &[y; 9],
            viscosity(1e-6),
            nx,
            ny,
            1e-3,
            1e-3,
        );
        (f1[4], f2[4])
    };
    // √k/(β*ωy) = 0.2222: F₁ = tanh(0.2222⁴)
    let (f1, _) = blend(1e-4, 10.0, 0.05);
    assert_relative_eq!(f1, 0.002_438_647_810_181_315_6, epsilon = 1e-15);
    // Log layer and sublayer
    for (k, omega, y) in [(1e-2, 500.0, 1e-3), (1e-5, 1e5, 1e-5)] {
        let (f1, f2) = blend(k, omega, y);
        assert_relative_eq!(f1, 1.0, epsilon = 1e-12);
        assert_relative_eq!(f2, 1.0, epsilon = 1e-12);
    }
}

/// One step on a field with both signs of cross-diffusion, `F₁` from 0.35 to 1 and
/// the limiter active in two thirds of the nodes.
#[test]
fn sst_step_matches_an_independent_evaluation() {
    let (nx, ny, dx, dy) = (8, 9, 0.02, 0.01);
    let mut k = sample(nx, ny, |i, j| {
        0.02 + 0.015 * (9.0 * i * dx + 25.0 * j * dy).sin()
    });
    let mut omega = sample(nx, ny, |i, j| {
        40.0 + 25.0 * (11.0 * i * dx - 31.0 * j * dy).cos()
    });
    let velocity = sample(nx, ny, |i, j| {
        Vector2::new(
            1.5 * (20.0 * j * dy).sin() + 0.4 * (12.0 * i * dx).cos(),
            0.3 * (15.0 * i * dx + 8.0 * j * dy).sin(),
        )
    });
    let nu = 1e-5;
    let (k_before, omega_before) = (k.clone(), omega.clone());
    let mut model = KOmegaSSTModel::<f64>::new(nx, ny);
    model
        .update(&mut k, &mut omega, &velocity, viscosity(nu), 1e-3, dx, dy)
        .expect("invariant: valid SST grid");

    for (i, j, expected_k, expected_omega, expected_nu_t) in [
        (
            1,
            1,
            0.026_371_485_388_015_56,
            65.203_241_399_197_41,
            0.000_242_869_780_670_884_78,
        ),
        (
            2,
            4,
            0.034_740_366_915_150_964,
            57.438_965_497_404,
            0.000_454_049_571_879_904_04,
        ),
        (
            4,
            4,
            0.034_866_129_609_726_04,
            63.298_805_588_153_83,
            0.000_502_402_113_172_869_7,
        ),
        (
            5,
            3,
            0.035_012_823_403_928_83,
            64.643_793_621_770_77,
            0.000_439_394_608_065_951_6,
        ),
        (
            6,
            7,
            0.024_495_783_305_892_63,
            56.286_077_118_078_42,
            0.000_435_377_137_047_105_3,
        ),
        (
            3,
            6,
            0.033_331_844_806_057_33,
            48.961_436_588_677_095,
            0.000_680_384_189_644_405_9,
        ),
    ] {
        let idx = j * nx + i;
        assert_relative_eq!(k[idx], expected_k, epsilon = 1e-15);
        assert_relative_eq!(omega[idx], expected_omega, epsilon = 1e-11);
        let nu_t = model.eddy_viscosity_at(&k_before, &omega_before, &velocity, i, j, dx, dy);
        assert_relative_eq!(nu_t.into_base(), expected_nu_t, epsilon = 1e-16);
    }

    // Walls: k = 0 and ω = 60ν/(β₁ dy²)
    for i in 0..nx {
        for j in [0, ny - 1] {
            assert_eq!(k[j * nx + i], 0.0);
            assert_relative_eq!(
                omega[j * nx + i],
                60.0 * nu / (0.075 * dy * dy),
                epsilon = 1e-10
            );
        }
    }
}

/// Uniform shear on a grid wide enough that no boundary reaches the centre in 20
/// steps. A fluid is given by its dynamic viscosity and density, and the result
/// depends on their ratio alone.
#[test]
fn homogeneous_shear_does_not_depend_on_the_density() {
    let (n, shear, steps, dt) = (45, 10.0, 20, 1e-3);
    let centre = n / 2 * n + n / 2;
    let run = |model: &mut dyn TurbulenceModel<f64>,
               start: (f64, f64),
               spacing: f64,
               nu: f64,
               density: f64| {
        let nu = DynamicViscosity::from_base(nu * density) / MassDensity::from_base(density);
        let velocity = sample(n, n, |_, j| Vector2::new(shear * j * spacing, 0.0));
        let mut k = vec![start.0; n * n];
        let mut second = vec![start.1; n * n];
        for _ in 0..steps {
            model
                .update(&mut k, &mut second, &velocity, nu, dt, spacing, spacing)
                .expect("invariant: valid RANS grid");
        }
        (k[centre], second[centre])
    };
    for density in [1.0, 998.0] {
        // y = 0.22 m and ν = 0.01 m²/s give F₁ = F₂ = 1, y = 2.2 km gives F₁ = F₂ = 0.
        for (spacing, nu, expected) in [
            (
                1e-2,
                1e-2,
                (0.010_440_832_210_140_773, 10.947_121_544_902_16),
            ),
            (
                1e2,
                1e-6,
                (0.011_806_026_875_007_803, 10.664_596_142_042_06),
            ),
        ] {
            let mut sst = KOmegaSSTModel::new(n, n);
            let (k, omega) = run(&mut sst, (1e-2, 10.0), spacing, nu, density);
            assert_relative_eq!(k / expected.0, 1.0, epsilon = 1e-11);
            assert_relative_eq!(omega / expected.1, 1.0, epsilon = 1e-11);
        }
        let mut k_epsilon = KEpsilonModel::new(n, n);
        let (k, epsilon) = run(&mut k_epsilon, (1e-2, 1e-2), 1e-1, 1e-6, density);
        assert_relative_eq!(k, 0.011_664_056_866_207_572, epsilon = 1e-14);
        assert_relative_eq!(epsilon, 0.012_355_488_565_844_13, epsilon = 1e-14);
    }
}

// Spalart-Allmaras

/// `ν_t = ν̃ χ³/(χ³ + 7.1³)` with the viscosity of the fluid. The trait used to
/// assume `ν = 1e-5`.
#[test]
fn spalart_allmaras_uses_the_viscosity_of_the_fluid() {
    let model = SpalartAllmaras::<f64>::new(3, 3);
    for (nu, nu_tilde) in [(1.0e-6, 1e-5), (3.3e-6, 5e-5), (1.5e-5, 1e-5)] {
        let chi_cubed = f64::powi(nu_tilde / nu, 3);
        let expected = nu_tilde * chi_cubed / (chi_cubed + 7.1_f64.powi(3));
        let nu_t = model.turbulent_viscosity(0.0, nu_tilde, viscosity(nu));
        assert_relative_eq!(nu_t.into_base() / expected, 1.0, epsilon = 1e-14);
    }
}

// SSG

/// Integrates homogeneous shear with the pressure-strain term of the model until
/// the anisotropy is stationary.
///
/// Published SSG equilibrium: `b₁₁ = 0.219`, `b₂₂ = −0.146`, `b₁₂ = −0.164` and
/// `Sk/ε = 5.75`. With the opposite sign of the rotation term `Sk/ε` does not
/// settle at a realizable state.
#[test]
fn ssg_reaches_the_published_homogeneous_shear_equilibrium() {
    let mut model = ReynoldsStressModel::<f64>::new(1, 1);
    model.pressure_strain_model = PressureStrainModel::SSG;
    let (shear, c_eps1, c_eps2) = (1.0, 1.44, 1.83);
    // The same flow in a frame turned by a quarter turn: dV/dx = −S.
    for turned in [false, true] {
        let gradient = if turned {
            [[0.0, 0.0], [-shear, 0.0]]
        } else {
            [[0.0, shear], [0.0, 0.0]]
        };
        let (strain, rotation) = model.calculate_strain_rotation_rates(&gradient);
        let mut stresses = model.initialize_reynolds_stresses(1.0, 0.3);
        let mut zz = 2.0 / 3.0;
        let point = [0, 0];
        let dt = 0.002;
        for _ in 0..20_000 {
            let production = |i, j| model.production_term(&stresses, &gradient, i, j, 0, 0);
            let redistribution =
                |i, j| model.pressure_strain_term(&stresses, &strain, &rotation, i, j, 0, 0);
            let k = stresses.k[point];
            let epsilon = stresses.epsilon[point];
            let (p_xx, p_xy, p_yy) = (production(0, 0), production(0, 1), production(1, 1));
            let (phi_xx, phi_xy, phi_yy) = (
                redistribution(0, 0),
                redistribution(0, 1),
                redistribution(1, 1),
            );
            let p_k = 0.5 * (p_xx + p_yy);
            let isotropic = 2.0 / 3.0 * epsilon;
            stresses.xx[point] += dt * (p_xx + phi_xx - isotropic);
            stresses.xy[point] += dt * (p_xy + phi_xy);
            stresses.yy[point] += dt * (p_yy + phi_yy - isotropic);
            zz += dt * (-(phi_xx + phi_yy) - isotropic);
            stresses.epsilon[point] += dt * epsilon / k * (c_eps1 * p_k - c_eps2 * epsilon);
            // Only ratios matter: rescale to k = 1 at a fixed Sk/ε.
            let k_new = 0.5 * (stresses.xx[point] + stresses.yy[point] + zz);
            for field in [&mut stresses.xx, &mut stresses.xy, &mut stresses.yy] {
                field[point] /= k_new;
            }
            zz /= k_new;
            stresses.epsilon[point] /= k_new;
            stresses.k[point] = 1.0;
        }
        let b = |stress: f64| 0.5 * stress;
        let (streamwise, normal) = if turned {
            (stresses.yy[[0, 0]], stresses.xx[[0, 0]])
        } else {
            (stresses.xx[[0, 0]], stresses.yy[[0, 0]])
        };
        let sign = if turned { -1.0 } else { 1.0 };
        assert_relative_eq!(b(streamwise) - 1.0 / 3.0, 0.219, epsilon = 1e-3);
        assert_relative_eq!(b(normal) - 1.0 / 3.0, -0.146, epsilon = 1e-3);
        assert_relative_eq!(sign * b(stresses.xy[[0, 0]]), -0.164, epsilon = 1e-3);
        assert_relative_eq!(shear / stresses.epsilon[[0, 0]], 5.75, epsilon = 2e-2);
    }
}

/// `Φ` is a tensor: the components in a turned frame are the turned components.
/// It has no trace in three dimensions.
#[test]
fn ssg_term_is_frame_invariant() {
    let model = {
        let mut model = ReynoldsStressModel::<f64>::new(1, 1);
        model.pressure_strain_model = PressureStrainModel::SSG;
        model
    };
    let stress = [[0.9, -0.3], [-0.3, 0.5]];
    let gradient = [[0.4, 1.7], [-0.6, -0.4]];
    let turn = |t: &[[f64; 2]; 2], angle: f64| {
        let (s, c) = angle.sin_cos();
        let q = [[c, -s], [s, c]];
        let mut out = [[0.0; 2]; 2];
        for i in 0..2 {
            for j in 0..2 {
                for k in 0..2 {
                    for l in 0..2 {
                        out[i][j] += q[i][k] * t[k][l] * q[j][l];
                    }
                }
            }
        }
        out
    };
    let phi = |r: &[[f64; 2]; 2], g: &[[f64; 2]; 2]| {
        let mut stresses = model.initialize_reynolds_stresses(1.0, 0.3);
        stresses.xx[[0, 0]] = r[0][0];
        stresses.xy[[0, 0]] = r[0][1];
        stresses.yy[[0, 0]] = r[1][1];
        let (strain, rotation) = model.calculate_strain_rotation_rates(g);
        let term = |i, j| model.pressure_strain_term(&stresses, &strain, &rotation, i, j, 0, 0);
        [[term(0, 0), term(0, 1)], [term(1, 0), term(1, 1)]]
    };
    let reference = phi(&stress, &gradient);
    for angle in [0.4, 1.3, 2.9] {
        let turned = phi(&turn(&stress, angle), &turn(&gradient, angle));
        let expected = turn(&reference, angle);
        for i in 0..2 {
            for j in 0..2 {
                assert_relative_eq!(turned[i][j], expected[i][j], epsilon = 1e-14);
            }
        }
    }
}
