//! RANS closures against independently computed values.
//!
//! # Sources
//!
//! - SST and k-ε steps: a NumPy evaluation of the finite-volume scheme with the
//!   monotonized central limiter, and of the SST-2003 equations as listed by the NASA Turbulence
//!   Modeling Resource, on the full grid. It uses no code of this crate.
//! - Homogeneous shear: the 0-D iteration of the same equations with the linearised
//!   implicit sinks of the scheme.
//! - SSG: table 1 of Speziale & Abid, "Reynolds stress calculations of homogeneous
//!   turbulent shear flow with bounded energy states", ICASE 92-32, NASA CR-189682
//!   (1992), for `C_ε1 = 1.44` and `C_ε2 = 1.83`.

use super::boundary_conditions::TurbulenceBoundaryCondition;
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
            0.026_247_300_667_204_14,
            65.178_799_735_933_9,
            0.000_242_869_780_670_884_78,
        ),
        (
            2,
            4,
            0.034_683_211_171_758_83,
            57.288_640_655_135_794,
            0.000_454_049_571_879_904_04,
        ),
        (
            4,
            4,
            0.034_891_831_518_554_59,
            63.260_475_167_387_504,
            0.000_502_402_113_172_869_7,
        ),
        (
            5,
            3,
            0.035_012_108_671_750_37,
            64.652_566_690_230_32,
            0.000_439_394_608_065_951_6,
        ),
        (
            6,
            7,
            0.024_768_649_809_571_59,
            56.095_347_847_314_1,
            0.000_435_377_137_047_105_3,
        ),
        (
            3,
            6,
            0.033_485_557_181_305_57,
            48.737_962_063_209_82,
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

/// One k-ε step on the same velocity field, against the NumPy evaluation.
#[test]
fn k_epsilon_step_matches_an_independent_evaluation() {
    let (nx, ny, dx, dy) = (8, 9, 0.02, 0.01);
    let mut k = sample(nx, ny, |i, j| {
        0.02 + 0.015 * (9.0 * i * dx + 25.0 * j * dy).sin()
    });
    let mut epsilon = sample(nx, ny, |i, j| {
        0.05 + 0.03 * (7.0 * i * dx + 19.0 * j * dy).cos()
    });
    let velocity = sample(nx, ny, |i, j| {
        Vector2::new(
            1.5 * (20.0 * j * dy).sin() + 0.4 * (12.0 * i * dx).cos(),
            0.3 * (15.0 * i * dx + 8.0 * j * dy).sin(),
        )
    });
    KEpsilonModel::<f64>::new(nx, ny)
        .update(
            &mut k,
            &mut epsilon,
            &velocity,
            viscosity(1e-5),
            1e-3,
            dx,
            dy,
        )
        .expect("invariant: valid k-ε grid");
    for (i, j, expected_k, expected_epsilon) in [
        (1, 1, 0.026_942_884_848_697_588, 0.081_762_149_728_924_1),
        (3, 4, 0.035_835_107_884_134_18, 0.063_952_884_460_616_28),
        (6, 7, 0.024_930_855_453_620_834, 0.033_548_457_422_753_176),
    ] {
        let idx = j * nx + i;
        assert_relative_eq!(k[idx], expected_k, epsilon = 1e-15);
        assert_relative_eq!(epsilon[idx], expected_epsilon, epsilon = 1e-15);
    }
}

/// `k = 0.01 + 0.02x` at `ε = 1e-3` has `∇·(ν_t ∇k) = 2 C_μ k (∂k/∂x)²/ε`, which is
/// 1.44e-3 m²/s³ at `x = 0.5`. `Γ ∇²k` is zero.
#[test]
fn k_epsilon_diffusion_keeps_the_gradient_of_the_viscosity() {
    let (nx, ny, h) = (101, 5, 0.01);
    let k_at = |i: f64| 0.01 + 0.02 * i * h;
    let (rate, dt) = (1e-3, 1e-9);
    let mut k = sample(nx, ny, |i, _| k_at(i));
    let mut epsilon = vec![rate; nx * ny];
    let velocity = vec![Vector2::zeros(); nx * ny];
    KEpsilonModel::<f64>::new(nx, ny)
        .update(&mut k, &mut epsilon, &velocity, viscosity(1e-6), dt, h, h)
        .expect("invariant: valid k-ε grid");
    for i in [20, 50, 80] {
        let before = k_at(i as f64);
        let diffusion = (k[2 * nx + i] - before) / dt + rate;
        let expected = 2.0 * 0.09 * before * 0.02 * 0.02 / rate;
        assert_relative_eq!(diffusion / expected, 1.0, epsilon = 1e-4);
    }
}

/// Turbulence moves with a uniform flow in all three models. The result used to be the
/// same for `U = 1` and `U = 0`.
#[test]
fn turbulence_is_convected() {
    let (nx, ny, h) = (61, 7, 0.01);
    let pulse = |x: f64| 1.0 + (-((x - 0.2) / 0.05).powi(2)).exp();
    let peak = |field: &[f64]| {
        let row = &field[ny / 2 * nx..(ny / 2 + 1) * nx];
        let highest = (1..nx - 1).max_by(|&a, &b| row[a].total_cmp(&row[b]));
        highest.expect("invariant: the row has interior nodes") as f64 * h
    };
    for speed in [0.0, 1.0] {
        let velocity = vec![Vector2::new(speed, 0.0); nx * ny];
        let time = 0.2;
        // Decay is negligible during the 0.2 s and the edge values stay in place.
        let mut k = sample(nx, ny, |i, _| 1e-6 * pulse(i * h));
        let mut omega = vec![0.1; nx * ny];
        KOmegaSSTModel::<f64>::new(nx, ny)
            .update(&mut k, &mut omega, &velocity, viscosity(1e-9), time, h, h)
            .expect("invariant: valid SST grid");
        assert_relative_eq!(peak(&k), 0.2 + speed * time, epsilon = 2.5 * h);

        let mut k = sample(nx, ny, |i, _| 1e-6 * pulse(i * h));
        let mut epsilon = vec![1e-9; nx * ny];
        let mut model = KEpsilonModel::<f64>::new(nx, ny);
        model.set_boundaries(Vec::new());
        model
            .update(&mut k, &mut epsilon, &velocity, viscosity(1e-9), time, h, h)
            .expect("invariant: valid k-ε grid");
        assert_relative_eq!(peak(&k), 0.2 + speed * time, epsilon = 2.5 * h);

        let mut nu_tilde = sample(nx, ny, |i, _| 1e-8 * pulse(i * h));
        let mut model = SpalartAllmaras::<f64>::new(nx, ny);
        model.set_boundaries(Vec::new());
        model
            .update_with_distance(
                &mut nu_tilde,
                &velocity,
                1e-9,
                &vec![1e3; nx * ny],
                h,
                h,
                time,
            )
            .expect("invariant: valid SA grid");
        assert_relative_eq!(peak(&nu_tilde), 0.2 + speed * time, epsilon = 2.5 * h);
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
        let nu = aequitas::systems::si::quantities::KinematicViscosity::from_base(
            (DynamicViscosity::from_base(nu * density) / MassDensity::from_base(density))
                .into_base(),
        );
        // The centre is at rest, which keeps the step within the stability limit.
        let middle = (n / 2) as f64;
        let velocity = sample(n, n, |_, j| {
            Vector2::new(shear * (j - middle) * spacing, 0.0)
        });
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
                (0.010_440_422_453_438_741, 10.945_661_325_602_583),
            ),
            (
                1e2,
                1e-6,
                (0.011_804_181_345_738_629, 10.663_418_974_224_683),
            ),
        ] {
            let mut sst = KOmegaSSTModel::new(n, n);
            let (k, omega) = run(&mut sst, (1e-2, 10.0), spacing, nu, density);
            assert_relative_eq!(k / expected.0, 1.0, epsilon = 1e-11);
            assert_relative_eq!(omega / expected.1, 1.0, epsilon = 1e-11);
        }
        let mut k_epsilon = KEpsilonModel::new(n, n);
        let (k, epsilon) = run(&mut k_epsilon, (1e-2, 1e-2), 1e-1, 1e-6, density);
        assert_relative_eq!(k, 0.011_662_918_005_637_988, epsilon = 1e-14);
        assert_relative_eq!(epsilon, 0.012_346_368_823_388_323, epsilon = 1e-14);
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

/// A field or a velocity that is not finite is an error and changes nothing, with a step
/// below and above the stability limit. An infinite `ε` or `ω` gives a finite diffusivity
/// and used to pass. So did the velocity at a corner, which no flux and no gradient needs,
/// and in the SST model `u` on a wall, which only the gradient next to it needs.
#[test]
fn values_that_are_not_finite_are_reported() {
    type NewModel = fn(usize, usize) -> Box<dyn TurbulenceModel<f64>>;
    let (nx, ny, spacing) = (6, 5, 0.1);
    let nu = KinematicViscosity::from_base(1e-3);
    let models: [NewModel; 4] = [
        |nx, ny| Box::new(KEpsilonModel::new(nx, ny)),
        |nx, ny| Box::new(KEpsilonModel::new_realizable(nx, ny)),
        |nx, ny| Box::new(KOmegaSSTModel::new(nx, ny)),
        |nx, ny| Box::new(SpalartAllmaras::new(nx, ny)),
    ];
    let start = [0.01, 0.1, 0.2, 0.0];
    let (corner, wall, interior) = (nx * ny - 1, 3, 2 * nx + 3);
    for (index, model) in models.into_iter().enumerate() {
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            // k, the second field, u and v. Spalart-Allmaras does not read the first one.
            for field in usize::from(index == 3)..4 {
                for (node, dt) in [corner, wall, interior]
                    .into_iter()
                    .flat_map(|node| [(node, 1e-6), (node, 10.0)])
                {
                    let mut fields = start.map(|start| vec![start; nx * ny]);
                    fields[field][node] = value;
                    let velocity: Vec<_> = (0..nx * ny)
                        .map(|node| Vector2::new(fields[2][node], fields[3][node]))
                        .collect();
                    let [k, second, ..] = &mut fields;
                    let result =
                        model(nx, ny).update(k, second, &velocity, nu, dt, spacing, spacing);
                    let case = format!("model {index}, field {field}[{node}] = {value}, dt = {dt}");
                    assert!(result.is_err(), "{case}");
                    for (n, start) in start.into_iter().enumerate() {
                        for (at, &present) in fields[n].iter().enumerate() {
                            assert_eq!(present != start, (n, at) == (field, node), "{case}");
                        }
                    }
                }
            }
        }
    }
}

/// An inlet without a finite `k`, `ε` or `ν̃` is an error. The first step used to succeed,
/// with an infinite `ε` on the boundary, or with `k = 0` in the place of NaN.
#[test]
fn boundary_values_that_are_not_finite_are_reported() {
    let (nx, ny) = (6, 5);
    let nu = 1e-3;
    let velocity = vec![Vector2::new(0.1, 0.0); nx * ny];
    // Turbulence intensity, length scale and velocity
    for (inlet, valid) in [
        ([0.05, 0.01, 1.0], [true, true]),
        ([0.05, 0.0, 1.0], [false, true]),
        ([f64::NAN, 0.01, 1.0], [false, false]),
        ([0.05, f64::NAN, 1.0], [false, false]),
        ([0.05, 0.01, f64::INFINITY], [false, false]),
    ] {
        for side in ["west", "east", "south", "north"] {
            let boundaries = || {
                let [
                    turbulence_intensity,
                    turbulence_length_scale,
                    reference_velocity,
                ] = inlet;
                let inlet = TurbulenceBoundaryCondition::Inlet {
                    turbulence_intensity,
                    turbulence_length_scale,
                    reference_velocity,
                };
                vec![(side.to_string(), inlet)]
            };
            let (mut k, mut epsilon) = (vec![0.01; nx * ny], vec![0.1; nx * ny]);
            let mut model = KEpsilonModel::<f64>::new(nx, ny);
            model.set_boundaries(boundaries());
            let viscosity = KinematicViscosity::from_base(nu);
            let k_epsilon =
                model.update(&mut k, &mut epsilon, &velocity, viscosity, 1e-6, 0.1, 0.1);
            let mut nu_tilde = vec![1e-3; nx * ny];
            let mut model = SpalartAllmaras::<f64>::new(nx, ny);
            model.set_boundaries(boundaries());
            let spalart_allmaras = model.update(&mut nu_tilde, &velocity, nu, 0.1, 0.1, 1e-6);
            let accepted = [k_epsilon.is_ok(), spalart_allmaras.is_ok()];
            assert_eq!(accepted, valid, "{side} inlet {inlet:?}");
        }
    }

    // Menter's ω at a wall, 60ν/(β₁y₁²), overflows in single precision.
    let (mut k, mut omega) = (vec![0.0_f32; nx * ny], vec![1.0; nx * ny]);
    KOmegaSSTModel::<f32>::new(nx, ny)
        .update(
            &mut k,
            &mut omega,
            &vec![Vector2::new(0.0, 0.0); nx * ny],
            KinematicViscosity::from_base(0.1),
            0.0,
            1.0,
            1e-19,
        )
        .expect_err("the value at the wall overflows");
}
