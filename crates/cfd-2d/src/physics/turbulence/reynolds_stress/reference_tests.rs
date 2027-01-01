//! The time step against independent solutions of the Reynolds stress equations.
//!
//! The reference values come from SciPy: `solve_ivp` with the method DOP853 and a
//! relative tolerance of 1e-12, on the equations written with full 3 × 3 matrices, and
//! from closed forms where a test gives one. No code of this crate is involved.

use super::pressure_strain::{SsgConstants, pressure_strain_ssg};
use super::{PressureStrainModel, ReynoldsStressModel, ReynoldsStressTensor};
use eunomia::assert_relative_eq;
use leto::Array2;

const MODELS: [PressureStrainModel; 3] = [
    PressureStrainModel::LinearReturnToIsotropy,
    PressureStrainModel::Quadratic,
    PressureStrainModel::SSG,
];

/// Nodes per side. The centre is `[2, 2]`.
const N: usize = 5;

/// Spacing at which neither diffusion nor the walls reach the centre.
const FAR: f64 = 1e4;

fn field(value: impl Fn(f64, f64) -> f64, spacing: f64) -> Array2<f64> {
    let mut array = Array2::zeros([N, N]);
    for i in 0..N {
        for j in 0..N {
            array[[i, j]] = value(i as f64 * spacing, j as f64 * spacing);
        }
    }
    array
}

/// Uniform stresses `[xx, xy, yy, zz]` and `ε`.
fn uniform([xx, xy, yy, zz, epsilon]: [f64; 5]) -> ReynoldsStressTensor<f64> {
    let constant = |value| Array2::from_elem([N, N], value);
    ReynoldsStressTensor {
        xx: constant(xx),
        xy: constant(xy),
        yy: constant(yy),
        k: constant(0.5 * (xx + yy + zz)),
        epsilon: constant(epsilon),
        epsilon_xx: None,
        epsilon_xy: None,
        epsilon_yy: None,
    }
}

/// Velocity with a constant gradient that is at rest in the centre.
fn linear_velocity(gradient: [[f64; 2]; 2], spacing: f64) -> [Array2<f64>; 2] {
    let centre = 2.0 * spacing;
    gradient.map(|[x, y]| field(|a, b| x * (a - centre) + y * (b - centre), spacing))
}

fn centre(rs: &ReynoldsStressTensor<f64>) -> [f64; 5] {
    let at = [2, 2];
    [rs.xx[at], rs.xy[at], rs.yy[at], rs.zz(2, 2), rs.epsilon[at]]
}

/// Homogeneous turbulence with a constant velocity gradient after `steps` steps.
fn homogeneous(
    model: PressureStrainModel,
    gradient: [[f64; 2]; 2],
    start: [f64; 5],
    steps: usize,
    dt: f64,
) -> [f64; 5] {
    let mut rsm = ReynoldsStressModel::new(N, N);
    rsm.pressure_strain_model = model;
    let mut rs = uniform(start);
    let velocity = linear_velocity(gradient, FAR);
    for _ in 0..steps {
        rsm.update_reynolds_stresses(&mut rs, &velocity, dt, FAR, FAR)
            .expect("invariant: valid RSM grid");
        // The centre stays homogeneous if its neighbours have the same state.
        let state = centre(&rs);
        for i in 1..N - 1 {
            for j in 1..N - 1 {
                rs.xx[[i, j]] = state[0];
                rs.xy[[i, j]] = state[1];
                rs.yy[[i, j]] = state[2];
                rs.k[[i, j]] = 0.5 * (state[0] + state[2] + state[3]);
                rs.epsilon[[i, j]] = state[4];
            }
        }
    }
    centre(&rs)
}

const SHEAR: [[f64; 2]; 2] = [[0.0, 1.0], [0.0, 0.0]];
const ISOTROPIC: [f64; 5] = [2.0 / 3.0, 0.0, 2.0 / 3.0, 2.0 / 3.0, 0.3];

fn assert_close(model: PressureStrainModel, result: [f64; 5], expected: [f64; 5], tolerance: f64) {
    let scale = expected[0].max(expected[2]).max(expected[3]);
    for (component, (value, expected)) in result.into_iter().zip(expected).enumerate() {
        let scale = if component == 4 { expected } else { scale };
        let tol = eunomia::Tol::abs(tolerance * scale);
        if eunomia::CloseComparable::check_close(value, expected, tol.into()).is_err() {
            eunomia::assert_close!(
                &format!("{model:?}, component {component}"),
                value,
                expected,
                tol
            );
        }
    }
}

/// Sheared isotropic turbulence at `S k/ε = 3.3` after `St = 1` and `St = 5`. With the
/// former production `P_k` had the wrong sign and `ε` decayed.
#[test]
fn homogeneous_shear_follows_the_reference_solution() {
    for (model, early, late) in [
        (
            PressureStrainModel::LinearReturnToIsotropy,
            [
                0.956_962_4,
                -0.458_142_5,
                0.517_045_0,
                0.517_045_0,
                0.261_178_2,
            ],
            [
                3.685_297_7,
                -0.972_949_1,
                0.539_887_6,
                0.539_887_6,
                0.565_333_2,
            ],
        ),
        (
            PressureStrainModel::Quadratic,
            [
                0.976_953_1,
                -0.471_278_1,
                0.521_719_4,
                0.499_518_2,
                0.262_515_1,
            ],
            [
                4.747_776_2,
                -1.050_052_1,
                0.310_136_8,
                0.154_092_1,
                0.636_711_4,
            ],
        ),
        (
            PressureStrainModel::SSG,
            [
                0.665_530_7,
                -0.208_273_7,
                0.515_856_6,
                0.550_890_5,
                0.219_317_9,
            ],
            [
                1.403_803_1,
                -0.436_235_8,
                0.517_802_0,
                0.687_395_2,
                0.277_077_7,
            ],
        ),
    ] {
        let dt = 5e-4;
        assert_close(
            model,
            homogeneous(model, SHEAR, ISOTROPIC, 2_000, dt),
            early,
            1e-3,
        );
        assert_close(
            model,
            homogeneous(model, SHEAR, ISOTROPIC, 10_000, dt),
            late,
            2e-3,
        );
    }
}

/// The time step reaches the equilibrium of homogeneous shear of Speziale, Sarkar &
/// Gatski (1991): `b₁₁ = 0.219`, `b₁₂ = −0.164`, `b₂₂ = −0.146`, `S k/ε = 5.75` and
/// `P/ε = 1.88`.
#[test]
fn ssg_step_reaches_the_published_shear_equilibrium() {
    let [xx, xy, yy, zz, epsilon] =
        homogeneous(PressureStrainModel::SSG, SHEAR, ISOTROPIC, 20_000, 2e-3);
    let k = 0.5 * (xx + yy + zz);
    let third = 1.0 / 3.0;
    assert_relative_eq!(xx / (2.0 * k) - third, 0.219, epsilon = 1e-3);
    assert_relative_eq!(xy / (2.0 * k), -0.164, epsilon = 1e-3);
    assert_relative_eq!(yy / (2.0 * k) - third, -0.146, epsilon = 1e-3);
    assert_relative_eq!(k / epsilon, 5.75, epsilon = 0.02);
    assert_relative_eq!(-xy / epsilon, 1.88, epsilon = 0.01);
}

/// Irrotational plane strain, where `P₁₁` and `P₂₂` have opposite signs. The former
/// step had `P₁₁ = 0`.
#[test]
fn plane_strain_follows_the_reference_solution() {
    let strain = [[1.0, 0.0], [0.0, -1.0]];
    let expected = [0.346_119_9, 0.0, 1.410_988_2, 0.717_741_7, 0.364_436_5];
    let model = PressureStrainModel::SSG;
    let result = homogeneous(model, strain, ISOTROPIC, 2_000, 5e-4);
    assert_close(model, result, expected, 1e-3);
}

/// Anisotropic turbulence without a mean gradient after `t = 2`.
#[test]
fn return_to_isotropy_follows_the_reference_solution() {
    let start = [1.2, -0.35, 0.5, 0.3, 0.4];
    for (model, expected) in MODELS.into_iter().zip([
        [
            0.547_305_3,
            -0.118_955_3,
            0.309_394_7,
            0.241_420_2,
            0.126_511_5,
        ],
        [
            0.598_317_2,
            -0.154_794_2,
            0.288_728_8,
            0.211_074_1,
            0.126_511_5,
        ],
        [
            0.588_669_0,
            -0.151_785_2,
            0.285_098_6,
            0.209_112_1,
            0.130_153_8,
        ],
    ]) {
        let result = homogeneous(model, [[0.0; 2]; 2], start, 4_000, 5e-4);
        assert_close(model, result, expected, 1e-3);
    }
}

/// Isotropic decay: `k = k₀ [1 + (C_ε2 − 1) ε₀t/k₀]^{−1/(C_ε2 − 1)}` for any level of `k`,
/// with all three normal stresses equal. `k` used to lose a third in the first step and
/// reached zero after `0.36 k₀/ε₀`.
#[test]
fn isotropic_turbulence_decays_with_the_closed_form() {
    for model in MODELS {
        let c2 = if model == PressureStrainModel::SSG {
            1.83
        } else {
            1.92
        };
        for k in [0.01, 1.0, 100.0] {
            let epsilon = 0.1 * k;
            let normal = 2.0 / 3.0 * k;
            let start = [normal, 0.0, normal, normal, epsilon];
            // One turnover time of 10 s
            let result = homogeneous(model, [[0.0; 2]; 2], start, 2_000, 5e-3);
            let expected = 2.0 / 3.0 * k * c2_decay(c2);
            for normal in [result[0], result[2], result[3]] {
                assert_relative_eq!(normal / expected, 1.0, epsilon = 1e-3);
            }
            assert_eq!(result[1], 0.0);

            let first = homogeneous(model, [[0.0; 2]; 2], start, 1, 1e-5);
            assert_relative_eq!(first[0] / start[0], 1.0, epsilon = 2e-6);
        }
    }

    /// `k/k₀` after one turnover time
    fn c2_decay(c2: f64) -> f64 {
        c2.powf(-1.0 / (c2 - 1.0))
    }
}

/// `dR/dt` of the step for general stresses and gradients, against `−(R Gᵀ + G R)`, the
/// model of the pressure strain with 3 × 3 matrices, and `−(2/3) ε δ_ij`.
#[test]
fn sources_match_the_matrix_form() {
    type Matrix = [[f64; 3]; 3];
    let build = |f: &dyn Fn(usize, usize) -> f64| -> Matrix {
        [0, 1, 2].map(|i| [0, 1, 2].map(|j| f(i, j)))
    };
    let product = |a: &Matrix, b: &Matrix| build(&|i, j| (0..3).map(|l| a[i][l] * b[l][j]).sum());
    let delta = |i: usize, j: usize| f64::from(u8::from(i == j));

    let mut seed = 11_u64;
    let mut random = || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        2.0 * ((seed >> 11) as f64 / (1_u64 << 53) as f64) - 1.0
    };
    for case in 0..30 {
        let (xx, yy, zz) = (
            1.0 + 0.5 * random(),
            1.0 + 0.5 * random(),
            1.0 + 0.5 * random(),
        );
        let (xy, epsilon) = (0.4 * random(), 1.0 + 0.5 * random());
        let (g11, g12, g21) = (random(), random(), random());
        let gradient = [[g11, g12], [g21, -g11]];
        let k = 0.5 * (xx + yy + zz);

        let r: Matrix = [[xx, xy, 0.0], [xy, yy, 0.0], [0.0, 0.0, zz]];
        let g: Matrix = [[g11, g12, 0.0], [g21, -g11, 0.0], [0.0; 3]];
        let (gr, strain, rotation) = (
            product(&g, &r),
            build(&|i, j| 0.5 * (g[i][j] + g[j][i])),
            build(&|i, j| 0.5 * (g[i][j] - g[j][i])),
        );
        let production = build(&|i, j| -(gr[i][j] + gr[j][i]));
        let p_k = 0.5 * (production[0][0] + production[1][1]);
        let b = build(&|i, j| r[i][j] / (2.0 * k) - delta(i, j) / 3.0);
        let (bb, bs, bw) = (
            product(&b, &b),
            product(&b, &strain),
            product(&b, &rotation),
        );
        let (square, b_s) = (
            bb[0][0] + bb[1][1] + bb[2][2],
            bs[0][0] + bs[1][1] + bs[2][2],
        );
        for model in MODELS {
            let phi = build(&|i, j| {
                let quadratic = bb[i][j] - square * delta(i, j) / 3.0;
                match model {
                    PressureStrainModel::LinearReturnToIsotropy => -1.8 * epsilon * 2.0 * b[i][j],
                    PressureStrainModel::Quadratic => epsilon * (-3.4 * b[i][j] + 4.2 * quadratic),
                    PressureStrainModel::SSG => {
                        -(3.4 * epsilon + 1.8 * p_k) * b[i][j]
                            + 4.2 * epsilon * quadratic
                            + (0.8 - 1.3 * square.sqrt()) * k * strain[i][j]
                            + 1.25 * k * (bs[i][j] + bs[j][i] - 2.0 / 3.0 * b_s * delta(i, j))
                            // b_ik W_jk + b_jk W_ik = −(b W)_ij − (b W)_ji
                            - 0.4 * k * (bw[i][j] + bw[j][i])
                    }
                }
            });
            let dt = 1e-7;
            let start = [xx, xy, yy, zz, epsilon];
            let after = homogeneous(model, gradient, start, 1, dt);
            for (n, (i, j)) in [(0, 0), (0, 1), (1, 1), (2, 2)].into_iter().enumerate() {
                let rate = (after[n] - start[n]) / dt;
                let expected = production[i][j] + phi[i][j] - 2.0 / 3.0 * epsilon * delta(i, j);
                assert!(
                    (rate - expected).abs() < 1e-5,
                    "case {case}, {model:?}, ({i}, {j}): {rate}, expected {expected}"
                );
            }
            let c2 = if model == PressureStrainModel::SSG {
                1.83
            } else {
                1.92
            };
            let rate = (after[4] - epsilon) / dt;
            let expected = epsilon / k * (1.44 * p_k - c2 * epsilon);
            assert!(
                (rate - expected).abs() < 1e-5,
                "ε: {rate}, expected {expected}"
            );

            // The public function returns the same Φ_ij.
            let rsm = {
                let mut rsm = ReynoldsStressModel::<f64>::new(N, N);
                rsm.pressure_strain_model = model;
                rsm
            };
            let (s, w) = rsm.calculate_strain_rotation_rates(&gradient);
            for (i, j) in [(0, 0), (0, 1), (1, 0), (1, 1)] {
                let value = rsm.pressure_strain_term(&uniform(start), &s, &w, i, j, 1, 1);
                assert_relative_eq!(value, phi[i][j], epsilon = 1e-13);
            }
        }
        let ssg = SsgConstants::default();
        let flat = [b[0][0], b[0][1], b[1][1]];
        let zero = pressure_strain_ssg(&ssg, [0.0; 3], k, epsilon, &[[0.0; 2]; 2]);
        assert_eq!(zero, [0.0; 3]);
        assert!(
            pressure_strain_ssg(&ssg, flat, k, epsilon, &gradient)
                .iter()
                .all(|p| p.is_finite())
        );
    }
}

/// The three fields of the issue at `k = 1`, `ε = 0.1`. The transport of `R_ij` is the
/// divergence of `C_s (k/ε) R_lm ∂R_ij/∂x_m`: a linear `R_xy` gives none, `R_yy` is
/// driven by its own curvature, and a linear `R_xx` gives `C_s (k/ε)(∂R_xx/∂x)²`.
#[test]
fn transport_is_the_divergence_of_the_daly_harlow_flux() {
    let h = 0.25;
    let two_thirds = 2.0 / 3.0;
    let constant = |_: f64, _: f64| two_thirds;
    let zero = |_: f64, _: f64| 0.0;
    type Field<'a> = &'a dyn Fn(f64, f64) -> f64;
    let cases: [([Field; 3], [f64; 3]); 3] = [
        ([&constant, &|_, y| 0.1 * y, &constant], [0.0; 3]),
        (
            [&constant, &zero, &|_, y| two_thirds + 0.1 * y * y],
            // 2.2 ∂/∂y[(2/3 + 0.1y²) 0.2y] at y = 1/2
            [0.0, 0.0, 2.2 * (0.2 * two_thirds + 0.06 * 0.25)],
        ),
        (
            [&|x, _| two_thirds + 0.1 * x, &zero, &constant],
            [2.2 * 0.01, 0.0, 0.0],
        ),
    ];
    for (fields, expected) in cases {
        let [xx, xy, yy] = fields.map(|f| field(f, h));
        let mut rs = ReynoldsStressTensor {
            xx,
            xy,
            yy,
            k: Array2::from_elem([N, N], 1.0),
            epsilon: Array2::from_elem([N, N], 0.1),
            epsilon_xx: None,
            epsilon_xy: None,
            epsilon_yy: None,
        };
        let before = centre(&rs);
        // Without redistribution the only source is −(2/3)ε of the normal stresses.
        let mut rsm = ReynoldsStressModel::<f64>::new(N, N);
        rsm.pressure_strain_model = PressureStrainModel::LinearReturnToIsotropy;
        rsm.c1 = 0.0;
        let rest = [Array2::zeros([N, N]), Array2::zeros([N, N])];
        let dt = 1e-7;
        rsm.update_reynolds_stresses(&mut rs, &rest, dt, h, h)
            .expect("invariant: valid RSM grid");
        let after = centre(&rs);
        for (n, dissipation) in [(0, 0.2 / 3.0), (1, 0.0), (2, 0.2 / 3.0)] {
            let transport = (after[n] - before[n]) / dt + dissipation;
            // The face value of R_yy differs from the quadratic by O(h²).
            assert!(
                (transport - expected[n]).abs() < 2e-3,
                "component {n}: {transport}, expected {}",
                expected[n]
            );
        }
    }
}

/// Stresses move with the flow and keep the inlet values. The columns at the ends used
/// to be reset to zero.
#[test]
fn stresses_are_convected() {
    let (nx, ny, h) = (41, 5, 0.01);
    let mut rsm = ReynoldsStressModel::<f64>::new(nx, ny);
    let mut rs = rsm.initialize_reynolds_stresses(1e-6, 1e-7);
    let level = rs.xx[[0, 2]];
    for j in 1..ny - 1 {
        rs.xx[[0, j]] = 2.0 * level;
        rs.yy[[0, j]] = 2.0 * level;
        rs.k[[0, j]] = 2e-6;
    }
    let velocity = [
        Array2::from_elem([nx, ny], 1.0),
        Array2::from_elem([nx, ny], 0.0),
    ];
    // The front moves by 0.2 m, half of the length.
    rsm.update_reynolds_stresses(&mut rs, &velocity, 0.2, h, h)
        .expect("invariant: valid RSM grid");
    assert_relative_eq!(rs.xx[[10, 2]] / (2.0 * level), 1.0, epsilon = 0.05);
    assert_relative_eq!(rs.xx[[30, 2]] / level, 1.0, epsilon = 0.05);
    assert_relative_eq!(rs.k[[0, 2]], 2e-6, epsilon = 1e-20);
}

/// Random stresses up to the realizability limits, strong gradients and steps far above
/// the time scales of the sources.
#[test]
fn realizability_holds_for_any_state_and_step() {
    let mut seed = 5_u64;
    let mut random = move || {
        seed = seed
            .wrapping_mul(6_364_136_223_846_793_005)
            .wrapping_add(1_442_695_040_888_963_407);
        (seed >> 11) as f64 / (1_u64 << 53) as f64
    };
    for case in 0..60 {
        let model = MODELS[case % 3];
        let mut rsm = ReynoldsStressModel::<f64>::new(N, N);
        rsm.pressure_strain_model = model;
        let mut rs = uniform([1.0, 0.0, 1.0, 1.0, 1.0]);
        let mut velocity = [Array2::zeros([N, N]), Array2::zeros([N, N])];
        for i in 0..N {
            for j in 0..N {
                // One of the normal stresses is zero in some nodes.
                let normal = [0, 1, 2].map(|_| (random() - 0.1).max(0.0));
                rs.xx[[i, j]] = normal[0];
                rs.yy[[i, j]] = normal[1];
                rs.xy[[i, j]] = (2.0 * random() - 1.0) * (normal[0] * normal[1]).sqrt();
                rs.k[[i, j]] = 0.5 * (normal[0] + normal[1] + normal[2]);
                rs.epsilon[[i, j]] = 0.05 + random();
                velocity[0][[i, j]] = 20.0 * (random() - 0.5);
                velocity[1][[i, j]] = 20.0 * (random() - 0.5);
            }
        }
        for _ in 0..5 {
            rsm.update_reynolds_stresses(&mut rs, &velocity, 0.3, 1.0, 0.7)
                .expect("invariant: valid RSM grid");
            for i in 0..N {
                for j in 0..N {
                    let (xx, xy, yy) = (rs.xx[[i, j]], rs.xy[[i, j]], rs.yy[[i, j]]);
                    let (zz, k) = (rs.zz(i, j), rs.k[[i, j]]);
                    let state = format!("case {case}, {model:?}, [{i}, {j}]: {xx} {xy} {yy} {zz}");
                    assert!(xx >= 0.0 && yy >= 0.0, "{state}");
                    assert!(zz >= -1e-14 * k.max(1.0) && k.is_finite(), "{state}");
                    assert!(xy.abs() <= (xx * yy).sqrt() * (1.0 + 1e-14), "{state}");
                    assert!(rs.epsilon[[i, j]] >= 0.0, "{state}");
                }
            }
        }
    }
}

/// The stored dissipation tensor follows the transported `ε`. It used to keep its first
/// value.
#[test]
fn dissipation_tensor_follows_epsilon() {
    let mut rsm = ReynoldsStressModel::<f64>::new(N, N);
    let mut rs = rsm.initialize_reynolds_stresses(1.0, 0.1);
    assert!(rs.epsilon_xx.is_none());
    rsm.enable_dissipation_tensor(&mut rs, 0.1);
    let velocity = linear_velocity(SHEAR, 1.0);
    rsm.update_reynolds_stresses(&mut rs, &velocity, 0.5, 1.0, 1.0)
        .expect("invariant: valid RSM grid");
    let epsilon = rs.epsilon[[2, 2]];
    assert!((epsilon - 0.1).abs() > 1e-3, "ε did not change: {epsilon}");
    for (i, j, factor) in [(0, 0, 2.0 / 3.0), (0, 1, 0.0), (1, 1, 2.0 / 3.0)] {
        let value = rsm.dissipation_tensor(&rs, i, j, 2, 2);
        assert_relative_eq!(value, factor * epsilon, epsilon = 1e-16);
    }
}

/// Arrays of another shape and values that are not finite are errors, and leave the
/// stresses as they are.
#[test]
fn invalid_input_is_reported() {
    let mut rsm = ReynoldsStressModel::<f64>::new(N, N);
    let mut rs = rsm.initialize_reynolds_stresses(1.0, 0.1);
    let rest = || [Array2::<f64>::zeros([N, N]), Array2::zeros([N, N])];
    let small = [Array2::zeros([3, 3]), Array2::zeros([3, 3])];
    let mut broken = rest();
    broken[1][[1, 3]] = f64::NAN;
    for (velocity, dt, dx) in [
        (small, 0.1, 1.0),
        (broken, 0.1, 1.0),
        (rest(), f64::NAN, 1.0),
        (rest(), -0.1, 1.0),
        (rest(), 0.1, 0.0),
    ] {
        let result = rsm.update_reynolds_stresses(&mut rs, &velocity, dt, dx, 1.0);
        assert!(result.is_err());
        assert_relative_eq!(rs.k[[2, 2]], 1.0, epsilon = 1e-15);
        assert_relative_eq!(rs.xx[[2, 2]], 2.0 / 3.0, epsilon = 1e-15);
    }
}

/// A stress, `k`, `ε` or velocity that is not finite is an error and changes nothing, with
/// a step below and above the stability limit. An infinite `ε` gives a zero diffusivity,
/// `k = NaN` used to become `⟨w'w'⟩ = 0`, and no flux and no gradient needs the velocity
/// at a corner.
#[test]
fn values_that_are_not_finite_are_reported() {
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        for (component, node) in (0..7).flat_map(|c| [(c, [N - 1, 0]), (c, [2, 0]), (c, [2, 1])]) {
            for dt in [1e-6, 10.0] {
                let mut rsm = ReynoldsStressModel::<f64>::new(N, N);
                let mut rs = rsm.initialize_reynolds_stresses(0.7, 0.1);
                let mut velocity = [Array2::<f64>::zeros([N, N]), Array2::zeros([N, N])];
                {
                    let [u, v] = &mut velocity;
                    let fields = [&mut rs.xx, &mut rs.xy, &mut rs.yy, &mut rs.k];
                    let [xx, xy, yy, k] = fields;
                    [xx, xy, yy, k, &mut rs.epsilon, u, v][component][node] = value;
                }
                let before = rs.clone();
                let result = rsm.update_reynolds_stresses(&mut rs, &velocity, dt, 1.0, 1.0);
                let case = format!("component {component} = {value} at {node:?}, dt = {dt}");
                assert!(result.is_err(), "{case}");
                for (after, before) in [
                    (&rs.xx, &before.xx),
                    (&rs.xy, &before.xy),
                    (&rs.yy, &before.yy),
                    (&rs.k, &before.k),
                    (&rs.epsilon, &before.epsilon),
                ] {
                    for i in 0..N {
                        for j in 0..N {
                            let [after, before] = [after, before].map(|field| field[[i, j]]);
                            assert_eq!(after.to_bits(), before.to_bits(), "{case}");
                        }
                    }
                }
            }
        }
    }
}
