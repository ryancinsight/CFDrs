//! Subgrid-scale closures against published and independently computed values.
//!
//! # Sources
//!
//! - Operator values for canonical gradients: table 1 of Baya Toda, Cabrit,
//!   Balarac, Bose, Lee, Choi & Nicoud, "A subgrid-scale model based on singular
//!   values for LES in complex geometries", Proceedings of the CTR Summer Program
//!   2010, 193-202. For a unit gradient the operators read 0.90 (WALE), 0.71
//!   (Vreman) and 0 (σ) in solid rotation, and 0 for all three in pure shear.
//! - Values at general gradients: a NumPy evaluation of the full 3×3 tensors
//!   (`numpy.linalg.svd` for the σ-model), quoted next to each constant.

use super::SmagorinskyConfig;
use super::dynamic::update_dynamic_constant;
use super::model::SmagorinskyLES;
use super::sigma::{SigmaConfig, SigmaModel};
use super::vreman::{VremanConfig, VremanModel};
use super::wale::WaleModel;
use crate::physics::turbulence::traits::LESTurbulenceModel;
use eunomia::assert_relative_eq;
use leto::Array2;

/// Planar velocity gradient `g[i][j] = ∂u_i/∂x_j`.
type Gradient = [[f64; 2]; 2];

const PURE_SHEAR: Gradient = [[0.0, 1.0], [0.0, 0.0]];
const SOLID_ROTATION: Gradient = [[0.0, -1.0], [1.0, 0.0]];
/// Trace-free, with both strain and rotation.
const SOLENOIDAL: Gradient = [[1.0, 2.0], [0.5, -1.0]];
const COMPRESSIBLE: Gradient = [[0.3, -0.7], [1.1, 0.4]];

fn scaled(g: &Gradient, factor: f64) -> Gradient {
    g.map(|row| row.map(|value| factor * value))
}

/// `Q g Qᵀ` for a rotation of the frame by `angle`.
fn rotated(g: &Gradient, angle: f64) -> Gradient {
    let (s, c) = angle.sin_cos();
    let q = [[c, -s], [s, c]];
    let mut out = [[0.0; 2]; 2];
    for (i, row) in out.iter_mut().enumerate() {
        for (j, value) in row.iter_mut().enumerate() {
            for k in 0..2 {
                for l in 0..2 {
                    *value += q[i][k] * g[k][l] * q[j][l];
                }
            }
        }
    }
    out
}

/// Samples the linear flow `u = U + g·x`, whose differences are exact.
fn linear_flow(
    g: &Gradient,
    offset: [f64; 2],
    shape: [usize; 2],
    dx: f64,
    dy: f64,
) -> (Array2<f64>, Array2<f64>) {
    let component = |c: usize| {
        Array2::from_shape_fn(shape, |[i, j]| {
            offset[c] + g[c][0] * i as f64 * dx + g[c][1] * j as f64 * dy
        })
    };
    (component(0), component(1))
}

/// WALE viscosity of a linear flow at an interior node.
fn wale(g: &Gradient, c_w: f64, delta: f64) -> f64 {
    let (u, v) = linear_flow(g, [0.0; 2], [5, 5], 0.25, 0.5);
    WaleModel::with_constant(c_w)
        .sgs_viscosity(&u, &v, 2, 2, 0.25, 0.5, delta)
        .expect("invariant: valid WALE grid")
}

fn gradient_array(g: &Gradient) -> Array2<f64> {
    Array2::from_shape_fn([2, 2], |[i, j]| g[i][j])
}

// WALE

#[test]
fn wale_matches_the_nicoud_ducros_operator() {
    // NumPy: (Sd:Sd)^1.5 / ((S:S)^2.5 + (Sd:Sd)^1.25) on 3x3 tensors, C_w = 0.5.
    assert_relative_eq!(
        wale(&SOLENOIDAL, 0.5, 1.0),
        0.017_316_348_550_388_3,
        epsilon = 1e-14
    );
    assert_relative_eq!(
        wale(&COMPRESSIBLE, 0.5, 1.0),
        0.149_001_983_437_070_3,
        epsilon = 1e-14
    );
    // Published operator value 0.90; exactly (2/3)^(1/4).
    assert_relative_eq!(
        wale(&SOLID_ROTATION, 1.0, 1.0),
        (2.0_f64 / 3.0).powf(0.25),
        epsilon = 1e-14
    );
    assert_eq!(wale(&PURE_SHEAR, 0.5, 1.0), 0.0);
}

/// `ν` has units m²/s: `ν(λ∇u) = λ ν(∇u)` for every magnitude of the gradient.
#[test]
fn wale_is_homogeneous_of_degree_one_in_the_gradient() {
    let reference = wale(&SOLENOIDAL, 0.5, 1.0);
    for factor in [1e-9, 1e-4, 0.1, 10.0, 1e5, 1e9] {
        let nu = wale(&scaled(&SOLENOIDAL, factor), 0.5, 1.0);
        assert_relative_eq!(nu / (factor * reference), 1.0, epsilon = 1e-12);
    }
}

#[test]
fn wale_does_not_depend_on_the_frame() {
    let reference = wale(&SOLENOIDAL, 0.5, 1.0);
    for angle in [0.3, 1.1, 2.5] {
        assert_relative_eq!(
            wale(&rotated(&SOLENOIDAL, angle), 0.5, 1.0),
            reference,
            epsilon = 1e-14
        );
        assert!(wale(&rotated(&PURE_SHEAR, angle), 0.5, 1.0) < 1e-20);
    }
}

// σ-model

#[test]
fn sigma_vanishes_for_every_planar_gradient() {
    let model = SigmaModel::<f64>::new();
    for g in [PURE_SHEAR, SOLID_ROTATION, SOLENOIDAL, COMPRESSIBLE] {
        let gradient = gradient_array(&g);
        assert_eq!(model.sgs_viscosity(&gradient), 0.0);
        assert_eq!(model.sigma_invariant(&gradient), 0.0);
        assert!(model.sgs_stress(&gradient).iter().all(|&t| t == 0.0));
    }
}

#[test]
fn sigma_matches_singular_values_of_a_general_gradient() {
    let model = SigmaModel::with_config(SigmaConfig {
        c_sigma: 1.35,
        filter_width: 0.1,
    });
    // diag(1, 2, 3): σ = (3, 2, 1), so D_σ = 1·1·1/9.
    let diagonal =
        Array2::from_shape_fn([3, 3], |[i, j]| if i == j { 1.0 + i as f64 } else { 0.0 });
    assert_relative_eq!(model.sigma_invariant(&diagonal), 1.0 / 9.0, epsilon = 1e-14);
    // numpy.linalg.svd: σ = (2.08270208, 1.05068313, 0.45652712).
    let g = [[1.3, -0.4, 0.8], [0.9, -1.1, 0.2], [-0.6, 0.5, 0.7]];
    let gradient = Array2::from_shape_fn([3, 3], |[i, j]| g[i][j]);
    assert_relative_eq!(
        model.sgs_viscosity(&gradient),
        0.01 * 0.117_616_427_109_457_2,
        epsilon = 1e-15
    );
}

// Vreman

#[test]
fn vreman_matches_the_published_operator_on_planar_gradients() {
    let nu = |g: &Gradient, c_v: f64, filter_width: f64| {
        VremanModel::with_config(VremanConfig { c_v, filter_width })
            .sgs_viscosity(&gradient_array(g))
    };
    assert_eq!(nu(&PURE_SHEAR, 0.07, 1.0), 0.0);
    // Published operator value 0.71; exactly 1/√2.
    assert_relative_eq!(
        nu(&SOLID_ROTATION, 1.0, 1.0),
        std::f64::consts::FRAC_1_SQRT_2,
        epsilon = 1e-15
    );
    // NumPy, Vreman (2004) eqs. 5-8 on 3x3 tensors.
    assert_relative_eq!(nu(&SOLENOIDAL, 0.07, 1.0), 0.056, epsilon = 1e-15);
    assert_relative_eq!(
        nu(&COMPRESSIBLE, 0.07, 1.0),
        0.044_613_956_652_656_68,
        epsilon = 1e-15
    );
    // ν ∝ Δ²: β carries the filter width once.
    assert_relative_eq!(nu(&SOLENOIDAL, 0.07, 0.1), 0.000_56, epsilon = 1e-17);
    assert_relative_eq!(
        nu(&scaled(&SOLENOIDAL, 1e-8), 0.07, 1.0),
        0.056e-8,
        epsilon = 1e-22
    );
}

// Dynamic procedure

/// Coefficient field after one update.
fn dynamic_coefficient(u: &Array2<f64>, v: &Array2<f64>, dx: f64, dy: f64) -> Array2<f64> {
    let mut coefficient = Array2::zeros(u.shape());
    update_dynamic_constant(&mut coefficient, u, v, dx, dy);
    coefficient
}

/// A linear flow makes the Germano identity algebraic, so the coefficient is
/// known in closed form.
///
/// The test filter has variance `h²/3` along each axis, hence
/// `L_ij = (h²/3) g_ik g_jk`, and the strain is uniform, hence
/// `M_ij = 2h²(1 − 4)|S|S_ij`. For `u = −ax`, `v = 0` the deviators are
/// `L = h²a²/6` and `M = 3√2 h²a²`, so `C_s² = 1/(18√2)` for every compression
/// rate and grid spacing. Expansion gives the opposite sign, which is clipped.
#[test]
fn dynamic_procedure_recovers_the_closed_form_coefficient_of_a_linear_flow() {
    let expected = 1.0 / (18.0 * std::f64::consts::SQRT_2);
    for (rate, h) in [(2.0, 0.1), (300.0, 1e-5), (1e-3, 10.0)] {
        for (angle, offset) in [
            (0.0, [0.0; 2]),
            (0.4, [0.0; 2]),
            (0.0, [rate * h, -rate * h]),
        ] {
            let compression = rotated(&[[-rate, 0.0], [0.0, 0.0]], angle);
            let (u, v) = linear_flow(&compression, offset, [9, 7], h, h);
            for &c in dynamic_coefficient(&u, &v, h, h).iter() {
                assert_relative_eq!(c, expected, epsilon = 1e-12);
            }
            let expansion = scaled(&compression, -1.0);
            let (u, v) = linear_flow(&expansion, offset, [9, 7], h, h);
            assert!(dynamic_coefficient(&u, &v, h, h).iter().all(|&c| c == 0.0));
        }
    }
}

/// Samples of a non-uniform flow on a grid of spacing 0.1 × 0.07.
fn resolved_eddies(speed: f64) -> (Array2<f64>, Array2<f64>) {
    let shape = [14, 11];
    let at = |[i, j]: [usize; 2]| (i as f64 * 0.1, j as f64 * 0.07);
    let u = Array2::from_shape_fn(shape, |index| {
        let (x, y) = at(index);
        speed * ((3.0 * x).sin() * (5.0 * y).cos() + 0.4 * (11.0 * x + 7.0 * y).sin())
    });
    let v = Array2::from_shape_fn(shape, |index| {
        let (x, y) = at(index);
        speed * (0.6 * (4.0 * x).cos() * (6.0 * y).sin() - 0.3 * (9.0 * x - 8.0 * y).cos())
    });
    (u, v)
}

/// Values from a separate NumPy/SciPy evaluation with the full tensors
/// (`numpy.gradient(edge_order=2)`, `scipy.ndimage.convolve1d` with
/// `[1, 4, 1]/6` along each axis, and the two contractions filtered once more).
#[test]
fn dynamic_procedure_matches_an_independent_evaluation() {
    let (u, v) = resolved_eddies(1.0);
    let c = dynamic_coefficient(&u, &v, 0.1, 0.07);
    for (index, expected) in [
        ([7, 5], 0.007_698_077_578_102_308),
        ([6, 7], 0.011_780_836_321_820_08),
        ([2, 5], 0.013_635_660_009_528_93),
        ([4, 3], 0.0),
        ([9, 8], 0.0),
    ] {
        assert_relative_eq!(c[index], expected, epsilon = 1e-13);
    }
    // The coefficient varies in space: it is not one global constant.
    assert!(c.iter().any(|&value| value > 0.03));
}

/// `C_s²` is a number: relabelling metres or seconds leaves it alone.
#[test]
fn dynamic_coefficient_does_not_depend_on_units() {
    let (u, v) = resolved_eddies(1.0);
    let reference = dynamic_coefficient(&u, &v, 0.1, 0.07);
    for (length, speed) in [(1e-3, 1.0), (1e3, 1.0), (1.0, 1e-3), (1e-6, 1e3)] {
        let (u, v) = resolved_eddies(speed);
        let c = dynamic_coefficient(&u, &v, 0.1 * length, 0.07 * length);
        for (&value, &expected) in c.iter().zip(reference.iter()) {
            assert_relative_eq!(value, expected, epsilon = 1e-12);
        }
    }
}

#[test]
fn dynamic_coefficient_vanishes_in_parallel_shear() {
    let u = Array2::from_shape_fn([12, 16], |[_, j]| (0.7 * j as f64).sin() + 3.0);
    let v = Array2::zeros([12, 16]);
    assert!(
        dynamic_coefficient(&u, &v, 0.1, 0.1)
            .iter()
            .all(|&c| c == 0.0)
    );
}

/// The stored coefficient is `C_s²`, so the model returns `ν = C_s² Δ² |S|`,
/// a kinematic viscosity that does not depend on the density.
#[test]
fn dynamic_model_applies_the_coefficient_once() {
    let rate = 5.0;
    let h = 0.02;
    let (u, v) = linear_flow(&[[-rate, 0.0], [0.0, 0.0]], [0.0; 2], [9, 9], h, h);
    let pressure = Array2::zeros([9, 9]);
    let config = SmagorinskyConfig::default()
        .with_dynamic()
        .without_wall_damping();
    for density in [1.0, 998.0] {
        let mut model = SmagorinskyLES::new(9, 9, h, h, config.clone());
        model
            .update(&u, &v, &pressure, density, 1e-6, 1e-3, h, h)
            .expect("invariant: valid LES grid");
        // |S| = √2·a and C_s² = 1/(18√2) give ν = h²a/18.
        let expected = h * h * rate / 18.0;
        assert_relative_eq!(
            model.get_turbulent_viscosity_field()[[4, 4]],
            expected,
            epsilon = 1e-15
        );
        assert_relative_eq!(model.get_viscosity(4, 4), 1e-6 + expected, epsilon = 1e-15);
    }
}
