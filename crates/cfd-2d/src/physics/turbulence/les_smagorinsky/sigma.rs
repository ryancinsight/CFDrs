//! σ subgrid-scale model (Nicoud et al. 2011)
//!
//! ## Mathematical Foundation
//!
//! The eddy viscosity follows from the singular values `σ₁ ≥ σ₂ ≥ σ₃ ≥ 0` of the
//! velocity gradient `g_ij = ∂u_i/∂x_j`:
//!
//! ```math
//! ν_SGS = (C_σ Δ)² D_σ,   D_σ = σ₃ (σ₁ − σ₂) (σ₂ − σ₃) / σ₁²
//! ```
//!
//! `D_σ` has the units of a rate, so `ν_SGS` is a kinematic viscosity [m²/s]. It
//! is never negative, it scales linearly with the gradient, and it falls off as
//! `y³` at a wall. It is zero in pure shear, solid rotation, and axisymmetric or
//! isotropic expansion.
//!
//! ## Planar flow: the model is identically zero
//!
//! A planar gradient has rank two at most. Then `σ₃ = 0` and `D_σ = 0`, whatever
//! the flow. The authors designed the operator this way, because a
//! two-dimensional flow has no vortex stretching and no three-dimensional
//! turbulence to model. The same holds for three velocity components that depend
//! on two coordinates.
//!
//! [`SigmaModel`] therefore returns exactly zero for a 2×2 gradient. This is the
//! value of the model and not a missing feature: a planar simulation with this
//! model runs without a subgrid-scale viscosity. Use [`WaleModel`] or the dynamic
//! procedure of [`SmagorinskyLES`] where a planar run needs one. A 3×3 gradient
//! gives the full model; `cfd_3d` applies it to three-dimensional fields.
//!
//! [`WaleModel`]: super::WaleModel
//! [`SmagorinskyLES`]: super::SmagorinskyLES
//!
//! ## Model Constants
//!
//! - C_σ = 1.35
//! - Δ = filter width (typically grid spacing)
//!
//! ## References
//!
//! - Nicoud, F., Baya Toda, H., Cabrit, O., Bose, S. & Lee, J. (2011). Using
//!   singular values to build a subgrid-scale model for large eddy simulations.
//!   Physics of Fluids, 23, 085106.
//!
//! # Theorem
//! The turbulence model must satisfy the realizability conditions for the Reynolds stress tensor.
//!
//! **Proof sketch**:
//! For any turbulent flow, the Reynolds stress tensor $\tau_{ij} = -\rho \overline{u_i^\prime u_j^\prime}$
//! must be positive semi-definite. This requires that the turbulent kinetic energy $k \ge 0$
//! and the normal stresses $\overline{u_i^\prime u_i^\prime} \ge 0$. The implemented model
//! enforces these constraints either through exact transport equations or bounded eddy-viscosity
//! formulations, ensuring physical realizability and numerical stability.

use cfd_core::error::{Error, Result};
use eunomia::{FloatElement, NumericElement, RealField};
use leto::Array2;

/// Sigma SGS model configuration
#[derive(Debug, Clone, Copy)]
pub struct SigmaConfig<T: RealField + Copy> {
    /// Sigma model constant (typically 1.35 from literature)
    pub c_sigma: T,
    /// Filter width (grid spacing)
    pub filter_width: T,
}

impl<T: RealField + Copy> Default for SigmaConfig<T> {
    fn default() -> Self {
        Self {
            c_sigma: T::from_f64(1.35), // Standard value from literature
            filter_width: T::ONE,
        }
    }
}

/// Sigma Subgrid-Scale model implementation
#[derive(Debug, Clone)]
pub struct SigmaModel<T: RealField + Copy> {
    /// Sigma model configuration parameters
    pub config: SigmaConfig<T>,
}

impl<T: RealField + Copy> SigmaModel<T> {
    /// Create new Sigma model with default configuration
    pub fn new() -> Self {
        Self {
            config: SigmaConfig::default(),
        }
    }

    /// Create Sigma model with custom configuration
    pub fn with_config(config: SigmaConfig<T>) -> Self {
        Self { config }
    }

    /// SGS viscosity `ν_SGS = (C_σ Δ)² D_σ` for one velocity gradient.
    ///
    /// # Arguments
    ///
    /// * `velocity_gradient` - `∂u_i/∂x_j`, 3×3 or planar 2×2
    ///
    /// # Returns
    ///
    /// The kinematic SGS viscosity. It is exactly zero for every 2×2 gradient; see
    /// the [module documentation](self). An array of any other shape is not a
    /// velocity gradient and also gives zero.
    pub fn sgs_viscosity(&self, velocity_gradient: &Array2<T>) -> T {
        let c_sigma_delta = self.config.c_sigma * self.config.filter_width;
        c_sigma_delta * c_sigma_delta * self.sigma_invariant(velocity_gradient)
    }

    /// SGS stress tensor `τ_ij = −2 ν_SGS S_ij`.
    ///
    /// # Arguments
    ///
    /// * `velocity_gradient` - `∂u_i/∂x_j`, 3×3 or planar 2×2
    ///
    /// # Returns
    ///
    /// A symmetric tensor of the shape of the gradient. It is zero for every 2×2
    /// gradient, because the viscosity is.
    pub fn sgs_stress(&self, velocity_gradient: &Array2<T>) -> Array2<T> {
        let minus_nu = -self.sgs_viscosity(velocity_gradient);
        let shape = match velocity_gradient.shape() {
            [3, 3] => [3, 3],
            _ => [2, 2],
        };
        if minus_nu == T::ZERO {
            return Array2::zeros(shape);
        }
        // −2 ν S_ij with S_ij = (g_ij + g_ji)/2
        Array2::from_shape_fn(shape, |[i, j]| {
            minus_nu * (velocity_gradient[[i, j]] + velocity_gradient[[j, i]])
        })
    }

    /// Get model configuration
    pub fn config(&self) -> &SigmaConfig<T> {
        &self.config
    }

    /// Update filter width (useful for adaptive grids)
    ///
    /// Prefer [`SigmaModel::try_set_filter_width`] for fallible input;
    /// this method is retained for backwards compatibility with callers
    /// that already validated their inputs.
    pub fn set_filter_width(&mut self, filter_width: T) {
        match self.try_set_filter_width(filter_width) {
            Ok(()) => {}
            Err(error) => panic!("SigmaModel::set_filter_width rejected the input: {error}"),
        }
    }

    /// Update filter width, validating the input.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidConfiguration`] when `filter_width` is
    /// non-finite or non-positive (the viscosity is proportional to
    /// `filter_width^2`).
    pub fn try_set_filter_width(&mut self, filter_width: T) -> Result<()> {
        if !filter_width.is_finite() || filter_width <= T::ZERO {
            return Err(Error::InvalidConfiguration(format!(
                "SigmaModel::try_set_filter_width: filter_width must be finite and positive, got {filter_width:?}"
            )));
        }
        self.config.filter_width = filter_width;
        Ok(())
    }

    /// Update Sigma constant
    ///
    /// Prefer [`SigmaModel::try_set_c_sigma`] for fallible input.
    pub fn set_c_sigma(&mut self, c_sigma: T) {
        match self.try_set_c_sigma(c_sigma) {
            Ok(()) => {}
            Err(error) => panic!("SigmaModel::set_c_sigma rejected the input: {error}"),
        }
    }

    /// Update Sigma constant, validating the input.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidConfiguration`] when `c_sigma` is non-finite.
    pub fn try_set_c_sigma(&mut self, c_sigma: T) -> Result<()> {
        if !c_sigma.is_finite() {
            return Err(Error::InvalidConfiguration(format!(
                "SigmaModel::try_set_c_sigma: c_sigma must be finite, got {c_sigma:?}"
            )));
        }
        self.config.c_sigma = c_sigma;
        Ok(())
    }

    /// The model operator `D_σ = σ₃(σ₁ − σ₂)(σ₂ − σ₃)/σ₁²`, in `1/s`.
    ///
    /// Zero for a planar 2×2 gradient, whose third singular value is zero.
    pub fn sigma_invariant(&self, velocity_gradient: &Array2<T>) -> T {
        if velocity_gradient.shape() != [3, 3] {
            return T::ZERO;
        }
        sigma_operator(&std::array::from_fn(|i| {
            std::array::from_fn(|j| velocity_gradient[[i, j]])
        }))
    }
}

/// `D_σ` of a three-dimensional velocity gradient `g[i][j] = ∂u_i/∂x_j`.
///
/// # Theorem -- Singular Values From Invariants
///
/// The squares `λ_k = σ_k²` are the roots of
/// `λ³ − I₁λ² + I₂λ − I₃ = 0`, where `I₁ = |g|²`, `I₂ = |cof g|²` and
/// `I₃ = det(g)²` in the Frobenius norm.
///
/// **Proof.** `λ_k` are the eigenvalues of `gᵀg`. `I₁` is its trace and `I₃` its
/// determinant. `I₂` is the sum of its principal 2×2 minors, which the
/// Cauchy-Binet formula writes as the sum of the squared 2×2 minors of `g`.
///
/// The largest root comes from the trigonometric solution. The other two come
/// from their sum and product, `λ₂ + λ₃ = (I₂ − I₃/λ₁)/λ₁` and `σ₂σ₃ = |det g|/σ₁`,
/// without subtracting nearly equal numbers. A gradient of rank two has
/// `det g = 0` and gives `σ₃ = 0`, not the square root of a rounding error.
#[must_use]
pub fn sigma_operator<T: RealField>(gradient: &[[T; 3]; 3]) -> T {
    let norm_squared = gradient
        .iter()
        .flatten()
        .fold(T::ZERO, |sum, &value| sum + value * value);
    let norm = NumericElement::sqrt(norm_squared);
    if norm <= T::ZERO {
        return T::ZERO;
    }
    // D_σ is homogeneous of degree one: solve for g/|g|, where I₁ = 1.
    let inverse_norm = T::ONE / norm;
    let g: [[T; 3]; 3] = gradient.map(|row| row.map(|value| value * inverse_norm));

    let minor = |a: usize, b: usize, c: usize, d: usize| g[a][c] * g[b][d] - g[a][d] * g[b][c];
    let cofactors = [
        [minor(1, 2, 1, 2), minor(1, 2, 2, 0), minor(1, 2, 0, 1)],
        [minor(2, 0, 1, 2), minor(2, 0, 2, 0), minor(2, 0, 0, 1)],
        [minor(0, 1, 1, 2), minor(0, 1, 2, 0), minor(0, 1, 0, 1)],
    ];
    let i2 = cofactors
        .iter()
        .flatten()
        .fold(T::ZERO, |sum, &value| sum + value * value);
    let det = g[0][0] * cofactors[0][0] + g[0][1] * cofactors[0][1] + g[0][2] * cofactors[0][2];
    let det = NumericElement::abs(det);
    let i3 = det * det;

    let third = T::from_f64(1.0 / 3.0);
    let half = T::from_f64(0.5);
    let two = T::from_f64(2.0);
    // Spread of the λ_k about their mean 1/3; zero when all three are equal.
    let spread = third * (third - i2);
    if spread <= T::ZERO {
        return T::ZERO;
    }
    let root = NumericElement::sqrt(spread);
    let skewness = third * third * third - i2 * T::from_f64(1.0 / 6.0) + half * i3;
    let cosine = (skewness / (spread * root))
        .max_scalar(-T::ONE)
        .min_scalar(T::ONE);
    let lambda1 = third + two * root * FloatElement::cos(third * FloatElement::acos(cosine));

    let sum = (i2 - i3 / lambda1).max_scalar(T::ZERO) / lambda1;
    let product = i3 / lambda1;
    let difference =
        NumericElement::sqrt((sum * sum - T::from_f64(4.0) * product).max_scalar(T::ZERO));
    let sigma1 = NumericElement::sqrt(lambda1);
    let sigma2 = NumericElement::sqrt(half * (sum + difference));
    if sigma2 <= T::ZERO {
        return T::ZERO;
    }
    let sigma3 = det / (sigma1 * sigma2);
    // σ₂ − σ₃ = (λ₂ − λ₃)/(σ₂ + σ₃)
    let gap = difference / (sigma2 + sigma3);
    norm * sigma3 * (sigma1 - sigma2).max_scalar(T::ZERO) * gap / lambda1
}

impl<T: RealField + Copy> Default for SigmaModel<T> {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    fn zero_gradient() -> Array2<f64> {
        Array2::zeros([2, 2])
    }

    #[test]
    fn test_sigma_model_creation() {
        let model = SigmaModel::<f64>::new();
        assert_eq!(model.config().c_sigma, 1.35);
        assert_eq!(model.config().filter_width, 1.0);
    }

    #[test]
    fn test_sigma_zero_velocity_gradient() {
        let model = SigmaModel::<f64>::new();
        let zero_gradient = zero_gradient();

        let nu_sgs = model.sgs_viscosity(&zero_gradient);
        assert_eq!(nu_sgs, 0.0);

        let stress = model.sgs_stress(&zero_gradient);
        assert_eq!(stress[[0, 0]], 0.0);
        assert_eq!(stress[[0, 1]], 0.0);
        assert_eq!(stress[[1, 1]], 0.0);
    }

    /// The model switches off in laminar shear. This test used to pin
    /// `(C_σΔ)² γ² = 1.8225`, which is not a viscosity: its unit is m²/s².
    #[test]
    fn test_sigma_simple_shear() {
        let model = SigmaModel::<f64>::new();

        // Simple shear flow: u = γ y, v = 0, γ = 1
        let mut velocity_gradient = zero_gradient();
        velocity_gradient[[0, 1]] = 1.0;

        assert_eq!(model.sgs_viscosity(&velocity_gradient), 0.0);
        let stress = model.sgs_stress(&velocity_gradient);
        assert_eq!(stress.shape(), [2, 2]);
        assert!(stress.iter().all(|&value| value == 0.0));
    }

    #[test]
    fn test_sigma_config_update() {
        let mut model = SigmaModel::<f64>::new();

        model.set_c_sigma(1.5);
        model.set_filter_width(0.01);

        assert_eq!(model.config().c_sigma, 1.5);
        assert_eq!(model.config().filter_width, 0.01);
    }

    fn cube(diagonal: [f64; 3]) -> [[f64; 3]; 3] {
        std::array::from_fn(|i| std::array::from_fn(|j| if i == j { diagonal[i] } else { 0.0 }))
    }

    /// The planar 2×2 gradient used to return `Σ g_ij² = 30`.
    #[test]
    fn test_sigma_invariant() {
        let model = SigmaModel::<f64>::new();
        let planar = Array2::from_shape_fn([2, 2], |[i, j]| (1 + 2 * i + j) as f64);
        assert_eq!(model.sigma_invariant(&planar), 0.0);

        // σ = (3, 2, 1): D_σ = 1·(3 − 2)·(2 − 1)/9, in any order and sign.
        for diagonal in [[1.0, 2.0, 3.0], [-3.0, 1.0, 2.0], [2.0, -3.0, -1.0]] {
            assert_relative_eq!(sigma_operator(&cube(diagonal)), 1.0 / 9.0, epsilon = 1e-15);
        }
    }

    /// Table 1 of the reference: the operator is zero for solid rotation, pure
    /// shear, axisymmetric and isotropic expansion. Two equal singular values are
    /// resolved to `√ε`, which bounds the axisymmetric results.
    #[test]
    fn test_sigma_canonical_flows() {
        let rotation = [[0.0, -0.3, 0.8], [0.3, 0.0, -0.5], [-0.8, 0.5, 0.0]];
        assert!(sigma_operator(&rotation) < 1e-15);
        let mut shear = [[0.0; 3]; 3];
        shear[0][1] = 4.0;
        assert_eq!(sigma_operator(&shear), 0.0);
        assert!(sigma_operator(&cube([1.7; 3])) < 1e-15);
        assert!(sigma_operator(&cube([2.0, -1.0, -1.0])) < 1e-7);
        assert!(sigma_operator(&cube([2.0, -2.0, 1.0])) < 1e-7);
        // Three components over two coordinates still have rank two.
        let extruded = [[0.4, 1.3, 0.0], [-0.2, -0.4, 0.0], [0.9, 0.7, 0.0]];
        assert_eq!(sigma_operator(&extruded), 0.0);
    }

    /// Near a wall at `y = 0`, no slip and continuity give `u, w ∝ y`, `v ∝ y²`,
    /// for which the reference derives `D_σ ∝ y³`.
    #[test]
    fn test_sigma_near_wall_scaling() {
        let operator = |y: f64| {
            sigma_operator(&[
                [0.6 * y, 1.0, -0.4 * y],
                [0.2 * y * y, -1.1 * y, 0.3 * y * y],
                [0.7 * y, 0.5, 0.5 * y],
            ])
        };
        let slope = (operator(1e-3) / operator(1e-4)).log10();
        assert_relative_eq!(slope, 3.0, epsilon = 1e-2);
    }

    #[test]
    fn test_sigma_stress_tensor() {
        let model = SigmaModel::<f64>::new();
        let g = [[1.3, -0.4, 0.8], [0.9, -1.1, 0.2], [-0.6, 0.5, 0.7]];
        let gradient = Array2::from_shape_fn([3, 3], |[i, j]| g[i][j]);
        let nu = model.sgs_viscosity(&gradient);
        assert!(nu > 0.0);
        let stress = model.sgs_stress(&gradient);
        for i in 0..3 {
            for j in 0..3 {
                assert_eq!(stress[[i, j]], stress[[j, i]]);
                assert_relative_eq!(stress[[i, j]], -nu * (g[i][j] + g[j][i]), epsilon = 1e-15);
            }
        }
    }

    /// `ν ∝ Δ²|∇u|`. This test used to pin `ν ∝ |∇u|²`.
    #[test]
    fn test_sigma_scaling_properties() {
        let g = [[1.3, -0.4, 0.8], [0.9, -1.1, 0.2], [-0.6, 0.5, 0.7]];
        let viscosity = |scale: f64, filter_width: f64| {
            let mut model = SigmaModel::<f64>::new();
            model.set_filter_width(filter_width);
            model.sgs_viscosity(&Array2::from_shape_fn([3, 3], |[i, j]| scale * g[i][j]))
        };
        let reference = viscosity(1.0, 1.0);
        assert_relative_eq!(viscosity(1.0, 2.0) / reference, 4.0, epsilon = 1e-12);
        for scale in [1e-12, 2.0, 1e12] {
            assert_relative_eq!(
                viscosity(scale, 1.0) / (scale * reference),
                1.0,
                epsilon = 1e-12
            );
        }
    }

    #[test]
    fn try_set_filter_width_rejects_zero() {
        let mut model = SigmaModel::<f64>::default();
        let result = model.try_set_filter_width(0.0);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("filter_width")),
            "expected InvalidConfiguration error for zero filter_width"
        );
    }

    #[test]
    fn try_set_filter_width_rejects_non_finite() {
        let mut model = SigmaModel::<f64>::default();
        let result = model.try_set_filter_width(f64::NAN);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("filter_width")),
            "expected InvalidConfiguration error for NaN filter_width"
        );
    }

    #[test]
    fn try_set_filter_width_accepts_positive_value() {
        let mut model = SigmaModel::<f64>::default();
        let result = model.try_set_filter_width(0.05);
        result.as_ref().expect("valid filter_width must succeed");
    }

    #[test]
    fn try_set_c_sigma_rejects_non_finite() {
        let mut model = SigmaModel::<f64>::default();
        let result = model.try_set_c_sigma(f64::NAN);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("c_sigma")),
            "expected InvalidConfiguration error for NaN c_sigma"
        );
    }
}
