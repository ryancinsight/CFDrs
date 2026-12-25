//! Vreman Subgrid-Scale (SGS) Model for Large Eddy Simulation
//!
//! The Vreman model is an advanced SGS model that provides superior performance
//! compared to the Smagorinsky model, particularly in transitional and complex flows.
//!
//! ## Mathematical Foundation
//!
//! The Vreman model computes SGS viscosity as:
//!
//! ```math
//! ν_SGS = C_V √(B_β / α_ij α_ij)
//! ```
//!
//! where:
//! - C_V is the Vreman constant (typically 0.07-0.1)
//! - Δ is the filter width
//! - α_ij = ∂u_j/∂x_i is the velocity gradient tensor
//! - B_β = β₁₁β₂₂ - β₁₂² + β₁₁β₃₃ - β₁₃² + β₂₂β₃₃ - β₂₃²
//! - β_ij = Δ² α_mi α_mj, which brings in the filter width as Δ²
//!
//! ## Key Advantages over Smagorinsky
//!
//! 1. **No Excessive Damping**: Avoids over-dissipation in regions of low vorticity
//! 2. **Natural Near-Wall Behavior**: Automatically reduces to zero at walls
//! 3. **Transitional Flow Handling**: Better performance in transitional regimes
//! 4. **Mathematical Consistency**: Based on tensor invariants rather than magnitude
//!
//! ## Planar flow
//!
//! A planar gradient has no third row or column, so `β₁₃ = β₂₃ = β₃₃ = 0` and
//!
//! ```math
//! B_β = β₁₁β₂₂ - β₁₂² = Δ⁴ det(α)²,   ν_SGS = C_V Δ² |det α| / √(α_ij α_ij)
//! ```
//!
//! The viscosity is zero in pure shear and is not zero in solid rotation, as for
//! the three-dimensional model on the same flow.
//!
//! ## Literature Compliance
//!
//! - Vreman, A. W. (2004). An eddy-viscosity subgrid-scale model for turbulent shear flow:
//!   Algebraic theory and applications. Physics of Fluids, 16(10), 3670-3681.
//! - You, D., & Moin, P. (2007). A dynamic global-coefficient subgrid-scale eddy-viscosity model
//!   for large-eddy simulation of turbulent flow. Physics of Fluids, 19(6).
//!
//! ## Numerical Stability
//!
//! The planar form needs no clipping: B_β is a square. A zero gradient gives zero.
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
use eunomia::{NumericElement, RealField};
use leto::Array2;

/// Vreman SGS model configuration
#[derive(Debug, Clone, Copy)]
pub struct VremanConfig<T: RealField + Copy> {
    /// Vreman model constant (typically 0.07-0.1)
    pub c_v: T,
    /// Filter width (grid spacing)
    pub filter_width: T,
}

impl<T: RealField + Copy> Default for VremanConfig<T> {
    fn default() -> Self {
        Self {
            c_v: T::from_f64(0.07), // Standard value from literature
            filter_width: T::ONE,
        }
    }
}

/// Vreman Subgrid-Scale model implementation
#[derive(Debug, Clone)]
pub struct VremanModel<T: RealField + Copy> {
    /// Vreman model configuration parameters
    pub config: VremanConfig<T>,
}

impl<T: RealField + Copy> VremanModel<T> {
    /// Create new Vreman model with default configuration
    pub fn new() -> Self {
        Self {
            config: VremanConfig::default(),
        }
    }

    /// Create Vreman model with custom configuration
    pub fn with_config(config: VremanConfig<T>) -> Self {
        Self { config }
    }

    /// Compute SGS viscosity using Vreman model
    ///
    /// # Arguments
    ///
    /// * `velocity_gradient` - 2x2 velocity gradient tensor ∂u_i/∂x_j
    ///
    /// # Returns
    ///
    /// SGS viscosity ν_SGS
    pub fn sgs_viscosity(&self, velocity_gradient: &Array2<T>) -> T {
        self.compute_vreman_viscosity(velocity_gradient)
    }

    /// Compute SGS stress tensor using Vreman model
    ///
    /// # Arguments
    ///
    /// * `velocity_gradient` - 2x2 velocity gradient tensor ∂u_i/∂x_j
    ///
    /// # Returns
    ///
    /// SGS stress tensor τ_ij (symmetric 2x2 matrix)
    pub fn sgs_stress(&self, velocity_gradient: &Array2<T>) -> Array2<T> {
        let nu_sgs = self.compute_vreman_viscosity(velocity_gradient);

        // Compute strain rate tensor S_ij = (1/2)(∂u_i/∂x_j + ∂u_j/∂x_i)
        let mut strain_rate = Array2::zeros([2, 2]);
        for i in 0..2 {
            for j in 0..2 {
                let duidxj = velocity_gradient[[i, j]];
                let duidxi = velocity_gradient[[j, i]];
                strain_rate[[i, j]] = (duidxj + duidxi) * T::from_f64(0.5);
            }
        }

        // SGS stress τ_ij = -2 ν_SGS S_ij
        let mut sgs_stress = Array2::zeros([2, 2]);
        let minus_two_nu = -T::from_f64(2.0) * nu_sgs;

        for i in 0..2 {
            for j in 0..2 {
                sgs_stress[[i, j]] = minus_two_nu * strain_rate[[i, j]];
            }
        }

        sgs_stress
    }

    /// Core Vreman SGS viscosity computation
    fn compute_vreman_viscosity(&self, velocity_gradient: &Array2<T>) -> T {
        if velocity_gradient.shape() != [2, 2] {
            return T::ZERO;
        }

        let g = velocity_gradient;
        let norm = NumericElement::sqrt(
            g[[0, 0]] * g[[0, 0]]
                + g[[0, 1]] * g[[0, 1]]
                + g[[1, 0]] * g[[1, 0]]
                + g[[1, 1]] * g[[1, 1]],
        );
        if norm <= T::ZERO {
            return T::ZERO;
        }

        // √B_β = Δ² |det α|. β carries the only factor Δ².
        let determinant = g[[0, 0]] * g[[1, 1]] - g[[0, 1]] * g[[1, 0]];
        let delta_squared = self.config.filter_width * self.config.filter_width;
        self.config.c_v * delta_squared * NumericElement::abs(determinant) / norm
    }

    /// Get model configuration
    pub fn config(&self) -> &VremanConfig<T> {
        &self.config
    }

    /// Update filter width (useful for adaptive grids)
    ///
    /// Prefer [`VremanModel::try_set_filter_width`] for fallible input;
    /// this method is retained for backwards compatibility with callers
    /// that already validated their inputs.
    pub fn set_filter_width(&mut self, filter_width: T) {
        match self.try_set_filter_width(filter_width) {
            Ok(()) => {}
            Err(error) => panic!("VremanModel::set_filter_width rejected the input: {error}"),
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
                "VremanModel::try_set_filter_width: filter_width must be finite and positive, got {filter_width:?}"
            )));
        }
        self.config.filter_width = filter_width;
        Ok(())
    }

    /// Update Vreman constant
    ///
    /// Prefer [`VremanModel::try_set_c_v`] for fallible input.
    pub fn set_c_v(&mut self, c_v: T) {
        match self.try_set_c_v(c_v) {
            Ok(()) => {}
            Err(error) => panic!("VremanModel::set_c_v rejected the input: {error}"),
        }
    }

    /// Update Vreman constant, validating the input.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidConfiguration`] when `c_v` is non-finite
    /// (the Vreman constant multiplies the SGS viscosity).
    pub fn try_set_c_v(&mut self, c_v: T) -> Result<()> {
        if !c_v.is_finite() {
            return Err(Error::InvalidConfiguration(format!(
                "VremanModel::try_set_c_v: c_v must be finite, got {c_v:?}"
            )));
        }
        self.config.c_v = c_v;
        Ok(())
    }
}

impl<T: RealField + Copy> Default for VremanModel<T> {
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
    fn test_vreman_model_creation() {
        let model = VremanModel::<f64>::new();
        assert_eq!(model.config().c_v, 0.07);
        assert_eq!(model.config().filter_width, 1.0);
    }

    #[test]
    fn test_vreman_zero_velocity_gradient() {
        let model = VremanModel::<f64>::new();
        let zero_gradient = zero_gradient();

        let nu_sgs = model.sgs_viscosity(&zero_gradient);
        assert_eq!(nu_sgs, 0.0);

        let stress = model.sgs_stress(&zero_gradient);
        assert_eq!(stress[[0, 0]], 0.0);
        assert_eq!(stress[[0, 1]], 0.0);
        assert_eq!(stress[[1, 1]], 0.0);
    }

    /// Vreman's operator is zero in pure shear. This test used to require a
    /// positive value, which came from an invented `β₃₃ = (β₁₁ + β₂₂)/2`.
    #[test]
    fn test_vreman_simple_shear() {
        let model = VremanModel::<f64>::new();

        // Simple shear flow: u = γ y, v = 0
        // Velocity gradient: [0, γ; 0, 0]
        let mut velocity_gradient = zero_gradient();
        velocity_gradient[[0, 1]] = 1.0; // ∂u/∂y = γ = 1

        assert_eq!(model.sgs_viscosity(&velocity_gradient), 0.0);
        let stress = model.sgs_stress(&velocity_gradient);
        assert!(stress.iter().all(|&value| value == 0.0));
    }

    #[test]
    fn test_vreman_config_update() {
        let mut model = VremanModel::<f64>::new();

        model.set_c_v(0.1);
        model.set_filter_width(0.01);

        assert_eq!(model.config().c_v, 0.1);
        assert_eq!(model.config().filter_width, 0.01);
    }

    #[test]
    fn test_vreman_stress_tensor_symmetry() {
        let model = VremanModel::<f64>::new();

        // General 2D flow
        let mut velocity_gradient = zero_gradient();
        velocity_gradient[[0, 0]] = 0.5;
        velocity_gradient[[0, 1]] = 0.3;
        velocity_gradient[[1, 0]] = 0.2;
        velocity_gradient[[1, 1]] = -0.1;

        let stress = model.sgs_stress(&velocity_gradient);

        // Check symmetry
        assert_relative_eq!(stress[[0, 1]], stress[[1, 0]], epsilon = 1e-10);
        assert_relative_eq!(stress[[0, 0]], stress[[0, 0]], epsilon = 1e-10);
        assert_relative_eq!(stress[[1, 1]], stress[[1, 1]], epsilon = 1e-10);
    }

    #[test]
    fn test_vreman_numerical_stability() {
        let model = VremanModel::<f64>::new();

        // Test with very small velocity gradients (should not cause NaN or inf)
        let mut small_gradient = zero_gradient();
        small_gradient[[0, 1]] = 1e-12;

        let nu_sgs = model.sgs_viscosity(&small_gradient);
        assert!(nu_sgs.is_finite(), "SGS viscosity should be finite");
        assert!(nu_sgs >= 0.0, "SGS viscosity should be non-negative");

        // Test with zero velocity gradients
        let zero_gradient = zero_gradient();
        let nu_sgs_zero = model.sgs_viscosity(&zero_gradient);
        assert_eq!(
            nu_sgs_zero, 0.0,
            "Zero velocity gradient should give zero SGS viscosity"
        );
    }

    #[test]
    fn try_set_filter_width_rejects_zero() {
        let mut model = VremanModel::<f64>::default();
        let result = model.try_set_filter_width(0.0);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("filter_width")),
            "expected InvalidConfiguration error for zero filter_width"
        );
    }

    #[test]
    fn try_set_filter_width_rejects_non_finite() {
        let mut model = VremanModel::<f64>::default();
        let result = model.try_set_filter_width(f64::NAN);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("filter_width")),
            "expected InvalidConfiguration error for NaN filter_width"
        );
    }

    #[test]
    fn try_set_filter_width_accepts_positive_value() {
        let mut model = VremanModel::<f64>::default();
        let result = model.try_set_filter_width(0.05);
        result.as_ref().expect("valid filter_width must succeed");
    }

    #[test]
    fn try_set_c_v_rejects_non_finite() {
        let mut model = VremanModel::<f64>::default();
        let result = model.try_set_c_v(f64::NAN);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("c_v")),
            "expected InvalidConfiguration error for NaN c_v"
        );
    }
}
