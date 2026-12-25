//! # Wall-Adapting Local Eddy-viscosity (WALE) Model
//!
//! ## Mathematical Foundation
//!
//! The WALE model (Nicoud & Ducros, 1999) improves near-wall behavior compared
//! to the Smagorinsky model by using a different invariant of the velocity
//! gradient tensor that better captures the turbulence structures near walls.
//!
//! ### WALE SGS Viscosity
//!
//! The subgrid-scale viscosity is computed as:
//!
//! ```math
//! \nu_{sgs} = (C_w \Delta)^2 \frac{(S_{ij}^d S_{ij}^d)^{3/2}}{(\bar{S}_{ij} \bar{S}_{ij})^{5/2} + (S_{ij}^d S_{ij}^d)^{5/4}}
//! ```
//!
//! where:
//! - $C_w$ is the WALE model constant (typically 0.5)
//! - $\Delta$ is the filter width
//! - $\bar{S}_{ij} \bar{S}_{ij}$ is the contraction of the resolved strain rate tensor
//!   (without the factor 2 of the Smagorinsky $|S|^2$)
//! - $S_{ij}^d$ is the traceless symmetric part of the square of the velocity gradient tensor
//!
//! ### WALE Tensor $S_{ij}^d$
//!
//! With $g_{ij} = \partial u_i / \partial x_j$ and $g^2_{ij} = g_{ik} g_{kj}$:
//!
//! ```math
//! S_{ij}^d = \frac{1}{2} (g^2_{ij} + g^2_{ji}) - \frac{1}{3} \delta_{ij} g^2_{kk}
//! ```
//!
//! ### Planar flow
//!
//! The model is three-dimensional. This module evaluates it for a planar gradient,
//! that is with zero third row and column, and keeps the component
//! $S_{zz}^d = -g^2_{kk}/3$ that the three-dimensional trace leaves behind. The
//! result equals the three-dimensional model on the same flow. The trace is not
//! replaced by $\frac{1}{2} g^2_{kk}$: a divergence-free planar gradient has
//! $g^2 = -\det(g) I$, so that variant is zero for every incompressible flow.
//!
//! The closure is zero in pure shear. It is not zero in solid rotation, where the
//! operator is $(2/3)^{1/4} \Omega \approx 0.90\,\Omega$ (Baya Toda et al. 2010,
//! table 1). At a wall, $\nu_{sgs} \propto y^3$ from the off-diagonal part of
//! $g^2$. That part is proportional to the divergence in planar flow, so an
//! incompressible planar flow has $\nu_{sgs} \propto y^6$.
//!
//! ## References
//!
//! - Nicoud, F. & Ducros, F. (1999). Subgrid-scale stress modelling based on the square of the velocity gradient tensor. Flow, Turbulence and Combustion, 62(3), 183-200.
//! - Ducros, F., et al. (1998). Wall-adapting local eddy-viscosity model. AIAA Paper 98-0714.
//! - Baya Toda, H., et al. (2010). A subgrid-scale model based on singular values for LES in complex geometries. CTR Proceedings of the Summer Program 2010.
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

/// WALE model constant (literature value: 0.5)
const C_WALE: f64 = 0.5;

/// Wall-Adapting Local Eddy-viscosity (WALE) SGS model
#[derive(Debug, Clone)]
pub struct WaleModel<T: RealField + Copy> {
    /// WALE model constant
    c_w: T,
}

impl<T: RealField + Copy> Default for WaleModel<T> {
    fn default() -> Self {
        Self {
            c_w: T::from_f64(C_WALE),
        }
    }
}

impl<T: RealField + Copy> WaleModel<T> {
    /// Create new WALE model
    pub fn new() -> Self {
        Self::default()
    }

    /// Create WALE model with custom constant
    pub fn with_constant(c_w: T) -> Self {
        Self { c_w }
    }

    /// Compute WALE SGS viscosity at a grid point
    ///
    /// # Arguments
    /// * `velocity_u` - x-component velocity field
    /// * `velocity_v` - y-component velocity field
    /// * `i`, `j` - Grid indices
    /// * `dx`, `dy` - Grid spacings
    /// * `delta` - Filter width (typically (dx*dy*dz)^(1/3))
    ///
    /// # Errors
    /// Returns an error when the velocity component fields have mismatched
    /// shapes, the queried point is outside the field, the grid has fewer than
    /// two cells in either direction, or a grid spacing is non-positive.
    pub fn sgs_viscosity(
        &self,
        velocity_u: &Array2<T>,
        velocity_v: &Array2<T>,
        i: usize,
        j: usize,
        dx: T,
        dy: T,
        delta: T,
    ) -> Result<T> {
        Self::validate_velocity_fields(velocity_u, velocity_v, i, j, dx, dy)?;

        // Compute velocity gradients
        let (du_dx, du_dy, dv_dx, dv_dy) =
            self.velocity_gradients(velocity_u, velocity_v, i, j, dx, dy)?;

        Ok(self.viscosity_from_gradient(&[[du_dx, du_dy], [dv_dx, dv_dy]], delta))
    }

    /// WALE SGS viscosity for one planar velocity gradient.
    ///
    /// # Arguments
    /// * `gradient` - `[[∂u/∂x, ∂u/∂y], [∂v/∂x, ∂v/∂y]]`
    /// * `delta` - Filter width
    ///
    /// # Theorem -- Evaluation Without Fractional Powers
    ///
    /// Let `t = (S^d:S^d)^{1/4}` and `s = (S:S)^{1/2}`, both in `1/s`. Then
    ///
    /// ```text
    /// nu = (C_w Delta)^2 t^6 / (s^5 + t^5) = (C_w Delta)^2 t / (1 + (s/t)^5)
    /// ```
    ///
    /// **Proof.** Substitute `S^d:S^d = t^4` and `S:S = s^2` in the definition and
    /// divide both terms by `t^5`. The quotient `s/t` is dimensionless, so `nu`
    /// scales with the gradient and no absolute threshold is needed: `t = 0` is
    /// pure shear, uniform flow or no flow, where `nu = 0`.
    #[must_use]
    pub fn viscosity_from_gradient(&self, gradient: &[[T; 2]; 2], delta: T) -> T {
        let [[du_dx, du_dy], [dv_dx, dv_dy]] = *gradient;
        let wale_contraction = Self::wale_tensor_magnitude_squared(du_dx, du_dy, dv_dx, dv_dy);
        let wale_rate = NumericElement::sqrt(NumericElement::sqrt(wale_contraction));
        if wale_rate <= T::ZERO {
            return T::ZERO;
        }

        let shear = du_dy + dv_dx;
        let strain_rate =
            NumericElement::sqrt(du_dx * du_dx + dv_dy * dv_dy + T::from_f64(0.5) * shear * shear);
        let quotient = strain_rate / wale_rate;
        let quotient_sq = quotient * quotient;
        let width = self.c_w * delta;
        width * width * wale_rate / (T::ONE + quotient_sq * quotient_sq * quotient)
    }

    /// Compute velocity gradients using central and one-sided differences.
    ///
    /// # Theorem -- Boundary-Consistent Differentiation
    ///
    /// For a uniform mesh and a component value `f_i`, the interior stencil
    /// `(f_{i+1}-f_{i-1})/(2h)` and the boundary stencils
    /// `(-3f_0+4f_1-f_2)/(2h)`, `(3f_n-4f_{n-1}+f_{n-2})/(2h)` are exact for
    /// all quadratic polynomials up to the derivative truncation term
    /// `O(h^2)`.
    ///
    /// **Proof.** Taylor expansion about the evaluation point gives
    /// `f(x+h)=f+h f'+h^2 f''/2+h^3 f'''/6+O(h^4)` and analogous terms for
    /// `x-h` and `x+2h`. Substituting the coefficients cancels the constant
    /// and second-derivative terms while leaving one unit of `f'`; the first
    /// uncancelled term is proportional to `h^2 f'''`. Therefore boundary
    /// gradients preserve the same second-order accuracy as the interior
    /// stencil for smooth velocity fields instead of imposing an artificial
    /// zero-gradient state.
    fn velocity_gradients(
        &self,
        velocity_u: &Array2<T>,
        velocity_v: &Array2<T>,
        i: usize,
        j: usize,
        dx: T,
        dy: T,
    ) -> Result<(T, T, T, T)> {
        Self::validate_velocity_fields(velocity_u, velocity_v, i, j, dx, dy)?;
        let [nx, ny] = velocity_u.shape();

        let du_dx = Self::differentiate_uniform(nx, i, dx, |ii| velocity_u[[ii, j]]);
        let du_dy = Self::differentiate_uniform(ny, j, dy, |jj| velocity_u[[i, jj]]);
        let dv_dx = Self::differentiate_uniform(nx, i, dx, |ii| velocity_v[[ii, j]]);
        let dv_dy = Self::differentiate_uniform(ny, j, dy, |jj| velocity_v[[i, jj]]);

        Ok((du_dx, du_dy, dv_dx, dv_dy))
    }

    fn validate_velocity_fields(
        velocity_u: &Array2<T>,
        velocity_v: &Array2<T>,
        i: usize,
        j: usize,
        dx: T,
        dy: T,
    ) -> Result<()> {
        let u_shape = velocity_u.shape();
        let v_shape = velocity_v.shape();
        if u_shape != v_shape {
            return Err(Error::InvalidInput(format!(
                "WALE velocity component shape mismatch: u={u_shape:?}, v={v_shape:?}"
            )));
        }
        let [nx, ny] = u_shape;
        if nx < 2 || ny < 2 {
            return Err(Error::InvalidInput(format!(
                "WALE velocity fields require at least 2 cells per dimension, got {nx}x{ny}"
            )));
        }
        if i >= nx {
            return Err(Error::IndexOutOfBounds { index: i, size: nx });
        }
        if j >= ny {
            return Err(Error::IndexOutOfBounds { index: j, size: ny });
        }
        if dx <= T::ZERO || dy <= T::ZERO {
            return Err(Error::InvalidInput(
                "WALE grid spacing must be positive".to_string(),
            ));
        }
        Ok(())
    }

    #[inline]
    fn differentiate_uniform<F>(n: usize, idx: usize, spacing: T, sample: F) -> T
    where
        F: Fn(usize) -> T,
    {
        let two = T::from_f64(2.0);
        if n == 2 {
            return (sample(1) - sample(0)) / spacing;
        }
        if idx == 0 {
            return (-T::from_f64(3.0) * sample(0) + T::from_f64(4.0) * sample(1) - sample(2))
                / (two * spacing);
        }
        if idx + 1 == n {
            return (T::from_f64(3.0) * sample(n - 1) - T::from_f64(4.0) * sample(n - 2)
                + sample(n - 3))
                / (two * spacing);
        }
        (sample(idx + 1) - sample(idx - 1)) / (two * spacing)
    }

    /// Compute WALE tensor magnitude squared
    ///
    /// The WALE tensor S_ij^d is the traceless symmetric part of the square
    /// of the velocity gradient tensor. Its magnitude squared is computed as:
    ///
    /// |S^d|² = S_ij^d S_ij^d where
    /// S_ij^d = (1/2)(∂_i u_k ∂_k u_j + ∂_j u_k ∂_k u_i) - (1/3)δ_ij ∂_k u_l ∂_l u_k
    ///
    /// The sum runs over three dimensions: S_zz^d = -(1/3) ∂_k u_l ∂_l u_k is not
    /// zero in planar flow.
    #[inline]
    fn wale_tensor_magnitude_squared(du_dx: T, du_dy: T, dv_dx: T, dv_dy: T) -> T {
        // Velocity gradient tensor G_ij = ∂u_i/∂x_j
        let g_xx = du_dx;
        let g_xy = du_dy;
        let g_yx = dv_dx;
        let g_yy = dv_dy;

        // Square of velocity gradient: G²_ij = G_ik G_kj
        let g2_xx = g_xx * g_xx + g_xy * g_yx;
        let g2_xy = g_xx * g_xy + g_xy * g_yy;
        let g2_yx = g_yx * g_xx + g_yy * g_yx;
        let g2_yy = g_yx * g_xy + g_yy * g_yy;

        // Symmetric part of G²: (1/2)(G²_ij + G²_ji)
        let s2_xx = g2_xx;
        let s2_xy = T::from_f64(0.5) * (g2_xy + g2_yx);
        let s2_yy = g2_yy;

        // Trace of symmetric G²: tr(S²) = S²_kk
        let trace_s2 = s2_xx + s2_yy;

        // WALE tensor: S_ij^d = S²_ij - (1/3)δ_ij tr(S²)
        let sd_zz = -T::from_f64(1.0 / 3.0) * trace_s2;
        let sd_xx = s2_xx + sd_zz;
        let sd_xy = s2_xy; // Off-diagonal terms unchanged
        let sd_yy = s2_yy + sd_zz;

        // Magnitude squared: S^d_ij S^d_ij
        sd_xx * sd_xx + T::from_f64(2.0) * sd_xy * sd_xy + sd_yy * sd_yy + sd_zz * sd_zz
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    #[test]
    fn test_wale_viscosity() {
        let model = WaleModel::<f64>::new();
        let mut velocity_u = Array2::from_elem([5, 5], 1.0);
        let velocity_v = Array2::zeros([5, 5]);

        // Set up a simple shear flow: u = y, v = 0
        for i in 0..5 {
            for j in 0..5 {
                let y = j as f64 * 0.1;
                velocity_u[[i, j]] = y;
            }
        }

        let nu_sgs = model
            .sgs_viscosity(&velocity_u, &velocity_v, 2, 2, 0.1, 0.1, 0.1)
            .expect("invariant: valid WALE test grid");

        // u = y is pure shear: g² = 0, so the WALE tensor and the viscosity vanish.
        assert_eq!(nu_sgs, 0.0);
    }

    #[test]
    fn test_wale_at_wall() {
        let model = WaleModel::<f64>::new();
        let velocity_u = Array2::zeros([5, 5]);
        let velocity_v = Array2::zeros([5, 5]);

        let nu_sgs_wall = model
            .sgs_viscosity(&velocity_u, &velocity_v, 2, 0, 0.1, 0.1, 0.1)
            .expect("invariant: valid WALE wall test grid");

        // At walls, WALE tensor should vanish, giving zero viscosity
        assert_relative_eq!(nu_sgs_wall, 0.0, epsilon = 1e-10);
    }

    /// Near a wall at `y = 0` the reference derives `ν ∝ y³`. It needs the
    /// off-diagonal part of `g²`, which a divergence-free planar flow does not
    /// have; there `S^d:S^d ∝ y⁴` and `ν ∝ y⁶`.
    #[test]
    fn near_wall_scaling() {
        let model = WaleModel::<f64>::new();
        let slope = |gradient: &dyn Fn(f64) -> [[f64; 2]; 2]| {
            let viscosity = |y: f64| model.viscosity_from_gradient(&gradient(y), 1.0);
            (viscosity(1e-3) / viscosity(1e-4)).log10()
        };
        // u = (1.3 + x) y at x = 0, v = 0
        assert_relative_eq!(slope(&|y| [[y, 1.3], [0.0, 0.0]]), 3.0, epsilon = 1e-4);
        // u = y f, v = −y² f'/2 with f = 1.165, f' = 0.8, f'' = 1
        assert_relative_eq!(
            slope(&|y| [[0.8 * y, 1.165], [-0.5 * y * y, -0.8 * y]]),
            6.0,
            epsilon = 1e-4
        );
    }

    #[test]
    fn boundary_gradients_use_second_order_one_sided_stencils() {
        let model = WaleModel::<f64>::new();
        let mut velocity_u = Array2::zeros([5, 5]);
        let mut velocity_v = Array2::zeros([5, 5]);

        for i in 0..5 {
            for j in 0..5 {
                let x = i as f64 * 0.25;
                let y = j as f64 * 0.25;
                velocity_u[[i, j]] = x * x + 2.0 * y;
                velocity_v[[i, j]] = 3.0 * x + y * y;
            }
        }

        let (du_dx_left, du_dy_bottom, dv_dx_left, dv_dy_bottom) = model
            .velocity_gradients(&velocity_u, &velocity_v, 0, 0, 0.25, 0.25)
            .expect("invariant: valid WALE gradient test grid");
        assert_relative_eq!(du_dx_left, 0.0, epsilon = 1.0e-12);
        assert_relative_eq!(du_dy_bottom, 2.0, epsilon = 1.0e-12);
        assert_relative_eq!(dv_dx_left, 3.0, epsilon = 1.0e-12);
        assert_relative_eq!(dv_dy_bottom, 0.0, epsilon = 1.0e-12);

        let (du_dx_right, _, _, dv_dy_top) = model
            .velocity_gradients(&velocity_u, &velocity_v, 4, 4, 0.25, 0.25)
            .expect("invariant: valid WALE gradient test grid");
        assert_relative_eq!(du_dx_right, 2.0, epsilon = 1.0e-12);
        assert_relative_eq!(dv_dy_top, 2.0, epsilon = 1.0e-12);
    }

    #[test]
    fn mismatched_velocity_component_shapes_are_rejected() {
        let model = WaleModel::<f64>::new();
        let velocity_u = Array2::zeros([5, 5]);
        let velocity_v = Array2::zeros([4, 5]);

        let error = model
            .sgs_viscosity(&velocity_u, &velocity_v, 2, 2, 0.1, 0.1, 0.1)
            .expect_err("mismatched WALE velocity fields must be rejected");

        assert!(
            matches!(error, Error::InvalidInput(message) if message.contains("shape mismatch"))
        );
    }
}
