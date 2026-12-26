//! Dissipation and turbulent transport terms for the RSTM.
//!
//! ### Dissipation Tensor ε_ij
//!
//! The time step uses the isotropic closure `ε_ij = (2/3) ε δ_ij` with the transported
//! `ε`, for which the pressure-strain models are calibrated. [`dissipation_tensor`]
//! reads the components stored in [`ReynoldsStressTensor`] when they are populated; the
//! time step keeps them equal to the closure.
//!
//! ### Turbulent Transport T_ij (Daly & Harlow, 1970)
//!
//! ```text
//! T_ij = ∂/∂x_l [ C_s (k/ε) R_lm ∂R_ij/∂x_m ],    C_s = 0.22
//! ```
//!
//! [`turbulent_diffusivity`] is the tensor `C_s (k/ε) R_lm`. The time step evaluates the
//! flux at the faces of the control volumes and takes the difference, so the transport
//! conserves `∫R_ij`. The dissipation rate has the same transport with `C_ε = 0.15`
//! (Hanjalić & Launder, 1972).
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

use super::tensor::ReynoldsStressTensor;
use eunomia::RealField;

fn c<T: RealField + Copy>(v: f64) -> T {
    T::from_f64(v)
}

/// Compute the dissipation tensor component `ε_ij` at grid point `(x, y)`.
///
/// Uses the stored anisotropic components when available and otherwise applies
/// the isotropic closure.
#[inline]
pub fn dissipation_tensor<T: RealField + Copy>(
    rs: &ReynoldsStressTensor<T>,
    i: usize,
    j: usize,
    x: usize,
    y: usize,
) -> T {
    if let (Some(eps_xx), Some(eps_xy), Some(eps_yy)) =
        (&rs.epsilon_xx, &rs.epsilon_xy, &rs.epsilon_yy)
    {
        match (i, j) {
            (0, 0) => eps_xx[[x, y]],
            (0, 1) | (1, 0) => eps_xy[[x, y]],
            (1, 1) => eps_yy[[x, y]],
            _ => T::ZERO,
        }
    } else {
        let epsilon = rs.epsilon[[x, y]];
        match (i, j) {
            (0, 0) | (1, 1) => c::<T>(2.0 / 3.0) * epsilon,
            _ => T::ZERO,
        }
    }
}

/// Diffusivity `C (k/ε) R_lm` of the gradient-diffusion model of Daly & Harlow (1970), in
/// m²/s, as `[D_xx, D_xy, D_yy]`. It is zero where `k` or `ε` is.
#[inline]
pub fn turbulent_diffusivity<T: RealField>(
    coefficient: T,
    k: T,
    epsilon: T,
    stress: [T; 3],
) -> [T; 3] {
    let quotient = coefficient * k / epsilon;
    // A value that is not a number stays one.
    let scale = if k <= T::ZERO || epsilon <= T::ZERO {
        T::ZERO
    } else {
        quotient
    };
    stress.map(|stress| scale * stress)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::turbulence::reynolds_stress::model::ReynoldsStressModel;
    use eunomia::assert_relative_eq;
    use leto::Array2;

    #[test]
    fn dissipation_tensor_prefers_anisotropic_components_when_available() {
        let model = ReynoldsStressModel::<f64>::new(2, 2);
        let mut tensor = model.initialize_reynolds_stresses(0.3, 0.1);

        tensor.epsilon_xx = Some(Array2::from_elem([2, 2], 1.23));
        tensor.epsilon_xy = Some(Array2::from_elem([2, 2], 0.45));
        tensor.epsilon_yy = Some(Array2::from_elem([2, 2], 2.34));

        assert_relative_eq!(
            dissipation_tensor(&tensor, 0, 0, 1, 1),
            1.23,
            epsilon = 1e-15
        );
        assert_relative_eq!(
            dissipation_tensor(&tensor, 0, 1, 1, 1),
            0.45,
            epsilon = 1e-15
        );
        assert_relative_eq!(
            dissipation_tensor(&tensor, 1, 1, 1, 1),
            2.34,
            epsilon = 1e-15
        );
    }

    #[test]
    fn turbulent_diffusivity_is_proportional_to_the_stress() {
        let stress = [1.2, -0.3, 0.6];
        let diffusivity = turbulent_diffusivity(0.22, 1.5, 0.4, stress);
        for (value, stress) in diffusivity.into_iter().zip(stress) {
            assert_relative_eq!(value, 0.22 * 1.5 / 0.4 * stress, epsilon = 1e-15);
        }
        assert_eq!(turbulent_diffusivity(0.22, 0.0, 0.0, [0.0; 3]), [0.0; 3]);
    }
}
