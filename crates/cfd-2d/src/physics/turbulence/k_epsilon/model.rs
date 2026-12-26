//! Core k-ε turbulence model structure and solver.
//!
//! This module contains the `KEpsilonModel` struct — the primary data holder
//! and time-stepper for both the standard and realizable k-ε variants.

use super::kato_launder;
use super::realizable;
use crate::physics::turbulence::boundary_conditions::{
    TurbulenceBoundaryCondition, TurbulenceBoundaryManager,
};
use crate::physics::turbulence::constants::{
    C_MU, C1_EPSILON, C2_EPSILON, EPSILON_MIN, K_MIN, SIGMA_EPSILON, SIGMA_K,
};
use crate::physics::turbulence::traits::TurbulenceModel;
use crate::physics::turbulence::wall_functions::{WallFunction, WallTreatment};
use aequitas::systems::si::quantities::KinematicViscosity;
use cfd_core::{
    error::{Error, Result},
    physics::constants::mathematical::numeric::{ONE_HALF, TWO},
};
use eunomia::{NumericElement, RealField};
use leto::geometry::Vector2;

/// k-ε turbulence model.
///
/// Supports both the standard k-ε formulation (Launder & Spalding 1974) and the
/// Realizable k-ε variant (Shih, Zhu & Lumley 1995).
///
/// When `use_realizable` is `true`, the fixed constant C_mu = 0.09 is replaced by
/// a strain-rate-dependent formulation that prevents unphysical over-prediction of
/// turbulent viscosity in stagnation regions:
///
/// ```text
/// C_mu = 1 / (A_0 + A_s · S̃ · k / ε)
/// ```
///
/// # Reference
///
/// Shih, T.-H., Zhu, J., & Lumley, J. L. (1995). A New Reynolds Stress Algebraic
/// Equation Model. *Computers & Fluids*, 24(3), 227–238.
pub struct KEpsilonModel<T: RealField> {
    /// Grid X dimension.
    pub(crate) nx: usize,
    /// Grid Y dimension.
    pub(crate) ny: usize,
    /// Model coefficient C_μ.
    pub(crate) c_mu: T,
    /// Model coefficient C_ε1.
    pub(crate) c1_epsilon: T,
    /// Model coefficient C_ε2.
    pub(crate) c2_epsilon: T,
    /// Turbulent Prandtl number for k.
    pub(crate) sigma_k: T,
    /// Turbulent Prandtl number for ε.
    pub(crate) sigma_epsilon: T,
    /// When `true`, use the Realizable k-ε formulation (Shih et al. 1995)
    /// with a strain-rate-dependent C_mu instead of the fixed constant.
    pub(crate) use_realizable: bool,
    /// When `true`, use the Kato-Launder (1993) vorticity-strain production
    /// term P_k = ν_t · S · Ω instead of the standard P_k = ν_t · S².
    pub(crate) use_kato_launder: bool,
    /// Scratch buffer for k values at previous timestep (avoids per-update allocation).
    pub(crate) k_scratch: Vec<T>,
    /// Scratch buffer for epsilon values at previous timestep.
    pub(crate) eps_scratch: Vec<T>,
    /// Boundary condition of each side, see [`Self::set_boundaries`].
    boundaries: Vec<(String, TurbulenceBoundaryCondition<T>)>,
}

impl<T: RealField> KEpsilonModel<T> {
    /// Create a new standard k-ε model (C_mu = 0.09 fixed).
    ///
    /// # Panics
    /// Panics if `nx == 0` or `ny == 0` (see [`Self::try_new`]).
    pub fn new(nx: usize, ny: usize) -> Self {
        Self::try_new(nx, ny).unwrap_or_else(|error| {
            panic!("KEpsilonModel::new called with invalid grid: {error}");
        })
    }

    /// Create a new standard k-ε model with grid-dimension validation.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `nx == 0` or `ny == 0`.
    pub fn try_new(nx: usize, ny: usize) -> Result<Self> {
        if nx == 0 {
            return Err(Error::InvalidConfiguration(
                "KEpsilonModel::try_new: nx (number of x cells) must be at least 1".to_string(),
            ));
        }
        if ny == 0 {
            return Err(Error::InvalidConfiguration(
                "KEpsilonModel::try_new: ny (number of y cells) must be at least 1".to_string(),
            ));
        }
        let n = nx * ny;
        Ok(Self {
            nx,
            ny,
            c_mu: T::from_f64(C_MU),
            c1_epsilon: T::from_f64(C1_EPSILON),
            c2_epsilon: T::from_f64(C2_EPSILON),
            sigma_k: T::from_f64(SIGMA_K),
            sigma_epsilon: T::from_f64(SIGMA_EPSILON),
            use_realizable: false,
            use_kato_launder: false,
            k_scratch: vec![T::ZERO; n],
            eps_scratch: vec![T::ZERO; n],
            boundaries: ["west", "east", "south", "north"]
                .map(|side| {
                    let wall_treatment = WallTreatment::new(WallFunction::Standard);
                    (
                        side.to_string(),
                        TurbulenceBoundaryCondition::Wall { wall_treatment },
                    )
                })
                .into(),
        })
    }

    /// Create a new Realizable k-ε model (Shih et al. 1995).
    ///
    /// The realizable variant computes C_mu from the local strain rate,
    /// bounding it above by `1/A_0 ≈ 0.247` and reducing it in regions of
    /// strong strain to prevent unphysical turbulent viscosity.
    ///
    /// # Panics
    /// Panics if `nx == 0` or `ny == 0` (see [`Self::try_new_realizable`]).
    pub fn new_realizable(nx: usize, ny: usize) -> Self {
        Self::try_new_realizable(nx, ny).unwrap_or_else(|error| {
            panic!("KEpsilonModel::new_realizable called with invalid grid: {error}");
        })
    }

    /// Create a new Realizable k-ε model with grid-dimension validation.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `nx == 0` or `ny == 0`.
    pub fn try_new_realizable(nx: usize, ny: usize) -> Result<Self> {
        let mut model = Self::try_new(nx, ny)?;
        model.use_realizable = true;
        Ok(model)
    }

    /// Enable or disable the Realizable k-ε formulation.
    pub fn set_realizable(&mut self, enabled: bool) {
        self.use_realizable = enabled;
    }

    /// Returns whether the Realizable formulation is active.
    pub fn is_realizable(&self) -> bool {
        self.use_realizable
    }

    /// Enable or disable the Kato-Launder (1993) vorticity-strain production.
    pub fn set_kato_launder(&mut self, enabled: bool) {
        self.use_kato_launder = enabled;
    }

    /// Returns whether the Kato-Launder formulation is active.
    pub fn is_kato_launder(&self) -> bool {
        self.use_kato_launder
    }

    /// Calculate strain rate tensor magnitude |S| = √(2 S_ij S_ij).
    ///
    /// ## Theorem — Strain Rate Magnitude
    ///
    /// For the symmetric part S_ij = ½(∂u_i/∂x_j + ∂u_j/∂x_i), the
    /// Frobenius norm |S| = √(2 S_ij S_ij) is always non-negative and
    /// vanishes if and only if the flow is in rigid-body rotation.
    pub(crate) fn strain_rate(&self, velocity_gradient: &[[T; 2]; 2]) -> T {
        let mut s_ij = [[T::ZERO; 2]; 2];

        // S_ij = 0.5 * (du_i/dx_j + du_j/dx_i)
        for i in 0..2 {
            for j in 0..2 {
                s_ij[i][j] =
                    (velocity_gradient[i][j] + velocity_gradient[j][i]) * T::from_f64(ONE_HALF);
            }
        }

        // Calculate magnitude: sqrt(2 * S_ij * S_ij)
        let mut s_squared = T::ZERO;
        for i in 0..2 {
            for j in 0..2 {
                s_squared += s_ij[i][j] * s_ij[i][j];
            }
        }

        <T as NumericElement>::sqrt(T::from_f64(TWO) * s_squared)
    }

    /// Set the boundary condition of each side of the grid.
    ///
    /// The sides are called `"west"`, `"east"`, `"south"` and `"north"`. A side that
    /// is not listed keeps the values the caller stores in `k` and `ε`. A new model
    /// has a wall with the standard wall function on all four sides.
    pub fn set_boundaries(&mut self, boundaries: Vec<(String, TurbulenceBoundaryCondition<T>)>) {
        self.boundaries = boundaries;
    }

    /// Apply the conditions of [`Self::set_boundaries`] on the grid of `manager`.
    pub(crate) fn apply_boundary_conditions(
        &self,
        manager: &TurbulenceBoundaryManager<T>,
        k: &mut [T],
        epsilon: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
    ) {
        manager.apply_k_epsilon_boundaries(
            k,
            epsilon,
            velocity,
            molecular_viscosity,
            &self.boundaries,
        );
    }
}

impl<T: RealField> TurbulenceModel<T> for KEpsilonModel<T> {
    fn turbulent_viscosity(
        &self,
        k: T,
        epsilon: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> KinematicViscosity<T> {
        let eps_min = T::from_f64(EPSILON_MIN);
        KinematicViscosity::from_base(self.c_mu * k * k / epsilon.max_scalar(eps_min))
    }

    fn production_term(
        &self,
        velocity_gradient: &[[T; 2]; 2],
        turbulent_viscosity: KinematicViscosity<T>,
        _turbulence_variable: T,
        _wall_distance: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> T {
        // P_k = ν_t · |S|² where strain_rate() returns |S| = sqrt(2·S_ij·S_ij)
        // Reference: Launder & Spalding (1974), Eq. (2.5)
        let strain = self.strain_rate(velocity_gradient);
        turbulent_viscosity.into_base() * strain * strain
    }

    fn dissipation_term(&self, _k: T, epsilon: T) -> T {
        epsilon
    }

    fn update(
        &mut self,
        k: &mut [T],
        epsilon: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        // A spacing that is not positive and finite leaves the fields as they are.
        let manager = TurbulenceBoundaryManager::try_new(self.nx, self.ny, dx, dy)?;
        let nu = molecular_viscosity.into_base();
        let nx = self.nx;
        let ny = self.ny;

        // Copy previous timestep values into persistent scratch buffers
        self.k_scratch.copy_from_slice(k);
        self.eps_scratch.copy_from_slice(epsilon);

        // Hoist scalar conversions out of the inner loop.
        let two = T::from_f64(TWO);
        let two_f = T::from_f64(2.0);
        let k_min = T::from_f64(K_MIN);
        let eps_min = T::from_f64(EPSILON_MIN);

        let two_dx = two * dx;
        let two_dy = two * dy;
        let dx_sq = dx * dx;
        let dy_sq = dy * dy;

        // Update interior points
        for j in 1..ny - 1 {
            for i in 1..nx - 1 {
                let idx = j * nx + i;

                let k_prev = self.k_scratch[idx];
                let eps_prev = self.eps_scratch[idx];

                // Calculate velocity gradients
                let du_dx = (velocity[idx + 1][0] - velocity[idx - 1][0]) / two_dx;
                let du_dy = (velocity[idx + nx][0] - velocity[idx - nx][0]) / two_dy;
                let dv_dx = (velocity[idx + 1][1] - velocity[idx - 1][1]) / two_dx;
                let dv_dy = (velocity[idx + nx][1] - velocity[idx - nx][1]) / two_dy;

                let grad = [[du_dx, du_dy], [dv_dx, dv_dy]];

                // Calculate turbulent viscosity
                let nu_t = if self.use_realizable {
                    let c_mu_local = realizable::realizable_c_mu(self, &grad, k_prev, eps_prev);
                    KinematicViscosity::from_base(
                        c_mu_local * k_prev * k_prev / eps_prev.max_scalar(eps_min),
                    )
                } else {
                    self.turbulent_viscosity(k_prev, eps_prev, molecular_viscosity)
                };

                // Production term
                let p_k = if self.use_kato_launder {
                    kato_launder::kato_launder_production(&grad, nu_t.into_base())
                } else {
                    self.production_term(&grad, nu_t, k_prev, T::ZERO, molecular_viscosity)
                };

                // Diffusion terms
                let nu_t = nu_t.into_base();
                let nu_eff_k = nu + nu_t / self.sigma_k;
                let nu_eff_eps = nu + nu_t / self.sigma_epsilon;

                // k equation diffusion
                let diff_k_x =
                    (self.k_scratch[idx + 1] - two_f * k_prev + self.k_scratch[idx - 1]) / dx_sq;
                let diff_k_y =
                    (self.k_scratch[idx + nx] - two_f * k_prev + self.k_scratch[idx - nx]) / dy_sq;
                let diff_k = nu_eff_k * (diff_k_x + diff_k_y);

                // epsilon equation diffusion
                let diff_eps_x = (self.eps_scratch[idx + 1] - two_f * eps_prev
                    + self.eps_scratch[idx - 1])
                    / dx_sq;
                let diff_eps_y = (self.eps_scratch[idx + nx] - two_f * eps_prev
                    + self.eps_scratch[idx - nx])
                    / dy_sq;
                let diff_eps = nu_eff_eps * (diff_eps_x + diff_eps_y);

                // Update k with realizability constraints
                let k_new = k_prev + dt * (p_k - eps_prev + diff_k);
                k[idx] = k_new.max_scalar(k_min);

                // Update epsilon with realizability constraints
                let k_denom = k_prev.max_scalar(eps_min);
                let eps_source = self.c1_epsilon * eps_prev / k_denom * p_k;
                let eps_sink = self.c2_epsilon * eps_prev * eps_prev / k_denom;
                let eps_new = eps_prev + dt * (eps_source - eps_sink + diff_eps);
                epsilon[idx] = eps_new.max_scalar(eps_min);
            }
        }

        // Apply boundary conditions
        self.apply_boundary_conditions(&manager, k, epsilon, velocity, molecular_viscosity);

        Ok(())
    }

    fn name(&self) -> &'static str {
        "k-epsilon"
    }

    fn is_valid_for_reynolds(&self, reynolds: T) -> bool {
        reynolds > T::from_f64(1e4)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **Positive**: `try_new` accepts valid grid dimensions.
    #[test]
    fn k_epsilon_try_new_accepts_valid_grid() {
        let model = KEpsilonModel::<f64>::try_new(8, 12).expect("valid grid must succeed");
        assert_eq!(model.nx, 8);
        assert_eq!(model.ny, 12);
        assert_eq!(model.k_scratch.len(), 96);
        assert_eq!(model.eps_scratch.len(), 96);
        assert!(!model.use_realizable);
    }

    /// **Positive**: `try_new_realizable` accepts valid grid dimensions
    /// and enables the realizable flag.
    #[test]
    fn k_epsilon_try_new_realizable_accepts_valid_grid() {
        let model =
            KEpsilonModel::<f64>::try_new_realizable(8, 12).expect("valid grid must succeed");
        assert!(model.use_realizable);
    }

    /// **Adversarial**: zero `nx` is rejected.
    #[test]
    fn k_epsilon_try_new_rejects_zero_nx() {
        match KEpsilonModel::<f64>::try_new(0, 10) {
            Err(e) => assert!(e.to_string().contains("nx"), "error must mention nx: {e}"),
            Ok(_) => panic!("zero nx must be rejected"),
        }
    }

    /// **Adversarial**: zero `ny` is rejected.
    #[test]
    fn k_epsilon_try_new_rejects_zero_ny() {
        match KEpsilonModel::<f64>::try_new(10, 0) {
            Err(e) => assert!(e.to_string().contains("ny"), "error must mention ny: {e}"),
            Ok(_) => panic!("zero ny must be rejected"),
        }
    }

    /// **Boundary**: `new` panics on zero dims (thin wrapper contract).
    #[test]
    #[should_panic(expected = "nx")]
    fn k_epsilon_new_panics_on_zero_nx() {
        let _ = KEpsilonModel::<f64>::new(0, 10);
    }

    /// **Boundary**: `new_realizable` panics on zero dims (thin wrapper contract).
    #[test]
    #[should_panic(expected = "ny")]
    fn k_epsilon_new_realizable_panics_on_zero_ny() {
        let _ = KEpsilonModel::<f64>::new_realizable(10, 0);
    }
}
