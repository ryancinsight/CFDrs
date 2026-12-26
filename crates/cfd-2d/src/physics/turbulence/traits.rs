//! Turbulence model trait definitions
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

use aequitas::systems::si::quantities::KinematicViscosity;
use eunomia::RealField;
use leto::{Array2, geometry::Vector2};

/// Trait for RANS turbulence models (k-ε, k-ω, SA)
///
/// # Units
///
/// The transport equations are those of constant-density flow divided by the
/// density. No density enters a model. Every viscosity is a
/// [`KinematicViscosity`], in and out, so a dynamic viscosity in `Pa·s` does not
/// compile. A momentum equation in conservative form multiplies `ν_t` by the
/// density once.
pub trait TurbulenceModel<T: RealField> {
    /// Turbulent kinematic viscosity `ν_t`
    ///
    /// # Arguments
    /// * `k` - Turbulent kinetic energy [m²/s²]
    /// * `epsilon_or_omega` - Dissipation rate ε [m²/s³], specific dissipation
    ///   rate ω [1/s], or modified viscosity ν̃ [m²/s] for Spalart-Allmaras
    /// * `molecular_viscosity` - Molecular viscosity ν (needed for SA)
    fn turbulent_viscosity(
        &self,
        k: T,
        epsilon_or_omega: T,
        molecular_viscosity: KinematicViscosity<T>,
    ) -> KinematicViscosity<T>;

    /// Turbulent kinematic viscosity with the strain-rate limiter of the SST model
    ///
    /// `ν_t = a₁k / max(a₁ω, S F₂)`. Models without a limiter return
    /// [`Self::turbulent_viscosity`].
    ///
    /// # Arguments
    /// * `k` - Turbulent kinetic energy
    /// * `omega` - Specific dissipation rate
    /// * `molecular_viscosity` - Molecular viscosity ν
    /// * `strain_rate_magnitude` - Magnitude of strain rate tensor S = sqrt(2*Sij*Sij)
    /// * `f2` - Blending function F2 value (1 near walls, 0 in freestream)
    fn turbulent_viscosity_with_limiter(
        &self,
        k: T,
        omega: T,
        molecular_viscosity: KinematicViscosity<T>,
        strain_rate_magnitude: T,
        f2: T,
    ) -> KinematicViscosity<T> {
        // Default implementation without limiter (for k-ε and SA models)
        // Parameters intentionally unused in default implementation
        let _ = (strain_rate_magnitude, f2);
        self.turbulent_viscosity(k, omega, molecular_viscosity)
    }

    /// Production of the primary turbulence variable, per unit mass
    ///
    /// # Arguments
    /// * `velocity_gradient` - Gradient of the velocity field
    /// * `turbulent_viscosity` - Eddy viscosity νt
    /// * `turbulence_variable` - Primary turbulence variable (e.g., k for k-ε/k-ω, ν̃ for SA)
    /// * `wall_distance` - Distance to nearest wall (needed for SA)
    /// * `molecular_viscosity` - Molecular viscosity ν (needed for SA)
    fn production_term(
        &self,
        velocity_gradient: &[[T; 2]; 2],
        turbulent_viscosity: KinematicViscosity<T>,
        turbulence_variable: T,
        wall_distance: T,
        molecular_viscosity: KinematicViscosity<T>,
    ) -> T;

    /// Calculate dissipation/destruction term
    fn dissipation_term(&self, k: T, epsilon_or_omega: T) -> T;

    /// Advance the turbulence quantities by `dt`
    ///
    /// The quantities are convected by the velocity, diffused and produced as in the
    /// transport equations of the model. The step is explicit, and an interval longer
    /// than its stability limit is divided into sub-steps. For a steady solution on
    /// thin cells that can be many.
    ///
    /// # Errors
    /// Rejects a spacing that is not positive and finite, a time step that is negative
    /// or not finite, one of more than a million sub-steps, and a velocity or fields
    /// that are not finite. The fields are unchanged then. An error is also returned if a
    /// boundary condition gives a value that is not finite, or if a value overflows during
    /// a step, which extreme states can reach in single precision. The fields are not
    /// usable then.
    ///
    /// # Arguments
    /// * `k`, `epsilon_or_omega` - Fields to advance, `j * nx + i`
    /// * `velocity` - Velocity at the same nodes
    /// * `molecular_viscosity` - Molecular viscosity ν
    /// * `dt` - Time interval
    /// * `dx`, `dy` - Grid spacing
    fn update(
        &mut self,
        k: &mut [T],
        epsilon_or_omega: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        dx: T,
        dy: T,
    ) -> cfd_core::error::Result<()>;

    /// Get model name
    fn name(&self) -> &str;

    /// Check if model is valid for given Reynolds number
    fn is_valid_for_reynolds(&self, reynolds: T) -> bool;
}

/// Trait for LES/DES turbulence models (Smagorinsky LES, Detached Eddy Simulation)
///
/// Every viscosity in this trait is kinematic [m²/s], in and out. A momentum
/// equation in conservative form multiplies the result by the density.
pub trait LESTurbulenceModel {
    /// Update turbulence model with flow field data
    ///
    /// # Arguments
    /// * `velocity_u` - x-velocity field
    /// * `velocity_v` - y-velocity field
    /// * `pressure` - pressure field
    /// * `density` - fluid density
    /// * `viscosity` - molecular kinematic viscosity ν [m²/s]
    /// * `dt` - time step
    /// * `dx`, `dy` - grid spacing
    fn update(
        &mut self,
        velocity_u: &Array2<f64>,
        velocity_v: &Array2<f64>,
        pressure: &Array2<f64>,
        density: f64,
        viscosity: f64,
        dt: f64,
        dx: f64,
        dy: f64,
    ) -> cfd_core::error::Result<()>;

    /// Get the total kinematic viscosity ν + ν_t [m²/s] at a grid point
    fn get_viscosity(&self, i: usize, j: usize) -> f64;

    /// Get the turbulent kinematic viscosity field ν_t [m²/s], without the
    /// molecular part
    fn get_turbulent_viscosity_field(&self) -> &Array2<f64>;

    /// Get turbulent kinetic energy at a grid point.
    fn get_turbulent_kinetic_energy(&self, i: usize, j: usize) -> f64;

    /// Get dissipation rate at a grid point
    fn get_dissipation_rate(&self, i: usize, j: usize) -> f64;

    /// Update boundary conditions
    fn boundary_condition_update(
        &mut self,
        boundary_manager: &super::boundary_conditions::TurbulenceBoundaryManager<f64>,
    ) -> cfd_core::error::Result<()>;

    /// Get model name
    fn get_model_name(&self) -> &str;

    /// Get model constants as (name, value) pairs
    fn get_model_constants(&self) -> Vec<(&str, f64)>;
}
