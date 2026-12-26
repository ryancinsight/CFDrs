//! Update and trait-impl methods for `SpalartAllmaras`.

use super::SpalartAllmaras;
use super::wall_distance::wall_distance_field_2d;
use aequitas::systems::si::quantities::KinematicViscosity;
use cfd_core::{error::Result, physics::constants::mathematical::numeric::TWO};
use eunomia::RealField;
use leto::geometry::Vector2;
use tracing::instrument;

impl<T: RealField> SpalartAllmaras<T> {
    /// Update modified turbulent viscosity field with explicit wall distances
    ///
    /// This method allows providing custom wall distances (e.g., for DES where d is replaced by min(d, Cdes*Delta))
    #[instrument(skip(
        self,
        nu_tilde,
        velocity,
        molecular_viscosity,
        wall_distances,
        dx,
        dy,
        dt
    ))]
    pub fn update_with_distance(
        &self,
        nu_tilde: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: T,
        wall_distances: &[T],
        dx: T,
        dy: T,
        dt: T,
    ) -> Result<()> {
        // Temporary storage for new values
        let mut nu_new = vec![T::ZERO; nu_tilde.len()];
        let two = T::from_f64(TWO);

        for j in 1..self.ny - 1 {
            for i in 1..self.nx - 1 {
                let idx = j * self.nx + i;

                // Compute velocity gradients
                let du_dx = (velocity[idx + 1][0] - velocity[idx - 1][0]) / (two * dx);
                let du_dy = (velocity[idx + self.nx][0] - velocity[idx - self.nx][0]) / (two * dy);
                let dv_dx = (velocity[idx + 1][1] - velocity[idx - 1][1]) / (two * dx);
                let dv_dy = (velocity[idx + self.nx][1] - velocity[idx - self.nx][1]) / (two * dy);

                let velocity_gradient = [[du_dx, du_dy], [dv_dx, dv_dy]];

                // Calculate vorticity
                let vorticity = self.vorticity_magnitude(&velocity_gradient);

                // Calculate modified vorticity
                let s_tilde = self.modified_vorticity(
                    vorticity,
                    nu_tilde[idx],
                    molecular_viscosity,
                    wall_distances[idx],
                );

                // Production term
                let production = self.production(nu_tilde[idx], s_tilde);

                // Wall destruction function
                let fw =
                    self.wall_destruction_function(nu_tilde[idx], s_tilde, wall_distances[idx]);

                // Destruction term
                let destruction = self.destruction(nu_tilde[idx], wall_distances[idx], fw);

                // Diffusion term: (1/σ)∇·[(ν+ν̃)∇ν̃]
                let nu_total_e = molecular_viscosity + nu_tilde[idx + 1];
                let nu_total_w = molecular_viscosity + nu_tilde[idx - 1];
                let nu_total_n = molecular_viscosity + nu_tilde[idx + self.nx];
                let nu_total_s = molecular_viscosity + nu_tilde[idx - self.nx];

                let dnu_dx_e = (nu_tilde[idx + 1] - nu_tilde[idx]) / dx;
                let dnu_dx_w = (nu_tilde[idx] - nu_tilde[idx - 1]) / dx;
                let dnu_dy_n = (nu_tilde[idx + self.nx] - nu_tilde[idx]) / dy;
                let dnu_dy_s = (nu_tilde[idx] - nu_tilde[idx - self.nx]) / dy;

                let diffusion_x = (nu_total_e * dnu_dx_e - nu_total_w * dnu_dx_w) / dx;
                let diffusion_y = (nu_total_n * dnu_dy_n - nu_total_s * dnu_dy_s) / dy;
                let diffusion = (diffusion_x + diffusion_y) / self.sigma;

                // Cross-diffusion term: (Cb2/σ)|∇ν̃|²
                let dnu_dx = (nu_tilde[idx + 1] - nu_tilde[idx - 1]) / (two * dx);
                let dnu_dy = (nu_tilde[idx + self.nx] - nu_tilde[idx - self.nx]) / (two * dy);
                let grad_nu_sq = dnu_dx * dnu_dx + dnu_dy * dnu_dy;
                let cross_diffusion = (self.cb2 / self.sigma) * grad_nu_sq;

                // Trip term (zero for fully turbulent)
                let trip = self.trip_term(nu_tilde[idx], wall_distances[idx]);

                // Explicit time integration
                nu_new[idx] = nu_tilde[idx]
                    + dt * (production - destruction + diffusion + cross_diffusion + trip);

                // Ensure positive values
                nu_new[idx] = nu_new[idx].max_scalar(T::ZERO);
            }
        }

        // Update field with efficient slice copy
        nu_tilde.copy_from_slice(&nu_new);

        // Apply boundary conditions
        self.apply_boundary_conditions(nu_tilde);

        Ok(())
    }

    /// Update modified turbulent viscosity field
    ///
    /// Solves: ∂ν̃/∂t = P - D + (1/σ)∇·[(ν+ν̃)∇ν̃] + (Cb2/σ)|∇ν̃|²
    #[instrument(skip(self, nu_tilde, velocity, molecular_viscosity, dx, dy, dt))]
    pub fn update(
        &self,
        nu_tilde: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: T,
        dx: T,
        dy: T,
        dt: T,
    ) -> Result<()> {
        // Calculate wall distances
        let wall_distances = wall_distance_field_2d(self.nx, self.ny, dx, dy);

        // Update with calculated wall distances
        self.update_with_distance(
            nu_tilde,
            velocity,
            molecular_viscosity,
            &wall_distances,
            dx,
            dy,
            dt,
        )
    }
}

// Implement TurbulenceModel trait for Spalart-Allmaras
impl<T: RealField> crate::physics::turbulence::TurbulenceModel<T> for SpalartAllmaras<T> {
    /// `ν_t = ν̃ f_v1(ν̃/ν)`. `k` is not used; `epsilon_or_omega` is ν̃.
    fn turbulent_viscosity(
        &self,
        _k: T,
        epsilon_or_omega: T,
        molecular_viscosity: KinematicViscosity<T>,
    ) -> KinematicViscosity<T> {
        KinematicViscosity::from_base(
            self.eddy_viscosity(epsilon_or_omega, molecular_viscosity.into_base()),
        )
    }

    fn production_term(
        &self,
        velocity_gradient: &[[T; 2]; 2],
        _turbulent_viscosity: KinematicViscosity<T>,
        turbulence_variable: T,
        wall_distance: T,
        molecular_viscosity: KinematicViscosity<T>,
    ) -> T {
        // For SA model, production is calculated as P = Cb1 * S̃ * ν̃
        // turbulence_variable corresponds to ν̃ (nu_tilde)
        let nu_tilde = turbulence_variable;
        let vorticity = self.vorticity_magnitude(velocity_gradient);

        let s_tilde = self.modified_vorticity(
            vorticity,
            nu_tilde,
            molecular_viscosity.into_base(),
            wall_distance,
        );

        self.cb1 * s_tilde * nu_tilde
    }

    /// Destruction `C_w1 f_w (ν̃/d)²` at `f_w = 1`, its value in the log layer.
    ///
    /// `f_w` depends on the vorticity, which this method does not receive. Use
    /// [`SpalartAllmaras::destruction`] with the actual `f_w` elsewhere.
    fn dissipation_term(&self, nu_tilde: T, wall_distance: T) -> T {
        use crate::physics::turbulence::constants::EPSILON_MIN;
        let wall_distance = wall_distance.max_scalar(T::from_f64(EPSILON_MIN));
        let ratio = nu_tilde / wall_distance;
        self.cw1 * ratio * ratio
    }

    fn update(
        &mut self,
        k: &mut [T],
        epsilon_or_omega: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        // For SA model, k is not used, epsilon_or_omega represents ν̃ (modified viscosity)
        // Update the SA transport equation
        SpalartAllmaras::update(
            self,
            epsilon_or_omega,
            velocity,
            molecular_viscosity.into_base(),
            dx,
            dy,
            dt,
        )?;

        // k is not updated in SA model (single equation model)
        // Set k to zero or some reference value if needed
        for k_val in k.iter_mut() {
            *k_val = T::ZERO;
        }

        Ok(())
    }

    fn name(&self) -> &'static str {
        "Spalart-Allmaras"
    }

    fn is_valid_for_reynolds(&self, reynolds: T) -> bool {
        // SA model is valid for moderate to high Reynolds numbers
        reynolds > T::from_f64(1e4)
    }
}
