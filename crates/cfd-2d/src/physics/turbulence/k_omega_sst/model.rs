//! k-ω SST model struct and `TurbulenceModel` trait implementation.
//!
//! # Turbulent Viscosity (Bradshaw Assumption)
//!
//! The SST eddy viscosity is computed with a limiter to ensure the
//! Bradshaw assumption holds in the logarithmic layer:
//!
//! ```text
//! ν_t = a₁ k / max(a₁ ω, S F₂)
//! ```
//!
//! This bounds `τ / ρk ≤ a₁` in the logarithmic and wake regions,
//! preventing overshoot of the Reynolds shear stress.
//!
//! # References
//! - Menter, F.R. (1994). AIAA Journal, 32(8), 1598-1605.
//! - Menter, F.R., Kuntz, M. & Langtry, R. (2003). Turbulence,
//!   Heat and Mass Transfer 4:625-632.

use super::blending::{blend_coefficient, blending_functions_at, cross_diffusion};
use super::limiter::limit_production;
use super::wall::wall_specific_dissipation;
use crate::physics::turbulence::constants::{
    K_MIN, OMEGA_MIN, SST_ALPHA_1, SST_BETA_1, SST_BETA_2, SST_BETA_STAR, SST_GAMMA_1, SST_GAMMA_2,
    SST_SIGMA_K1, SST_SIGMA_K2, SST_SIGMA_OMEGA1, SST_SIGMA_OMEGA2,
};
use crate::physics::turbulence::traits::TurbulenceModel;
use aequitas::systems::si::quantities::KinematicViscosity;
use cfd_core::error::{Error, Result};
use eunomia::{NumericElement, RealField};
use leto::geometry::Vector2;

/// k-ω SST (Shear Stress Transport) turbulence model.
///
/// Combines the robust near-wall k-ω model with the freestream-independent
/// k-ε model through blending functions F1 and F2 (Menter 1994). The constants
/// and limiters are those of the 2003 version (Menter, Kuntz & Langtry 2003).
///
/// # Geometry
///
/// The grid is a plane channel: the rows `j = 0` and `j = ny − 1` lie on walls,
/// and the wall distance is the distance to the nearer of them. The columns
/// `i = 0` and `i = nx − 1` are left to the caller.
pub struct KOmegaSSTModel<T: RealField> {
    /// Grid x-dimension.
    nx: usize,
    /// Grid y-dimension.
    ny: usize,
    /// Blending function F2 values (flat, `nx * ny`).
    f2: Vec<T>,
    /// `k` before the step.
    k_previous: Vec<T>,
    /// `ω` before the step.
    omega_previous: Vec<T>,
}

/// `|S|² = 2 S_ij S_ij`.
#[inline]
fn strain_rate_squared<T: RealField>(gradient: &[[T; 2]; 2]) -> T {
    let two = T::from_f64(2.0);
    let shear = gradient[0][1] + gradient[1][0];
    two * (gradient[0][0] * gradient[0][0] + gradient[1][1] * gradient[1][1]) + shear * shear
}

/// `k/ν_t = max(ω, S F₂/a₁)`, the inverse time scale of the limited viscosity.
#[inline]
fn inverse_time_scale<T: RealField>(omega: T, strain_rate_magnitude: T, f2: T) -> T {
    omega
        .max_scalar(strain_rate_magnitude * f2 * T::from_f64(1.0 / SST_ALPHA_1))
        .max_scalar(T::from_f64(OMEGA_MIN))
}

impl<T: RealField> KOmegaSSTModel<T> {
    /// Create a new k-ω SST model for a grid of dimension `nx × ny`.
    ///
    /// # Panics
    /// Panics if `nx == 0` or `ny == 0` (see [`Self::try_new`]).
    #[must_use]
    pub fn new(nx: usize, ny: usize) -> Self {
        Self::try_new(nx, ny).unwrap_or_else(|error| {
            panic!("KOmegaSSTModel::new called with invalid grid: {error}");
        })
    }

    /// Create a new k-ω SST model with grid-dimension validation.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `nx == 0` or `ny == 0`.
    pub fn try_new(nx: usize, ny: usize) -> Result<Self> {
        if nx == 0 {
            return Err(Error::InvalidConfiguration(
                "KOmegaSSTModel::try_new: nx (number of x cells) must be at least 1".to_string(),
            ));
        }
        if ny == 0 {
            return Err(Error::InvalidConfiguration(
                "KOmegaSSTModel::try_new: ny (number of y cells) must be at least 1".to_string(),
            ));
        }
        let size = nx * ny;
        Ok(Self {
            nx,
            ny,
            f2: vec![T::ZERO; size],
            k_previous: vec![T::ZERO; size],
            omega_previous: vec![T::ZERO; size],
        })
    }

    /// Limited eddy viscosity `ν_t = a₁k / max(a₁ω, S F₂)` at node `(i, j)`.
    ///
    /// This is the viscosity for the momentum equation. `F₂` is that of the last
    /// [`TurbulenceModel::update`]; before the first one it is zero and the limiter
    /// is inactive. The strain rate uses central differences, one-sided on the edge
    /// of the grid.
    ///
    /// # Arguments
    /// * `k`, `omega`, `velocity` - Fields, `j * nx + i`
    /// * `i`, `j` - Node
    /// * `dx`, `dy` - Grid spacing
    pub fn eddy_viscosity_at(
        &self,
        k: &[T],
        omega: &[T],
        velocity: &[Vector2<T>],
        i: usize,
        j: usize,
        dx: T,
        dy: T,
    ) -> KinematicViscosity<T> {
        let node = |i: usize, j: usize| j * self.nx + i;
        let (west, east) = (i.saturating_sub(1), (i + 1).min(self.nx - 1));
        let (south, north) = (j.saturating_sub(1), (j + 1).min(self.ny - 1));
        let slope = |from: usize, to: usize, component: usize, steps: usize, spacing: T| {
            if steps == 0 {
                T::ZERO
            } else {
                (velocity[to][component] - velocity[from][component])
                    / (T::from_f64(steps as f64) * spacing)
            }
        };
        let gradient = [0, 1].map(|component| {
            [
                slope(node(west, j), node(east, j), component, east - west, dx),
                slope(node(i, south), node(i, north), component, north - south, dy),
            ]
        });
        let strain_rate = <T as NumericElement>::sqrt(strain_rate_squared(&gradient));
        let idx = node(i, j);
        KinematicViscosity::from_base(
            k[idx] / inverse_time_scale(omega[idx], strain_rate, self.f2[idx]),
        )
    }

    /// Apply positivity everywhere, and `k = 0` and Menter's ω on the two walls.
    fn apply_boundary_conditions(
        &self,
        k: &mut [T],
        omega: &mut [T],
        molecular_viscosity: KinematicViscosity<T>,
        dy: T,
    ) {
        let k_min = T::from_f64(K_MIN);
        let omega_min = T::from_f64(OMEGA_MIN);

        for value in k.iter_mut() {
            *value = value.max_scalar(k_min);
        }
        for value in omega.iter_mut() {
            *value = value.max_scalar(omega_min);
        }

        let omega_wall = wall_specific_dissipation(molecular_viscosity, dy);
        for row in [0, self.ny - 1] {
            let wall = row * self.nx..(row + 1) * self.nx;
            k[wall.clone()].fill(T::ZERO);
            omega[wall].fill(omega_wall);
        }
    }
}

impl<T: RealField> TurbulenceModel<T> for KOmegaSSTModel<T> {
    /// `ν_t = k/ω`, the SST viscosity where its limiter is inactive.
    fn turbulent_viscosity(
        &self,
        k: T,
        omega: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> KinematicViscosity<T> {
        KinematicViscosity::from_base(k / omega.max_scalar(T::from_f64(OMEGA_MIN)))
    }

    fn turbulent_viscosity_with_limiter(
        &self,
        k: T,
        omega: T,
        _molecular_viscosity: KinematicViscosity<T>,
        strain_rate_magnitude: T,
        f2: T,
    ) -> KinematicViscosity<T> {
        KinematicViscosity::from_base(k / inverse_time_scale(omega, strain_rate_magnitude, f2))
    }

    fn production_term(
        &self,
        velocity_gradient: &[[T; 2]; 2],
        turbulent_viscosity: KinematicViscosity<T>,
        _turbulence_variable: T,
        _wall_distance: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> T {
        turbulent_viscosity.into_base() * strain_rate_squared(velocity_gradient)
    }

    fn dissipation_term(&self, k: T, omega: T) -> T {
        let beta_star = T::from_f64(SST_BETA_STAR);
        beta_star * k * omega
    }

    /// One explicit step of
    ///
    /// ```text
    /// ∂k/∂t = P̃ − β* k ω + (ν + σ_k ν_t) ∇²k
    /// ∂ω/∂t = γ P̃/ν_t − β ω² + (ν + σ_ω ν_t) ∇²ω + (1 − F₁) 2σ_ω₂ ∇k·∇ω/ω
    /// ```
    ///
    /// with `ν_t = a₁k / max(a₁ω, S F₂)` and `P̃ = min(ν_t S², 10 β* k ω)`.
    fn update(
        &mut self,
        k: &mut [T],
        omega: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        let nx = self.nx;
        let ny = self.ny;

        self.k_previous.copy_from_slice(k);
        self.omega_previous.copy_from_slice(omega);
        let k_previous = &self.k_previous;
        let omega_previous = &self.omega_previous;

        let nu = molecular_viscosity.into_base();
        let two = T::from_f64(2.0);
        let inverse_two_dx = T::ONE / (two * dx);
        let inverse_two_dy = T::ONE / (two * dy);
        let inverse_dx_sq = T::ONE / (dx * dx);
        let inverse_dy_sq = T::ONE / (dy * dy);
        let beta_star = T::from_f64(SST_BETA_STAR);
        let k_min = T::from_f64(K_MIN);
        let omega_min = T::from_f64(OMEGA_MIN);

        // Wall distance (channel geometry: walls at y=0 and y=H)
        let wall_distance = |j: usize| T::from_f64(j.min(ny - 1 - j) as f64) * dy;

        // F₂ on the edge of the grid. It does not depend on the cross-diffusion, whose
        // stencil does not fit there.
        for j in 0..ny {
            let on_wall = j == 0 || j == ny - 1;
            let step = if on_wall { 1 } else { (nx - 1).max(1) };
            for i in (0..nx).step_by(step) {
                let idx = j * nx + i;
                (_, self.f2[idx]) = blending_functions_at(
                    k_previous[idx],
                    omega_previous[idx],
                    wall_distance(j),
                    molecular_viscosity,
                    T::ZERO,
                );
            }
        }

        // Update interior points
        for j in 1..ny - 1 {
            let y = wall_distance(j);
            for i in 1..nx - 1 {
                let idx = j * nx + i;
                let k_node = k_previous[idx];
                let omega_node = omega_previous[idx];

                // Cross-diffusion keeps its sign; only F1 applies a floor to it.
                let cd_kw = cross_diffusion(k_previous, omega_previous, idx, nx, ny, dx, dy);
                let (f1, f2) =
                    blending_functions_at(k_node, omega_node, y, molecular_viscosity, cd_kw);
                self.f2[idx] = f2;

                let beta = blend_coefficient(SST_BETA_1, SST_BETA_2, f1);
                let gamma = blend_coefficient(SST_GAMMA_1, SST_GAMMA_2, f1);
                let sigma_k = blend_coefficient(SST_SIGMA_K1, SST_SIGMA_K2, f1);
                let sigma_omega = blend_coefficient(SST_SIGMA_OMEGA1, SST_SIGMA_OMEGA2, f1);

                // Velocity gradients (central differences)
                let du_dx = (velocity[idx + 1][0] - velocity[idx - 1][0]) * inverse_two_dx;
                let du_dy = (velocity[idx + nx][0] - velocity[idx - nx][0]) * inverse_two_dy;
                let dv_dx = (velocity[idx + 1][1] - velocity[idx - 1][1]) * inverse_two_dx;
                let dv_dy = (velocity[idx + nx][1] - velocity[idx - nx][1]) * inverse_two_dy;
                let strain_sq = strain_rate_squared(&[[du_dx, du_dy], [dv_dx, dv_dy]]);

                let k_over_nu_t =
                    inverse_time_scale(omega_node, <T as NumericElement>::sqrt(strain_sq), f2);
                let nu_t = k_node / k_over_nu_t;

                // Limited production per unit eddy viscosity, P̃/ν_t. It is finite
                // where k and ν_t vanish.
                let production_rate =
                    limit_production(strain_sq, k_over_nu_t, omega_node, beta_star);
                let p_k = nu_t * production_rate;

                // Effective viscosities
                let nu_eff_k = nu + nu_t * sigma_k;
                let nu_eff_omega = nu + nu_t * sigma_omega;

                // Diffusion (2nd-order central)
                let laplacian = |field: &[T]| {
                    (field[idx + 1] - two * field[idx] + field[idx - 1]) * inverse_dx_sq
                        + (field[idx + nx] - two * field[idx] + field[idx - nx]) * inverse_dy_sq
                };
                let diff_k = nu_eff_k * laplacian(k_previous);
                let diff_omega = nu_eff_omega * laplacian(omega_previous);

                let cd_term = (T::ONE - f1) * cd_kw;

                // Advance k
                let k_new = k_node + dt * (p_k - beta_star * k_node * omega_node + diff_k);
                k[idx] = k_new.max_scalar(k_min);

                // Advance ω
                let omega_new = omega_node
                    + dt * (gamma * production_rate - beta * omega_node * omega_node
                        + diff_omega
                        + cd_term);
                omega[idx] = omega_new.max_scalar(omega_min);
            }
        }

        self.apply_boundary_conditions(k, omega, molecular_viscosity, dy);
        Ok(())
    }

    fn name(&self) -> &'static str {
        "k-omega-SST"
    }

    fn is_valid_for_reynolds(&self, reynolds: T) -> bool {
        reynolds > T::ZERO
    }
}

#[cfg(test)]
mod tests {
    use super::super::blending::compute_blending_functions;
    use super::*;

    /// `update` evaluates `F₂` node by node, with a separate pass for the edge of the
    /// grid. Every node must hold the value of the whole-field evaluation.
    #[test]
    fn update_stores_f2_of_every_node() {
        let (dx, dy, nu) = (0.02, 0.01, KinematicViscosity::from_base(1e-4));
        for (nx, ny) in [(8, 9), (2, 6), (1, 5), (6, 2), (5, 1)] {
            let field = |mean: f64, amplitude: f64, step: f64| -> Vec<f64> {
                (0..nx * ny)
                    .map(|idx| mean + amplitude * (step * idx as f64).sin())
                    .collect()
            };
            let (mut k, mut omega) = (field(0.02, 0.015, 0.7), field(400.0, 250.0, 1.3));
            let wall_distance: Vec<f64> = (0..nx * ny)
                .map(|idx| (idx / nx).min(ny - 1 - idx / nx) as f64 * dy)
                .collect();
            let (mut f1, mut f2) = (vec![f64::NAN; nx * ny], vec![f64::NAN; nx * ny]);
            compute_blending_functions(
                &mut f1,
                &mut f2,
                &k,
                &omega,
                &wall_distance,
                nu,
                nx,
                ny,
                dx,
                dy,
            );

            let mut model = KOmegaSSTModel::<f64>::new(nx, ny);
            let velocity = vec![Vector2::zeros(); nx * ny];
            model
                .update(&mut k, &mut omega, &velocity, nu, 1e-4, dx, dy)
                .expect("invariant: valid SST grid");
            assert_eq!(model.f2, f2, "{nx} x {ny}");
        }
    }

    /// **Positive**: `try_new` accepts valid grid dimensions.
    #[test]
    fn k_omega_sst_try_new_accepts_valid_grid() {
        let model = KOmegaSSTModel::<f64>::try_new(8, 12).expect("valid grid must succeed");
        assert_eq!(model.nx, 8);
        assert_eq!(model.ny, 12);
        assert_eq!(model.f2.len(), 96);
    }

    /// **Adversarial**: zero `nx` is rejected.
    #[test]
    fn k_omega_sst_try_new_rejects_zero_nx() {
        match KOmegaSSTModel::<f64>::try_new(0, 10) {
            Err(e) => assert!(e.to_string().contains("nx"), "error must mention nx: {e}"),
            Ok(_) => panic!("zero nx must be rejected"),
        }
    }

    /// **Adversarial**: zero `ny` is rejected.
    #[test]
    fn k_omega_sst_try_new_rejects_zero_ny() {
        match KOmegaSSTModel::<f64>::try_new(10, 0) {
            Err(e) => assert!(e.to_string().contains("ny"), "error must mention ny: {e}"),
            Ok(_) => panic!("zero ny must be rejected"),
        }
    }

    /// **Boundary**: `new` panics on zero dims (thin wrapper contract).
    #[test]
    #[should_panic(expected = "nx")]
    fn k_omega_sst_new_panics_on_zero_nx() {
        let _ = KOmegaSSTModel::<f64>::new(0, 10);
    }
}
