//! Wall-specific boundary condition implementations for turbulence models.
//!
//! Provides wall boundary conditions for k-ε, k-ω SST, and Spalart-Allmaras models.

use super::manager::{TurbulenceBoundaryCondition, TurbulenceBoundaryManager};
use crate::physics::turbulence::constants::{C_MU, EPSILON_MIN};
use crate::physics::turbulence::k_omega_sst::wall_specific_dissipation;
use crate::physics::turbulence::scalar_transport::larger;
use crate::physics::turbulence::wall_functions::WallFunction;
use aequitas::systems::si::quantities::KinematicViscosity;
use eunomia::RealField;
use leto::geometry::Vector2;

impl<T: RealField> TurbulenceBoundaryManager<T> {
    /// Apply wall boundaries for k-ε model
    pub(super) fn apply_wall_boundaries_k_epsilon(
        &self,
        k: &mut [T],
        epsilon: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        boundaries: &[(String, TurbulenceBoundaryCondition<T>)],
    ) {
        let eps_min = T::from_f64(EPSILON_MIN);
        let c_mu = T::from_f64(C_MU);

        for (name, bc) in boundaries {
            let TurbulenceBoundaryCondition::Wall { wall_treatment } = bc else {
                continue;
            };
            let Some(side) = self.side(name) else {
                continue;
            };
            let resolves_sublayer = matches!(
                wall_treatment.wall_function_type(),
                WallFunction::LowReynolds
            );
            for node in 0..side.count {
                let idx = side.first + node * side.stride;
                let u_tau = if resolves_sublayer {
                    T::ZERO
                } else {
                    wall_treatment.friction_velocity(
                        velocity[idx][side.tangential],
                        side.centre_distance,
                        T::ONE,
                        molecular_viscosity.into_base(),
                    )
                };
                k[idx] = wall_treatment.wall_k(u_tau, c_mu);
                epsilon[idx] = larger(
                    eps_min,
                    wall_treatment.wall_epsilon(u_tau, side.centre_distance),
                );
            }
        }
    }

    /// Apply wall boundaries for k-ω SST model
    pub(super) fn apply_wall_boundaries_k_omega(
        &self,
        k: &mut [T],
        omega: &mut [T],
        molecular_viscosity: KinematicViscosity<T>,
        boundaries: &[(String, TurbulenceBoundaryCondition<T>)],
    ) {
        for (name, bc) in boundaries {
            if let TurbulenceBoundaryCondition::Wall { .. } = bc
                && let Some(side) = self.side(name)
            {
                let omega_wall =
                    wall_specific_dissipation(molecular_viscosity, side.centre_distance);
                for node in 0..side.count {
                    let idx = side.first + node * side.stride;
                    k[idx] = T::ZERO;
                    omega[idx] = omega_wall;
                }
            }
        }
    }

    /// Apply wall boundaries for Spalart-Allmaras model
    pub(super) fn apply_wall_boundaries_sa(
        &self,
        nu_tilde: &mut [T],
        boundaries: &[(String, TurbulenceBoundaryCondition<T>)],
    ) {
        for (name, bc) in boundaries {
            if let TurbulenceBoundaryCondition::Wall { .. } = bc {
                match name.as_str() {
                    "west" => {
                        for j in 0..self.ny {
                            nu_tilde[j * self.nx] = T::ZERO;
                        }
                    }
                    "east" => {
                        for j in 0..self.ny {
                            nu_tilde[j * self.nx + (self.nx - 1)] = T::ZERO;
                        }
                    }
                    "south" => {
                        for i in 0..self.nx {
                            nu_tilde[i] = T::ZERO;
                        }
                    }
                    "north" => {
                        let base_idx = (self.ny - 1) * self.nx;
                        for i in 0..self.nx {
                            nu_tilde[base_idx + i] = T::ZERO;
                        }
                    }
                    _ => {}
                }
            }
        }
    }
}
