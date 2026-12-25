//! Wall value of the specific dissipation rate.

use super::super::constants::{OMEGA_WALL_COEFFICIENT, SST_BETA_1};
use aequitas::systems::si::quantities::KinematicViscosity;
use eunomia::RealField;

/// Menter's smooth-wall value `ω_w = 10 · 6ν / (β₁ y₁²)`.
///
/// `ω` behaves as `6ν / (β₁ y²)` in the viscous sublayer and is singular on the
/// wall. The wall node takes ten times the value at the first node away from it.
///
/// # Arguments
/// * `molecular_viscosity` - Molecular viscosity ν
/// * `first_node_distance` - Distance `y₁` from the wall to the first node that is
///   not on it, or to the first cell centre \[m]
///
/// # Reference
/// Menter, F.R. (1994). AIAA Journal, 32(8), 1598-1605.
#[inline]
#[must_use]
pub fn wall_specific_dissipation<T: RealField>(
    molecular_viscosity: KinematicViscosity<T>,
    first_node_distance: T,
) -> T {
    T::from_f64(OMEGA_WALL_COEFFICIENT / SST_BETA_1) * molecular_viscosity.into_base()
        / (first_node_distance * first_node_distance)
}
