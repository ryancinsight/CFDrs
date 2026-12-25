//! Analytical solutions for CFD validation
//!
//! This module provides exact analytical solutions for various fluid flow problems
//! that can be used to validate numerical CFD solvers.
//!
//! # Pressure-gradient convention
//!
//! Every pressure-driven solution ([`CouetteFlow`], [`PoiseuilleFlow`],
//! [`PowerLawPoiseuille`], [`CassonPoiseuille`] and [`WomersleyFlow`]) takes the
//! *driving* pressure gradient `G = −dp/dx`. Positive `G` means that the
//! pressure falls along `+x` and pushes the fluid towards `+x`, and
//! [`AnalyticalSolution::pressure`] returns `p(x) = −G·x` relative to the inlet.
//! Pass `−dp/dx`, not `dp/dx`.

pub mod blasius;
pub mod couette;
pub mod dimensionless;
pub mod ethier_steinman;
pub mod poiseuille;
pub mod poiseuille_2d;
pub mod stokes;
pub mod taylor_green;
pub mod womersley;

pub use blasius::BlasiusBoundaryLayer;
pub use couette::CouetteFlow;
pub use dimensionless::{AnalyticalUtils, FlowGeometry};
pub use ethier_steinman::EthierSteinmanFlow;
pub use poiseuille::{PoiseuilleFlow, PoiseuilleGeometry};
pub use poiseuille_2d::{CassonPoiseuille, PowerLawModel, PowerLawPoiseuille, RheologicalModel};
pub use stokes::StokesFlow;
pub use taylor_green::{TaylorGreen3dInitial, TaylorGreenVortex};
pub use womersley::WomersleyFlow;

use crate::scalar;
use eunomia::{NumericElement, RealField};
use leto::geometry::Vector3;

/// Radial position `√(y² + z²)` in a pipe of radius `radius` along the x-axis,
/// or `None` outside the pipe.
fn pipe_radius<T: NumericElement>(y: T, z: T, radius: T) -> Option<T> {
    let r = scalar::sqrt(y * y + z * z);
    (r <= radius).then_some(r)
}

/// Trait for analytical solutions
///
/// [`evaluate`](Self::evaluate) and [`pressure`](Self::pressure) describe one
/// flow: together they satisfy the equations of motion that the implementing
/// type names, at every point of the domain and every time `t ≥ 0`. A field
/// that is only an initial condition, such as [`TaylorGreen3dInitial`], does
/// not implement this trait.
///
/// [`BlasiusBoundaryLayer`] does not meet this contract yet: its transverse
/// velocity falls to zero for `η ≥ 8` instead of approaching its limit.
pub trait AnalyticalSolution<T: RealField + Copy> {
    /// Evaluate the solution at given coordinates and time
    fn evaluate(&self, x: T, y: T, z: T, t: T) -> Vector3<T>;

    /// Get the velocity field at given coordinates and time
    fn velocity(&self, x: T, y: T, z: T, t: T) -> Vector3<T> {
        self.evaluate(x, y, z, t)
    }

    /// Get the pressure field at given coordinates and time
    fn pressure(&self, x: T, y: T, z: T, t: T) -> T;

    /// Get the name of the analytical solution
    fn name(&self) -> &str;

    /// Get the domain bounds [`x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max`]
    fn domain_bounds(&self) -> [T; 6];

    /// Check if the solution is valid at given coordinates
    fn is_valid_point(&self, x: T, y: T, z: T) -> bool {
        let bounds = self.domain_bounds();
        x >= bounds[0]
            && x <= bounds[1]
            && y >= bounds[2]
            && y <= bounds[3]
            && z >= bounds[4]
            && z <= bounds[5]
    }

    /// Get the characteristic length scale
    fn length_scale(&self) -> T;

    /// Get the characteristic velocity scale
    fn velocity_scale(&self) -> T;

    /// Get the characteristic time scale
    fn time_scale(&self) -> T {
        self.length_scale() / self.velocity_scale()
    }
}
