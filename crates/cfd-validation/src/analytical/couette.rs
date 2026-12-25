//! Couette flow - shear-driven flow between parallel plates

use super::AnalyticalSolution;
use crate::scalar;
use aequitas::systems::si::quantities::{
    Dimensionless, DynamicViscosity, Length, MassDensity, Pressure, PressureGradient,
    ReciprocalTime, Velocity,
};
use eunomia::FloatElement;
use eunomia::RealField;
use leto::geometry::Vector3;

/// Couette flow analytical solution
///
/// Laminar flow between a stationary plate at `y = 0` and a plate at `y = h`
/// moving with velocity `U`, optionally driven by a pressure gradient:
///
/// ```text
/// u(y) = U·y/h + G/(2μ)·y(h − y),   p(x) = −G·x,   G = −dp/dx
/// ```
///
/// so that `μ·u'' = dp/dx`. `G` follows the convention of
/// [the module](super#pressure-gradient-convention): positive `G` drives the
/// fluid towards `+x`.
pub struct CouetteFlow<T: RealField + Copy> {
    /// Velocity of the moving wall
    pub wall_velocity: Velocity<T>,
    /// Gap height between plates
    pub gap_height: Length<T>,
    /// Driving pressure gradient `G = −dp/dx` (zero for pure Couette flow)
    pub pressure_gradient: PressureGradient<T>,
    /// Dynamic viscosity
    pub viscosity: DynamicViscosity<T>,
}

impl<T: RealField + Copy + FloatElement> CouetteFlow<T> {
    /// Create Couette flow solution
    ///
    /// `pressure_gradient` is the driving gradient `G = −dp/dx`.
    pub fn create(
        wall_velocity: Velocity<T>,
        gap_height: Length<T>,
        pressure_gradient: PressureGradient<T>,
        viscosity: DynamicViscosity<T>,
    ) -> Self {
        Self {
            wall_velocity,
            gap_height,
            pressure_gradient,
            viscosity,
        }
    }

    /// Create pure Couette flow (no pressure gradient)
    pub fn pure(wall_velocity: Velocity<T>, gap_height: Length<T>) -> Self {
        Self {
            wall_velocity,
            gap_height,
            pressure_gradient: PressureGradient::from_base(scalar::zero::<T>()),
            viscosity: DynamicViscosity::from_base(scalar::one::<T>()),
        }
    }

    /// Get the shear rate
    pub fn shear_rate(&self) -> ReciprocalTime<T> {
        ReciprocalTime::from_base(self.wall_velocity.into_base() / self.gap_height.into_base())
    }

    /// Shear stress `μ·du/dy` at the stationary lower wall (`y = 0`):
    /// `μU/h + Gh/2`
    pub fn lower_wall_shear_stress(&self) -> Pressure<T> {
        Pressure::from_base(self.wall_driven_stress() + self.pressure_driven_stress())
    }

    /// Shear stress `μ·du/dy` at the moving upper wall (`y = h`):
    /// `μU/h − Gh/2`
    pub fn upper_wall_shear_stress(&self) -> Pressure<T> {
        Pressure::from_base(self.wall_driven_stress() - self.pressure_driven_stress())
    }

    /// Shear stress at the stationary lower wall
    #[deprecated(
        note = "the walls differ when a pressure gradient acts; use `lower_wall_shear_stress` or `upper_wall_shear_stress`"
    )]
    pub fn wall_shear_stress(&self) -> Pressure<T> {
        self.lower_wall_shear_stress()
    }

    /// `μU/h`, uniform across the gap
    fn wall_driven_stress(&self) -> T {
        self.viscosity.into_base() * self.wall_velocity.into_base() / self.gap_height.into_base()
    }

    /// `Gh/2`, the magnitude reached at either wall
    fn pressure_driven_stress(&self) -> T {
        self.pressure_gradient.into_base() * self.gap_height.into_base()
            / <T as FloatElement>::from_f64(2.0)
    }

    /// Get Reynolds number based on gap height
    pub fn reynolds_number(&self, density: MassDensity<T>) -> Dimensionless<T> {
        Dimensionless::from_base(
            density.into_base() * self.wall_velocity.into_base() * self.gap_height.into_base()
                / self.viscosity.into_base(),
        )
    }
}

impl<T: RealField + Copy + FloatElement> AnalyticalSolution<T> for CouetteFlow<T> {
    fn evaluate(&self, _x: T, y: T, _z: T, _t: T) -> Vector3<T> {
        // Normalize y coordinate: η = y/h where y ∈ [0, h]
        let gap_height = self.gap_height.into_base();
        let wall_velocity = self.wall_velocity.into_base();
        let pressure_gradient = self.pressure_gradient.into_base();
        let viscosity = self.viscosity.into_base();
        let eta = y / gap_height;

        // Couette-Poiseuille flow: u(y) = U·y/h + G/(2μ)·y(h − y), G = −dp/dx
        let couette_part = wall_velocity * eta;

        let poiseuille_part = if pressure_gradient == scalar::zero::<T>() {
            scalar::zero::<T>()
        } else {
            let two = <T as FloatElement>::from_f64(2.0);
            let factor = pressure_gradient / (two * viscosity);
            factor * y * (gap_height - y)
        };

        let u = couette_part + poiseuille_part;

        Vector3::new(u, scalar::zero::<T>(), scalar::zero::<T>())
    }

    fn pressure(&self, x: T, _y: T, _z: T, _t: T) -> T {
        // p(x) = −G·x relative to the inlet, so dp/dx = −G
        -self.pressure_gradient.into_base() * x
    }

    fn name(&self) -> &str {
        if self.pressure_gradient.into_base() == scalar::zero::<T>() {
            "Pure Couette Flow"
        } else {
            "Couette-Poiseuille Flow"
        }
    }

    fn domain_bounds(&self) -> [T; 6] {
        let large = <T as FloatElement>::from_f64(1000.0);
        [
            scalar::zero::<T>(),
            large, // x: [0, L]
            scalar::zero::<T>(),
            self.gap_height.into_base(), // y: [0, h]
            -large,
            large, // z: arbitrary
        ]
    }

    fn length_scale(&self) -> T {
        self.gap_height.into_base()
    }

    fn velocity_scale(&self) -> T {
        self.wall_velocity.into_base()
    }
}
