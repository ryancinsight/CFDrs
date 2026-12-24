//! Poiseuille flow - laminar flow between parallel plates or in a pipe

use super::{AnalyticalSolution, pipe_radius};
use crate::scalar;
use aequitas::systems::si::quantities::{
    AreaPerTime, Dimensionless, DynamicViscosity, Length, MassDensity, PressureGradient, Velocity,
    VolumetricFlowRate,
};
use eunomia::FloatElement;
use eunomia::RealField;
use leto::geometry::Vector3;

/// Poiseuille flow configuration
#[derive(Debug, Clone, Copy)]
pub enum PoiseuilleGeometry {
    /// Flow between parallel plates
    Plates,
    /// Flow in a circular pipe
    Pipe,
}

/// Flow-rate result whose unit follows the selected geometry.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum PoiseuilleFlowRate<T> {
    /// Planar flow rate per unit width, in square metres per second.
    PerWidth(AreaPerTime<T>),
    /// Pipe flow rate, in cubic metres per second.
    Volumetric(VolumetricFlowRate<T>),
}

/// Poiseuille flow analytical solution
///
/// Represents laminar flow driven by a pressure gradient in a channel or pipe.
/// For parallel plates: `u(y) = u_max·(1 − (y/h)²)`, `u_max = G·h²/(2μ)`.
/// For a circular pipe: `u(r) = u_max·(1 − (r/R)²)`, `u_max = G·R²/(4μ)`.
/// The fluid is at rest outside the walls.
///
/// `u_max` and `pressure_gradient` are stored independently; they describe one
/// flow only when `u_max` comes from
/// [`velocity_from_pressure_gradient`](Self::velocity_from_pressure_gradient).
pub struct PoiseuilleFlow<T: RealField + Copy> {
    /// Maximum velocity at centerline
    pub u_max: Velocity<T>,
    /// Channel half-width (plates) or pipe radius
    pub characteristic_length: Length<T>,
    /// Driving pressure gradient `G = −dp/dx`, positive for flow towards `+x`
    /// (see [the module](super#pressure-gradient-convention))
    pub pressure_gradient: PressureGradient<T>,
    /// Dynamic viscosity
    pub viscosity: DynamicViscosity<T>,
    /// Geometry type
    pub geometry: PoiseuilleGeometry,
}

impl<T: RealField + Copy + FloatElement> PoiseuilleFlow<T> {
    /// Create Poiseuille flow solution
    ///
    /// `pressure_gradient` is the driving gradient `G = −dp/dx`.
    pub fn create(
        u_max: Velocity<T>,
        characteristic_length: Length<T>,
        pressure_gradient: PressureGradient<T>,
        viscosity: DynamicViscosity<T>,
        geometry: PoiseuilleGeometry,
    ) -> Self {
        Self {
            u_max,
            characteristic_length,
            pressure_gradient,
            viscosity,
            geometry,
        }
    }

    /// Centerline velocity driven by the pressure gradient `G = −dp/dx`
    ///
    /// `G·h²/(2μ)` between plates and `G·R²/(4μ)` in a pipe, with the sign of `G`.
    pub fn velocity_from_pressure_gradient(
        pressure_gradient: PressureGradient<T>,
        characteristic_length: Length<T>,
        viscosity: DynamicViscosity<T>,
        geometry: PoiseuilleGeometry,
    ) -> Velocity<T> {
        let factor = match geometry {
            PoiseuilleGeometry::Plates => <T as FloatElement>::from_f64(2.0),
            PoiseuilleGeometry::Pipe => <T as FloatElement>::from_f64(4.0),
        };

        Velocity::from_base(
            pressure_gradient.into_base()
                * characteristic_length.into_base()
                * characteristic_length.into_base()
                / (factor * viscosity.into_base()),
        )
    }

    /// Get the geometry-specific flow rate.
    pub fn flow_rate(&self) -> PoiseuilleFlowRate<T> {
        let u_max = self.u_max.into_base();
        let characteristic_length = self.characteristic_length.into_base();
        match self.geometry {
            PoiseuilleGeometry::Plates => {
                // Q/W = ∫_{-h}^{h} u_max (1 − (y/h)²) dy = (4/3)·u_max·h,
                // equivalently ū·2h with ū = (2/3)·u_max over the full gap 2h
                // (characteristic_length is the half-gap h; see u_max above).
                let four_thirds = <T as FloatElement>::from_f64(4.0 / 3.0);
                PoiseuilleFlowRate::PerWidth(AreaPerTime::from_base(
                    four_thirds * u_max * characteristic_length,
                ))
            }
            PoiseuilleGeometry::Pipe => {
                // Q = (π/2) * u_max * R²
                let pi_half = <T as FloatElement>::from_f64(std::f64::consts::PI / 2.0);
                PoiseuilleFlowRate::Volumetric(VolumetricFlowRate::from_base(
                    pi_half * u_max * characteristic_length * characteristic_length,
                ))
            }
        }
    }

    /// Cross-section mean velocity: `(2/3)·u_max` between plates, `u_max/2` in a
    /// pipe
    pub fn mean_velocity(&self) -> Velocity<T> {
        let ratio = match self.geometry {
            PoiseuilleGeometry::Plates => <T as FloatElement>::from_f64(2.0 / 3.0),
            PoiseuilleGeometry::Pipe => <T as FloatElement>::from_f64(0.5),
        };
        Velocity::from_base(ratio * self.u_max.into_base())
    }

    /// Hydraulic diameter `4A/P`: `4h` between plates with half-gap `h`, `2R` in
    /// a pipe
    pub fn hydraulic_diameter(&self) -> Length<T> {
        let ratio = match self.geometry {
            PoiseuilleGeometry::Plates => <T as FloatElement>::from_f64(4.0),
            PoiseuilleGeometry::Pipe => <T as FloatElement>::from_f64(2.0),
        };
        Length::from_base(ratio * self.characteristic_length.into_base())
    }

    /// Reynolds number `ρ·|ū|·D_h/μ` from the [mean velocity](Self::mean_velocity)
    /// and the [hydraulic diameter](Self::hydraulic_diameter)
    ///
    /// This is the definition behind the pipe-flow transition value of 2300
    /// (White, *Viscous Fluid Flow*, 3rd ed.).
    pub fn reynolds_number(&self, density: MassDensity<T>) -> Dimensionless<T> {
        self.reynolds_number_of(density, self.mean_velocity(), self.hydraulic_diameter())
    }

    /// Reynolds number `ρ·|u_max|·2L/μ` from the centerline velocity and twice the
    /// [characteristic length](Self::characteristic_length)
    ///
    /// Twice [`reynolds_number`](Self::reynolds_number) in a pipe and 3/4 of it
    /// between plates, so it must not be compared with the 2300 criterion.
    pub fn reynolds_number_centerline(&self, density: MassDensity<T>) -> Dimensionless<T> {
        let two = <T as FloatElement>::from_f64(2.0);
        let width = Length::from_base(two * self.characteristic_length.into_base());
        self.reynolds_number_of(density, self.u_max, width)
    }

    fn reynolds_number_of(
        &self,
        density: MassDensity<T>,
        velocity: Velocity<T>,
        length: Length<T>,
    ) -> Dimensionless<T> {
        Dimensionless::from_base(
            density.into_base() * scalar::abs(velocity.into_base()) * length.into_base()
                / self.viscosity.into_base(),
        )
    }
}

impl<T: RealField + Copy + FloatElement> AnalyticalSolution<T> for PoiseuilleFlow<T> {
    fn evaluate(&self, _x: T, y: T, z: T, _t: T) -> Vector3<T> {
        // Distance from the centerline: |y| between plates, √(y² + z²) in a pipe.
        let half_width = self.characteristic_length.into_base();
        let distance = match self.geometry {
            PoiseuilleGeometry::Plates => {
                let distance = scalar::abs(y);
                (distance <= half_width).then_some(distance)
            }
            PoiseuilleGeometry::Pipe => pipe_radius(y, z, half_width),
        };
        let velocity = distance.map_or(scalar::zero::<T>(), |distance| {
            let normalized = distance / half_width;
            self.u_max.into_base() * (scalar::one::<T>() - normalized * normalized)
        });

        Vector3::new(velocity, scalar::zero::<T>(), scalar::zero::<T>())
    }

    fn pressure(&self, x: T, _y: T, _z: T, _t: T) -> T {
        // p(x) = −G·x relative to the inlet, so dp/dx = −G
        -self.pressure_gradient.into_base() * x
    }

    fn name(&self) -> &str {
        match self.geometry {
            PoiseuilleGeometry::Plates => "Poiseuille Flow (Parallel Plates)",
            PoiseuilleGeometry::Pipe => "Poiseuille Flow (Pipe)",
        }
    }

    fn domain_bounds(&self) -> [T; 6] {
        let large = <T as FloatElement>::from_f64(1000.0);
        match self.geometry {
            PoiseuilleGeometry::Plates => [
                scalar::zero::<T>(),
                large, // x: [0, L]
                -self.characteristic_length.into_base(),
                self.characteristic_length.into_base(), // y: [-h, h]
                -large,
                large, // z: arbitrary
            ],
            PoiseuilleGeometry::Pipe => [
                scalar::zero::<T>(),
                large, // x: [0, L]
                -self.characteristic_length.into_base(),
                self.characteristic_length.into_base(), // y: [-R, R]
                -self.characteristic_length.into_base(),
                self.characteristic_length.into_base(), // z: [-R, R]
            ],
        }
    }

    fn length_scale(&self) -> T {
        self.characteristic_length.into_base()
    }

    fn velocity_scale(&self) -> T {
        scalar::abs(self.u_max.into_base())
    }
}
