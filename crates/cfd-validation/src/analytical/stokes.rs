//! Stokes flow solutions - low Reynolds number flows

use super::AnalyticalSolution;
use crate::scalar;
use aequitas::systems::si::quantities::{
    Angle, Dimensionless, DynamicViscosity, Force, Length, MassDensity, Velocity,
    VolumetricFlowRate,
};
use eunomia::FloatElement;
use eunomia::RealField;
use leto::geometry::Vector3;
use std::f64::consts::PI;

/// Stokes flow around a sphere
///
/// Creeping flow of a uniform stream `U` along `+x` past a sphere of radius `a`
/// at the origin. The fields solve the Stokes equations, i.e. Navier-Stokes
/// without inertia, so they describe a real flow only for `Re ≪ 1`:
///
/// ```text
/// u = U·[(1 − 3a/(4r) − a³/(4r³))·e_x − (3a/(4r) − 3a³/(4r³))·(x/r²)·(x, y, z)]
/// p = −(3/2)·μ·U·a·x/r³
/// ```
pub struct StokesFlow<T: RealField + Copy> {
    /// Sphere radius
    pub sphere_radius: Length<T>,
    /// Free stream velocity
    pub free_stream_velocity: Velocity<T>,
    /// Dynamic viscosity
    pub viscosity: DynamicViscosity<T>,
    /// Fluid density
    pub density: MassDensity<T>,
}

impl<T: RealField + Copy + FloatElement> StokesFlow<T> {
    /// Create Stokes flow solution
    pub fn create(
        sphere_radius: Length<T>,
        free_stream_velocity: Velocity<T>,
        viscosity: DynamicViscosity<T>,
        density: MassDensity<T>,
    ) -> Self {
        Self {
            sphere_radius,
            free_stream_velocity,
            viscosity,
            density,
        }
    }

    /// Get the drag force on the sphere (Stokes' law)
    pub fn drag_force(&self) -> Force<T> {
        let pi = <T as FloatElement>::from_f64(PI);
        let six = <T as FloatElement>::from_f64(6.0);

        Force::from_base(
            six * pi
                * self.viscosity.into_base()
                * self.sphere_radius.into_base()
                * self.free_stream_velocity.into_base(),
        )
    }

    /// Get the Stokes drag coefficient `C_D = 24/Re`
    ///
    /// It grows without bound as `Re → 0` and is infinite for a fluid at rest,
    /// because the dynamic pressure it is normalized by vanishes.
    pub fn drag_coefficient(&self) -> Dimensionless<T> {
        Dimensionless::from_base(
            <T as FloatElement>::from_f64(24.0) / self.reynolds_number().into_base(),
        )
    }

    /// Get Reynolds number based on sphere diameter
    pub fn reynolds_number(&self) -> Dimensionless<T> {
        let diameter = <T as FloatElement>::from_f64(2.0) * self.sphere_radius.into_base();
        Dimensionless::from_base(
            self.density.into_base() * self.free_stream_velocity.into_base() * diameter
                / self.viscosity.into_base(),
        )
    }

    /// Get the stream function value at (r, θ)
    pub fn stream_function(&self, r: Length<T>, theta: Angle<T>) -> VolumetricFlowRate<T> {
        let r = r.into_base();
        let a = self.sphere_radius.into_base();
        let u_inf = self.free_stream_velocity.into_base();

        // ψ = (U∞/2) * r² * sin²(θ) * (1 - 3a/(2r) + a³/(2r³))
        let sin_theta = scalar::sin(theta.into_base());
        let sin2_theta = sin_theta * sin_theta;

        let half = <T as FloatElement>::from_f64(0.5);
        let three_halves = <T as FloatElement>::from_f64(1.5);

        let term1 = scalar::one::<T>();
        let term2 = -three_halves * a / r;
        let term3 = half * a * a * a / (r * r * r);

        VolumetricFlowRate::from_base(half * u_inf * r * r * sin2_theta * (term1 + term2 + term3))
    }
}

impl<T: RealField + Copy + FloatElement> AnalyticalSolution<T> for StokesFlow<T> {
    fn evaluate(&self, x: T, y: T, z: T, _t: T) -> Vector3<T> {
        let r = scalar::sqrt(x * x + y * y + z * z);
        let a = self.sphere_radius.into_base();
        if r < a {
            // Inside sphere: no flow
            return Vector3::zeros();
        }

        // With s = a/r the two coefficients of the vector form factor as
        //   1 − 3s/4 − s³/4 = (1 − s)(1 + (s + s²)/4)
        //   3s/4 − 3s³/4    = (1 − s)·3(s + s²)/4
        // so no-slip at s = 1 is exact instead of a cancellation.
        let one = scalar::one::<T>();
        let quarter = <T as FloatElement>::from_f64(0.25);
        let three = <T as FloatElement>::from_f64(3.0);
        let s = a / r;
        let correction = quarter * (s + s * s);
        let slip = self.free_stream_velocity.into_base() * (one - s);
        let radial = -three * slip * correction * x / (r * r);

        Vector3::new(
            slip * (one + correction) + radial * x,
            radial * y,
            radial * z,
        )
    }

    fn pressure(&self, x: T, y: T, z: T, _t: T) -> T {
        let r = scalar::sqrt(x * x + y * y + z * z);

        if r < self.sphere_radius.into_base() {
            // Inside sphere
            return scalar::zero::<T>();
        }

        // p = p∞ - (3μU∞a/2) * (x/r³)
        let three_halves = <T as FloatElement>::from_f64(1.5);
        let pressure_drop = three_halves
            * self.viscosity.into_base()
            * self.free_stream_velocity.into_base()
            * self.sphere_radius.into_base()
            * x
            / (r * r * r);

        -pressure_drop // Relative to p∞
    }

    fn name(&self) -> &'static str {
        "Stokes Flow Around Sphere"
    }

    fn domain_bounds(&self) -> [T; 6] {
        let domain_size = <T as FloatElement>::from_f64(10.0) * self.sphere_radius.into_base();
        [
            -domain_size,
            domain_size, // x
            -domain_size,
            domain_size, // y
            -domain_size,
            domain_size, // z
        ]
    }

    fn length_scale(&self) -> T {
        self.sphere_radius.into_base()
    }

    fn velocity_scale(&self) -> T {
        self.free_stream_velocity.into_base()
    }
}
