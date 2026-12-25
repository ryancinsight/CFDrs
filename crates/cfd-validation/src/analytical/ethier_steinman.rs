//! Ethier-Steinman flow: an exact, time-dependent, three-dimensional solution
//!
//! # Reference
//! - Ethier, C.R. & Steinman, D.A. (1994). "Exact fully 3D Navier-Stokes
//!   solutions for benchmarking", *International Journal for Numerical Methods in
//!   Fluids*, 19(5):369-375.

use super::AnalyticalSolution;
use crate::scalar;
use aequitas::systems::si::quantities::{
    Dimensionless, KinematicViscosity, Length, MassDensity, ReciprocalTime, Velocity,
};
use eunomia::FloatElement;
use eunomia::RealField;
use leto::geometry::Vector3;
use std::f64::consts::{FRAC_PI_2, FRAC_PI_4};

/// Ethier-Steinman flow.
///
/// Solves the incompressible Navier-Stokes equations exactly at every Reynolds
/// number and time, with all three velocity components, advection and pressure
/// active. It replaces the three-dimensional Taylor-Green vortex wherever a
/// solver must be compared with a reference at `t > 0`. In terms of
/// `X = x/L`, `Y = y/L`, `Z = z/L` and `E = e^(−νd²t/L²)`:
///
/// ```text
/// u = −U·a·[e^(aX)·sin(aY + dZ) + e^(aZ)·cos(aX + dY)]·E
/// v = −U·a·[e^(aY)·sin(aZ + dX) + e^(aX)·cos(aY + dZ)]·E
/// w = −U·a·[e^(aZ)·sin(aX + dY) + e^(aY)·cos(aZ + dX)]·E
/// p = −(ρU²a²/2)·[e^(2aX) + e^(2aY) + e^(2aZ)
///       + 2·sin(aX + dY)·cos(aZ + dX)·e^(a(Y+Z))
///       + 2·sin(aY + dZ)·cos(aX + dY)·e^(a(Z+X))
///       + 2·sin(aZ + dX)·cos(aY + dZ)·e^(a(X+Y))]·E²
/// ```
///
/// The velocity is prescribed on the boundary of the domain; it is not periodic.
pub struct EthierSteinmanFlow<T: RealField + Copy> {
    /// Length `L`; the usual domain is the cube `[−L, L]³`.
    pub length_scale: Length<T>,
    /// Velocity scale `U`.
    pub velocity_scale: Velocity<T>,
    /// Kinematic viscosity.
    pub viscosity: KinematicViscosity<T>,
    /// Density.
    pub density: MassDensity<T>,
    /// Growth parameter `a`.
    pub a: Dimensionless<T>,
    /// Oscillation parameter `d`, which also sets the decay rate.
    pub d: Dimensionless<T>,
}

impl<T: RealField + Copy + FloatElement> EthierSteinmanFlow<T> {
    /// Create the flow for arbitrary parameters `a` and `d`.
    pub fn create(
        length_scale: Length<T>,
        velocity_scale: Velocity<T>,
        viscosity: KinematicViscosity<T>,
        density: MassDensity<T>,
        a: Dimensionless<T>,
        d: Dimensionless<T>,
    ) -> Self {
        Self {
            length_scale,
            velocity_scale,
            viscosity,
            density,
            a,
            d,
        }
    }

    /// Create the benchmark case of the reference: `a = π/4`, `d = π/2`.
    pub fn benchmark(
        length_scale: Length<T>,
        velocity_scale: Velocity<T>,
        viscosity: KinematicViscosity<T>,
        density: MassDensity<T>,
    ) -> Self {
        Self::create(
            length_scale,
            velocity_scale,
            viscosity,
            density,
            Dimensionless::from_base(<T as FloatElement>::from_f64(FRAC_PI_4)),
            Dimensionless::from_base(<T as FloatElement>::from_f64(FRAC_PI_2)),
        )
    }

    /// Get the velocity decay rate `νd²/L²`.
    pub fn decay_rate(&self) -> ReciprocalTime<T> {
        let wave_number = self.d.into_base() / self.length_scale.into_base();
        ReciprocalTime::from_base(self.viscosity.into_base() * wave_number * wave_number)
    }

    /// Velocity amplitude `U·a·e^(−νd²t/L²)`
    fn amplitude(&self, t: T) -> T {
        self.velocity_scale.into_base()
            * self.a.into_base()
            * scalar::exp(-self.decay_rate().into_base() * t)
    }

    /// Growth factors `[e^(aX), e^(aY), e^(aZ)]` and phases
    /// `[aX + dY, aY + dZ, aZ + dX]`
    fn factors(&self, x: T, y: T, z: T) -> ([T; 3], [T; 3]) {
        let length = self.length_scale.into_base();
        let scaled = [x / length, y / length, z / length];
        let (a, d) = (self.a.into_base(), self.d.into_base());
        (
            scaled.map(|s| scalar::exp(a * s)),
            std::array::from_fn(|i| a * scaled[i] + d * scaled[(i + 1) % 3]),
        )
    }
}

impl<T: RealField + Copy + FloatElement> AnalyticalSolution<T> for EthierSteinmanFlow<T> {
    fn evaluate(&self, x: T, y: T, z: T, t: T) -> Vector3<T> {
        let amplitude = self.amplitude(t);
        let ([ex, ey, ez], [xy, yz, zx]) = self.factors(x, y, z);
        Vector3::new(
            -amplitude * (ex * scalar::sin(yz) + ez * scalar::cos(xy)),
            -amplitude * (ey * scalar::sin(zx) + ex * scalar::cos(yz)),
            -amplitude * (ez * scalar::sin(xy) + ey * scalar::cos(zx)),
        )
    }

    fn pressure(&self, x: T, y: T, z: T, t: T) -> T {
        let amplitude = self.amplitude(t);
        let half = <T as FloatElement>::from_f64(0.5);
        let two = <T as FloatElement>::from_f64(2.0);
        let ([ex, ey, ez], [xy, yz, zx]) = self.factors(x, y, z);
        let squares = ex * ex + ey * ey + ez * ez;
        let products = scalar::sin(xy) * scalar::cos(zx) * ey * ez
            + scalar::sin(yz) * scalar::cos(xy) * ez * ex
            + scalar::sin(zx) * scalar::cos(yz) * ex * ey;
        -half * self.density.into_base() * amplitude * amplitude * (squares + two * products)
    }

    fn name(&self) -> &'static str {
        "Ethier-Steinman Flow"
    }

    /// The cube `[−L, L]³`
    fn domain_bounds(&self) -> [T; 6] {
        let length = self.length_scale.into_base();
        [-length, length, -length, length, -length, length]
    }

    fn length_scale(&self) -> T {
        self.length_scale.into_base()
    }

    fn velocity_scale(&self) -> T {
        self.velocity_scale.into_base()
    }
}
