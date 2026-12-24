//! Taylor-Green vortex: the exact two-dimensional solution and the
//! three-dimensional initial condition
//!
//! Both fields use the wave number `k = π/L`, where `L` is the size of one
//! vortex cell. They repeat after two cells, so the periodic domain is
//! `[0, 2L]` in every direction and holds `2^d` equal cells. Energies are
//! reported for one cell (`L²` per unit depth, or `L³`).
//!
//! The two cases have different types because only the first one is known for
//! all times. In two dimensions `curl((u·∇)u) = 0`, a pressure field balances
//! the advection term, and the vortex decays without changing shape. In three
//! dimensions that curl does not vanish: vortex stretching sets in immediately
//! and there is no closed form for `t > 0`. Use
//! [`EthierSteinmanFlow`](super::EthierSteinmanFlow) for an exact,
//! time-dependent three-dimensional reference.

use super::AnalyticalSolution;
use crate::scalar;
use aequitas::systems::si::quantities::{
    Dimensionless, Energy, Force, KinematicViscosity, Length, MassDensity, ReciprocalTime,
    ReciprocalTimeSquared, Time, Velocity,
};
use eunomia::FloatElement;
use eunomia::RealField;
use leto::geometry::Vector3;
use std::f64::consts::PI;

/// Wave number `k = π/L` of a vortex cell of size `L`
fn wave_number<T: RealField + Copy + FloatElement>(length_scale: Length<T>) -> T {
    <T as FloatElement>::from_f64(PI) / length_scale.into_base()
}

/// Decay rate `d·νk²` of a Laplacian eigenmode with the same wave number in `d`
/// directions
fn viscous_rate<T: RealField + Copy + FloatElement>(
    dimensions: f64,
    viscosity: KinematicViscosity<T>,
    length_scale: Length<T>,
) -> T {
    let k = wave_number(length_scale);
    <T as FloatElement>::from_f64(dimensions) * viscosity.into_base() * k * k
}

/// Two-dimensional Taylor-Green vortex.
///
/// An exact solution of the incompressible Navier-Stokes equations at every
/// Reynolds number, with `k = π/L`:
///
/// ```text
/// u =  U·cos(kx)·sin(ky)·e^(−2νk²t)
/// v = −U·sin(kx)·cos(ky)·e^(−2νk²t)
/// p = −(ρU²/4)·(cos 2kx + cos 2ky)·e^(−4νk²t)
/// ```
pub struct TaylorGreenVortex<T: RealField + Copy> {
    /// Size `L` of one vortex cell; the field repeats after `2L`.
    pub length_scale: Length<T>,
    /// Characteristic velocity scale.
    pub velocity_scale: Velocity<T>,
    /// Kinematic viscosity.
    pub viscosity: KinematicViscosity<T>,
    /// Density for pressure and energy calculations.
    pub density: MassDensity<T>,
}

impl<T: RealField + Copy + FloatElement> TaylorGreenVortex<T> {
    /// Create a two-dimensional Taylor-Green vortex.
    pub fn create(
        length_scale: Length<T>,
        velocity_scale: Velocity<T>,
        viscosity: KinematicViscosity<T>,
        density: MassDensity<T>,
    ) -> Self {
        Self {
            length_scale,
            velocity_scale,
            viscosity,
            density,
        }
    }

    /// Create a two-dimensional Taylor-Green vortex with unit density.
    pub fn create_2d(
        length_scale: Length<T>,
        velocity_scale: Velocity<T>,
        viscosity: KinematicViscosity<T>,
    ) -> Self {
        Self::create(
            length_scale,
            velocity_scale,
            viscosity,
            MassDensity::from_base(scalar::one::<T>()),
        )
    }

    /// Get the Reynolds number `UL/ν`.
    pub fn reynolds_number(&self) -> Dimensionless<T> {
        Dimensionless::from_base(
            self.velocity_scale.into_base() * self.length_scale.into_base()
                / self.viscosity.into_base(),
        )
    }

    /// Get the velocity decay rate `2νk²`.
    pub fn decay_rate(&self) -> ReciprocalTime<T> {
        ReciprocalTime::from_base(viscous_rate(2.0, self.viscosity, self.length_scale))
    }

    /// Get the kinetic energy of one vortex cell `[0, L]²` per unit depth at
    /// time `t`: `(ρU²L²/4)·e^(−4νk²t)`.
    pub fn kinetic_energy(&self, t: Time<T>) -> Force<T> {
        let length = self.length_scale.into_base();
        let velocity = self.velocity_scale.into_base();
        let quarter = <T as FloatElement>::from_f64(0.25);
        Force::from_base(
            quarter
                * self.density.into_base()
                * velocity
                * velocity
                * length
                * length
                * self.quadratic_decay(t.into_base()),
        )
    }

    /// Get the mean squared vorticity at time `t`: `U²k²·e^(−4νk²t)`.
    pub fn enstrophy(&self, t: Time<T>) -> ReciprocalTimeSquared<T> {
        let amplitude = self.velocity_scale.into_base() * wave_number(self.length_scale);
        ReciprocalTimeSquared::from_base(
            amplitude * amplitude * self.quadratic_decay(t.into_base()),
        )
    }

    /// Decay factor `e^(−4νk²t)` of quantities quadratic in the velocity
    fn quadratic_decay(&self, t: T) -> T {
        let two = <T as FloatElement>::from_f64(2.0);
        scalar::exp(-(two * self.decay_rate().into_base() * t))
    }
}

impl<T: RealField + Copy + FloatElement> AnalyticalSolution<T> for TaylorGreenVortex<T> {
    fn evaluate(&self, x: T, y: T, _z: T, t: T) -> Vector3<T> {
        let k = wave_number(self.length_scale);
        let amplitude =
            self.velocity_scale.into_base() * scalar::exp(-self.decay_rate().into_base() * t);
        let (kx, ky) = (k * x, k * y);

        Vector3::new(
            amplitude * scalar::cos(kx) * scalar::sin(ky),
            -amplitude * scalar::sin(kx) * scalar::cos(ky),
            scalar::zero::<T>(),
        )
    }

    fn pressure(&self, x: T, y: T, _z: T, t: T) -> T {
        let velocity = self.velocity_scale.into_base();
        let two_k = <T as FloatElement>::from_f64(2.0) * wave_number(self.length_scale);

        <T as FloatElement>::from_f64(-0.25)
            * self.density.into_base()
            * velocity
            * velocity
            * (scalar::cos(two_k * x) + scalar::cos(two_k * y))
            * self.quadratic_decay(t)
    }

    fn name(&self) -> &'static str {
        "2D Taylor-Green Vortex"
    }

    /// One period `[0, 2L]²` in the plane `z = 0`
    fn domain_bounds(&self) -> [T; 6] {
        let zero = scalar::zero::<T>();
        let period = <T as FloatElement>::from_f64(2.0) * self.length_scale.into_base();
        [zero, period, zero, period, zero, zero]
    }

    fn length_scale(&self) -> T {
        self.length_scale.into_base()
    }

    fn velocity_scale(&self) -> T {
        self.velocity_scale.into_base()
    }
}

/// Initial condition of the three-dimensional Taylor-Green vortex.
///
/// With `k = π/L`:
///
/// ```text
/// u =  U·sin(kx)·cos(ky)·cos(kz)
/// v = −U·cos(kx)·sin(ky)·cos(kz)
/// w =  0
/// p =  (ρU²/16)·(cos 2kx + cos 2ky)·(cos 2kz + 2)
/// ```
///
/// The velocity is divergence-free and `p` solves the pressure Poisson equation
/// for it. This type deliberately offers no velocity for `t > 0` and does not
/// implement [`AnalyticalSolution`], because none is known at finite Reynolds
/// number (see [the module](self)).
pub struct TaylorGreen3dInitial<T: RealField + Copy> {
    /// Size `L` of one vortex cell; the field repeats after `2L`.
    pub length_scale: Length<T>,
    /// Characteristic velocity scale.
    pub velocity_scale: Velocity<T>,
    /// Kinematic viscosity.
    pub viscosity: KinematicViscosity<T>,
    /// Density for pressure and energy calculations.
    pub density: MassDensity<T>,
}

impl<T: RealField + Copy + FloatElement> TaylorGreen3dInitial<T> {
    /// Create the three-dimensional Taylor-Green initial condition.
    pub fn create(
        length_scale: Length<T>,
        velocity_scale: Velocity<T>,
        viscosity: KinematicViscosity<T>,
        density: MassDensity<T>,
    ) -> Self {
        Self {
            length_scale,
            velocity_scale,
            viscosity,
            density,
        }
    }

    /// Get the initial velocity.
    pub fn velocity(&self, x: T, y: T, z: T) -> Vector3<T> {
        let k = wave_number(self.length_scale);
        let (kx, ky) = (k * x, k * y);
        let amplitude = self.velocity_scale.into_base() * scalar::cos(k * z);

        Vector3::new(
            amplitude * scalar::sin(kx) * scalar::cos(ky),
            -amplitude * scalar::cos(kx) * scalar::sin(ky),
            scalar::zero::<T>(),
        )
    }

    /// Get the initial pressure, with zero mean over a period.
    pub fn pressure(&self, x: T, y: T, z: T) -> T {
        let velocity = self.velocity_scale.into_base();
        let two = <T as FloatElement>::from_f64(2.0);
        let two_k = two * wave_number(self.length_scale);

        <T as FloatElement>::from_f64(1.0 / 16.0)
            * self.density.into_base()
            * velocity
            * velocity
            * (scalar::cos(two_k * x) + scalar::cos(two_k * y))
            * (scalar::cos(two_k * z) + two)
    }

    /// Get the Reynolds number `UL/ν`.
    pub fn reynolds_number(&self) -> Dimensionless<T> {
        Dimensionless::from_base(
            self.velocity_scale.into_base() * self.length_scale.into_base()
                / self.viscosity.into_base(),
        )
    }

    /// Get the initial kinetic energy of one vortex cell `[0, L]³`: `ρU²L³/8`.
    pub fn kinetic_energy(&self) -> Energy<T> {
        let length = self.length_scale.into_base();
        let velocity = self.velocity_scale.into_base();
        Energy::from_base(
            <T as FloatElement>::from_f64(0.125)
                * self.density.into_base()
                * velocity
                * velocity
                * length
                * length
                * length,
        )
    }

    /// Get the initial mean squared vorticity: `(3/4)·U²k²`.
    pub fn enstrophy(&self) -> ReciprocalTimeSquared<T> {
        let amplitude = self.velocity_scale.into_base() * wave_number(self.length_scale);
        ReciprocalTimeSquared::from_base(
            <T as FloatElement>::from_f64(0.75) * amplitude * amplitude,
        )
    }

    /// Get the rate `3νk²` at which viscosity alone damps the initial velocity.
    pub fn viscous_decay_rate(&self) -> ReciprocalTime<T> {
        ReciprocalTime::from_base(viscous_rate(3.0, self.viscosity, self.length_scale))
    }

    /// Get the kinetic energy of one vortex cell under viscous decay alone:
    /// `(ρU²L³/8)·e^(−6νk²t)`.
    ///
    /// This is the Stokes limit `Re → 0`. At finite Reynolds number it is a
    /// short-time reference: vortex stretching vanishes at `t = 0`, so the curve
    /// matches the Navier-Stokes energy through second order in `t` and exceeds
    /// it by the relative amount `(5/24)·νU²k⁴·t³` at leading order, from the
    /// `5t²/48` term of the enstrophy series of Taylor & Green (1937).
    pub fn viscous_decay_energy(&self, t: Time<T>) -> Energy<T> {
        let two = <T as FloatElement>::from_f64(2.0);
        let decay = scalar::exp(-(two * self.viscous_decay_rate().into_base() * t.into_base()));
        Energy::from_base(self.kinetic_energy().into_base() * decay)
    }

    /// Get one period `[0, 2L]³` as
    /// [`x_min`, `x_max`, `y_min`, `y_max`, `z_min`, `z_max`].
    pub fn domain_bounds(&self) -> [T; 6] {
        let zero = scalar::zero::<T>();
        let period = <T as FloatElement>::from_f64(2.0) * self.length_scale.into_base();
        [zero, period, zero, period, zero, period]
    }
}
