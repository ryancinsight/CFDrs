//! Complete Womersley flow solver for arterial segments.
//!
//! Provides time-varying flow solutions for vessel segments with
//! given inlet conditions and geometry.

use super::WomersleyNumber;
use super::profile::WomersleyProfile;
use aequitas::systems::si::quantities::{
    DynamicViscosity, HydraulicResistance, Length, MassDensity, Pressure, PressureGradient,
    ReciprocalTime, Time, Velocity,
};
use cfd_core::CfdScalar;
use eunomia::{Complex, FloatElement, RealField};
use serde::{Deserialize, Serialize};

/// Complete Womersley flow solver for arterial segments
///
/// Provides time-varying flow solutions for vessel segments with
/// given inlet conditions and geometry.
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct WomersleyFlow<T: CfdScalar + Copy> {
    /// Vessel radius \[m]
    pub radius: Length<T>,
    /// Vessel length \[m]
    pub length: Length<T>,
    /// Fluid density [kg/m³]
    pub density: MassDensity<T>,
    /// Dynamic viscosity [Pa·s]
    pub viscosity: DynamicViscosity<T>,
    /// Angular frequency \[rad/s]
    pub omega: ReciprocalTime<T>,
    /// Inlet pressure amplitude \[Pa]
    pub inlet_pressure_amplitude: Pressure<T>,
    /// Mean pressure gradient [Pa/m]
    pub mean_pressure_gradient: PressureGradient<T>,
}

impl<T: CfdScalar + FloatElement + Copy> WomersleyFlow<T> {
    /// Create new Womersley flow solver
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        radius: Length<T>,
        length: Length<T>,
        density: MassDensity<T>,
        viscosity: DynamicViscosity<T>,
        omega: ReciprocalTime<T>,
        inlet_pressure_amplitude: Pressure<T>,
        mean_pressure_gradient: PressureGradient<T>,
    ) -> Self {
        Self {
            radius,
            length,
            density,
            viscosity,
            omega,
            inlet_pressure_amplitude,
            mean_pressure_gradient,
        }
    }

    /// Get Womersley number for this flow configuration
    pub fn womersley_number(&self) -> WomersleyNumber<T> {
        WomersleyNumber::new(self.radius, self.omega, self.density, self.viscosity)
    }

    /// Get velocity profile calculator
    pub fn profile(&self) -> WomersleyProfile<T> {
        let pressure_gradient_amplitude = PressureGradient::from_base(
            self.inlet_pressure_amplitude.into_base() / self.length.into_base(),
        );
        WomersleyProfile::new(self.womersley_number(), pressure_gradient_amplitude)
    }

    /// Calculate total velocity (mean + pulsatile) at position and time
    pub fn velocity(&self, xi: T, t: Time<T>) -> Velocity<T> {
        // Mean (steady) component - Poiseuille
        let r = self.radius.into_base();
        let mu = self.viscosity.into_base();
        let four = T::ONE + T::ONE + T::ONE + T::ONE;
        let u_mean =
            -self.mean_pressure_gradient.into_base() * r * r / (four * mu) * (T::ONE - xi * xi);

        // Pulsatile component
        let u_pulsatile = self.profile().velocity(xi, t).into_base();

        Velocity::from_base(u_mean + u_pulsatile)
    }

    /// Calculate the complex longitudinal impedance `Z = ΔP / Q` of this segment
    /// for a pressure difference `Re(ΔP·e^{iωt})`
    ///
    /// The real part is the resistance to flow in phase with the pressure and
    /// the imaginary part is the reactance `ω × inertance`.
    ///
    /// # Theorem (Womersley 1955)
    ///
    /// ```text
    /// Z = iωρL / (πR²·(1 − F₁₀)),   F₁₀ = 2J₁(z)/(z·J₀(z)),   z = α·i^{3/2}
    /// ```
    ///
    /// `J₀ + J₂ = 2J₁/z` turns `1 − F₁₀` into `−J₂/J₀`, and the three-term
    /// recurrence of `Jₙ` expands that ratio as a continued fraction in `iα²`:
    ///
    /// ```text
    ///       μL  ⎡               2·iα²            ⎤
    /// Z = ───── ⎢ 8 + iα² + ───────────────────  ⎥
    ///      πR⁴  ⎢                     iα²        ⎥
    ///           ⎢            6 + ─────────────   ⎥
    ///           ⎣                 8 + iα²/(10+…) ⎦
    /// ```
    ///
    /// Every partial value of the fraction lies in the first quadrant, hence:
    ///
    /// - `Re Z ≥ 8μL/(πR⁴)`: the segment never resists less than in steady flow;
    /// - `α → 0`: `Z → 8μL/(πR⁴) + i·(4/3)·ωρL/(πR²)`;
    /// - `α → ∞`: `Z → iωρL/(πR²)`.
    ///
    /// The same expression holds at `ω = 0` and for every `α`; there is no
    /// regime switch.
    pub fn complex_impedance(&self) -> Complex<HydraulicResistance<T>> {
        let (scale, z) = self.scaled_impedance();
        Complex::new(
            HydraulicResistance::from_base(scale * z.re),
            HydraulicResistance::from_base(scale * z.im),
        )
    }

    /// Calculate impedance magnitude `|Z|` for this segment
    ///
    /// The norm of [`Self::complex_impedance`]: `8μL/(πR⁴)` in steady flow,
    /// growing monotonically with `ω` towards `ωρL/(πR²)`.
    pub fn impedance_magnitude(&self) -> HydraulicResistance<T> {
        let (scale, z) = self.scaled_impedance();
        HydraulicResistance::from_base(scale * z.norm())
    }

    /// `(μL/(πR⁴), Z·πR⁴/(μL))`
    fn scaled_impedance(&self) -> (T, Complex<T>) {
        let alpha = self.womersley_number().value().into_base();
        let radius = self.radius.into_base();
        let scale = self.viscosity.into_base() * self.length.into_base()
            / (T::pi() * <T as FloatElement>::powi(radius, 4));
        (scale, dimensionless_impedance(alpha * alpha))
    }
}

/// `Z·πR⁴/(μL) = 8 + iα² + 2W`, `W = iα²/(6 + iα²/(8 + iα²/(10 + …)))`.
///
/// Evaluated forwards with Steed's algorithm. For this Stieltjes fraction, whose
/// variable `iα²` has argument `π/2`, the truncation error is at most the
/// distance between the last two convergents (Henrici & Pfluger 1966), so the
/// loop stops once that distance is below the rounding unit of the result. The
/// denominators add a positive number to a value in the first quadrant and
/// cannot cancel. The step count grows like `√α`: 8 at `α = 1`, 20 at `α = 10`
/// and 630 at `α = 10⁴` in `f64`.
///
/// Reference: Henrici, P. & Pfluger, P. (1966). Truncation error estimates for
/// Stieltjes fractions. *Numer. Math.* 9, 120–138.
fn dimensionless_impedance<T: CfdScalar>(alpha_squared: T) -> Complex<T> {
    let two = T::ONE + T::ONE;
    let numerator = Complex::new(T::ZERO, alpha_squared);
    let leading = Complex::new(<T as FloatElement>::from_f64(8.0), alpha_squared);
    let tolerance = <T as RealField>::EPSILON * <T as RealField>::EPSILON;

    let mut partial_denominator = <T as FloatElement>::from_f64(6.0);
    let mut inverse = Complex::new(T::ONE / partial_denominator, T::ZERO);
    let mut increment = numerator * inverse * two;
    let mut impedance = leading + increment;
    // A NaN input fails the comparison and ends the loop as well.
    while increment.norm_sqr() > tolerance * impedance.norm_sqr() {
        partial_denominator += two;
        let coupling = numerator * inverse;
        inverse = Complex::new(T::ONE, T::ZERO) / (coupling + partial_denominator);
        increment = -(coupling * inverse * increment);
        impedance += increment;
    }
    impedance
}
