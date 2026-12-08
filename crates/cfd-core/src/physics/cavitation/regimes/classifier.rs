//! Cavitation regime classifier: stable vs. inertial cavitation.
//!
//! Classifies cavitation behavior based on bubble dynamics, acoustic
//! characteristics, and flow conditions using Blake and Apfel–Holland
//! thresholds.

use aequitas::systems::si::quantities::{Dimensionless, Frequency, Length, Pressure, Velocity};
use aequitas::systems::si::units::{Megahertz, Megapascal};
use eunomia::{FloatElement, NumericElement};
use serde::{Deserialize, Serialize};

use crate::error::{Error, Result};

use super::super::rayleigh_plesset::RayleighPlesset;
use super::types::{AcousticCavitationMedium, CavitationRegime};

/// Cavitation regime classifier
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CavitationRegimeClassifier<T: FloatElement + Copy> {
    /// Rayleigh-Plesset bubble model
    pub(super) bubble_model: RayleighPlesset<T>,
    /// Ambient pressure (Pa)
    pub(super) ambient_pressure: Pressure<T>,
    /// Peak rarefactional pressure as a nonnegative amplitude, if applicable.
    pub(super) acoustic_pressure: Option<Pressure<T>>,
    /// Acoustic frequency (Hz), if applicable
    acoustic_frequency: Option<Frequency<T>>,
    /// Host fluid used for the empirical acoustic threshold.
    #[serde(default)]
    acoustic_medium: AcousticCavitationMedium,
}

impl<T: FloatElement + Copy> CavitationRegimeClassifier<T> {
    /// Create a classifier using the water fit for acoustic cavitation.
    pub fn new(
        bubble_model: RayleighPlesset<T>,
        ambient_pressure: Pressure<T>,
        acoustic_pressure: Option<Pressure<T>>,
        acoustic_frequency: Option<Frequency<T>>,
    ) -> Self {
        Self {
            bubble_model,
            ambient_pressure,
            acoustic_pressure,
            acoustic_frequency,
            acoustic_medium: AcousticCavitationMedium::Water,
        }
    }

    /// Select the host-fluid fit used for acoustic cavitation.
    #[must_use]
    pub fn with_acoustic_medium(mut self, medium: AcousticCavitationMedium) -> Self {
        self.acoustic_medium = medium;
        self
    }

    /// Classify cavitation regime based on bubble behavior.
    ///
    /// After the Blake criterion is met, an acoustic case is classified as
    /// inertial only when its pressure exceeds an available inertial threshold.
    pub fn classify_regime(&self) -> CavitationRegime {
        let min_pressure = self.minimum_pressure();
        if min_pressure >= self.blake_threshold() {
            CavitationRegime::None
        } else {
            self.classify_after_inception(min_pressure, self.inertial_threshold())
        }
    }

    pub(super) fn classify_after_inception(
        &self,
        min_pressure: Pressure<T>,
        inertial_threshold: Option<Pressure<T>>,
    ) -> CavitationRegime {
        if let Some(p_ac) = self.acoustic_pressure {
            if inertial_threshold.is_some_and(|threshold| p_ac > threshold) {
                CavitationRegime::Inertial
            } else {
                CavitationRegime::Stable
            }
        } else {
            let sigma = self.estimated_cavitation_number(min_pressure);
            let one_half = <T as FloatElement>::from_f64(0.5);
            let one_and_half = <T as FloatElement>::from_f64(1.5);

            if sigma.into_base() > one_and_half {
                CavitationRegime::None
            } else if sigma.into_base() > one_half {
                CavitationRegime::Stable
            } else {
                CavitationRegime::Inertial
            }
        }
    }

    /// Calculate Blake threshold pressure
    pub fn blake_threshold(&self) -> Pressure<T> {
        let four_thirds = <T as FloatElement>::from_f64(4.0 / 3.0);
        let r_critical = self
            .bubble_model
            .blake_critical_radius(self.ambient_pressure.into_base());

        Pressure::from_base(
            self.bubble_model.vapor_pressure.into_base()
                + four_thirds * self.bubble_model.surface_tension.into_base() / r_critical,
        )
    }

    /// Estimate the acoustic inertial-cavitation threshold for an optimal
    /// nucleus using the Apfel–Holland (1991) fit.
    ///
    /// Returns `None` when the frequency is missing or invalid, or the result
    /// lies outside the scalar range. The Blake threshold evaluates inception
    /// for the configured bubble model.
    pub fn inertial_threshold(&self) -> Option<Pressure<T>> {
        let frequency_mhz = frequency_in_megahertz(self.acoustic_frequency?)?;
        let (exponent, coefficient) = match self.acoustic_medium {
            AcousticCavitationMedium::Water => (2.10, 0.06),
            AcousticCavitationMedium::Blood => (1.67, 0.13),
        };
        let threshold_mpa = (coefficient * frequency_mhz).powf(1.0 / exponent);
        let threshold = Pressure::from_unit::<Megapascal>(threshold_mpa).cast::<T>();
        let pressure_pa = threshold.into_base();
        (pressure_pa.is_finite() && pressure_pa > <T as NumericElement>::ZERO).then_some(threshold)
    }

    pub(super) fn minimum_pressure(&self) -> Pressure<T> {
        self.acoustic_pressure
            .map_or(self.ambient_pressure, |p_ac| self.ambient_pressure - p_ac)
    }

    pub(super) fn estimated_cavitation_number(
        &self,
        local_pressure: Pressure<T>,
    ) -> Dimensionless<T> {
        let pressure_drop = self.ambient_pressure - local_pressure;
        let two = <T as FloatElement>::from_f64(2.0);
        let v_sq = pressure_drop.into_base() * two / self.bubble_model.liquid_density.into_base();
        let velocity = if v_sq > <T as NumericElement>::ZERO {
            <T as NumericElement>::sqrt(v_sq)
        } else {
            <T as FloatElement>::from_f64(1e-6)
        };
        self.cavitation_number(local_pressure, Velocity::from_base(velocity))
    }

    /// Estimate maximum bubble radius for a given cavitation regime
    pub(super) fn estimate_max_radius(&self, regime: CavitationRegime) -> Length<T> {
        match regime {
            CavitationRegime::None => self.bubble_model.initial_radius,
            CavitationRegime::Stable => {
                let two = <T as FloatElement>::from_f64(2.0);
                Length::from_base(two * self.bubble_model.initial_radius.into_base())
            }
            CavitationRegime::Inertial => {
                let fifty = <T as FloatElement>::from_f64(50.0);
                Length::from_base(fifty * self.bubble_model.initial_radius.into_base())
            }
            CavitationRegime::Mixed => {
                let ten = <T as FloatElement>::from_f64(10.0);
                Length::from_base(ten * self.bubble_model.initial_radius.into_base())
            }
        }
    }

    /// Calculate cavitation number σ = (P - P_v) / (0.5 ρ v²)
    fn cavitation_number(
        &self,
        local_pressure: Pressure<T>,
        velocity: Velocity<T>,
    ) -> Dimensionless<T> {
        let half = <T as FloatElement>::from_f64(0.5);
        let velocity = velocity.into_base();
        let dynamic_pressure =
            half * self.bubble_model.liquid_density.into_base() * velocity * velocity;
        if dynamic_pressure > <T as FloatElement>::from_f64(f64::EPSILON) {
            Dimensionless::from_base(
                (local_pressure - self.bubble_model.vapor_pressure).into_base() / dynamic_pressure,
            )
        } else {
            Dimensionless::from_base(<T as FloatElement>::from_f64(1e10))
        }
    }

    /// Calculate the mechanical index from peak rarefactional pressure in MPa
    /// and the square root of center frequency in MHz.
    ///
    /// The caller supplies any required derating in the input pressure.
    /// Returns zero when either acoustic input is absent.
    ///
    /// # Errors
    /// Returns an error for a negative or non-finite pressure amplitude, a
    /// nonpositive or non-finite frequency, or an out-of-range result.
    pub fn mechanical_index(&self) -> Result<Dimensionless<T>> {
        let Some((pressure, frequency)) = self.acoustic_pressure.zip(self.acoustic_frequency)
        else {
            return Ok(Dimensionless::from_base(<T as NumericElement>::ZERO));
        };
        let pressure_pa = pressure.into_base().to_f64();
        if !pressure_pa.is_finite() || pressure_pa < 0.0 {
            return Err(Error::InvalidInput(
                "Peak rarefactional pressure must be finite and nonnegative".to_owned(),
            ));
        }
        let frequency_mhz = frequency_in_megahertz(frequency).ok_or_else(|| {
            Error::InvalidInput("Acoustic center frequency must be finite and positive".to_owned())
        })?;
        let pressure_mpa = Pressure::from_base(pressure_pa).in_unit::<Megapascal>();
        let index = Dimensionless::from_base(pressure_mpa / frequency_mhz.sqrt()).cast::<T>();
        if !index.into_base().is_finite() {
            return Err(Error::InvalidInput(
                "Mechanical index exceeds the scalar range".to_owned(),
            ));
        }
        Ok(index)
    }

    /// Estimate sonoluminescence probability based on regime.
    pub fn sonoluminescence_probability(&self) -> T {
        self.classify_regime().sonoluminescence_probability()
    }

    /// Estimate damage potential on a 0–1 scale.
    pub fn damage_potential(&self) -> T {
        self.classify_regime().damage_potential()
    }

    /// Estimate the regime-based hemolysis risk on a 0–1 scale.
    pub fn hemolysis_risk(&self) -> T {
        self.classify_regime().hemolysis_risk()
    }
}

fn frequency_in_megahertz<T: FloatElement>(frequency: Frequency<T>) -> Option<f64> {
    // Widen before applying the unit scale so it is representable even for f16.
    let frequency_mhz = Frequency::from_base(frequency.into_base().to_f64()).in_unit::<Megahertz>();
    (frequency_mhz.is_finite() && frequency_mhz > 0.0).then_some(frequency_mhz)
}
