//! Cavitation regime analysis results and reporting.

use aequitas::systems::si::quantities::{Dimensionless, Length, Pressure};
use aequitas::systems::si::units::{Meter, Percent};
use aequitas::unit::{Prefixed, prefixes::Micro};
use eunomia::FloatElement;
use serde::{Deserialize, Serialize};

use crate::error::Result;

use super::classifier::CavitationRegimeClassifier;
use super::types::CavitationRegime;

/// Cavitation regime analysis results
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CavitationRegimeAnalysis<T: FloatElement + Copy> {
    /// Identified regime
    pub regime: CavitationRegime,
    /// Blake threshold pressure (Pa)
    pub blake_threshold: Pressure<T>,
    /// Acoustic inertial threshold pressure amplitude (Pa), when available.
    pub inertial_threshold: Option<Pressure<T>>,
    /// Cavitation number
    pub cavitation_number: Dimensionless<T>,
    /// Mechanical index (for acoustic cavitation)
    pub mechanical_index: Dimensionless<T>,
    /// Estimated maximum bubble radius (m)
    pub max_bubble_radius: Length<T>,
    /// Sonoluminescence probability (0-1)
    pub sonoluminescence_probability: T,
    /// Material damage potential (0-1)
    pub damage_potential: T,
    /// Hemolysis risk (0-1)
    pub hemolysis_risk: T,
}

impl<T: FloatElement + Copy> CavitationRegimeClassifier<T> {
    /// Perform comprehensive regime analysis
    ///
    /// # Errors
    /// Returns an error if the acoustic inputs cannot produce a valid
    /// mechanical index.
    pub fn analyze(&self) -> Result<CavitationRegimeAnalysis<T>> {
        let mechanical_index = self.mechanical_index()?;
        let blake_threshold = self.blake_threshold();
        let inertial_threshold = self.inertial_threshold();
        let min_pressure = self.minimum_pressure();
        let regime = if min_pressure >= blake_threshold {
            CavitationRegime::None
        } else {
            self.classify_after_inception(min_pressure, inertial_threshold)
        };

        Ok(CavitationRegimeAnalysis {
            regime,
            blake_threshold,
            inertial_threshold,
            cavitation_number: self.estimated_cavitation_number(min_pressure),
            mechanical_index,
            max_bubble_radius: self.estimate_max_radius(regime),
            sonoluminescence_probability: regime.sonoluminescence_probability(),
            damage_potential: regime.damage_potential(),
            hemolysis_risk: regime.hemolysis_risk(),
        })
    }
}

impl<T: FloatElement + Copy + std::fmt::Display> std::fmt::Display for CavitationRegimeAnalysis<T> {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "Cavitation Regime Analysis:\n\
             Regime: {:?}\n\
             Blake Threshold: {} Pa\n\
             Inertial Threshold: ",
            self.regime,
            self.blake_threshold.into_base(),
        )?;
        if let Some(threshold) = self.inertial_threshold {
            writeln!(f, "{} Pa", threshold.into_base())?;
        } else {
            writeln!(f, "unavailable")?;
        }
        write!(
            f,
            "Cavitation Number: {}\n\
             Mechanical Index: {}\n\
             Max Bubble Radius: {} μm\n\
             Sonoluminescence Probability: {:.1}%\n\
             Damage Potential: {:.1}%\n\
             Hemolysis Risk: {:.1}%",
            self.cavitation_number.into_base(),
            self.mechanical_index.into_base(),
            Length::from_base(self.max_bubble_radius.into_base().to_f64())
                .in_unit::<Prefixed<Micro, Meter>>(),
            Dimensionless::from_base(self.sonoluminescence_probability.to_f64())
                .in_unit::<Percent>(),
            Dimensionless::from_base(self.damage_potential.to_f64()).in_unit::<Percent>(),
            Dimensionless::from_base(self.hemolysis_risk.to_f64()).in_unit::<Percent>(),
        )
    }
}
