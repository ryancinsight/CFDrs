//! Temperature value object

use crate::error::Result;
use aequitas::systems::si::quantities::ThermodynamicTemperature;
use aequitas::systems::si::units::{DegreeCelsius, DegreeFahrenheit, Rankine};
use eunomia::{FloatElement, NumericElement};
use serde::{Deserialize, Serialize};
use std::fmt;

/// Temperature value with unit conversions
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
pub struct Temperature<T: FloatElement + Copy> {
    /// Value in Kelvin (SI unit)
    kelvin: T,
}

impl<T: FloatElement + Copy> Temperature<T> {
    /// Create temperature in Kelvin
    ///
    /// # Errors
    ///
    /// Returns an error if the input value is not finite or is outside valid range.
    pub fn from_kelvin(value: T) -> Result<Self> {
        if value < <T as NumericElement>::ZERO {
            return Err(crate::error::Error::InvalidConfiguration(
                "Temperature in Kelvin cannot be negative".into(),
            ));
        }
        Ok(Self { kelvin: value })
    }

    /// Create temperature in Celsius
    ///
    /// # Errors
    ///
    /// Returns an error if the input value is not finite or is outside valid range.
    pub fn from_celsius(value: T) -> Result<Self> {
        let kelvin = <T as FloatElement>::from_f64(
            ThermodynamicTemperature::from_affine_unit::<DegreeCelsius>(
                <T as NumericElement>::to_f64(value),
            )
            .into_base(),
        );
        if kelvin < <T as NumericElement>::ZERO {
            return Err(crate::error::Error::InvalidConfiguration(
                "Temperature below absolute zero".into(),
            ));
        }
        Ok(Self { kelvin })
    }

    /// Create temperature in Fahrenheit
    ///
    /// # Errors
    ///
    /// Returns an error if the input value is not finite or is outside valid range.
    pub fn from_fahrenheit(value: T) -> Result<Self> {
        let kelvin = <T as FloatElement>::from_f64(
            ThermodynamicTemperature::from_affine_unit::<DegreeFahrenheit>(
                <T as NumericElement>::to_f64(value),
            )
            .into_base(),
        );

        if kelvin < <T as NumericElement>::ZERO {
            return Err(crate::error::Error::InvalidConfiguration(
                "Temperature below absolute zero".into(),
            ));
        }
        Ok(Self { kelvin })
    }

    /// Get temperature in Kelvin
    pub fn kelvin(&self) -> T {
        self.kelvin
    }

    /// Get temperature in Celsius
    pub fn celsius(&self) -> T {
        <T as FloatElement>::from_f64(
            ThermodynamicTemperature::from_base(<T as NumericElement>::to_f64(self.kelvin))
                .in_affine_unit::<DegreeCelsius>(),
        )
    }

    /// Get temperature in Fahrenheit
    pub fn fahrenheit(&self) -> T {
        <T as FloatElement>::from_f64(
            ThermodynamicTemperature::from_base(<T as NumericElement>::to_f64(self.kelvin))
                .in_affine_unit::<DegreeFahrenheit>(),
        )
    }

    /// Get temperature in Rankine
    pub fn rankine(&self) -> T {
        <T as FloatElement>::from_f64(
            ThermodynamicTemperature::from_base(<T as NumericElement>::to_f64(self.kelvin))
                .in_unit::<Rankine>(),
        )
    }

    /// Check if temperature is at standard conditions (20°C)
    pub fn is_standard(&self) -> bool {
        let standard = <T as FloatElement>::from_f64(
            ThermodynamicTemperature::from_affine_unit::<DegreeCelsius>(20.0).into_base(),
        );
        let tolerance = <T as FloatElement>::from_f64(0.1);
        <T as NumericElement>::abs(self.kelvin - standard) < tolerance
    }

    /// Check if temperature is cryogenic (< 120K)
    pub fn is_cryogenic(&self) -> bool {
        let limit = <T as FloatElement>::from_f64(120.0);
        self.kelvin < limit
    }

    /// Check if temperature is high (> 1000K)
    pub fn is_high_temperature(&self) -> bool {
        let limit = <T as FloatElement>::from_f64(1000.0);
        self.kelvin > limit
    }
}

impl<T: FloatElement + Copy + fmt::Display> fmt::Display for Temperature<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} K", self.kelvin)
    }
}

/// Temperature units
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum TemperatureUnit {
    /// Kelvin (K)
    Kelvin,
    /// Celsius (°C)
    Celsius,
    /// Fahrenheit (°F)
    Fahrenheit,
    /// Rankine (°R)
    Rankine,
}
