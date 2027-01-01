//! Pressure value object

use crate::error::Result;
use aequitas::systems::si::{
    dimensions,
    units::{Bar, MillimeterOfMercury, PoundPerSquareInch, StandardAtmosphere},
};
use aequitas::unit::LinearUnit;
use eunomia::{FloatElement, NumericElement};
use serde::{Deserialize, Serialize};
use std::fmt;

/// Pressure value with unit conversions
#[derive(Debug, Clone, Copy, PartialEq, PartialOrd, Serialize, Deserialize)]
#[serde(bound(deserialize = "T: Deserialize<'de>"))]
pub struct Pressure<T: FloatElement + Copy> {
    /// Value in Pascals (SI unit)
    #[serde(deserialize_with = "deserialize_pascals")]
    pascals: T,
}

fn deserialize_pascals<'de, T, D>(deserializer: D) -> std::result::Result<T, D::Error>
where
    T: FloatElement + Deserialize<'de>,
    D: serde::Deserializer<'de>,
{
    Pressure::from_pascals(T::deserialize(deserializer)?)
        .map(|value| value.pascals)
        .map_err(serde::de::Error::custom)
}

impl<T: FloatElement + Copy> Pressure<T> {
    /// Create zero pressure
    #[must_use]
    pub fn zero() -> Self {
        Self {
            pascals: <T as NumericElement>::ZERO,
        }
    }

    /// Create pressure in Pascals
    ///
    /// # Errors
    ///
    /// Returns an error if the input value is not finite or is outside valid range.
    pub fn from_pascals(value: T) -> Result<Self> {
        if !value.is_finite() {
            return Err(crate::error::Error::InvalidConfiguration(
                "Pressure in pascals must be finite".into(),
            ));
        }
        Ok(Self { pascals: value })
    }

    /// Bar and atmosphere exceed binary16's largest finite value even when
    /// the result fits. Use the associated accumulator for the scale and
    /// product (identity for binary32/64), rounding once to storage.
    #[inline]
    fn from_unit<U: LinearUnit<dimensions::Pressure>>(value: T) -> Result<Self> {
        let pa = value.to_accumulator() * T::Accumulator::from_f64(U::SCALE);
        // MAX_VALUE is infinity for IEEE types and the finite endpoint
        // for saturating types. Reject saturation before narrowing.
        if !pa.is_finite() || pa.abs() > T::MAX_VALUE.to_accumulator() {
            return Err(crate::error::Error::InvalidConfiguration(
                "Pressure exceeds the representable range".into(),
            ));
        }
        Self::from_pascals(T::from_accumulator(pa))
    }

    #[inline]
    fn in_unit<U: LinearUnit<dimensions::Pressure>>(&self) -> T {
        T::from_accumulator(self.pascals.to_accumulator() / T::Accumulator::from_f64(U::SCALE))
    }

    /// Create pressure in bar
    ///
    /// # Errors
    ///
    /// Returns an error if the input value is not finite or is outside valid range.
    pub fn from_bar(value: T) -> Result<Self> {
        Self::from_unit::<Bar>(value)
    }

    /// Create pressure in PSI
    ///
    /// # Errors
    ///
    /// Returns an error if the input value is not finite or is outside valid range.
    pub fn from_psi(value: T) -> Result<Self> {
        Self::from_unit::<PoundPerSquareInch>(value)
    }

    /// Get pressure in Pascals
    pub fn pascals(&self) -> T {
        self.pascals
    }

    /// Get pressure in bar
    pub fn bar(&self) -> T {
        self.in_unit::<Bar>()
    }

    /// Get pressure in PSI
    pub fn psi(&self) -> T {
        self.in_unit::<PoundPerSquareInch>()
    }

    /// Get pressure in atmospheres
    pub fn atmospheres(&self) -> T {
        self.in_unit::<StandardAtmosphere>()
    }

    /// Get pressure in mmHg
    pub fn mmhg(&self) -> T {
        self.in_unit::<MillimeterOfMercury>()
    }

    /// Check if pressure is gauge (relative to atmospheric)
    pub fn is_gauge(&self) -> bool {
        use crate::physics::constants::physics::thermo::P_ATM;
        self.pascals < <T as FloatElement>::from_f64(P_ATM)
    }
}

impl<T: FloatElement + Copy + fmt::Display> fmt::Display for Pressure<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{} Pa", self.pascals)
    }
}

/// Pressure units
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum PressureUnit {
    /// Pascals (Pa)
    Pascal,
    /// Bar
    Bar,
    /// Pounds per square inch (PSI)
    Psi,
    /// Atmospheres
    Atmosphere,
    /// Millimeters of mercury
    MmHg,
    /// Kilopascals
    KiloPascal,
    /// Megapascals
    MegaPascal,
}
