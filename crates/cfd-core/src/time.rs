//! Simulation time points and strictly positive steps.
//!
//! A time **point** is [`Instant`]. A strictly positive advance is [`StepSize`].
//! A duration that may be zero stays an aequitas [`Time`]. Both horae types are
//! `repr(transparent)` over that `Time`, so a kernel reads the same scalar it
//! stored before the field was typed.
//!
//! A point and a step are different types, so they cannot be swapped:
//!
//! ```compile_fail
//! use cfd_core::time::step_from_seconds;
//!
//! fn main() {
//!     let Ok(step) = step_from_seconds(1.0e-3_f64) else {
//!         return;
//!     };
//!     let _point: cfd_core::time::Instant<f64> = step;
//! }
//! ```
//!
//! [`Time`]: aequitas::systems::si::quantities::Time

use aequitas::systems::si::quantities::Time;
use eunomia::{FloatElement, NumericElement};
use serde::{Deserialize, Deserializer, Serialize, Serializer};

pub use horae::time::{Instant, StepSize, TimeError};

/// Simulation instant at a finite number of SI seconds.
///
/// # Errors
///
/// Returns [`TimeError::NonFinite`] when `seconds` is NaN or infinite.
pub fn instant_from_seconds<T>(seconds: T) -> Result<Instant<T>, TimeError>
where
    T: FloatElement,
{
    Instant::new(Time::from_base(seconds))
}

/// Strictly positive step from a number of SI seconds.
///
/// # Errors
///
/// Returns [`TimeError::NonFinite`] for NaN or infinity and
/// [`TimeError::NonPositiveStep`] for zero or a negative value.
pub fn step_from_seconds<T>(seconds: T) -> Result<StepSize<T>, TimeError>
where
    T: FloatElement,
{
    StepSize::new(Time::from_base(seconds))
}

/// The simulation epoch, `t = 0`.
///
/// Zero is finite, so constructing the epoch does not fail.
#[must_use]
pub fn epoch<T>() -> Instant<T>
where
    T: FloatElement,
{
    match Instant::new(Time::from_base(<T as NumericElement>::ZERO)) {
        Ok(instant) => instant,
        Err(_) => unreachable!("zero seconds is a finite simulation instant"),
    }
}

/// SI seconds stored in an instant.
///
/// This is the scalar the untyped `time: T` field used to hold.
#[must_use]
pub fn instant_seconds<T>(instant: Instant<T>) -> T
where
    T: FloatElement + Copy,
{
    instant.into_time().into_base()
}

/// SI seconds stored in a step.
#[must_use]
pub fn step_seconds<T>(step: StepSize<T>) -> T
where
    T: FloatElement + Copy,
{
    step.into_time().into_base()
}

/// Serialize an instant as its SI seconds, the checkpoint and CSV representation.
///
/// # Errors
///
/// Returns the serializer error from the scalar.
pub fn serialize_instant<S, T>(instant: &Instant<T>, serializer: S) -> Result<S::Ok, S::Error>
where
    S: Serializer,
    T: FloatElement + Serialize,
{
    instant.as_time().as_base().serialize(serializer)
}

/// Deserialize an instant from SI seconds.
///
/// # Errors
///
/// Returns an error when the scalar is missing or is not a finite time.
pub fn deserialize_instant<'de, D, T>(deserializer: D) -> Result<Instant<T>, D::Error>
where
    D: Deserializer<'de>,
    T: FloatElement + Deserialize<'de>,
{
    let seconds = T::deserialize(deserializer)?;
    Instant::new(Time::from_base(seconds)).map_err(serde::de::Error::custom)
}

#[cfg(test)]
mod tests {
    use super::{epoch, instant_from_seconds, instant_seconds, step_from_seconds, step_seconds};

    #[test]
    fn epoch_is_zero_seconds() {
        assert_eq!(instant_seconds(epoch::<f64>()), 0.0);
    }

    #[test]
    fn advance_matches_scalar_addition() {
        let start = instant_from_seconds(1.25_f64).expect("finite start");
        let step = step_from_seconds(1.0e-3).expect("positive step");
        let advanced = start.advance(step).expect("finite sum");

        assert_eq!(instant_seconds(advanced), 1.25 + 1.0e-3);
        assert_eq!(step_seconds(step), 1.0e-3);
        let elapsed = advanced.duration_since(start).expect("later than start");
        // Subtraction of the stored instants is the duration; it is within one
        // ulp of the step that was added.
        assert!((step_seconds(elapsed) - step_seconds(step)).abs() <= 1.0e-15);
    }

    #[test]
    fn zero_and_non_finite_steps_are_rejected() {
        assert!(step_from_seconds(0.0_f64).is_err());
        assert!(step_from_seconds(-1.0_f64).is_err());
        assert!(instant_from_seconds(f64::NAN).is_err());
        assert!(instant_from_seconds(f64::INFINITY).is_err());
    }
}
