//! Cavitation regime types.

use eunomia::{FloatElement, NumericElement};
use serde::{Deserialize, Serialize};

/// Host fluid for the Apfel–Holland optimal-nucleus acoustic threshold fit.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize)]
pub enum AcousticCavitationMedium {
    /// Water fit.
    #[default]
    Water,
    /// Blood fit.
    Blood,
}

/// Cavitation regime types
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum CavitationRegime {
    /// No cavitation occurring
    None,
    /// Stable oscillating cavitation
    Stable,
    /// Transient inertial cavitation
    Inertial,
    /// Mixed regime (both stable and inertial present)
    Mixed,
}

impl CavitationRegime {
    pub(super) fn sonoluminescence_probability<T: FloatElement>(self) -> T {
        match self {
            Self::None => <T as NumericElement>::ZERO,
            Self::Stable => T::from_f64(0.7),
            Self::Inertial => T::from_f64(0.95),
            Self::Mixed => T::from_f64(0.8),
        }
    }

    pub(super) fn damage_potential<T: FloatElement>(self) -> T {
        match self {
            Self::None => <T as NumericElement>::ZERO,
            Self::Stable => T::from_f64(0.1),
            Self::Inertial => <T as NumericElement>::ONE,
            Self::Mixed => T::from_f64(0.6),
        }
    }

    pub(super) fn hemolysis_risk<T: FloatElement>(self) -> T {
        match self {
            Self::None => <T as NumericElement>::ZERO,
            Self::Stable => T::from_f64(0.05),
            Self::Inertial => <T as NumericElement>::ONE,
            Self::Mixed => T::from_f64(0.4),
        }
    }
}
