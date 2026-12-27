//! Reynolds-Averaged Navier-Stokes (RANS) turbulence models
use super::fields::FlowField;
use super::turbulence::TurbulenceModel;
use aequitas::systems::si::quantities::AbsorbedDoseRate;
use eunomia::NumericElement;

/// Turbulent dissipation rate ε (m²/s³).
///
/// The dimension is the same coherent SI axis as absorbed dose rate. This
/// alias is the readable name at the RANS boundary.
pub type TurbulentDissipationRate<T = f64> = AbsorbedDoseRate<T>;

/// Base trait for RANS models
pub trait RANSModel<T: NumericElement>: TurbulenceModel<T> {
    /// Turbulent dissipation rate ε at each stored location.
    fn dissipation_rate(&self, flow_field: &FlowField<T>) -> Vec<TurbulentDissipationRate<T>>;

    /// Get model constants
    fn constants(&self) -> &dyn std::any::Any;
}
