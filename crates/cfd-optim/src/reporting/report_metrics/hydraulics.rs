//! Mechanical power and captured work per processed volume.

use aequitas::systems::si::quantities::{EnergyPerVolume, Power, Pressure, VolumetricFlowRate};
use eunomia::FloatElement;

/// For positive flow Q, hydraulic power is Δp Q. During any interval t > 0,
/// the captured work η Δp Q t is distributed over Q t of processed volume.
/// Cancel Q t before evaluation so neither rounding nor overflow of power
/// changes the specific work. One Pa is one J/m³. The report writer alone
/// converts that quantity to J/mL.
#[inline]
pub(super) fn hydraulic_metrics<T: FloatElement>(
    drop: Pressure<T>,
    flow: VolumetricFlowRate<T>,
    capture: T,
) -> (Power<T>, EnergyPerVolume<T>) {
    (drop * flow, drop * capture)
}
