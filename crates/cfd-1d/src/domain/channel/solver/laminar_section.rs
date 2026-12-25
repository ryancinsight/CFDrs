//! Fully developed laminar flow through one channel, per unit flow rate.

use super::shape_factors::poiseuille_number;
use crate::domain::channel::geometry::ChannelGeometry;
use cfd_core::CfdScalar;
use eunomia::{FloatElement, NumericElement};

/// The two geometric factors that turn a flow rate into a pressure drop and a
/// wall shear rate.
///
/// Both follow from the [Poiseuille number](poiseuille_number), so they hold
/// for every cross-section that it covers. They depend on the geometry alone:
/// a solver that evaluates many flow rates builds one `LaminarSection` per
/// channel.
#[derive(Debug, Clone, Copy)]
pub(crate) struct LaminarSection<T> {
    /// `R/μ = Po·L/(2·A·D_h²)` \[m⁻³]
    resistance_per_viscosity: T,
    /// `γ̇_w/Q = Po/(8·A·D_h)` \[m⁻³]
    wall_shear_per_flow: T,
}

impl<T: CfdScalar> LaminarSection<T> {
    /// Hydraulic resistance `R = Po·μ·L/(2·A·D_h²)`; `128μL/(πD⁴)` for a tube.
    pub(crate) fn resistance(&self, viscosity: T) -> T {
        self.resistance_per_viscosity * viscosity
    }

    /// Wall shear rate `γ̇_w = Po·|Q|/(8·A·D_h)`, averaged over the perimeter;
    /// `32|Q|/(πD³)` for a tube.
    ///
    /// The force balance `Δp·A = μ·γ̇_w·P·L` defines the average, so it is
    /// consistent with [`Self::resistance`] for every shape.
    pub(crate) fn wall_shear_rate(&self, flow_rate: T) -> T {
        self.wall_shear_per_flow * <T as NumericElement>::abs(flow_rate)
    }
}

impl<T: CfdScalar> ChannelGeometry<T> {
    /// Evaluate the laminar flow factors of this channel.
    pub(crate) fn laminar_section(&self) -> LaminarSection<T> {
        let po = poiseuille_number(&self.cross_section);
        let hydraulic_diameter = self.hydraulic_diameter().into_base();
        let area_diameter = self.area().into_base() * hydraulic_diameter;
        LaminarSection {
            resistance_per_viscosity: po * self.length.into_base()
                / (<T as FloatElement>::from_f64(2.0) * area_diameter * hydraulic_diameter),
            wall_shear_per_flow: po / (<T as FloatElement>::from_f64(8.0) * area_diameter),
        }
    }
}
