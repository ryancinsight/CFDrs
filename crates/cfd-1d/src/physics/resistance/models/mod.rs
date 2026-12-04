//! Core resistance models for 1D flow calculations.

pub mod bahrami_universal;
mod conductance;
mod darcy_weisbach;
mod entrance;
mod hagen_poiseuille;
mod junction_loss;
mod membrane;
mod rectangular;
mod serpentine;
pub mod slug_flow;
#[cfg(test)]
mod tests;
pub(crate) mod traits;
mod venturi;

pub use conductance::{cascade_treatment_flow_fractions, parallel_channel_flow_fractions};
pub use darcy_weisbach::DarcyWeisbachModel;
pub use entrance::{
    CombinationMethod, EntranceEffectsModel, durst_entrance_k, durst_entrance_length,
    durst_resistance_multiplier,
};
pub use hagen_poiseuille::HagenPoiseuilleModel;
pub(crate) use junction_loss::minor_loss_coefficient;
pub use junction_loss::{JunctionFlowDirection, JunctionLossModel, JunctionType};
pub use membrane::MembranePoreModel;
pub use rectangular::{RectangularChannelModel, rectangular_duct_poiseuille_number};
pub use serpentine::{
    BendType, SerpentineAnalysis, SerpentineCrossSection, SerpentineModel, bayat_rezai_enhancement,
};
pub use slug_flow::SlugFlowModel;
pub use traits::{FlowConditions, ResistanceModel};
pub use venturi::{ExpansionType, VenturiAnalysis, VenturiGeometry, VenturiModel};
