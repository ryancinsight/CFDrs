//! Cavitation regime classification: stable vs. inertial cavitation.
//!
//! ## Cavitation Regimes
//!
//! ### Stable Cavitation
//! Bubbles oscillate about equilibrium radius without collapse.
//! Less damaging to materials and biological cells.
//!
//! ### Inertial Cavitation
//! Bubbles grow rapidly and collapse violently. Produces shock waves,
//! microjets, and high local temperatures.
//!
//! ## Mathematical Criteria
//!
//! ### Blake Threshold
//! ```math
//! P_Blake = P_v + 4σ/(3R_c)
//! ```
//!
//! ### Inertial Cavitation Threshold (Apfel & Holland 1991)
//! ```math
//! P_opt[MPa] = (K · f[MHz])^(1/a)
//! ```
//! The fit describes short-pulse acoustic excitation of optimally sized
//! nuclei. The coefficients are `(a, K) = (2.10, 0.06)` for water and
//! `(1.67, 0.13)` for blood, as reported in Leighton (2007),
//! [doi:10.1016/j.pbiomolbio.2006.07.024](https://doi.org/10.1016/j.pbiomolbio.2006.07.024).

/// Cavitation regime analysis results and reporting.
mod analysis;
/// Cavitation regime classifier.
mod classifier;
/// Cavitation regime types.
mod types;

pub use analysis::CavitationRegimeAnalysis;
pub use classifier::CavitationRegimeClassifier;
pub use types::{AcousticCavitationMedium, CavitationRegime};

#[cfg(test)]
mod tests;
