//! # k-ω SST Turbulence Model
//!
//! ## Mathematical Foundation
//!
//! The k-ω SST (Shear Stress Transport) model was developed by Menter (1994).
//! It combines the robust near-wall performance of the k-ω model with
//! the freestream independence of the k-ε model through blending functions.
//!
//! ## Module Structure
//!
//! | Module | Responsibility |
//! |--------|---------------|
//! | [`blending`] | F1/F2 blending functions, cross-diffusion, coefficient blending |
//! | [`limiter`] | Menter (2003) SST production limiter |
//! | [`wall_specific_dissipation`] | ω on a smooth wall |
//! | [`KOmegaSSTModel`] | `KOmegaSSTModel` struct and `TurbulenceModel` trait impl |
//!
//! ## Governing Equations
//!
//! The model is the 2003 version, in kinematic form: the density is divided out of
//! every term.
//!
//! **k equation**: `∂k/∂t + Uⱼ ∂k/∂xⱼ = ∂/∂xⱼ[(ν + σₖ νₜ) ∂k/∂xⱼ] + P̃ₖ − β* k ω`
//!
//! **ω equation**: `∂ω/∂t + Uⱼ ∂ω/∂xⱼ = ∂/∂xⱼ[(ν + σω νₜ) ∂ω/∂xⱼ] + γ P̃ₖ/νₜ − β ω² + 2(1 − F₁) σω₂ ∇k·∇ω/ω`
//!
//! **Production**: `P̃ₖ = min(νₜ S², 10 β* k ω)` with `S = √(2 SᵢⱼSᵢⱼ)`
//!
//! **Eddy viscosity**: `νₜ = a₁ k / max(a₁ ω, S F₂)` (Bradshaw assumption)
//!
//! ## Realizability
//!
//! `k` and `ω` stay positive by construction: transport is a convex combination of
//! old values within its stability limit, production is a source, and dissipation and
//! a negative cross-diffusion are implicit sinks. The floors `k_min` and `ω_min` only
//! keep ratios such as `k/ω` defined.
//!
//! ## References
//! - Menter, F.R. (1994). AIAA Journal, 32(8), 1598-1605.
//! - Menter, F.R., Kuntz, M. & Langtry, R. (2003). Turbulence, Heat and
//!   Mass Transfer 4:625-632.
//! - Wilcox, D.C. (2008). *Turbulence Modeling for CFD*. DCW Industries.

pub mod blending;
pub mod limiter;
mod model;
mod wall;

pub use limiter::limit_production;
pub use model::KOmegaSSTModel;
pub use wall::wall_specific_dissipation;

#[cfg(test)]
mod channel_tests;
#[cfg(test)]
mod tests;
