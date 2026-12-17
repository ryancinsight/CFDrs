//! Level Set Method for interface tracking in 3D multiphase flows
//!
//! The Level Set method represents interfaces as the zero level set of a
//! signed distance function, providing accurate interface tracking.
//!
//! # Theorem — Signed-Distance Invariant Under Reinitialization
//!
//! Godunov reinitialization conditions the signed-distance field while
//! anchoring the original linearly interpolated grid-edge crossings.
//! It is not an exactly conservative volume transport scheme.

mod advection;
mod boundary;
pub mod config;
mod reinitialization;
pub mod solver;
mod weno;

// Re-export main types
pub use config::LevelSetConfig;
pub use solver::LevelSetSolver;
