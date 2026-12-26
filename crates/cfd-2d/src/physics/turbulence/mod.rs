//! Turbulence modeling for 2D CFD simulations
//!
//! Implements various turbulence models including:
//! - k-ε model (RANS)
//! - k-ω SST model (RANS)
//! - Reynolds Stress Transport Model (RSTM) (RANS)
//! - Spalart-Allmaras model (RANS)
//! - Smagorinsky LES model (LES)
//! - Sigma SGS model (LES)
//! - Vreman SGS model (LES)
//! - MILES (Monotone Integrated LES) (LES)
//! - Detached Eddy Simulation (DES)
//! - Wall functions for near-wall treatment
//!
//! # Theorem
//! The turbulence model must satisfy the realizability conditions for the Reynolds stress tensor.
//!
//! **Proof sketch**:
//! For any turbulent flow, the Reynolds stress tensor $\tau_{ij} = -\rho \overline{u_i^\prime u_j^\prime}$
//! must be positive semi-definite. This requires that the turbulent kinetic energy $k \ge 0$
//! and the normal stresses $\overline{u_i^\prime u_i^\prime} \ge 0$. The implemented model
//! enforces these constraints either through exact transport equations or bounded eddy-viscosity
//! formulations, ensuring physical realizability and numerical stability.

pub mod boundary_conditions;
pub mod constants;
pub mod constants_validation;
pub mod des;
pub mod k_epsilon;
pub mod k_omega_sst;
pub mod les_smagorinsky;
pub mod reynolds_stress;
pub(crate) mod scalar_transport;
pub mod spalart_allmaras;
pub mod traits;
pub mod validation;
pub mod wall_functions;

pub use boundary_conditions::{TurbulenceBoundaryCondition, TurbulenceBoundaryManager};
pub use constants::*;
pub use constants_validation::{
    ConstantsValidationResult, TurbulenceConstantsValidator, run_turbulence_constants_validation,
};
pub use des::DetachedEddySimulation;
pub use k_epsilon::KEpsilonModel;
pub use k_omega_sst::KOmegaSSTModel;
pub use les_smagorinsky::{MilesLES, SigmaModel, SmagorinskyLES, VremanModel};
pub use reynolds_stress::{PressureStrainModel, ReynoldsStressModel, ReynoldsStressTensor};
pub use spalart_allmaras::SpalartAllmaras;
pub use traits::{LESTurbulenceModel, TurbulenceModel};
pub use validation::{
    TurbulenceValidator, ValidationResult, run_les_benchmark_suite, run_rans_benchmark_suite,
    run_turbulence_validation,
};
pub use wall_functions::{WallFunction, WallTreatment};

// Literature-based validation tests
#[cfg(test)]
mod literature_validation_tests;

// Comprehensive k-ω SST tests
#[cfg(test)]
#[path = "k_omega_sst_tests.rs"]
mod k_omega_sst_tests;

// RANS closures against independently computed values
#[cfg(test)]
mod rans_reference_tests;
