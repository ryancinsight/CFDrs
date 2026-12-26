//! Pressure-strain correlation model implementations.
//!
//! Three variants are provided, selected at runtime via [`super::PressureStrainModel`]:
//! - **Linear** (Rotta, 1951): `Φ_ij = −C₁ ε a_ij`
//! - **Quadratic** (Sarkar & Speziale, 1990): quadratic return to isotropy
//! - **SSG** (Speziale-Sarkar-Gatski, 1991): full non-linear formulation with the mean
//!   strain and rotation
//!
//! The anisotropy is `a_ij = ⟨u_i'u_j'⟩/k − (2/3)δ_ij` for the first two and
//! `b_ij = a_ij/2` for SSG, as in the publications. Every function returns the three
//! components in the plane of the mean flow, in m²/s³. The tensor is redistributive, so
//! `Φ_zz = −Φ_xx − Φ_yy`.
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

pub mod linear;
pub mod quadratic;
pub mod ssg;

pub use linear::pressure_strain_linear;
pub use quadratic::pressure_strain_quadratic;
pub use ssg::{SsgConstants, pressure_strain_ssg};
