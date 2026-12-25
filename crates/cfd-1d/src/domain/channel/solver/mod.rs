//! Channel flow solver implementations.
//!
//! This module decomposes channel flow computation into four sub-modules
//! following the Single Responsibility Principle:
//!
//! | Module | Responsibility |
//! |--------|---------------|
//! | [`geometry_impls`] | `ChannelGeometry` cross-section methods (`area`, `D_h`, `P`) |
//! | [`shape_factors`] | Poiseuille number `Po = f·Re` for each cross-section shape |
//! | [`laminar_section`] | Resistance and wall shear of one channel per unit flow |
//! | [`flow_resistance`] | `Channel` resistance computation (Stokes/laminar/turbulent/slip) |
//!
//! # Governing Physics
//!
//! The hydraulic resistance `R = ΔP / Q` for each flow regime is derived from
//! the Darcy-Weisbach equation and the Poiseuille number:
//!
//! ```text
//! R = Po · μ · L / (2 · A · D_h²)    (laminar / Stokes)
//! R = f · ρ · L · V / (2 · D_h · A)  (turbulent, f from exact Colebrook-White)
//! R_slip = R_lam / (1 + C_s·Kn)      (Maxwell slip, Kn = λ/D_h, C_s = 8 for a tube)
//! ```

mod flow_resistance;
mod geometry_impls;
mod laminar_section;
pub mod shape_factors;

pub(crate) use laminar_section::LaminarSection;

#[cfg(test)]
mod tests;
