//! Menter (2003) SST production limiter.
//!
//! # Theorem — Production Limiter (Menter, Kuntz & Langtry 2003)
//!
//! The turbulence production term in the k-equation is limited to prevent
//! unphysical kinetic energy buildup in stagnation regions:
//!
//! ```text
//! P_k = min(P_k_unlimited, C_lim · β* · k · ω)
//! ```
//!
//! where `C_lim = 10` (standard value) and `β* = 0.09`. Both sides are per unit
//! mass [m²/s³].
//!
//! **Proof**: In stagnation regions, the strain rate `S` can be large while
//! the turbulent kinetic energy `k` is small, causing `P_k = ν_t S² >> ε`.
//! The limiter bounds `P_k` to be at most `C_lim` times the dissipation rate,
//! preventing runaway growth that would violate the realizability condition
//! `2k/3 >= max(u'², v'², w'²)`.
//!
//! # References
//! - Menter, F.R., Kuntz, M. & Langtry, R. (2003). "Ten Years of Industrial
//!   Experience with the SST Turbulence Model", *Turbulence, Heat and Mass
//!   Transfer* 4:625-632.

use crate::physics::turbulence::scalar_transport::smaller;
use eunomia::RealField;

/// Production limit as a multiple of the dissipation rate.
pub(super) const PRODUCTION_LIMIT: f64 = 10.0;

/// Apply the Menter (2003) SST production limiter.
///
/// Returns `min(P_k, C_lim · β* · k · ω)` with `C_lim = 10`.
///
/// # Arguments
/// - `p_k` — unlimited production term `ν_t · 2 · S_ij · S_ij` [m²/s³]
/// - `k` — turbulent kinetic energy [m²/s²]
/// - `omega` — specific dissipation rate [1/s]
/// - `beta_star` — model constant (0.09 for SST)
#[inline]
#[must_use]
pub fn limit_production<T: RealField>(p_k: T, k: T, omega: T, beta_star: T) -> T {
    smaller(p_k, T::from_f64(PRODUCTION_LIMIT) * beta_star * k * omega)
}
