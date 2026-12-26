//! Linear Return-to-Isotropy pressure-strain model (Rotta, 1951).
//!
//! ### Theorem: Linear Relaxation
//!
//! ```text
//! Φ_ij = −C₁ (ε/k) (⟨u_i'u_j'⟩ − (2/3)k δ_ij) = −C₁ ε a_ij
//! ```
//!
//! **Proof**: Without mean shear `dk/dt = −ε`, so the anisotropy
//! `a_ij = ⟨u_i'u_j'⟩/k − (2/3)δ_ij` obeys `da_ij/dt = −(C₁ − 1)(ε/k) a_ij`. For
//! `C₁ > 1` it decays to zero, the isotropic state (Rotta, 1951).

use eunomia::RealField;

/// Compute `Φ_xx`, `Φ_xy` and `Φ_yy` for the linear return-to-isotropy (Rotta, 1951)
/// model. The trace is zero, so `Φ_zz = −Φ_xx − Φ_yy`.
///
/// # Arguments
/// * `c1` — Rotta constant (≈ 1.8)
/// * `a` — anisotropy `a_ij = ⟨u_i'u_j'⟩/k − (2/3)δ_ij`, as `[a_xx, a_xy, a_yy]`
/// * `epsilon` — dissipation rate ε
#[inline]
pub fn pressure_strain_linear<T: RealField>(c1: T, a: [T; 3], epsilon: T) -> [T; 3] {
    a.map(|a| -c1 * epsilon * a)
}
