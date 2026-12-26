//! Quadratic return-to-isotropy model (Sarkar & Speziale, 1990).
//!
//! ### Theorem: Quadratic Slow Redistribution
//!
//! ```text
//! Φ_ij = −C₁ ε a_ij + C₂ ε (a_ik a_kj − (1/3) a_kl a_kl δ_ij),    C₁ = 1.7, C₂ = 1.05
//! ```
//!
//! This is the slow part of the model of Speziale, Sarkar & Gatski (1991), which has the
//! constants 3.4 and 4.2 for `b_ij = a_ij/2`. It is the general isotropic function of
//! `a_ij` up to second order. The trace of both terms is zero.
//!
//! The model contains no mean velocity gradient. It describes how turbulence returns to
//! isotropy after a distortion. In a sustained shear it tends to one-component
//! turbulence, because nothing opposes the production of `⟨u'u'⟩` alone; use
//! [`PressureStrainModel::SSG`](super::super::PressureStrainModel::SSG) there.
//!
//! **Reference**: Sarkar, S. & Speziale, C. G. (1990). A simple nonlinear model for the
//! return to isotropy in turbulence. *Phys. Fluids A* 2(1), 84-93.

use eunomia::RealField;

/// Compute `Φ_xx`, `Φ_xy` and `Φ_yy` for the quadratic return-to-isotropy model.
///
/// # Arguments
/// * `c1`, `c2` — constants for `a_ij`
/// * `a` — anisotropy `a_ij = ⟨u_i'u_j'⟩/k − (2/3)δ_ij`, as `[a_xx, a_xy, a_yy]`
/// * `epsilon` — dissipation rate ε
#[inline]
pub fn pressure_strain_quadratic<T: RealField>(
    c1: T,
    c2: T,
    [xx, xy, yy]: [T; 3],
    epsilon: T,
) -> [T; 3] {
    let zz = -(xx + yy);
    let third_square =
        T::from_f64(1.0 / 3.0) * (xx * xx + yy * yy + zz * zz + T::from_f64(2.0) * xy * xy);
    [
        epsilon * (c2 * (xx * xx + xy * xy - third_square) - c1 * xx),
        epsilon * (c2 * (xx + yy) * xy - c1 * xy),
        epsilon * (c2 * (xy * xy + yy * yy - third_square) - c1 * yy),
    ]
}
