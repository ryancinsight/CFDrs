//! Realizable k-ε variant: strain-rate-dependent C_μ.
//!
//! ## Theorem — Realizable C_μ (Shih, Zhu & Lumley 1995)
//!
//! The standard k-ε model uses a fixed C_μ = 0.09. The Realizable variant
//! makes C_μ a function of the mean strain rate:
//!
//! ```text
//! C_μ = 1 / (A₀ + A_s · S̃ · k / ε)
//! ```
//!
//! where:
//! - A₀ = 4.04 (calibrated constant ensuring C_μ ≤ 1/4.04 ≈ 0.247)
//! - A_s = √6 · cos φ, φ = ⅓ arccos(√6 · W)
//! - W = S_ij S_jk S_ki / S̃³ (third invariant of the strain tensor)
//! - S̃ = √(2 S_ij S_ij) (strain rate magnitude)
//!
//! **Proof sketch**: The denominator A₀ + A_s·S̃·k/ε ≥ A₀ > 0 by
//! construction, so C_μ ∈ (0, 1/A₀]. For S̃ → 0, C_μ → 1/A₀ ≈ 0.247.
//! For S̃ → ∞, C_μ → 0, preventing stagnation-region over-prediction.
//!
//! ## Reference
//!
//! Shih, T.-H., Zhu, J., & Lumley, J. L. (1995). A New Reynolds Stress
//! Algebraic Equation Model. *Computers & Fluids*, 24(3), 227–238.

use super::model::KEpsilonModel;
use crate::physics::turbulence::constants::{EPSILON_MIN, REALIZABLE_A0};
use crate::physics::turbulence::scalar_transport::larger;
use cfd_core::physics::constants::mathematical::numeric::{ONE_HALF, TWO};
use eunomia::{NumericElement, RealField};

/// Compute the Realizable C_μ from local strain rate, k, and ε.
///
/// Returns the local realizable C_μ value, bounded in (0, 1/A₀].
pub fn realizable_c_mu<T: RealField>(
    model: &KEpsilonModel<T>,
    velocity_gradient: &[[T; 2]; 2],
    k: T,
    epsilon: T,
) -> T {
    let _ = model; // model fields not needed beyond this point; API future-proofing.
    local_c_mu(velocity_gradient, k, epsilon)
}

/// `cos(arccos(x)/3)` for `|x| ≤ √3/2`.
///
/// It is the largest root of `4y³ − 3y = x`. Newton's iteration starts from an
/// interpolating polynomial with a relative error of 4e-3 and is at round-off after three
/// steps. Unlike the library functions it compiles to vector instructions.
#[inline]
fn cosine_of_third<T: RealField>(x: T) -> T {
    let mut y = T::ZERO;
    for coefficient in [-0.0311, 0.0442, -0.0448, 0.1625, 0.866] {
        y = y * x + T::from_f64(coefficient);
    }
    for _ in 0..3 {
        let square = y * y;
        y = (T::from_f64(8.0) * y * square + x) / (T::from_f64(12.0) * square - T::from_f64(3.0));
    }
    y
}

/// [`realizable_c_mu`] without the model, whose fields it does not use.
///
/// The strain rate of a planar flow has the eigenvalues `a`, `b` and zero, so
/// `√6 W = √6 (a³ + b³)/(2a² + 2b²)^{3/2}`, which lies between `−√3/2` and `√3/2`.
#[inline]
pub(super) fn local_c_mu<T: RealField>(velocity_gradient: &[[T; 2]; 2], k: T, epsilon: T) -> T {
    let eps_safe = larger(T::from_f64(EPSILON_MIN), epsilon);
    let half = T::from_f64(ONE_HALF);

    // Build symmetric strain rate tensor S_ij = 0.5 * (du_i/dx_j + du_j/dx_i)
    let s00 = velocity_gradient[0][0];
    let s11 = velocity_gradient[1][1];
    let s01 = (velocity_gradient[0][1] + velocity_gradient[1][0]) * half;

    // S̃ = sqrt(2 * S_ij * S_ij)
    let two = T::from_f64(TWO);
    let s_sq = s00 * s00 + s11 * s11 + two * s01 * s01;
    let s_tilde = <T as NumericElement>::sqrt(two * s_sq);

    // Compute W = S_ij * S_jk * S_ki / S̃³  (third invariant)
    let ss00 = s00 * s00 + s01 * s01;
    let ss01 = s00 * s01 + s01 * s11;
    let ss11 = s01 * s01 + s11 * s11;

    let trace_s3 = ss00 * s00 + two * ss01 * s01 + ss11 * s11;

    let s_tilde_cubed = s_tilde * s_tilde * s_tilde;
    let s_tilde_min = T::from_f64(1e-30);

    let ratio = trace_s3 / s_tilde_cubed;
    let w = if s_tilde_cubed > s_tilde_min {
        ratio
    } else {
        T::ZERO
    };

    // A_s = √6 * cos(φ) with φ = (1/3) * arccos(√6 * W)
    let sqrt6 = T::from_f64(6.0_f64.sqrt());
    let a_s = sqrt6 * cosine_of_third(sqrt6 * w);

    // C_μ = 1 / (A₀ + A_s * S̃ * k / ε). A negative k counts as zero, so C_μ ≤ 1/A₀.
    let a0 = T::from_f64(REALIZABLE_A0);
    eps_safe / (a0 * eps_safe + larger(a_s * s_tilde * k, T::ZERO))
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    #[test]
    fn cosine_of_third_matches_the_library_functions() {
        let end = 0.75_f64.sqrt();
        for step in -1000..=1000 {
            let x = end * f64::from(step) / 1000.0;
            assert_relative_eq!(cosine_of_third(x), (x.acos() / 3.0).cos(), epsilon = 1e-15);
        }
    }

    /// The invariant stays within the range of `cosine_of_third` for every planar strain.
    #[test]
    fn third_invariant_of_a_planar_strain_is_bounded() {
        for step in 0..=2000 {
            let b = f64::from(step) / 1000.0 - 1.0;
            let w = (1.0 + b.powi(3)) / (2.0 * (1.0 + b * b)).powf(1.5);
            assert!(
                (6.0_f64.sqrt() * w).abs() <= 0.75_f64.sqrt() + 1e-15,
                "b = {b}"
            );
        }
    }
}
