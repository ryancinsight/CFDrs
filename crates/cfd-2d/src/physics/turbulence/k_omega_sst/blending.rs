//! SST blending functions and cross-diffusion computation.
//!
//! # SST Blending Functions (Menter, Kuntz & Langtry 2003)
//!
//! All quantities are kinematic: the published form with every density divided
//! out.
//!
//! ## Theorem: F1 Blending Function
//!
//! The primary blending function determines the transition between
//! k-ω (near-wall) and k-ε (freestream) behavior:
//!
//! ```text
//! F₁ = tanh(arg₁⁴),  arg₁ = min[max(√k / (β* ω y), 500ν / (y² ω)), 4σ_ω₂ k / (CD_kω y²)]
//! ```
//!
//! where the cross-diffusion term is:
//! ```text
//! CD_kω = max(2σ_ω₂ (1/ω) (∂k/∂xⱼ)(∂ω/∂xⱼ), 10⁻¹⁰)
//! ```
//!
//! The floor belongs to `arg₁` alone. The ω equation uses the cross-diffusion
//! itself, which may be negative; see [`cross_diffusion`].
//!
//! **Proof**: Close to a wall `√k / (β* ω y)` and `500ν / (y² ω)` are `O(1)` or
//! larger, so `F₁ → 1` and the k-ω constants apply. In the freestream both
//! arguments of the maximum fall with `y` while `CD_kω` sits on its floor, which
//! makes the third argument large; the minimum discards it and `F₁ → 0`. The
//! fourth power makes the switch sharp: `arg₁ = 0.3` gives `F₁ = 0.008`.
//!
//! ## Theorem: F2 Blending Function
//!
//! ```text
//! F₂ = tanh[max(2√k / (β* ω y), 500ν / (y² ω))²]
//! ```
//!
//! F₂ controls the eddy viscosity limiter in the Bradshaw assumption region.
//!
//! # References
//! - Menter, F.R. (1994). AIAA Journal, 32(8), 1598-1605.
//! - Menter, F.R., Kuntz, M. & Langtry, R. (2003). Turbulence, Heat and
//!   Mass Transfer 4:625-632.
//! - NASA Turbulence Modeling Resource, "The Menter Shear Stress Transport
//!   Turbulence Model", variant SST-2003.

use super::super::constants::{K_MIN, OMEGA_MIN, SST_BETA_STAR, SST_SIGMA_OMEGA2};
use super::super::scalar_transport::larger;
use aequitas::systems::si::quantities::KinematicViscosity;
use eunomia::{FloatElement, NumericElement, RealField};

/// Floor of `CD_kω` in the F1 argument (Menter, Kuntz & Langtry 2003).
const CROSS_DIFFUSION_FLOOR: f64 = 1e-10;

/// Cross-diffusion `2 σ_ω₂ (∇k · ∇ω) / ω` of the ω equation, in `1/s²`.
///
/// The value keeps its sign. It is zero on the edge of the grid, where the
/// central stencil does not fit.
pub fn cross_diffusion<T: RealField>(
    k: &[T],
    omega: &[T],
    idx: usize,
    nx: usize,
    ny: usize,
    dx: T,
    dy: T,
) -> T {
    let i = idx % nx;
    let j = idx / nx;

    if i == 0 || i == nx - 1 || j == 0 || j == ny - 1 {
        return T::ZERO;
    }

    // ∇k · ∇ω with central differences
    let four = T::from_f64(4.0);
    let grad_dot = (k[idx + 1] - k[idx - 1]) * (omega[idx + 1] - omega[idx - 1]) / (four * dx * dx)
        + (k[idx + nx] - k[idx - nx]) * (omega[idx + nx] - omega[idx - nx]) / (four * dy * dy);

    let sigma_omega2 = T::from_f64(SST_SIGMA_OMEGA2);
    T::from_f64(2.0) * sigma_omega2 * grad_dot / omega[idx].max_scalar(T::from_f64(OMEGA_MIN))
}

/// SST blending functions `(F₁, F₂)` at one point.
///
/// Both are 1 on a wall (`y = 0`).
///
/// # Arguments
/// * `k`, `omega` - Turbulent kinetic energy and specific dissipation rate
/// * `y` - Wall distance
/// * `molecular_viscosity` - Molecular viscosity ν
/// * `cross_diffusion` - Signed cross-diffusion, see [`cross_diffusion`]
#[inline]
pub fn blending_functions_at<T: RealField>(
    k: T,
    omega: T,
    y: T,
    molecular_viscosity: KinematicViscosity<T>,
    cross_diffusion: T,
) -> (T, T) {
    let inverse_omega = T::ONE / omega.max_scalar(T::from_f64(OMEGA_MIN));
    let [x1, x2] = blending_arguments(
        k,
        inverse_omega,
        T::ONE / y,
        molecular_viscosity.into_base(),
        cross_diffusion,
    );
    (switch(x1), switch(x2))
}

/// The arguments `arg₁⁴` and `arg₂²` of the hyperbolic tangents in `F₁` and `F₂`.
///
/// # Arguments
/// * `k` - Turbulent kinetic energy
/// * `inverse_omega`, `inverse_y` - `1/ω` and `1/y`, infinite on a wall
/// * `nu` - Molecular viscosity
/// * `cross_diffusion` - Signed cross-diffusion, see [`cross_diffusion`]
#[inline]
pub(super) fn blending_arguments<T: RealField>(
    k: T,
    inverse_omega: T,
    inverse_y: T,
    nu: T,
    cross_diffusion: T,
) -> [T; 2] {
    let k = larger(T::from_f64(K_MIN), k);
    let inverse_omega_y = inverse_omega * inverse_y;
    let turbulent =
        <T as NumericElement>::sqrt(k) * T::from_f64(1.0 / SST_BETA_STAR) * inverse_omega_y;
    let viscous = T::from_f64(500.0) * nu * inverse_omega_y * inverse_y;
    let cross_diffusion = larger(T::from_f64(CROSS_DIFFUSION_FLOOR), cross_diffusion);
    let outer = T::from_f64(4.0 * SST_SIGMA_OMEGA2) * k * inverse_y * inverse_y / cross_diffusion;

    let near_wall = larger(turbulent, viscous);
    let arg1 = if near_wall < outer { near_wall } else { outer };
    let arg2 = larger(turbulent + turbulent, viscous);
    let square = arg1 * arg1;
    [square * square, arg2 * arg2]
}

/// `tanh(x)` for `x ≥ 0`, to an absolute error of round-off.
///
/// `1 − tanh(20)` is 8e-18. Below that, one exponential costs less than the library
/// function, which also keeps the relative error for small `x`.
#[inline]
pub(super) fn switch<T: RealField>(x: T) -> T {
    if x > T::from_f64(20.0) {
        return T::ONE;
    }
    let exponential = <T as FloatElement>::exp(x + x);
    (exponential - T::ONE) / (exponential + T::ONE)
}

/// Compute SST blending functions F1 and F2 for all grid points.
///
/// F1 and F2 are stored in the provided mutable slices.
pub fn compute_blending_functions<T: RealField>(
    f1: &mut [T],
    f2: &mut [T],
    k: &[T],
    omega: &[T],
    wall_distance: &[T],
    molecular_viscosity: KinematicViscosity<T>,
    nx: usize,
    ny: usize,
    dx: T,
    dy: T,
) {
    for idx in 0..k.len() {
        (f1[idx], f2[idx]) = blending_functions_at(
            k[idx],
            omega[idx],
            wall_distance[idx],
            molecular_viscosity,
            cross_diffusion(k, omega, idx, nx, ny, dx, dy),
        );
    }
}

/// Blend coefficient between k-ω (set 1) and k-ε (set 2) using F1.
///
/// `φ = F₁ · φ₁ + (1 − F₁) · φ₂`
#[inline]
pub fn blend_coefficient<T: RealField>(coef1: f64, coef2: f64, f1: T) -> T {
    let c1 = T::from_f64(coef1);
    let c2 = T::from_f64(coef2);
    f1 * c1 + (T::ONE - f1) * c2
}
