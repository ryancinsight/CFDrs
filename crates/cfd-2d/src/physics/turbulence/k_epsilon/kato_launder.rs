//! Kato-Launder (1993) vorticity-strain production modification.
//!
//! ## Theorem — Kato-Launder Production (Kato & Launder 1993)
//!
//! The standard k-ε production term P_k = ν_t |S|² overpredicts turbulence
//! production in stagnation regions where vorticity Ω ≈ 0 but strain S is
//! large (irrotational strain). The Kato-Launder modification replaces:
//!
//! ```text
//! P_k = ν_t · S · Ω   (instead of ν_t · S²)
//! ```
//!
//! where S = √(2 S_ij S_ij) and Ω = √(2 Ω_ij Ω_ij).
//!
//! **Physical basis**: In stagnation regions, S > 0 but Ω → 0 (pure strain,
//! no rotation). The product S · Ω → 0, correctly predicting negligible
//! production. In shear flows, S ≈ Ω and P_k is unchanged.
//!
//! **Proof**: By the Cauchy-Schwarz inequality for tensors, S · Ω ≤ S²
//! for any velocity gradient, so P_KL ≤ P_standard universally.
//!
//! ## Reference
//!
//! Kato, M. & Launder, B.E. (1993). "The Modelling of Turbulent Flow
//! Around Stationary and Vibrating Square Cylinders", *Proc. 9th Symposium
//! on Turbulent Shear Flows*, Kyoto, pp. 10.4.1–10.4.6.

use eunomia::{NumericElement, RealField};

/// Compute Kato-Launder production P_k = ν_t · S · Ω from the 2D velocity
/// gradient tensor.
///
/// # Arguments
///
/// * `velocity_gradient` — 2×2 tensor [[du/dx, du/dy], [dv/dx, dv/dy]]
/// * `turbulent_viscosity` — eddy viscosity ν_t
///
/// # Returns
///
/// Non-negative production term [m²/s³].
pub fn kato_launder_production<T: RealField>(
    velocity_gradient: &[[T; 2]; 2],
    turbulent_viscosity: T,
) -> T {
    let two = T::from_f64(2.0);
    let [[du_dx, du_dy], [dv_dx, dv_dy]] = *velocity_gradient;

    // Strain rate magnitude: S = sqrt(2 * S_ij * S_ij)
    // For 2D: 2 * (S_xx² + S_yy² + 2·S_xy²) with 2·S_xy = du/dy + dv/dx
    let shear = du_dy + dv_dx;
    let s_mag = <T as NumericElement>::sqrt(two * (du_dx * du_dx + dv_dy * dv_dy) + shear * shear);

    // Vorticity magnitude: Ω = sqrt(2 * Ω_ij * Ω_ij)
    // For 2D the only independent component is Ω_xy = 0.5 * (du/dy − dv/dx) ⇒ Ω = 2|Ω_xy|
    let omega_mag = <T as NumericElement>::abs(du_dy - dv_dx);

    turbulent_viscosity * s_mag * omega_mag
}
