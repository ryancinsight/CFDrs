//! Full SSG (Speziale-Sarkar-Gatski, 1991) pressure-strain model.
//!
//! ### Theorem: SSG Full Pressure-Strain
//! ```text
//! Φ_ij = − (C₁ ε + C₁* P) b_ij
//!        + C₂ ε (b_ik b_kj − 1/3 II_b δ_ij)
//!        + (C₃ − C₃* √II_b) k S_ij
//!        + C₄ k (b_ik S_jk + b_jk S_ik − 2/3 b_kl S_kl δ_ij)
//!        + C₅ k (b_ik W_jk + b_jk W_ik)
//! ```
//!
//! with `b_ij = <u_i u_j>/(2k) − δ_ij/3`, `S_ij = (∂U_i/∂x_j + ∂U_j/∂x_i)/2` and
//! `W_ij = (∂U_i/∂x_j − ∂U_j/∂x_i)/2`. The constants in [`SsgConstants`] belong to
//! this `b_ij`. For `a_ij = 2b_ij` they have other values.
//!
//! `W` is antisymmetric, so the last term is `−C₅ k (bW − Wb)_ij`. With the
//! opposite sign homogeneous shear has no realizable equilibrium.
//!
//! **Reference**: Speziale, Sarkar & Gatski, J. Fluid Mech. 227:245-272 (1991).

use eunomia::{NumericElement, RealField};

/// Constants of the SSG model for `b_ij = <u_i u_j>/(2k) − δ_ij/3`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SsgConstants<T> {
    /// Slow return to isotropy, `C₁`.
    pub c1: T,
    /// Production part of the return to isotropy, `C₁*`.
    pub c1_star: T,
    /// Quadratic slow term, `C₂`.
    pub c2: T,
    /// Isotropic rapid term, `C₃`.
    pub c3: T,
    /// Anisotropy correction of the isotropic rapid term, `C₃*`.
    pub c3_star: T,
    /// Strain coupling, `C₄`.
    pub c4: T,
    /// Rotation coupling, `C₅`.
    pub c5: T,
}

impl<T: RealField> Default for SsgConstants<T> {
    fn default() -> Self {
        Self {
            c1: T::from_f64(3.4),
            c1_star: T::from_f64(1.8),
            c2: T::from_f64(4.2),
            c3: T::from_f64(0.8),
            c3_star: T::from_f64(1.3),
            c4: T::from_f64(1.25),
            c5: T::from_f64(0.4),
        }
    }
}

/// Compute `Φ_xx`, `Φ_xy` and `Φ_yy` for the full SSG pressure-strain model.
///
/// # Arguments
/// * `constants` — model constants
/// * `b` — anisotropy `b_ij = <u_i u_j>/(2k) − δ_ij/3`, as `[b_xx, b_xy, b_yy]`
/// * `k`, `epsilon` — turbulent kinetic energy and its dissipation rate
/// * `velocity_gradient` — `[[∂U/∂x, ∂U/∂y], [∂V/∂x, ∂V/∂y]]`
#[inline]
pub fn pressure_strain_ssg<T: RealField>(
    constants: &SsgConstants<T>,
    [xx, xy, yy]: [T; 3],
    k: T,
    epsilon: T,
    velocity_gradient: &[[T; 2]; 2],
) -> [T; 3] {
    let two = T::from_f64(2.0);
    let half = T::from_f64(0.5);
    let third = T::from_f64(1.0 / 3.0);
    let [[s11, u_y], [v_x, s22]] = *velocity_gradient;
    let (s12, w12) = (half * (u_y + v_x), half * (u_y - v_x));

    let zz = -(xx + yy);
    let square = xx * xx + yy * yy + zz * zz + two * xy * xy;
    // P = −2k b:S for a solenoidal mean flow
    let b_colon_s = xx * s11 + yy * s22 + two * xy * s12;
    let production = -two * k * b_colon_s;

    let slow = -(constants.c1 * epsilon + constants.c1_star * production);
    let quadratic = constants.c2 * epsilon;
    let isotropic = (constants.c3 - constants.c3_star * <T as NumericElement>::sqrt(square)) * k;
    let strain = constants.c4 * k;
    let rotation = constants.c5 * k;

    let normal = |b: T, s: T, b_dot_b: T, b_dot_s: T, rotated: T| {
        slow * b
            + quadratic * (b_dot_b - third * square)
            + isotropic * s
            + strain * two * (b_dot_s - third * b_colon_s)
            + rotation * rotated
    };
    [
        normal(
            xx,
            s11,
            xx * xx + xy * xy,
            xx * s11 + xy * s12,
            two * xy * w12,
        ),
        slow * xy
            + quadratic * (xx + yy) * xy
            + isotropic * s12
            + strain * ((xx + yy) * s12 + xy * (s11 + s22))
            + rotation * (yy - xx) * w12,
        normal(
            yy,
            s22,
            xy * xy + yy * yy,
            xy * s12 + yy * s22,
            -two * xy * w12,
        ),
    ]
}
