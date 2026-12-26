//! Reynolds stress production term.
//!
//! ### Theorem: Exact Production (Pope, 2000; Launder et al., 1975)
//!
//! ```text
//! P_ij = −⟨u_i'u_k'⟩ ∂U_j/∂x_k − ⟨u_j'u_k'⟩ ∂U_i/∂x_k
//! ```
//!
//! This is **not** the Boussinesq approximation `P_ij = −2 ν_t S_ij`.
//! The full tensor contraction captures anisotropy generation within the
//! second-moment closure (Launder, Reece & Rodi, 1975).

use super::tensor::ReynoldsStressTensor;
use eunomia::RealField;

/// Compute `P_xx`, `P_xy` and `P_yy` for a mean flow in the plane.
///
/// `P_zz` is zero, so the production of `k` is `P_k = (P_xx + P_yy)/2`.
///
/// # Arguments
/// * `stress` — `[⟨u'u'⟩, ⟨u'v'⟩, ⟨v'v'⟩]`
/// * `velocity_gradient` — `[[dU/dx, dU/dy], [dV/dx, dV/dy]]`
#[inline]
pub fn production_tensor<T: RealField>(
    [xx, xy, yy]: [T; 3],
    velocity_gradient: &[[T; 2]; 2],
) -> [T; 3] {
    let [[du_dx, du_dy], [dv_dx, dv_dy]] = *velocity_gradient;
    let two = T::from_f64(2.0);
    [
        -two * (xx * du_dx + xy * du_dy),
        -(xx * dv_dx + xy * dv_dy + xy * du_dx + yy * du_dy),
        -two * (xy * dv_dx + yy * dv_dy),
    ]
}

/// Compute the production tensor component `P_ij` at grid point `(x, y)`.
///
/// # Arguments
/// * `rs` — current Reynolds stress tensor field
/// * `velocity_gradient` — `[[dU/dx, dU/dy], [dV/dx, dV/dy]]` at `(x, y)`
/// * `i, j` — tensor index pair (symmetric: `(i,j) == (j,i)`)
/// * `x, y` — grid point indices
#[inline]
pub fn production_term<T: RealField + Copy>(
    rs: &ReynoldsStressTensor<T>,
    velocity_gradient: &[[T; 2]; 2],
    i: usize,
    j: usize,
    x: usize,
    y: usize,
) -> T {
    let stress = [rs.xx[[x, y]], rs.xy[[x, y]], rs.yy[[x, y]]];
    let [xx, xy, yy] = production_tensor(stress, velocity_gradient);
    match (i, j) {
        (0, 0) => xx,
        (0, 1) | (1, 0) => xy,
        (1, 1) => yy,
        _ => T::ZERO,
    }
}
