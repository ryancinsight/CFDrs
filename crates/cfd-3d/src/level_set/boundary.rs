//! Axial level-set closure for cell-centred physical grids.
//!
//! The default is linear extrapolation of the nearest two stage values;
//! a singleton axis is constant. This preserves affine signed distances,
//! including those crossing an exterior face. It is an extrapolative
//! numerical boundary, not prescribed inflow, periodicity or contact angle.

use cfd_core::CfdScalar;
use eunomia::FloatElement;

/// Read an axial stencil value, extending only outside the physical grid.
#[inline]
pub(super) fn sample<T: CfdScalar>(
    state: &[T],
    idx: usize,
    coord: usize,
    extent: usize,
    stride: usize,
    offset: isize,
) -> T {
    if extent == 1 {
        return state[idx];
    }
    let pos = coord as isize + offset;
    let end = extent as isize - 1;
    if pos < 0 {
        let edge = idx - coord * stride;
        state[edge]
            + <T as FloatElement>::from_f64((-pos) as f64) * (state[edge] - state[edge + stride])
    } else if pos > end {
        let edge = idx + (extent - 1 - coord) * stride;
        state[edge]
            + <T as FloatElement>::from_f64((pos - end) as f64)
                * (state[edge] - state[edge - stride])
    } else if offset < 0 {
        state[idx - offset.unsigned_abs() * stride]
    } else {
        state[idx + offset as usize * stride]
    }
}
