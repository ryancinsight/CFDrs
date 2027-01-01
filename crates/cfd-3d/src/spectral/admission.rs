//! Grid metadata is cheap to construct. Validate the layouts actually used
//! by the complete operator before allocating any axes or field buffers.
//! Apollo admits axes, Leto owns logical strides and element count, and
//! Rust's array layout includes the byte and alignment limits of each owner.
//! Individual allocations must fit independently. This is no guarantee
//! that the machine has enough free memory for a particular simulation.

use apollo_fft::{Complex64, Shape3D};
use cfd_core::error::{Error, Result};
use core::alloc::Layout;
use leto::Vector3;

pub(crate) fn cells((x, y, z): (usize, usize, usize)) -> Result<usize> {
    Shape3D::new(x, y, z).map_err(|e| Error::InvalidConfiguration(e.to_string()))?;
    let layout = leto::Layout::c_contiguous([x, y, z])
        .map_err(|e| Error::InvalidConfiguration(e.to_string()))?;
    let count = layout.size();
    if Layout::array::<Vector3<f64>>(count).is_err()
        || Layout::array::<Complex64>(count).is_err()
        || Layout::array::<f64>(count).is_err()
    {
        return Err(Error::InvalidConfiguration(format!(
            "spectral grid ({x}, {y}, {z}) exceeds addressable field storage"
        )));
    }
    Ok(count)
}
