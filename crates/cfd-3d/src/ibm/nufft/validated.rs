//! Check grid and sample dimensions before entering Apollo.
use apollo_fft::Complex64;
use apollo_nufft::{
    UniformGrid3D, nufft_type1_3d as apollo_nufft_type1_3d,
    nufft_type2_3d as apollo_nufft_type2_3d, position3_from_metres,
};
use cfd_core::error::{Error, Result};
use leto::Array3;

pub(super) fn nufft_type1_3d(
    positions: &[(f64, f64, f64)],
    values: &[Complex64],
    grid: UniformGrid3D,
) -> Result<Array3<Complex64>> {
    if positions.len() != values.len() {
        return Err(Error::DimensionMismatch {
            expected: positions.len(),
            actual: values.len(),
        });
    }
    Ok(apollo_nufft_type1_3d(
        position3_from_metres(positions),
        values,
        grid,
    ))
}

pub(super) fn nufft_type2_3d(
    positions: &[(f64, f64, f64)],
    modes: &Array3<Complex64>,
    grid: UniformGrid3D,
) -> Result<Vec<Complex64>> {
    if modes.shape() != [grid.nx(), grid.ny(), grid.nz()] {
        return Err(Error::DimensionMismatch {
            expected: grid.nx() * grid.ny() * grid.nz(),
            actual: modes.size(),
        });
    }
    Ok(apollo_nufft_type2_3d(
        position3_from_metres(positions),
        modes,
        grid,
    ))
}
