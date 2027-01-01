//! A public config can be modified after construction. Apply this same
//! admission rule to its actual values before the solver allocates axes.
use super::{Error, PeriodicPseudospectralDnsConfig, Result};
use crate::spectral::admission::cells;

impl PeriodicPseudospectralDnsConfig {
    pub(super) fn validate(&self) -> Result<usize> {
        let count = cells(self.dimensions)?;
        let (nx, ny, nz) = self.dimensions;
        let (lx, ly, lz) = self.lengths;
        let nu = self.kinematic_viscosity;
        let dt = self.time_step;
        if !nu.is_finite() || nu < 0.0 {
            return Err(Error::InvalidConfiguration(
                "kinematic viscosity must be finite and non-negative".into(),
            ));
        }
        if !dt.is_finite() || dt <= 0.0 {
            return Err(Error::InvalidConfiguration(
                "time step must be finite and positive".into(),
            ));
        }

        // Every nonconstant axis has a fundamental and maximal magnitude
        // floor(n/2) * 2π/L. Addition and multiplication of nonnegative
        // values are monotone. Check the projection reciprocal at the
        // smallest nonzero square and the solver denominator at the corner,
        // preserving the execution order of the floating-point operations.
        let mut max_square = 0.;
        for (size, length) in [(nx, lx), (ny, ly), (nz, lz)] {
            if !length.is_finite() || length <= 0. {
                return Err(Error::InvalidConfiguration(
                    "domain lengths must be finite and positive".into(),
                ));
            }
            if size == 1 {
                continue;
            }
            let step = std::f64::consts::TAU / length;
            if !(step * step).recip().is_finite() {
                return Err(Error::InvalidConfiguration(
                    "fundamental mode cannot be inverted".into(),
                ));
            }
            let peak = (size / 2) as f64 * step;
            max_square += peak * peak;
        }
        if !max_square.is_finite() || !(1. + nu * max_square * dt).is_finite() {
            return Err(Error::InvalidConfiguration(
                "spectral mode or viscous denominator exceeds finite range".into(),
            ));
        }
        Ok(count)
    }
}
