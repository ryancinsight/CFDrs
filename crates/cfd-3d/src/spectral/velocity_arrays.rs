//! Conversions between a [`VelocityField`] and per-component 3-D arrays.
//!
//! The pseudospectral DNS and the spectral forcing both transform each
//! velocity component separately, so they split a field into `u`, `v`, `w`
//! arrays before the FFTs and join the arrays back afterwards. The field
//! stores its samples x-fastest: sample `(i, j, k)` sits at
//! `k·nx·ny + j·nx + i`.

use crate::atlas_array::value;
use cfd_core::physics::fluid_dynamics::VelocityField;
use eunomia::NumericElement;
use leto::Array3;
use leto::geometry::Vector3;

/// Split `velocity` into its `u`, `v`, `w` component arrays of shape
/// `[nx, ny, nz]`.
pub(crate) fn split_components<T: NumericElement>(
    velocity: &VelocityField<T>,
) -> (Array3<T>, Array3<T>, Array3<T>) {
    let (nx, ny, nz) = velocity.dimensions;
    let sample = |[i, j, k]: [usize; 3]| velocity.components[(k * ny + j) * nx + i];
    (
        Array3::from_shape_fn([nx, ny, nz], |index| sample(index).x),
        Array3::from_shape_fn([nx, ny, nz], |index| sample(index).y),
        Array3::from_shape_fn([nx, ny, nz], |index| sample(index).z),
    )
}

/// Join component arrays of shape `dimensions` into a velocity field.
pub(crate) fn join_components<T: NumericElement>(
    dimensions: (usize, usize, usize),
    u: &Array3<T>,
    v: &Array3<T>,
    w: &Array3<T>,
) -> VelocityField<T> {
    let (nx, ny, nz) = dimensions;
    let mut components = Vec::with_capacity(nx * ny * nz);
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let index = [i, j, k];
                components.push(Vector3::new(
                    value(u, index),
                    value(v, index),
                    value(w, index),
                ));
            }
        }
    }
    VelocityField {
        components,
        dimensions,
    }
}

#[cfg(test)]
mod tests {
    use super::{join_components, split_components};
    use cfd_core::physics::fluid_dynamics::VelocityField;
    use leto::geometry::Vector3;

    #[test]
    fn split_then_join_round_trips_x_fastest_layout() {
        let dimensions = (3, 2, 2);
        let components = (0..12)
            .map(|n| {
                let n = f64::from(n);
                Vector3::new(n, 10.0 + n, 20.0 + n)
            })
            .collect();
        let field = VelocityField {
            components,
            dimensions,
        };
        let (u, v, w) = split_components(&field);
        // Sample (i, j, k) = (1, 1, 1) is stored at 1·6 + 1·3 + 1 = 10.
        assert_eq!(*u.get([1, 1, 1]).expect("in bounds"), 10.0);
        assert_eq!(*v.get([2, 0, 1]).expect("in bounds"), 18.0);
        assert_eq!(*w.get([0, 1, 0]).expect("in bounds"), 23.0);
        let joined = join_components(dimensions, &u, &v, &w);
        assert_eq!(joined.dimensions, dimensions);
        assert_eq!(joined.components, field.components);
    }
}
