//! Flow field operations
//!
//! Provides operations on flow fields including vorticity, divergence,
//! and other fluid mechanical quantities.
//!
//! The parallel writes are routed through the branded Melinoe partition
//! seam (`melinoe::brand_scope` + `moirai::par_partition_for_each_with_policy`):
//! the disjoint shards carry compile-time write-capability evidence, so a
//! concurrent write to overlapping cells is a type error, not a race
//! (ATLAS-THEMIS-MELINOE-ADOPTION-001).

use eunomia::{NumericElement, RealField};
use leto::geometry::Vector3;
use melinoe::MelinoeCell;
use moirai::melinoe_ext::par_partition_for_each_with_policy;
use moirai::{Adaptive, ParallelSlice};

use super::fields::VelocityField;

/// Operations on flow fields
pub struct FlowOperations;

impl FlowOperations {
    /// Calculate vorticity field (curl of velocity)
    #[must_use]
    pub fn vorticity<T: RealField + NumericElement + Copy + Send + Sync>(
        velocity: &VelocityField<T>,
    ) -> Vec<Vector3<T>> {
        let half = half::<T>();
        branded_fill_grid(velocity, |idx, i, j, k, nx, ny, nz, plane| {
            vorticity_at_point(velocity, idx, i, j, k, nx, ny, nz, plane, half)
        })
    }

    /// Calculate divergence field
    #[must_use]
    pub fn divergence<T: RealField + NumericElement + Copy + Send + Sync>(
        velocity: &VelocityField<T>,
    ) -> Vec<T> {
        let half = half::<T>();
        branded_fill_grid(velocity, |idx, i, j, k, nx, ny, nz, plane| {
            // Central differences with boundary handling
            let dudx = if i > 0 && i < nx - 1 {
                (velocity.components[idx + 1].x - velocity.components[idx - 1].x) * half
            } else {
                <T as NumericElement>::ZERO
            };

            let dvdy = if j > 0 && j < ny - 1 {
                (velocity.components[idx + nx].y - velocity.components[idx - nx].y) * half
            } else {
                <T as NumericElement>::ZERO
            };

            let dwdz = if k > 0 && k < nz - 1 {
                (velocity.components[idx + plane].z - velocity.components[idx - plane].z) * half
            } else {
                <T as NumericElement>::ZERO
            };

            dudx + dvdy + dwdz
        })
    }

    /// Calculate kinetic energy field
    #[must_use]
    pub fn kinetic_energy<T: RealField + NumericElement + Copy + Send + Sync>(
        velocity: &VelocityField<T>,
    ) -> Vec<T> {
        let half = half::<T>();

        // Use parallel iteration for better performance
        velocity
            .components
            .par()
            .map_collect(|v| half * v.norm_squared())
    }

    /// Calculate enstrophy field (`0.5 * |curl(velocity)|^2`)
    ///
    /// Fuses the curl evaluation and squared-norm reduction into a single
    /// branded parallel pass, avoiding an intermediate `Vec<Vector3<T>>`
    /// allocation.
    #[must_use]
    pub fn enstrophy<T: RealField + NumericElement + Copy + Send + Sync>(
        velocity: &VelocityField<T>,
    ) -> Vec<T> {
        let half = half::<T>();
        branded_fill_grid(velocity, |idx, i, j, k, nx, ny, nz, plane| {
            let w = vorticity_at_point(velocity, idx, i, j, k, nx, ny, nz, plane, half);
            half * w.norm_squared()
        })
    }
}

#[inline]
fn checked_grid_dims<T: NumericElement>(
    velocity: &VelocityField<T>,
) -> (usize, usize, usize, usize, usize) {
    let (nx, ny, nz) = velocity.dimensions;
    let plane = nx
        .checked_mul(ny)
        .expect("velocity field plane size overflow");
    let len = plane
        .checked_mul(nz)
        .expect("velocity field cell count overflow");
    assert!(
        velocity.components.len() >= len,
        "velocity field buffer has {} elements, expected at least {len}",
        velocity.components.len()
    );
    (nx, ny, nz, plane, len)
}

/// Fill a newly allocated `Vec<Out>` across disjoint branded Melinoe shards
/// without an upfront zero-fill pass.
///
/// The `Out: Copy` bound guarantees no destructor exists if `f` unwinds while
/// `out.len()` is still `0`.
#[inline]
fn branded_fill_grid<T, Out, F>(velocity: &VelocityField<T>, f: F) -> Vec<Out>
where
    T: NumericElement,
    Out: Copy + Send,
    F: Fn(usize, usize, usize, usize, usize, usize, usize, usize) -> Out + Send + Sync,
{
    let (nx, ny, nz, plane, len) = checked_grid_dims(velocity);
    let mut out = Vec::<Out>::with_capacity(len);

    if len > 0 {
        // Branded parallel write directly into uninitialized spare capacity:
        // skips a full-buffer zero-fill before every slot is overwritten.
        // The brand fuses disjoint shards to one scope so overlap would
        // fail to typecheck.
        melinoe::brand_scope(|_token| {
            let cells = MelinoeCell::from_mut_slice(&mut out.spare_capacity_mut()[..len]);
            par_partition_for_each_with_policy::<Adaptive, _, _>(
                cells,
                4096,
                |start, mut shard| {
                    let mut k = start / plane;
                    let rem = start - k * plane;
                    let mut j = rem / nx;
                    let mut i = rem - j * nx;
                    for (idx, cell) in (start..).zip(shard.iter_mut()) {
                        cell.write(f(idx, i, j, k, nx, ny, nz, plane));
                        i += 1;
                        if i == nx {
                            i = 0;
                            j += 1;
                            if j == ny {
                                j = 0;
                                k += 1;
                            }
                        }
                    }
                },
            );
        });
        // SAFETY: every slot in `0..len` was unconditionally initialized by
        // `cell.write(...)` across the disjoint shards covering `0..len`, and
        // `par_partition_for_each_with_policy` returned without panic. (On
        // panic, `out` keeps `len == 0` and frees cleanly; `Out: Copy`
        // guarantees no destructor.)
        unsafe {
            out.set_len(len);
        }
    }

    out
}

#[inline]
fn two<T: NumericElement>() -> T {
    <T as NumericElement>::ONE + <T as NumericElement>::ONE
}

#[inline]
fn half<T: NumericElement>() -> T {
    <T as NumericElement>::ONE / two::<T>()
}

// Helper function for vorticity calculation at a point
#[allow(clippy::similar_names, clippy::too_many_arguments)] // CFD derivatives use standard notation: dudx, dvdy, etc.
fn vorticity_at_point<T: RealField + NumericElement + Copy>(
    velocity: &VelocityField<T>,
    idx: usize,
    i: usize,
    j: usize,
    k: usize,
    nx: usize,
    ny: usize,
    nz: usize,
    plane: usize,
    half: T,
) -> Vector3<T> {
    // Calculate velocity gradients using central differences
    let (dwdy, dudy) = if j > 0 && j < ny - 1 {
        let plus = &velocity.components[idx + nx];
        let minus = &velocity.components[idx - nx];
        ((plus.z - minus.z) * half, (plus.x - minus.x) * half)
    } else {
        (<T as NumericElement>::ZERO, <T as NumericElement>::ZERO)
    };

    let (dvdz, dudz) = if k > 0 && k < nz - 1 {
        let plus = &velocity.components[idx + plane];
        let minus = &velocity.components[idx - plane];
        ((plus.y - minus.y) * half, (plus.x - minus.x) * half)
    } else {
        (<T as NumericElement>::ZERO, <T as NumericElement>::ZERO)
    };

    let (dwdx, dvdx) = if i > 0 && i < nx - 1 {
        let plus = &velocity.components[idx + 1];
        let minus = &velocity.components[idx - 1];
        ((plus.z - minus.z) * half, (plus.y - minus.y) * half)
    } else {
        (<T as NumericElement>::ZERO, <T as NumericElement>::ZERO)
    };

    // Vorticity = curl(velocity)
    Vector3::new(dwdy - dvdz, dudz - dwdx, dvdx - dudy)
}

#[cfg(test)]
mod tests {
    use super::{FlowOperations, VelocityField};
    use leto::geometry::Vector3;

    fn velocity_field(
        dimensions: (usize, usize, usize),
        component: impl Fn(usize, usize, usize) -> Vector3<f64>,
    ) -> VelocityField<f64> {
        let (nx, ny, nz) = dimensions;
        let mut components = Vec::with_capacity(nx * ny * nz);
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    components.push(component(i, j, k));
                }
            }
        }
        VelocityField {
            components,
            dimensions,
        }
    }

    #[test]
    fn constant_velocity_has_zero_divergence_and_vorticity() {
        let velocity = velocity_field((3, 3, 3), |_, _, _| Vector3::new(2.0, -1.0, 0.5));

        let divergence = FlowOperations::divergence(&velocity);
        let vorticity = FlowOperations::vorticity(&velocity);

        assert!(divergence.iter().all(|value| value.abs() < 1e-12));
        assert!(vorticity.iter().all(|value| value.norm() < 1e-12));
    }

    #[test]
    fn affine_velocity_divergence_matches_central_difference() {
        let velocity = velocity_field((3, 3, 3), |i, j, k| {
            Vector3::new(i as f64, j as f64, k as f64)
        });

        let divergence = FlowOperations::divergence(&velocity);
        let center_idx = 13;

        assert!((divergence[center_idx] - 3.0).abs() < 1e-12);
        assert_eq!(divergence[0], 0.0);
    }

    #[test]
    fn kinetic_energy_uses_half_velocity_norm_squared() {
        let velocity = velocity_field((1, 1, 1), |_, _, _| Vector3::new(2.0, 3.0, 6.0));

        let energy = FlowOperations::kinetic_energy(&velocity);

        assert_eq!(energy, vec![24.5]);
    }

    #[test]
    fn non_cubic_grid_incremental_indexing_matches_linear_coordinates() {
        let (nx, ny, nz) = (5, 4, 3);
        let velocity = velocity_field((nx, ny, nz), |i, j, k| {
            Vector3::new(
                2.0 * i as f64 + 3.0 * j as f64,
                4.0 * j as f64 - k as f64,
                5.0 * k as f64 + i as f64,
            )
        });

        let divergence = FlowOperations::divergence(&velocity);
        let vorticity = FlowOperations::vorticity(&velocity);

        for k in 1..(nz - 1) {
            for j in 1..(ny - 1) {
                for i in 1..(nx - 1) {
                    let idx = k * nx * ny + j * nx + i;
                    assert!((divergence[idx] - 11.0).abs() < 1e-12);
                    assert!((vorticity[idx].x - 1.0).abs() < 1e-12);
                    assert!((vorticity[idx].y - (-1.0)).abs() < 1e-12);
                    assert!((vorticity[idx].z - (-3.0)).abs() < 1e-12);
                }
            }
        }
    }

    #[test]
    fn multi_chunk_grid_matches_linear_curl_and_divergence() {
        // 17^3 = 4913 > chunk_size 4096, ensuring the second shard starts at
        // a non-zero boundary point (i=16, j=2, k=14, idx=4096).
        let (nx, ny, nz) = (17, 17, 17);
        let velocity = velocity_field((nx, ny, nz), |i, j, k| {
            Vector3::new(
                2.0 * i as f64 + 3.0 * j as f64,
                4.0 * j as f64 - k as f64,
                5.0 * k as f64 + i as f64,
            )
        });

        let divergence = FlowOperations::divergence(&velocity);
        let vorticity = FlowOperations::vorticity(&velocity);
        let plane = nx * ny;

        // Check every cell — interior, faces, edges, corners, and the shard seam.
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let idx = k * plane + j * nx + i;
                    let ix = i > 0 && i < nx - 1;
                    let iy = j > 0 && j < ny - 1;
                    let iz = k > 0 && k < nz - 1;
                    let expected_div = if ix { 2.0 } else { 0.0 }
                        + if iy { 4.0 } else { 0.0 }
                        + if iz { 5.0 } else { 0.0 };
                    let expected_wx = if iz { 1.0 } else { 0.0 };
                    let expected_wy = if ix { -1.0 } else { 0.0 };
                    let expected_wz = if iy { -3.0 } else { 0.0 };
                    assert!(
                        (divergence[idx] - expected_div).abs() < 1e-12,
                        "div mismatch at ({i},{j},{k}) idx={idx}"
                    );
                    assert!(
                        (vorticity[idx].x - expected_wx).abs() < 1e-12
                            && (vorticity[idx].y - expected_wy).abs() < 1e-12
                            && (vorticity[idx].z - expected_wz).abs() < 1e-12,
                        "vorticity mismatch at ({i},{j},{k}) idx={idx}"
                    );
                }
            }
        }
    }

    #[test]
    fn empty_and_singleton_grids_return_without_division_by_zero() {
        let empty = velocity_field((0, 5, 5), |_, _, _| Vector3::zeros());
        assert!(FlowOperations::divergence(&empty).is_empty());
        assert!(FlowOperations::vorticity(&empty).is_empty());

        let single = velocity_field((1, 1, 1), |_, _, _| Vector3::new(1.0, 2.0, 3.0));
        assert_eq!(FlowOperations::divergence(&single), vec![0.0]);
        assert_eq!(FlowOperations::vorticity(&single), vec![Vector3::zeros()]);
        assert_eq!(FlowOperations::enstrophy(&single), vec![0.0]);
        assert!(FlowOperations::enstrophy(&empty).is_empty());
    }

    #[test]
    fn fused_enstrophy_matches_half_vorticity_norm_squared() {
        let (nx, ny, nz) = (17, 17, 17);
        let velocity = velocity_field((nx, ny, nz), |i, j, k| {
            Vector3::new(
                2.0 * i as f64 + 3.0 * j as f64,
                4.0 * j as f64 - k as f64,
                5.0 * k as f64 + i as f64,
            )
        });

        let vorticity = FlowOperations::vorticity(&velocity);
        let enstrophy = FlowOperations::enstrophy(&velocity);
        assert_eq!(enstrophy.len(), vorticity.len());
        for (idx, (e, w)) in enstrophy.iter().zip(vorticity.iter()).enumerate() {
            let expected = 0.5 * w.norm_squared();
            assert!(
                (e - expected).abs() < 1e-12,
                "enstrophy mismatch at idx={idx}: got {e}, expected {expected}"
            );
        }
    }

    #[test]
    #[should_panic(expected = "velocity field buffer has 2 elements, expected at least 8")]
    fn vorticity_panics_on_short_velocity_buffer() {
        let velocity = VelocityField {
            components: vec![Vector3::<f64>::zeros(); 2],
            dimensions: (2, 2, 2),
        };
        let _ = FlowOperations::vorticity(&velocity);
    }

    #[test]
    #[should_panic(expected = "velocity field buffer has 2 elements, expected at least 8")]
    fn divergence_panics_on_short_velocity_buffer() {
        let velocity = VelocityField {
            components: vec![Vector3::<f64>::zeros(); 2],
            dimensions: (2, 2, 2),
        };
        let _ = FlowOperations::divergence(&velocity);
    }

    #[test]
    #[should_panic(expected = "velocity field buffer has 2 elements, expected at least 8")]
    fn enstrophy_panics_on_short_velocity_buffer() {
        let velocity = VelocityField {
            components: vec![Vector3::<f64>::zeros(); 2],
            dimensions: (2, 2, 2),
        };
        let _ = FlowOperations::enstrophy(&velocity);
    }

    #[test]
    #[should_panic(expected = "velocity field plane size overflow")]
    fn dimension_plane_overflow_panics_even_with_zero_nz() {
        let velocity = VelocityField {
            components: Vec::<Vector3<f64>>::new(),
            dimensions: (usize::MAX, 2, 0),
        };
        let _ = FlowOperations::vorticity(&velocity);
    }

    #[test]
    #[should_panic(expected = "velocity field cell count overflow")]
    fn dimension_len_overflow_panics() {
        let velocity = VelocityField {
            components: Vec::<Vector3<f64>>::new(),
            dimensions: (usize::MAX, 1, 2),
        };
        let _ = FlowOperations::divergence(&velocity);
    }

    #[test]
    fn branded_fill_grid_unwinds_cleanly_on_closure_panic() {
        let velocity = velocity_field((17, 17, 17), |_, _, _| Vector3::zeros());
        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            super::branded_fill_grid(&velocity, |idx, _, _, _, _, _, _, _| -> f64 {
                assert!(idx != 4097, "boom inside second shard");
                idx as f64
            })
        }));
        assert!(res.is_err());
    }
}
