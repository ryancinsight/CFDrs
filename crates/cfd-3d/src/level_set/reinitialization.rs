//! Discrete interface anchors for Godunov reinitialization.
//!
//! A sign-changing grid edge defines an interpolated zero crossing. Every
//! endpoint in a connected component of such edges is scaled by the same
//! positive factor, estimated from the component's initial gradient norms.
//! Thus all original edge crossings (and exactly-zero nodes) are invariant.
//! The unconstrained nodes can then evolve toward a signed distance.
//! This is a discrete geometric constraint, not a global mass correction.

use super::boundary::sample;
use crate::scalar;
use cfd_core::CfdScalar;
use eunomia::FloatElement;
use std::collections::BTreeMap;

pub(super) const FREE: usize = usize::MAX;

fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn connect(parent: &mut [usize], a: usize, b: usize) {
    if parent[a] == FREE {
        parent[a] = a;
    }
    if parent[b] == FREE {
        parent[b] = b;
    }
    let a = root(parent, a);
    let b = root(parent, b);
    if a != b {
        parent[b.max(a)] = a.min(b);
    }
}

/// Mark exact zeros and crossing endpoints, and normalize each connected
/// crossing component using a common factor. An all-one-sign field without
/// a physical zero crossing is left alone (no interface to redistance).
pub(super) fn anchor<T: CfdScalar>(
    phi: &mut [T],
    shape: [usize; 3],
    spacing: [T; 3],
) -> Vec<usize> {
    let [nx, ny, nz] = shape;
    let strides = [1, nx, nx * ny];
    let zero = scalar::zero::<T>();
    let one = scalar::one::<T>();
    let mut parent = vec![FREE; phi.len()];
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let idx = k * nx * ny + j * nx + i;
                if phi[idx] == zero && parent[idx] == FREE {
                    parent[idx] = idx;
                }
                for (axis, coord) in [i, j, k].into_iter().enumerate() {
                    if coord + 1 < shape[axis] {
                        let next = idx + strides[axis];
                        if (phi[idx] < zero && phi[next] > zero)
                            || (phi[idx] > zero && phi[next] < zero)
                        {
                            connect(&mut parent, idx, next);
                        }
                    }
                }
            }
        }
    }

    // Only crossing components require reduction storage.
    let mut stats = BTreeMap::<usize, (T, usize)>::new();
    for (idx, &value) in phi.iter().enumerate() {
        if parent[idx] == FREE || value == zero {
            continue;
        }
        let component = root(&mut parent, idx);
        let coords = [idx % nx, (idx / nx) % ny, idx / (nx * ny)];
        let mut norm_sq = zero;
        for axis in 0..3 {
            let a = sample(phi, idx, coords[axis], shape[axis], strides[axis], -1);
            let b = sample(phi, idx, coords[axis], shape[axis], strides[axis], 1);
            let d = (b - a) / (spacing[axis] + spacing[axis]);
            norm_sq += d * d;
        }
        let norm = scalar::sqrt(norm_sq);
        let entry = stats.entry(component).or_insert((zero, 0));
        entry.0 += norm;
        entry.1 += 1;
    }

    // Validate candidate scaling for *all* endpoints before committing any
    // component. A per-node fallback would change the cut-edge ratio.
    let mut factors: BTreeMap<usize, T> = stats
        .into_iter()
        .map(|(component, (sum, count))| {
            let mean = sum / <T as FloatElement>::from_f64(count as f64);
            let inverse = one / mean;
            let factor = if mean > zero && scalar::is_finite(inverse) && inverse > zero {
                inverse
            } else {
                one
            };
            (component, factor)
        })
        .collect();
    for (idx, &value) in phi.iter().enumerate() {
        if parent[idx] == FREE || value == zero {
            continue;
        }
        let component = root(&mut parent, idx);
        let factor = factors
            .get_mut(&component)
            .expect("crossing component has gradient statistics");
        let candidate = value * *factor;
        if !scalar::is_finite(candidate) || candidate == zero {
            *factor = one;
        }
    }
    for (idx, value) in phi.iter_mut().enumerate() {
        if parent[idx] != FREE && *value != zero {
            let component = root(&mut parent, idx);
            *value *= factors[&component];
        }
    }
    parent
}

/// Fixed two-cell axial neighborhood of the original physical interface.
/// This is independent of the input field's arbitrary distance scaling.
pub(super) fn convergence_band(anchors: &[usize], [nx, ny, nz]: [usize; 3]) -> Vec<u8> {
    let mut band: Vec<u8> = anchors
        .iter()
        .map(|&a| if a != FREE { 0 } else { 3 })
        .collect();
    for level in 0..2 {
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let idx = k * nx * ny + j * nx + i;
                    if band[idx] != level {
                        continue;
                    }
                    for (coordinate, extent, stride) in [(i, nx, 1), (j, ny, nx), (k, nz, nx * ny)]
                    {
                        if coordinate > 0 && band[idx - stride] > level + 1 {
                            band[idx - stride] = level + 1;
                        }
                        if coordinate + 1 < extent && band[idx + stride] > level + 1 {
                            band[idx + stride] = level + 1;
                        }
                    }
                }
            }
        }
    }
    band
}
