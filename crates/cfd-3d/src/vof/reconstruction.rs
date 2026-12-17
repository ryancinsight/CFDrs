//! Interface reconstruction methods for VOF
//!
//! # Theorem — PLIC Volume Conservation (Youngs 1982, Scardovelli & Zaleski 2000)
//!
//! Given a volume fraction field $\alpha(x)$ on a structured grid, the
//! Piecewise Linear Interface Construction (PLIC) method reconstructs a planar
//! interface in each cell $\Omega_i$ as a hyperplane
//!
//! ```text
//! n · x = C
//! ```
//!
//! where $\mathbf{n}$ is the outward interface normal estimated from a
//! dominant-axis height function when the interface is graph-like, or from
//! `-∇α / |∇α|` as a Youngs fallback, and $C$ is chosen so that the clipped
//! volume matches $\alpha_i |\Omega_i|$ exactly (to machine precision). This
//! ensures global volume conservation.
//!
//! **Proof sketch.** For a convex cell with normal $\mathbf{n}$ fixed, the
//! clipped volume $V(C)$ is a monotonically increasing, piecewise-polynomial
//! function of $C$. Inverting $V(C) = \alpha \cdot |\Omega|$ via the closed-form
//! Pilliod & Puckett (2004) formula gives the unique $C$.
//!
//! ## Mathematical Foundation
//! ```math
//! Γᵢ = { x ∈ Ω_i : n̂ᵢ · x = Cᵢ }
//! ```
//!
//! where `n̂ᵢ` is the unit outward normal and `Cᵢ` is chosen so that
//!
//! ```math
//! ∫_{Ω_i ∩ {n̂·x ≤ C}} dV = αᵢ |Ω_i|
//! ```
//!
//! **Normal Estimation** (Youngs 1984; Cummins et al. 2005): The normal is
//! estimated from a validated local height function when a local graph exists,
//! otherwise from the discrete gradient of α:
//!
//! ```math
//! n̂ᵢ ≈ -∇α / |∇α|  (mixed finite-difference gradient)
//! ```
//!
//! **Plane Constant** `Cᵢ` (in swept-flux evaluation): Obtained by binary bisection of the monotone function
//! `V(C) = ∫_{n·x≤C} dV`, using the analytical formula of Scardovelli & Zaleski
//! (2000) (Eqs. 2.34–2.38).
//!
//! **Accuracy**:
//! - Interface position: O(h²) for smooth interfaces
//! - Normal direction: O(h) for Youngs' gradient stencil
//!
//! ### Curvature Computation Theorem (continuum surface force)
//!
//! **Statement**: The interface curvature κ = −∇·n̂ computed from the
//! interface normal field **n̂** satisfies:
//!
//! ```math
//! κ = −(∂n̂_x/∂x + ∂n̂_y/∂y + ∂n̂_z/∂z)
//! ```
//!
//! **Reference**: Brackbill, J.U., Kothe, D.B. & Zemach, C. (1992).
//! "A continuum method for modeling surface tension".
//! J. Comput. Phys. 100:335–354.

#[cfg(test)]
use super::config::constants;
use super::config::{VOF_EPSILON, VOF_INTERFACE_LOWER, VOF_INTERFACE_UPPER, VofConfig};
#[cfg(test)]
use super::plic_geometry::volume_under_plane_3d;
use super::solver::VofSolver;
use crate::scalar;
use cfd_core::CfdScalar;
use eunomia::FloatElement;
use leto::geometry::Vector3;
use std::cmp::Ordering;

// ── Height-Function Normal Estimation ────────────────────────────────────────

use aequitas::systems::si::quantities::{Length, ReciprocalLength};

const HF_RADIUS: usize = 3;
const HF_MAX_RADIUS: usize = 6;

/// Integrate one monotone full-to-empty crossing using a common physical origin.
/// `positive` means alpha occupies the low-coordinate side of the interface.
fn local_column<T: CfdScalar>(
    mut sample: impl FnMut(usize) -> T,
    lo: usize,
    hi: usize,
    positive: bool,
    spacing: Length<T>,
) -> Option<Length<T>> {
    let zero = scalar::zero::<T>();
    let one = scalar::one::<T>();
    if lo >= hi {
        return None;
    }
    let mut prev = one;
    let mut sum = zero;
    for offset in 0..=hi - lo {
        let value = sample(if positive { lo + offset } else { hi - offset });
        // Reject truncated, reversed, or multiple crossings; never integrate a
        // second sheet.
        if !scalar::is_finite(value)
            || value < zero
            || value > prev
            || (offset == 0 && value != one)
            || (offset == hi - lo && value != zero)
        {
            return None;
        }
        sum += value;
        prev = value;
    }
    Some(Length::from_base(sum * spacing.into_base()))
}

/// Central differences of the phase thickness, not of a full chord.
/// Both orientations have -grad(H) in the transverse components; only the
/// axial normal sign changes. Curvature is -div(outward normal).
fn local_geometry<T: CfdScalar>(
    mut sample: impl FnMut([usize; 3]) -> T,
    dims: [usize; 3],
    center: [usize; 3],
    spacing: [Length<T>; 3],
    axis: usize,
) -> Option<(Vector3<T>, ReciprocalLength<T>)> {
    // Try a seven-cell window first. Larger windows can enclose steep or
    // anisotropic graphs; the shorter window can separate nearby sheets.
    for radius in [HF_RADIUS, 4, 5, HF_MAX_RADIUS, 2] {
        if let Some(result) =
            local_geometry_at_radius(&mut sample, dims, center, spacing, axis, radius)
        {
            return Some(result);
        }
    }
    None
}

fn local_geometry_at_radius<T: CfdScalar>(
    mut sample: impl FnMut([usize; 3]) -> T,
    dims: [usize; 3],
    center: [usize; 3],
    spacing: [Length<T>; 3],
    axis: usize,
    radius: usize,
) -> Option<(Vector3<T>, ReciprocalLength<T>)> {
    let [u, v] = match axis {
        0 => [1, 2],
        1 => [0, 2],
        _ => [0, 1],
    };
    if center.iter().zip(dims).any(|(&c, n)| c >= n)
        || center[u] == 0
        || center[u] + 1 >= dims[u]
        || center[v] == 0
        || center[v] + 1 >= dims[v]
    {
        return None;
    }
    let da = spacing[axis].into_base();
    let du = spacing[u].into_base();
    let dv = spacing[v].into_base();
    let zero = scalar::zero::<T>();
    let one = scalar::one::<T>();
    if [da, du, dv]
        .into_iter()
        .any(|d| !scalar::is_finite(d) || d <= zero)
    {
        return None;
    }
    let lo = center[axis].saturating_sub(radius);
    let hi = center[axis].saturating_add(radius).min(dims[axis] - 1);
    let mut end = center;
    end[axis] = lo;
    let low = sample(end);
    end[axis] = hi;
    let high = sample(end);
    let positive = if low == one && high == zero {
        true
    } else if low == zero && high == one {
        false
    } else {
        return None;
    };
    // All nine columns have the same axial extent and orientation. The
    // caller anchors the center column to the requested interface cell.
    let mut h = [[Length::from_base(zero); 3]; 3];
    for (a, row) in h.iter_mut().enumerate() {
        for (b, height) in row.iter_mut().enumerate() {
            let mut p = center;
            p[u] = center[u] - 1 + a;
            p[v] = center[v] - 1 + b;
            *height = local_column(
                |s| {
                    p[axis] = s;
                    sample(p)
                },
                lo,
                hi,
                positive,
                spacing[axis],
            )?;
        }
    }
    let at = |a: usize, b: usize| h[a][b].into_base();
    let two = one + one;
    let p = (at(2, 1) - at(0, 1)) / (two * du);
    let q = (at(1, 2) - at(1, 0)) / (two * dv);
    let pu = ((at(2, 1) - at(1, 1)) - (at(1, 1) - at(0, 1))) / du / du;
    let qv = ((at(1, 2) - at(1, 1)) - (at(1, 1) - at(1, 0))) / dv / dv;
    let pv = ((at(2, 2) - at(2, 0)) - (at(0, 2) - at(0, 0))) / (two * du) / (two * dv);
    let base = one + p * p + q * q;
    let curvature =
        ((one + q * q) * pu - two * p * q * pv + (one + p * p) * qv) / (base * scalar::sqrt(base));
    if !scalar::is_finite(curvature) || !scalar::is_finite(base) {
        return None;
    }
    let mut n = [zero; 3];
    n[axis] = if positive { one } else { -one };
    n[u] = -p;
    n[v] = -q;
    Some((
        Vector3::new(n[0], n[1], n[2]).normalize(),
        ReciprocalLength::from_base(curvature),
    ))
}

fn local_normal_2d(alpha: &[Vec<f64>], i: usize, j: usize, dx: f64, dy: f64) -> Option<[f64; 2]> {
    for radius in [HF_RADIUS, 4, 5, HF_MAX_RADIUS, 2] {
        if let Some(n) = local_normal_2d_at_radius(alpha, i, j, dx, dy, radius) {
            return Some(n);
        }
    }
    None
}

fn local_normal_2d_at_radius(
    alpha: &[Vec<f64>],
    i: usize,
    j: usize,
    dx: f64,
    dy: f64,
    radius: usize,
) -> Option<[f64; 2]> {
    let ny = alpha.get(i)?.len();
    if i == 0
        || i + 1 >= alpha.len()
        || j >= ny
        || !dx.is_finite()
        || dx <= 0.0
        || !dy.is_finite()
        || dy <= 0.0
    {
        return None;
    }
    if alpha[i - 1].len() != ny || alpha[i + 1].len() != ny {
        return None;
    }
    let lo = j.saturating_sub(radius);
    let hi = j.saturating_add(radius).min(ny - 1);
    let positive = match (alpha[i][lo], alpha[i][hi]) {
        (1.0, 0.0) => true,
        (0.0, 1.0) => false,
        _ => return None,
    };
    // A pure target is permitted only next to a crossing (legacy helper).
    if (alpha[i][j] == 0.0 || alpha[i][j] == 1.0)
        && alpha[i][j.saturating_sub(1)] == alpha[i][j]
        && alpha[i][(j + 1).min(ny - 1)] == alpha[i][j]
    {
        return None;
    }
    let spacing = Length::from_base(dy);
    local_column(|s| alpha[i][s], lo, hi, positive, spacing)?;
    let left = local_column(|s| alpha[i - 1][s], lo, hi, positive, spacing)?.into_base();
    let right = local_column(|s| alpha[i + 1][s], lo, hi, positive, spacing)?.into_base();
    let p = (right - left) / (2.0 * dx);
    let norm = p.hypot(1.0);
    Some([-p / norm, if positive { 1.0 / norm } else { -1.0 / norm }])
}

/// Local y-directed height-function normal; falls back to the outward Youngs
/// gradient if the requested cell is not a resolved single crossing.
#[must_use]
pub fn height_function_normal_2d(
    alpha: &[Vec<f64>],
    i: usize,
    j: usize,
    dx: f64,
    dy: f64,
) -> [f64; 2] {
    local_normal_2d(alpha, i, j, dx, dy).unwrap_or_else(|| youngs_normal_2d(alpha, i, j, dx, dy))
}

/// Local y-directed normal for the historical x-major flat helper layout.
/// Falls back to the outward discrete gradient when the local graph fails.
#[must_use]
pub fn height_function_normal_3d(
    alpha: &[f64],
    nx: usize,
    ny: usize,
    nz: usize,
    i: usize,
    j: usize,
    k: usize,
    dx: f64,
    dy: f64,
    dz: f64,
) -> [f64; 3] {
    let dims = [nx, ny, nz];
    let center = [i, j, k];
    let d = [dx, dy, dz];
    if dims.into_iter().try_fold(1usize, |a, b| a.checked_mul(b)) != Some(alpha.len())
        || center.iter().zip(dims).any(|(&c, n)| c >= n)
        || d.iter().any(|&v| !v.is_finite() || v <= 0.0)
    {
        return [0.0, 0.0, 0.0];
    }
    let sample = |p: [usize; 3]| alpha[p[0] * ny * nz + p[1] * nz + p[2]];
    let a = sample(center);
    let mut low = center;
    let mut high = center;
    low[1] = j.saturating_sub(1);
    high[1] = j.saturating_add(1).min(ny - 1);
    if ((a > 0.0 && a < 1.0) || sample(low) != a || sample(high) != a)
        && let Some((n, _)) = local_geometry(sample, dims, center, d.map(Length::from_base), 1)
    {
        return [n.x, n.y, n.z];
    }
    let mut g = [0.0; 3];
    for axis in 0..3 {
        let mut lo = center;
        let mut hi = center;
        lo[axis] = center[axis].saturating_sub(1);
        hi[axis] = center[axis].saturating_add(1).min(dims[axis] - 1);
        if hi[axis] > lo[axis] {
            g[axis] = (sample(lo) - sample(hi)) / ((hi[axis] - lo[axis]) as f64 * d[axis]);
        }
    }
    let norm = g[0].hypot(g[1]).hypot(g[2]);
    if norm > 0.0 && norm.is_finite() {
        g.map(|v| v / norm)
    } else {
        [0.0, 0.0, 0.0]
    }
}

/// Compute the Youngs (1982) gradient-based normal for a 2D volume fraction
/// field, for comparison with the height-function method.
///
/// Uses central differences: n = −∇α / |∇α|.
#[must_use]
pub fn youngs_normal_2d(alpha: &[Vec<f64>], i: usize, j: usize, dx: f64, dy: f64) -> [f64; 2] {
    let nx = alpha.len();
    let ny = if nx > 0 { alpha[0].len() } else { 0 };

    let i_left = if i > 0 { i - 1 } else { 0 };
    let i_right = if i + 1 < nx { i + 1 } else { nx - 1 };
    let j_left = if j > 0 { j - 1 } else { 0 };
    let j_right = if j + 1 < ny { j + 1 } else { ny - 1 };

    let da_dx = (alpha[i_right][j] - alpha[i_left][j]) / (2.0 * dx);
    let da_dy = (alpha[i][j_right] - alpha[i][j_left]) / (2.0 * dy);

    let mag = (da_dx * da_dx + da_dy * da_dy).sqrt();
    if mag < 1e-15 {
        return [0.0, 1.0];
    }

    // Normal points from fluid 1 to fluid 0: n = -∇α / |∇α|
    [-da_dx / mag, -da_dy / mag]
}

/// Cache blocking parameters for optimized 3D traversal
const CACHE_BLOCK_SIZE_I: usize = 8;
const CACHE_BLOCK_SIZE_J: usize = 8;
const CACHE_BLOCK_SIZE_K: usize = 8;

use serde::{Deserialize, Serialize};

/// Interface reconstruction strategy
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub enum InterfaceReconstruction {
    /// Piecewise Linear Interface Calculation (PLIC)
    ///
    /// Uses local height functions for normal and curvature with a gradient
    /// fallback. Swept flux performs the volume-matching plane inversion.
    PLIC,
    /// Simple gradient-based reconstruction (fastest, least accurate)
    Gradient,
}

impl InterfaceReconstruction {
    /// Create reconstruction method based on configuration.
    #[must_use]
    pub fn create(config: &VofConfig) -> Self {
        config.reconstruction_method
    }

    /// Reconstruct using one validated stencil for both PLIC normal and curvature.
    /// Retains the existing interior-only boundary contract.
    pub fn reconstruct<T: CfdScalar>(self, solver: &mut VofSolver<T>) {
        let lower = <T as FloatElement>::from_f64(VOF_INTERFACE_LOWER);
        let upper = <T as FloatElement>::from_f64(VOF_INTERFACE_UPPER);
        for kb in (1..solver.nz.saturating_sub(1)).step_by(CACHE_BLOCK_SIZE_K) {
            for jb in (1..solver.ny.saturating_sub(1)).step_by(CACHE_BLOCK_SIZE_J) {
                for ib in (1..solver.nx.saturating_sub(1)).step_by(CACHE_BLOCK_SIZE_I) {
                    for k in kb..(kb + CACHE_BLOCK_SIZE_K).min(solver.nz - 1) {
                        for j in jb..(jb + CACHE_BLOCK_SIZE_J).min(solver.ny - 1) {
                            for i in ib..(ib + CACHE_BLOCK_SIZE_I).min(solver.nx - 1) {
                                let idx = solver.index(i, j, k);
                                if solver.alpha[idx] > lower && solver.alpha[idx] < upper {
                                    let center = [i, j, k];
                                    let gradient = Self::gradient(solver, center);
                                    let geometry = if self == Self::PLIC {
                                        Self::local_plic(solver, center, gradient)
                                    } else {
                                        None
                                    };
                                    let (normal, curvature) = geometry.unwrap_or_else(|| {
                                        let fallback = Self::unit_or(
                                            gradient,
                                            Vector3::new(
                                                scalar::zero(),
                                                scalar::zero(),
                                                scalar::one(),
                                            ),
                                        );
                                        (
                                            fallback,
                                            Self::fallback_curvature(solver, center, fallback),
                                        )
                                    });
                                    solver.normals[idx] = normal;
                                    solver.curvature[idx] = curvature.into_base();
                                } else {
                                    solver.normals[idx] = Vector3::zeros();
                                    solver.curvature[idx] = scalar::zero();
                                }
                            }
                        }
                    }
                }
            }
        }
    }

    fn unit_or<T: CfdScalar>(v: Vector3<T>, default: Vector3<T>) -> Vector3<T> {
        let norm = v.norm();
        if scalar::is_finite(norm) && norm > <T as FloatElement>::from_f64(VOF_EPSILON) {
            v.normalize()
        } else {
            default
        }
    }

    /// Rank all axes by outward gradient, without excluding diagonal interfaces.
    fn local_plic<T: CfdScalar>(
        solver: &VofSolver<T>,
        center: [usize; 3],
        gradient: Vector3<T>,
    ) -> Option<(Vector3<T>, ReciprocalLength<T>)> {
        let components = [gradient.x, gradient.y, gradient.z];
        let mut axes = [0, 1, 2];
        axes.sort_unstable_by(|&a, &b| {
            scalar::abs(components[b])
                .partial_cmp(&scalar::abs(components[a]))
                .unwrap_or(Ordering::Equal)
                .then(a.cmp(&b))
        });
        let dims = [solver.nx, solver.ny, solver.nz];
        let spacing = solver.grid_spacing();
        for axis in axes {
            if let Some(geometry) = local_geometry(
                |p| solver.alpha[solver.index(p[0], p[1], p[2])],
                dims,
                center,
                spacing,
                axis,
            ) {
                // Phase endpoints determine orientation, not a dot-product flip.
                return Some(geometry);
            }
        }
        None
    }

    /// Outward gradient using existing solver layout. One-sided differences at
    /// domain edges; no fabricated full/empty ghost values.
    fn gradient<T: CfdScalar>(solver: &VofSolver<T>, center: [usize; 3]) -> Vector3<T> {
        let dims = [solver.nx, solver.ny, solver.nz];
        let spacing = [solver.dx, solver.dy, solver.dz];
        let mut g = [scalar::zero::<T>(); 3];
        for axis in 0..3 {
            let mut lo = center;
            let mut hi = center;
            lo[axis] = center[axis].saturating_sub(1);
            hi[axis] = center[axis].saturating_add(1).min(dims[axis] - 1);
            if hi[axis] > lo[axis] {
                let a = solver.alpha[solver.index(lo[0], lo[1], lo[2])];
                let b = solver.alpha[solver.index(hi[0], hi[1], hi[2])];
                g[axis] = (a - b) / (scalar::from_usize::<T>(hi[axis] - lo[axis]) * spacing[axis]);
            }
        }
        Vector3::new(g[0], g[1], g[2])
    }

    /// Lower-order fallback; use extended gradient normals instead of the zero
    /// normals stored in pure cells. No global second-order guarantee is implied.
    fn fallback_curvature<T: CfdScalar>(
        solver: &VofSolver<T>,
        center: [usize; 3],
        normal: Vector3<T>,
    ) -> ReciprocalLength<T> {
        let spacing = [solver.dx, solver.dy, solver.dz];
        let two = <T as FloatElement>::from_f64(2.0);
        let mut div = scalar::zero::<T>();
        for axis in 0..3 {
            let mut lo = center;
            let mut hi = center;
            lo[axis] -= 1;
            hi[axis] += 1;
            let a = Self::unit_or(Self::gradient(solver, lo), normal);
            let b = Self::unit_or(Self::gradient(solver, hi), normal);
            let aa = [a.x, a.y, a.z];
            let bb = [b.x, b.y, b.z];
            div += (bb[axis] - aa[axis]) / (two * spacing[axis]);
        }
        ReciprocalLength::from_base(-div)
    }

    /// Find the PLIC plane constant C by bisection such that
    /// `V_fluid(n, C, dx, dy, dz) = alpha * dx * dy * dz`.
    ///
    /// The bisection terminates when the volume residual is smaller than
    /// `PLIC_TOLERANCE * dx * dy * dz`, with a finite-precision guard that
    /// returns the last midpoint if the interval stops shrinking.
    #[cfg(test)]
    fn find_plane_constant<T: CfdScalar>(
        self,
        normal: Vector3<T>,
        target_volume: T,
        dx: T,
        dy: T,
        dz: T,
    ) -> T {
        let cell_volume = dx * dy * dz;
        let mut c_min = scalar::zero();
        let mut c_max =
            scalar::abs(normal.x) * dx + scalar::abs(normal.y) * dy + scalar::abs(normal.z) * dz;

        let tolerance = <T as FloatElement>::from_f64(constants::PLIC_TOLERANCE);
        let volume_tolerance = tolerance * cell_volume;
        let half = <T as FloatElement>::from_f64(0.5);

        loop {
            let c_mid = c_min + (c_max - c_min) * half;
            let volume = volume_under_plane_3d(normal, c_mid, dx, dy, dz);

            if scalar::abs(volume - target_volume * cell_volume) < volume_tolerance {
                return c_mid;
            }

            if c_mid == c_min || c_mid == c_max {
                return c_mid;
            }

            if volume < target_volume * cell_volume {
                c_min = c_mid;
            } else {
                c_max = c_mid;
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Horizontal interface (α=1 below midpoint, α=0 above) should yield
    /// a vertical normal [0, 1].
    #[test]
    fn test_height_function_flat_interface() {
        let nx = 10;
        let ny = 10;
        let dx = 1.0;
        let dy = 1.0;

        // Fill: bottom half = 1.0, top half = 0.0
        let alpha: Vec<Vec<f64>> = (0..nx)
            .map(|_| {
                (0..ny)
                    .map(|j| if j < ny / 2 { 1.0 } else { 0.0 })
                    .collect()
            })
            .collect();

        // At the interface row, the normal should point upward: [0, 1]
        let n = height_function_normal_2d(&alpha, 5, ny / 2, dx, dy);
        assert!(
            n[0].abs() < 1e-10,
            "n_x should be ~0 for flat interface, got {}",
            n[0]
        );
        assert!(
            n[1] > 0.99,
            "n_y should be ~1 for flat interface, got {}",
            n[1]
        );
    }

    /// Youngs-gradient reconstruction should use the same outward normal
    /// convention as the height-function path.
    #[test]
    fn test_youngs_gradient_flat_interface_points_upward() {
        let nx = 10;
        let ny = 10;
        let dx = 1.0;
        let dy = 1.0;

        let alpha: Vec<Vec<f64>> = (0..nx)
            .map(|_| {
                (0..ny)
                    .map(|j| if j < ny / 2 { 1.0 } else { 0.0 })
                    .collect()
            })
            .collect();

        let n = youngs_normal_2d(&alpha, 5, ny / 2, dx, dy);
        assert!(n[0].abs() < 1e-10, "n_x should be ~0 for flat interface");
        assert!(
            n[1] > 0.99,
            "n_y should be ~1 for flat interface, got {}",
            n[1]
        );
    }

    /// The solver-facing gradient reconstruction should match the helper
    /// orientation and point from fluid 1 toward fluid 0.
    #[test]
    fn test_gradient_reconstruction_flat_interface_points_upward() {
        let nx = 10;
        let ny = 10;
        let nz = 3;
        let dx = 1.0;
        let dy = 1.0;
        let dz = 1.0;

        let config = VofConfig {
            reconstruction_method: InterfaceReconstruction::Gradient,
            ..VofConfig::default()
        };
        let mut solver = VofSolver::create(config, nx, ny, nz, dx, dy, dz);

        let mut alpha = vec![0.0; nx * ny * nz];
        for k in 0..nz {
            for j in 0..ny {
                let value = if j < ny / 2 {
                    1.0
                } else if j == ny / 2 {
                    0.5
                } else {
                    0.0
                };
                for i in 0..nx {
                    alpha[k * ny * nx + j * nx + i] = value;
                }
            }
        }
        solver
            .set_volume_fraction(alpha)
            .expect("volume fraction field should match solver dimensions");
        solver.reconstruct_interface();

        let idx = solver.linear_index(5, ny / 2, 1);
        let normal: Vector3<f64> = solver.normals()[idx];
        assert!(
            normal.x.abs() < 1e-10_f64,
            "n_x should be ~0 for flat interface"
        );
        assert!(
            normal.y > 0.99,
            "n_y should be ~1 for flat interface, got {}",
            normal.y
        );
    }

    /// PLIC reconstruction should select the dominant-axis height function
    /// for a vertical interface and keep the outward normal orientation.
    #[test]
    fn test_plic_reconstruction_vertical_interface_points_right() {
        let nx = 10;
        let ny = 8;
        let nz = 6;
        let dx = 1.0;
        let dy = 1.0;
        let dz = 1.0;

        let config = VofConfig {
            reconstruction_method: InterfaceReconstruction::PLIC,
            ..VofConfig::default()
        };
        let mut solver = VofSolver::create(config, nx, ny, nz, dx, dy, dz);

        let mut alpha = vec![0.0; nx * ny * nz];
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let value = if i < nx / 2 {
                        1.0
                    } else if i == nx / 2 {
                        0.5
                    } else {
                        0.0
                    };
                    alpha[k * ny * nx + j * nx + i] = value;
                }
            }
        }

        solver
            .set_volume_fraction(alpha)
            .expect("volume fraction field should match solver dimensions");
        solver.reconstruct_interface();

        let idx = solver.linear_index(nx / 2, ny / 2, nz / 2);
        let normal: Vector3<f64> = solver.normals()[idx];
        assert!(
            normal.x > 0.99,
            "n_x should be ~1 for the vertical interface, got {}",
            normal.x
        );
        assert!(
            normal.y.abs() < 0.05,
            "n_y should be ~0 for the vertical interface, got {}",
            normal.y
        );
        assert!(
            normal.z.abs() < 0.05,
            "n_z should be ~0 for the vertical interface, got {}",
            normal.z
        );
        assert!(
            solver.curvature()[idx].abs() < 1e-10_f64,
            "curvature should be ~0 for a planar vertical interface, got {}",
            solver.curvature()[idx]
        );
    }

    /// A diagonal 3D interface should retain the correct outward normal.
    #[test]
    fn test_plic_reconstruction_diagonal_interface() {
        let nx = 6;
        let ny = 6;
        let nz = 6;
        let dx = 1.0;
        let dy = 1.0;
        let dz = 1.0;

        let config = VofConfig {
            reconstruction_method: InterfaceReconstruction::PLIC,
            ..VofConfig::default()
        };
        let mut solver = VofSolver::create(config, nx, ny, nz, dx, dy, dz);

        let mut alpha = vec![0.0; nx * ny * nz];
        for k in 0..nz {
            for j in 0..ny {
                for i in 0..nx {
                    let sum = i + j + k;
                    let value = if sum < 9 {
                        1.0
                    } else if sum == 9 {
                        0.5
                    } else {
                        0.0
                    };
                    alpha[k * ny * nx + j * nx + i] = value;
                }
            }
        }

        solver
            .set_volume_fraction(alpha)
            .expect("volume fraction field should match solver dimensions");
        solver.reconstruct_interface();

        let idx = solver.linear_index(3, 3, 3);
        // Validate the physical normal, not an obsolete dominance threshold.

        let normal: Vector3<f64> = solver.normals()[idx];
        let expected = Vector3::new(1.0, 1.0, 1.0).normalize();
        assert!(
            (normal - expected).norm() < 0.05,
            "fallback normal should track the Youngs gradient, got {:?} vs {:?}",
            normal,
            expected
        );
        assert!(
            solver.curvature()[idx].abs() < 1e-10_f64,
            "planar diagonal interface should have ~zero curvature, got {}",
            solver.curvature()[idx]
        );
    }

    /// 45-degree tilted interface should give a normal close to
    /// [-0.707, 0.707] (pointing from the filled region toward the empty region).
    #[test]
    fn test_height_function_tilted_interface() {
        let nx = 20;
        let ny = 20;
        let dx = 1.0;
        let dy = 1.0;

        // Fill: α = 1 where j < i (below a 45° line from bottom-left)
        // This creates a tilted interface where column height H_i = i * dy
        let alpha: Vec<Vec<f64>> = (0..nx)
            .map(|i| (0..ny).map(|j| if j < i { 1.0 } else { 0.0 }).collect())
            .collect();

        // At a central cell the height-function should detect the tilt.
        // H_i = i * dy, so dH/dx = dy/dx = 1.0
        // n_x = -1.0, n_y = 1.0, normalised: [-0.707, 0.707]
        let n = height_function_normal_2d(&alpha, 10, 10, dx, dy);
        let expected_nx = -1.0_f64 / 2.0_f64.sqrt();
        let expected_ny = 1.0_f64 / 2.0_f64.sqrt();

        assert!(
            (n[0] - expected_nx).abs() < 0.05,
            "n_x should be ~{:.4}, got {:.4}",
            expected_nx,
            n[0]
        );
        assert!(
            (n[1] - expected_ny).abs() < 0.05,
            "n_y should be ~{:.4}, got {:.4}",
            expected_ny,
            n[1]
        );
    }

    /// For a smooth graph-like interface, the height-function normal should
    /// have lower angular error than the Youngs gradient normal.
    #[test]
    fn test_height_function_vs_youngs_accuracy() {
        let nx = 48;
        let ny = 40;
        let dx = 1.0;
        let dy = 1.0;

        // Smooth single-valued interface: y = f(x)
        let interface = |x: f64| 19.0 + 3.5 * (x / 7.5).sin();
        let interface_derivative = |x: f64| (3.5 / 7.5) * (x / 7.5).cos();

        let alpha: Vec<Vec<f64>> = (0..nx)
            .map(|i| {
                let x = i as f64 + 0.5;
                let y0 = interface(x);
                (0..ny)
                    .map(|j| {
                        let y = j as f64 + 0.5;
                        if y < y0 - 0.5 {
                            1.0
                        } else if y > y0 + 0.5 {
                            0.0
                        } else {
                            // Linear sub-cell interpolation for interface cells.
                            (y0 + 0.5 - y).clamp(0.0, 1.0)
                        }
                    })
                    .collect()
            })
            .collect();

        let mut hf_total_error = 0.0;
        let mut youngs_total_error = 0.0;
        let mut count = 0u32;

        // Sample interface cells (those near the graph interface).
        for i in 2..nx - 2 {
            for j in 2..ny - 2 {
                let a = alpha[i][j];
                if a > 0.05 && a < 0.95 {
                    let x = i as f64 + 0.5;
                    let slope = interface_derivative(x);
                    let norm = (1.0 + slope * slope).sqrt();
                    let exact = [-slope / norm, 1.0 / norm];

                    let hf_n = height_function_normal_2d(&alpha, i, j, dx, dy);
                    let y_n = youngs_normal_2d(&alpha, i, j, dx, dy);

                    // Angular error (dot product → angle)
                    let hf_dot = (hf_n[0] * exact[0] + hf_n[1] * exact[1]).clamp(-1.0, 1.0);
                    let y_dot = (y_n[0] * exact[0] + y_n[1] * exact[1]).clamp(-1.0, 1.0);

                    hf_total_error += hf_dot.acos();
                    youngs_total_error += y_dot.acos();
                    count += 1;
                }
            }
        }

        assert!(
            count > 10,
            "Should have enough interface cells, got {count}"
        );

        let hf_mean_error = hf_total_error / count as f64;
        let youngs_mean_error = youngs_total_error / count as f64;

        assert!(
            hf_mean_error < youngs_mean_error,
            "Height-function mean angular error ({:.4} rad) should be less than \
             Youngs gradient error ({:.4} rad)",
            hf_mean_error,
            youngs_mean_error
        );
    }

    /// PLIC plane bisection must scale its stopping tolerance with the cell
    /// size used in the geometric inversion.
    #[test]
    fn test_find_plane_constant_scales_with_cell_size() {
        let normal = Vector3::new(0.83_f64, 0.31, 0.46).normalize();
        let dx = 1.0e-4_f64;
        let dy = 2.0e-4_f64;
        let dz = 4.0e-4_f64;
        let target_volume_fraction = 0.25_f64;

        let plane_constant = InterfaceReconstruction::PLIC.find_plane_constant(
            normal,
            target_volume_fraction,
            dx,
            dy,
            dz,
        );
        let volume = volume_under_plane_3d(normal, plane_constant, dx, dy, dz);
        let target_volume = target_volume_fraction * dx * dy * dz;
        let tolerance = constants::PLIC_TOLERANCE * dx * dy * dz;

        assert!(
            (volume - target_volume).abs() <= tolerance,
            "bisection volume error must scale with the cell size"
        );
        assert!(plane_constant >= 0.0);
        assert!(plane_constant <= normal.x.abs() * dx + normal.y.abs() * dy + normal.z.abs() * dz);
    }

    #[test]
    fn interface_local_sphere_poles_and_phase_complement() {
        // Integrate analytic sphere intersections independently within each
        // axial cell, with 8-point tensor Gauss-Legendre quadrature.
        let nodes = [
            -0.9602898564975363,
            -0.7966664774136267,
            -0.525532409916329,
            -0.1834346424956498,
            0.1834346424956498,
            0.525532409916329,
            0.7966664774136267,
            0.9602898564975363,
        ];
        let weights = [
            0.1012285362903763,
            0.2223810344533745,
            0.3137066458778873,
            0.362683783378362,
            0.362683783378362,
            0.3137066458778873,
            0.2223810344533745,
            0.1012285362903763,
        ];
        let mut errors = Vec::new();
        for n in [20usize, 40, 80, 160] {
            let d = 1.0 / n as f64;
            let r = 0.3_f64;
            let c = [0.513, 0.5, 0.5];
            let j = n / 2;
            let k = n / 2;
            let mut alpha = vec![0.0; n * 3 * 3];
            let idx = |i: usize, a: usize, b: usize| (a * 3 + b) * n + i;
            for a in 0..3 {
                for b in 0..3 {
                    for i in 0..n {
                        let mut fraction = 0.0;
                        let mut full = true;
                        let mut empty = true;
                        for (p, &x) in nodes.iter().enumerate() {
                            for (q, &y) in nodes.iter().enumerate() {
                                let u = (j + a - 1) as f64 * d + (x + 1.0) * d / 2.0 - c[1];
                                let v = (k + b - 1) as f64 * d + (y + 1.0) * d / 2.0 - c[2];
                                let t = (r * r - u * u - v * v).sqrt();
                                let lo = i as f64 * d;
                                let hi = (i + 1) as f64 * d;
                                full &= lo >= c[0] - t && hi <= c[0] + t;
                                empty &= hi <= c[0] - t || lo >= c[0] + t;
                                fraction += weights[p]
                                    * weights[q]
                                    * (hi.min(c[0] + t) - lo.max(c[0] - t)).max(0.0)
                                    / (4.0 * d);
                            }
                        }
                        alpha[idx(i, a, b)] = if full {
                            1.0
                        } else if empty {
                            0.0
                        } else {
                            fraction.clamp(0.0, 1.0)
                        };
                    }
                }
            }
            for complement in [false, true] {
                for side in [-1.0_f64, 1.0] {
                    let u = (j as f64 + 0.5) * d - c[1];
                    let v = (k as f64 + 0.5) * d - c[2];
                    let x = side * (r * r - u * u - v * v).sqrt();
                    let i = ((c[0] + x) / d) as usize;
                    let sign = if complement { -1.0 } else { 1.0 };
                    let (normal, curvature) = local_geometry(
                        |p| {
                            let a = alpha[idx(p[0], p[1], p[2])];
                            if complement { 1.0 - a } else { a }
                        },
                        [n, 3, 3],
                        [i, 1, 1],
                        [Length::from_base(d); 3],
                        0,
                    )
                    .expect("single local interface");
                    let expected = Vector3::new(sign * x / r, sign * u / r, sign * v / r);
                    let error = (curvature.into_base() + sign * 2.0 / r).abs();
                    assert!(normal.dot(expected) > 0.9999);
                    assert!(error < 0.1, "n={n}, sign={sign}, side={side}: {error}");
                    if !complement && side > 0.0 {
                        errors.push(error);
                    }
                }
            }
        }
        for pair in errors.windows(2) {
            assert!(pair[0] / pair[1] > 3.7, "errors: {errors:?}");
        }
    }

    #[test]
    fn local_stencil_rejects_second_crossing_and_reversed_neighbor() {
        let valid = [1.0_f64, 1.0, 1.0, 0.5, 0.0, 0.0, 0.0];
        for bad in [
            [1.0, 0.5, 0.0, 0.0, 0.5, 1.0, 0.0],
            [0.0, 0.0, 0.0, 0.5, 1.0, 1.0, 1.0],
            [0.5, 0.5, 0.5, 0.5, 0.0, 0.0, 0.0],
        ] {
            let sample = |p: [usize; 3]| {
                if p[1] == 0 && p[2] == 0 {
                    bad[p[0]]
                } else {
                    valid[p[0]]
                }
            };
            assert!(
                local_geometry_at_radius(
                    sample,
                    [7, 3, 3],
                    [3, 1, 1],
                    [Length::from_base(1.0); 3],
                    0,
                    3,
                )
                .is_none()
            );
        }
    }

    #[test]
    fn local_stencil_expands_for_diagonal_plane() {
        // Exact volume fractions of x = y + z + c, integrated using the
        // positive-part cubic identity over each unit transverse cell.
        let c = 0.05_f64;
        let sample = |p: [usize; 3]| {
            let a = 6.0 + c + (p[1] as f64 - 3.0) + (p[2] as f64 - 3.0) - p[0] as f64;
            let f = |x: f64| x.max(0.0).powi(3);
            let integ = (f(a + 2.0) - 3.0 * f(a + 1.0) + 3.0 * f(a) - f(a - 1.0)) / 6.0;
            if a >= 1.0 {
                1.0
            } else if a <= -2.0 {
                0.0
            } else {
                integ.clamp(0.0, 1.0)
            }
        };
        let spacing = [Length::from_base(1.0_f64); 3];
        let (n, k) = local_geometry(sample, [13, 7, 7], [7, 3, 3], spacing, 0)
            .expect("expanded single crossing");
        let target = Vector3::new(1.0, -1.0, -1.0).normalize();
        assert!(n.dot(target) > 1.0 - 1e-12);
        assert!(k.into_base().abs() < 1e-12);
    }

    // Independent sphere-cell volume reference: exact disk/rectangle
    // intersection in the transverse plane, then split Gauss integration in x.
    // Pure cells are classified by min/max distance before quadrature.
    fn sphere_cell_fraction(lo: [f64; 3], hi: [f64; 3], radius: f64, d: f64) -> f64 {
        let mut min2 = 0.0;
        let mut max2 = 0.0;
        for axis in 0..3 {
            let a = lo[axis].abs();
            let b = hi[axis].abs();
            if lo[axis] * hi[axis] > 0.0 {
                min2 += a.min(b).powi(2);
            }
            max2 += a.max(b).powi(2);
        }
        let r2 = radius * radius;
        if min2 >= r2 {
            return 0.0;
        }
        if max2 <= r2 {
            return 1.0;
        }

        // Split at every axial location at which the disk crosses a
        // transverse rectangle edge or corner. No subvoxel thresholding.
        let mut breaks = [0.0; 20];
        breaks[0] = lo[0];
        breaks[1] = hi[0];
        let mut count = 2;
        for y in [0.0, lo[1], hi[1]] {
            for z in [0.0, lo[2], hi[2]] {
                let t2 = r2 - y * y - z * z;
                if t2 > 0.0 {
                    let t = t2.sqrt();
                    for x in [-t, t] {
                        if x > lo[0] && x < hi[0] {
                            breaks[count] = x;
                            count += 1;
                        }
                    }
                }
            }
        }
        breaks[..count].sort_unstable_by(f64::total_cmp);
        const GAUSS: [(f64, f64); 12] = [
            (0.06405689286260563, 0.12793819534675202),
            (0.1911188674736163, 0.12583745634682825),
            (0.3150426796961634, 0.1216704729278033),
            (0.4337935076260451, 0.11550566805372552),
            (0.5454214713888396, 0.10744427011596556),
            (0.6480936519369756, 0.09761865210411393),
            (0.7401241915785544, 0.0861901615319532),
            (0.820001985973903, 0.07334648141108016),
            (0.8864155270044011, 0.05929858491543636),
            (0.9382745520027328, 0.04427743881741941),
            (0.9747285559713095, 0.02853138862893356),
            (0.9951872199970213, 0.01234122979998869),
        ];
        let mut volume = 0.0;
        for interval in breaks[..count].windows(2) {
            let mid = (interval[0] + interval[1]) / 2.0;
            let half = (interval[1] - interval[0]) / 2.0;
            for (node, weight) in GAUSS {
                for x in [mid - half * node, mid + half * node] {
                    let r = (r2 - x * x).max(0.0).sqrt();
                    volume += half
                        * weight
                        * (disk_quadrant(hi[1], hi[2], r)
                            - disk_quadrant(lo[1], hi[2], r)
                            - disk_quadrant(hi[1], lo[2], r)
                            + disk_quadrant(lo[1], lo[2], r));
                }
            }
        }
        (volume / d.powi(3)).clamp(0.0, 1.0)
    }

    fn disk_quadrant(x: f64, y: f64, r: f64) -> f64 {
        if r <= 0.0 {
            return 0.0;
        }
        let a = x.abs().min(r);
        let b = y.abs().min(r);
        let integral = if a * a + b * b <= r * r {
            a * b
        } else {
            let t = (r * r - b * b).max(0.0).sqrt();
            let primitive = |q: f64| {
                0.5 * (q * (r * r - q * q).max(0.0).sqrt() + r * r * (q / r).min(1.0).asin())
            };
            b * t + primitive(a) - primitive(t)
        };
        if x * y >= 0.0 { integral } else { -integral }
    }

    #[test]
    fn solver_sphere_curvature_converges_over_every_mixed_cell() {
        let radius = 0.3_f64;
        let center = [0.513, 0.487, 0.504];
        let exact_volume = 4.0 * std::f64::consts::PI * radius.powi(3) / 3.0;
        let mut errors = [0.0; 2];
        // Coarse grids with unresolved geometry are intentionally not claimed
        // to be second order. Both resolutions below resolve the full sphere.
        for (level, n) in [80usize, 160].into_iter().enumerate() {
            let d = 1.0 / n as f64;
            let mut solver = VofSolver::create(VofConfig::default(), n, n, n, d, d, d);
            for (idx, alpha) in solver.alpha_mut().iter_mut().enumerate() {
                let p = [idx % n, (idx / n) % n, idx / (n * n)];
                let lo = std::array::from_fn(|axis| p[axis] as f64 * d - center[axis]);
                let hi = lo.map(|v| v + d);
                *alpha = sphere_cell_fraction(lo, hi, radius, d);
            }
            let volume = solver.alpha().iter().sum::<f64>() * d.powi(3);
            assert!((volume / exact_volume - 1.0).abs() < 1e-9);
            solver.reconstruct_interface();
            let mut squared_error = 0.0;
            let mut max_error: f64 = 0.0;
            let mut count = 0usize;
            for (idx, &a) in solver.alpha().iter().enumerate() {
                if a <= 0.0 || a >= 1.0 {
                    continue;
                }
                let p = [idx % n, (idx / n) % n, idx / (n * n)];
                let curvature = solver
                    .curvature_at(p[0], p[1], p[2])
                    .expect("fixture index is valid")
                    .into_base();
                let error = (curvature * radius / 2.0 + 1.0).abs();
                assert!(error.is_finite());
                squared_error += error * error;
                max_error = max_error.max(error);
                let radial = Vector3::new(
                    (p[0] as f64 + 0.5) * d - center[0],
                    (p[1] as f64 + 0.5) * d - center[1],
                    (p[2] as f64 + 0.5) * d - center[2],
                )
                .normalize();
                let normal = solver.normals()[idx];
                assert!(normal.dot(radial) > 0.98, "invalid normal at {p:?}");
                assert!((normal.norm() - 1.0).abs() < 1e-10);
                count += 1;
            }
            assert!(count > n * n);
            errors[level] = (squared_error / count as f64).sqrt();
            assert!(max_error < 0.03, "n={n}, max={max_error}");
            assert!(errors[level] < 0.003, "n={n}, RMS={}", errors[level]);
            let after = solver.alpha().iter().sum::<f64>() * d.powi(3);
            assert_eq!(after, volume, "reconstruction must not change phase volume");
        }
        assert!(
            errors[0] / errors[1] > 3.0,
            "full-interface errors: {errors:?}"
        );
    }

    #[test]
    fn local_planar_geometry_supports_binary32_and_typed_curvature() {
        let mut solver =
            VofSolver::create(VofConfig::default(), 12, 8, 8, 0.1_f32, 0.2_f32, 0.3_f32);
        for (idx, a) in solver.alpha_mut().iter_mut().enumerate() {
            *a = match idx % 12 {
                0..=5 => 1.0,
                6 => 0.4,
                _ => 0.0,
            };
        }
        solver.reconstruct_interface();
        let normal = solver.normals()[solver.linear_index(6, 4, 4)];
        let curvature: ReciprocalLength<f32> = solver.curvature_at(6, 4, 4).expect("valid index");
        assert!(normal.x > 0.99999);
        assert!(curvature.into_base().abs() < 1e-5);
        assert_eq!(solver.grid_spacing()[0].into_base(), 0.1_f32);
    }
}
