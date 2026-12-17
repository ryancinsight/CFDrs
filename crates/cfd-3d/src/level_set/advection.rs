//! Level-set advection helpers.
//!
//! The production path uses WENO5-Z spatial reconstruction with an SSPRK3
//! (TVD-RK3) time integrator when the grid admits the required 7-point stencil.
//! Smaller domains fall back to first-order upwind so the solver remains
//! well-defined on small meshes. All physical cells evolve; missing axial
//! stencil values use the current stage's linear extension.

use super::{boundary::sample, config::LevelSetConfig, weno::weno5_derivative};
use crate::scalar;
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use eunomia::FloatElement;
use leto::geometry::Vector3;

#[inline]
fn linear_index(nx: usize, ny: usize, i: usize, j: usize, k: usize) -> usize {
    k * ny * nx + j * nx + i
}

/// Advance the level set by one time step using the configured advection scheme.
#[allow(clippy::too_many_arguments)]
pub(super) fn advance<T>(
    nx: usize,
    ny: usize,
    nz: usize,
    dx: T,
    dy: T,
    dz: T,
    config: &LevelSetConfig,
    dt: T,
    velocity: &[Vector3<T>],
    phi_previous: &[T],
    phi: &mut [T],
    phi_reinit: &mut [T],
) -> Result<()>
where
    T: CfdScalar,
{
    validate_transport_inputs(dx, dy, dz, dt, velocity)?;

    let supports_weno = nx >= 7 && ny >= 7 && nz >= 7;
    if config.use_weno && supports_weno {
        advance_weno5_rk3(
            nx,
            ny,
            nz,
            dx,
            dy,
            dz,
            dt,
            velocity,
            phi_previous,
            phi,
            phi_reinit,
        );
    } else {
        // First-order upwind is the mathematically admissible fallback when the
        // 7-point WENO stencil cannot be formed on at least one axis.
        advance_first_order_euler(nx, ny, nz, dx, dy, dz, dt, velocity, phi_previous, phi);
    }

    Ok(())
}

fn validate_transport_inputs<T>(dx: T, dy: T, dz: T, dt: T, velocity: &[Vector3<T>]) -> Result<()>
where
    T: CfdScalar,
{
    if !scalar::is_finite(dt) || dt <= scalar::zero::<T>() {
        return Err(Error::InvalidConfiguration(
            "level-set time step must be finite and positive for Hamilton-Jacobi transport"
                .to_string(),
        ));
    }

    if !scalar::is_finite(dx)
        || !scalar::is_finite(dy)
        || !scalar::is_finite(dz)
        || dx <= scalar::zero::<T>()
        || dy <= scalar::zero::<T>()
        || dz <= scalar::zero::<T>()
    {
        return Err(Error::InvalidConfiguration(
            "level-set grid spacing must be finite and positive for Hamilton-Jacobi transport"
                .to_string(),
        ));
    }

    for vel in velocity {
        if !scalar::is_finite(vel.x) || !scalar::is_finite(vel.y) || !scalar::is_finite(vel.z) {
            return Err(Error::InvalidConfiguration(
                "level-set velocity field must be finite for Hamilton-Jacobi transport".to_string(),
            ));
        }
    }

    Ok(())
}

/// Copy the halo cells from one buffer into another.
#[allow(clippy::too_many_arguments)]
pub(super) fn copy_halo_between_buffers<T>(
    nx: usize,
    ny: usize,
    nz: usize,
    source: &[T],
    dest: &mut [T],
    halo: usize,
) where
    T: Copy,
{
    if halo == 0 || nx == 0 || ny == 0 || nz == 0 {
        return;
    }

    debug_assert_eq!(source.len(), dest.len());

    let halo_x = halo.min(nx);
    let halo_y = halo.min(ny);
    let halo_z = halo.min(nz);
    if halo_x == nx || halo_y == ny || halo_z == nz {
        dest.copy_from_slice(source);
        return;
    }

    let x_inner_start = halo_x;
    let x_inner_end = nx.saturating_sub(halo_x);
    let y_inner_start = halo_y;
    let y_inner_end = ny.saturating_sub(halo_y);
    let z_inner_start = halo_z;
    let z_inner_end = nz.saturating_sub(halo_z);
    let row_len = nx;
    let slab_len = nx * ny;

    for k in 0..z_inner_start {
        let base = k * slab_len;
        dest[base..base + slab_len].copy_from_slice(&source[base..base + slab_len]);
    }

    for k in z_inner_end..nz {
        let base = k * slab_len;
        dest[base..base + slab_len].copy_from_slice(&source[base..base + slab_len]);
    }

    for k in z_inner_start..z_inner_end {
        let slab_base = k * slab_len;

        for j in 0..y_inner_start {
            let row_base = slab_base + j * row_len;
            dest[row_base..row_base + row_len]
                .copy_from_slice(&source[row_base..row_base + row_len]);
        }

        for j in y_inner_end..ny {
            let row_base = slab_base + j * row_len;
            dest[row_base..row_base + row_len]
                .copy_from_slice(&source[row_base..row_base + row_len]);
        }

        for j in y_inner_start..y_inner_end {
            let row_base = slab_base + j * row_len;
            if halo_x > 0 {
                dest[row_base..row_base + x_inner_start]
                    .copy_from_slice(&source[row_base..row_base + x_inner_start]);
            }
            if x_inner_end < row_len {
                dest[row_base + x_inner_end..row_base + row_len]
                    .copy_from_slice(&source[row_base + x_inner_end..row_base + row_len]);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn advance_weno5_rk3<T>(
    nx: usize,
    ny: usize,
    nz: usize,
    dx: T,
    dy: T,
    dz: T,
    dt: T,
    velocity: &[Vector3<T>],
    phi_previous: &[T],
    phi: &mut [T],
    phi_reinit: &mut [T],
) where
    T: CfdScalar,
{
    let zero = scalar::zero::<T>();
    let one = scalar::one::<T>();
    let quarter = <T as FloatElement>::from_f64(0.25);
    let three_quarters = <T as FloatElement>::from_f64(0.75);
    let one_third = <T as FloatElement>::from_f64(1.0 / 3.0);
    let two_thirds = <T as FloatElement>::from_f64(2.0 / 3.0);

    rk3_stage_weno(
        nx,
        ny,
        nz,
        dx,
        dy,
        dz,
        dt,
        velocity,
        phi_previous,
        phi_previous,
        phi,
        zero,
        one,
    );

    rk3_stage_weno(
        nx,
        ny,
        nz,
        dx,
        dy,
        dz,
        dt,
        velocity,
        phi_previous,
        phi,
        phi_reinit,
        three_quarters,
        quarter,
    );

    rk3_stage_weno(
        nx,
        ny,
        nz,
        dx,
        dy,
        dz,
        dt,
        velocity,
        phi_previous,
        phi_reinit,
        phi,
        one_third,
        two_thirds,
    );
}

#[allow(clippy::too_many_arguments)]
fn rk3_stage_weno<T>(
    nx: usize,
    ny: usize,
    nz: usize,
    dx: T,
    dy: T,
    dz: T,
    dt: T,
    velocity: &[Vector3<T>],
    source: &[T],
    stage_input: &[T],
    dest: &mut [T],
    source_weight: T,
    stage_weight: T,
) where
    T: CfdScalar,
{
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let idx = linear_index(nx, ny, i, j, k);
                let vel = velocity[idx];
                let transport =
                    weno_transport_term(nx, ny, nz, dx, dy, dz, stage_input, vel, i, j, k);
                dest[idx] = source_weight * source[idx]
                    + stage_weight * (stage_input[idx] - dt * transport);
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn advance_first_order_euler<T>(
    nx: usize,
    ny: usize,
    nz: usize,
    dx: T,
    dy: T,
    dz: T,
    dt: T,
    velocity: &[Vector3<T>],
    phi_previous: &[T],
    phi: &mut [T],
) where
    T: CfdScalar,
{
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let idx = linear_index(nx, ny, i, j, k);
                let vel = velocity[idx];
                let transport =
                    first_order_transport_term(nx, ny, nz, dx, dy, dz, phi_previous, vel, i, j, k);
                phi[idx] = phi_previous[idx] - dt * transport;
            }
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn weno_transport_term<T>(
    nx: usize,
    ny: usize,
    nz: usize,
    dx: T,
    dy: T,
    dz: T,
    state: &[T],
    vel: Vector3<T>,
    i: usize,
    j: usize,
    k: usize,
) -> T
where
    T: CfdScalar,
{
    let idx = linear_index(nx, ny, i, j, k);

    let axis = |coord, extent, stride, h, u| {
        if u == scalar::zero::<T>() {
            return scalar::zero::<T>();
        }
        let v = if coord >= 3 && coord + 3 < extent {
            // Keep the ordinary interior stencil free of boundary sampling.
            [
                state[idx - 3 * stride],
                state[idx - 2 * stride],
                state[idx - stride],
                state[idx],
                state[idx + stride],
                state[idx + 2 * stride],
                state[idx + 3 * stride],
            ]
        } else {
            std::array::from_fn(|n| sample(state, idx, coord, extent, stride, n as isize - 3))
        };
        u * weno5_derivative(v, h, u)
    };
    axis(i, nx, 1, dx, vel.x) + axis(j, ny, nx, dy, vel.y) + axis(k, nz, nx * ny, dz, vel.z)
}

#[allow(clippy::too_many_arguments)]
fn first_order_transport_term<T>(
    nx: usize,
    ny: usize,
    nz: usize,
    dx: T,
    dy: T,
    dz: T,
    state: &[T],
    vel: Vector3<T>,
    i: usize,
    j: usize,
    k: usize,
) -> T
where
    T: CfdScalar,
{
    let idx = linear_index(nx, ny, i, j, k);

    let axis = |coord, extent, stride, h, u| {
        if u > scalar::zero::<T>() {
            u * (state[idx] - sample(state, idx, coord, extent, stride, -1)) / h
        } else if u < scalar::zero::<T>() {
            u * (sample(state, idx, coord, extent, stride, 1) - state[idx]) / h
        } else {
            scalar::zero::<T>()
        }
    };
    axis(i, nx, 1, dx, vel.x) + axis(j, ny, nx, dy, vel.y) + axis(k, nz, nx * ny, dz, vel.z)
}
