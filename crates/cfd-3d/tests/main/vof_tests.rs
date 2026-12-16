#![allow(missing_docs)]
//! # Comprehensive VOF Solver Tests
//!
//! ## Test Coverage Matrix
//!
//! | Category     | Tests                                                             |
//! |-------------|-------------------------------------------------------------------|
//! | Positive     | Volume conservation, PLIC normal accuracy, sphere curvature       |
//! | Boundary     | Zero velocity, full/empty cell, CFL=1                            |
//! | Adversarial  | NaN velocity, Inf velocity, α outside [0,1] input                |
//! | Property     | α ∈ [0,1] invariant, volume monotone, curvature sign            |

use aequitas::systems::si::quantities::SurfaceTension;
use cfd_3d::vof::{AdvectionMethod, InterfaceReconstruction, VofConfig, VofSolver};
use eunomia::assert_relative_eq;
use leto::geometry::Vector3;

fn surface_tension(value: f64) -> SurfaceTension<f64> {
    SurfaceTension::from_base(value)
}

// ─────────────────────────────────────────────────────────────────────────────
// Helpers
// ─────────────────────────────────────────────────────────────────────────────

fn default_config() -> VofConfig {
    VofConfig {
        surface_tension_coefficient: surface_tension(0.072),
        interface_compression: 0.0,
        reconstruction_method: InterfaceReconstruction::PLIC,
        advection_method: AdvectionMethod::Geometric,
        max_iterations: 20,
        tolerance: 1e-8,
        cfl_number: 0.3,
        enable_compression: false,
    }
}

fn algebraic_config() -> VofConfig {
    VofConfig {
        advection_method: AdvectionMethod::Algebraic,
        ..default_config()
    }
}

fn make_solver(nx: usize, ny: usize, nz: usize, config: VofConfig) -> VofSolver<f64> {
    VofSolver::new(nx, ny, nz, config).expect("VofSolver::new failed")
}

// ─────────────────────────────────────────────────────────────────────────────
// Positive Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Positive**: With no flow (u=0), volume fraction is conserved exactly.
///
/// Invariant: geometric advection with u≡0 must produce zero net flux → α unchanged.
#[test]
fn test_zero_velocity_volume_conservation() {
    let mut solver = make_solver(10, 10, 10, default_config());

    // Initialize: half the domain filled
    {
        let alpha = solver.alpha_mut();
        for (i, a) in alpha.iter_mut().enumerate() {
            *a = if i < 500 { 1.0 } else { 0.0 };
        }
    }
    // velocity is already zero (default)

    let initial_volume: f64 = solver.alpha().iter().sum();

    for _ in 0..50 {
        solver.step(1e-4, &[], &[], &[]).ok();
    }

    let final_volume: f64 = solver.alpha().iter().sum();
    let rel_error = (final_volume - initial_volume).abs() / (initial_volume + 1e-15);
    assert!(
        rel_error < 1e-12,
        "Zero-velocity advection must conserve volume exactly, relative error = {rel_error:.3e}"
    );
}

/// **Positive**: Volume fraction ∈ [0,1] is preserved after advection with moderate velocity.
#[test]
fn test_volume_fraction_bounds_preserved_geometric() {
    let mut solver = make_solver(12, 12, 12, default_config());

    // Set a smooth initial distribution
    let nx = 12usize;
    {
        let alpha = solver.alpha_mut();
        for (idx, a) in alpha.iter_mut().enumerate() {
            let i = idx % nx;
            *a = if i < nx / 2 { 1.0 } else { 0.0 };
        }
    }

    // Uniform x-velocity (CFL ≈ 0.1)
    let n = 12 * 12 * 12;
    let vel = vec![Vector3::new(0.1, 0.0, 0.0); n];
    for (idx, velocity) in vel.iter().copied().enumerate() {
        solver.set_velocity_at(idx, velocity);
    }

    for _ in 0..20 {
        solver.step(1e-4, &[], &[], &[]).ok();
        for &a in solver.alpha() {
            assert!(
                (-1e-12..=1.0 + 1e-12).contains(&a),
                "Volume fraction out of bounds: {a}"
            );
        }
    }
}

/// **Positive**: Algebraic advection preserves volume fraction bounds.
#[test]
fn test_volume_fraction_bounds_algebraic() {
    let mut solver = make_solver(10, 10, 10, algebraic_config());
    let nx = 10usize;
    {
        let alpha = solver.alpha_mut();
        for (idx, a) in alpha.iter_mut().enumerate() {
            let i = idx % nx;
            *a = if i < 5 { 0.9 } else { 0.1 };
        }
    }

    let n = 10 * 10 * 10;
    let vel = vec![Vector3::new(0.05, 0.0, 0.0); n];
    for (idx, velocity) in vel.iter().copied().enumerate() {
        solver.set_velocity_at(idx, velocity);
    }

    for _ in 0..30 {
        solver.step(1e-4, &[], &[], &[]).ok();
        for &a in solver.alpha() {
            assert!(
                (-1e-9..=1.0 + 1e-9).contains(&a),
                "Algebraic advection out of bounds: {a}"
            );
        }
    }
}

/// **Positive**: Weakly mixed cells remain part of the interface and respond
/// to the configured compression coefficient.
#[test]
fn test_weakly_mixed_interface_cells_participate_in_compression() {
    let nx = 201usize;
    let ny = 5usize;
    let nz = 5usize;

    let mut compression_off = make_solver(
        nx,
        ny,
        nz,
        VofConfig {
            interface_compression: 0.0,
            enable_compression: true,
            ..default_config()
        },
    );
    let mut compression_on = make_solver(
        nx,
        ny,
        nz,
        VofConfig {
            interface_compression: 1.0,
            enable_compression: true,
            ..default_config()
        },
    );

    for solver in [&mut compression_off, &mut compression_on] {
        let alpha = solver.alpha_mut();
        for (idx, a) in alpha.iter_mut().enumerate() {
            let i = idx % nx;
            *a = i as f64 / (nx - 1) as f64;
        }
        solver.reconstruct_interface();
    }

    let weak_idx = compression_on.linear_index(1, 2, 2);
    let before = compression_on.alpha()[weak_idx];

    assert!(
        compression_on.normals()[weak_idx].norm() > 0.0,
        "weakly mixed cell must be classified as interface"
    );

    AdvectionMethod::Geometric
        .apply_compression(&mut compression_off, 0.5)
        .expect("compression with zero coefficient failed");
    AdvectionMethod::Geometric
        .apply_compression(&mut compression_on, 0.5)
        .expect("compression with unit coefficient failed");

    let off_after = compression_off.alpha()[weak_idx];
    let on_after = compression_on.alpha()[weak_idx];

    assert_relative_eq!(off_after, before, epsilon = 1e-15);
    assert!(
        (on_after - before).abs() > 1e-12,
        "configured compression coefficient must change the weakly mixed cell"
    );
    assert!(
        (on_after - off_after).abs() > 1e-12,
        "compression coefficient must affect the update"
    );
}

/// **Positive**: Planar interface — PLIC normal should align with x-axis.
///
/// A partially filled planar interface has an outward normal in the +x direction.
#[test]
fn test_plic_normal_planar_interface() {
    let nx = 20usize;
    let mut solver = make_solver(nx, 6, 6, default_config());
    for (idx, a) in solver.alpha_mut().iter_mut().enumerate() {
        let i = idx % nx;
        *a = if i < nx / 2 {
            1.0
        } else if i == nx / 2 {
            0.4
        } else {
            0.0
        };
    }
    solver.reconstruct_interface();
    for k in 1..5 {
        for j in 1..5 {
            let idx = solver.linear_index(nx / 2, j, k);
            let n = solver.normals()[idx];
            assert!(n.x > 0.9999 && n.y.abs() < 1e-8 && n.z.abs() < 1e-8);
            assert!((n.norm() - 1.0).abs() < 1e-8);
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Boundary Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Boundary**: Completely full domain (α=1 everywhere) → volume unchanged.
#[test]
fn test_full_domain_no_volume_change() {
    let mut solver = make_solver(8, 8, 8, default_config());
    {
        solver.alpha_mut().fill(1.0);
    }
    let vol0: f64 = solver.alpha().iter().sum();

    let n = 8 * 8 * 8;
    let vel = vec![Vector3::new(0.3, 0.2, 0.1); n];
    for (idx, velocity) in vel.iter().copied().enumerate() {
        solver.set_velocity_at(idx, velocity);
    }

    for _ in 0..10 {
        solver.step(1e-3, &[], &[], &[]).ok();
    }

    let vol1: f64 = solver.alpha().iter().sum();
    assert_relative_eq!(vol0, vol1, epsilon = 1e-10);
}

/// **Boundary**: Diagonal flow timestep must satisfy the same summed CFL
/// inequality enforced by the geometric advection operator.
///
/// Invariant: for dx=dy=dz=1 and u=(1,1,1), CFL = 3dt, so a target CFL of 1
/// requires dt=1/3. The former norm/min-spacing estimate returned 1/sqrt(3),
/// which violates the accepted donor-cell swept-volume bound.
#[test]
fn test_calculate_timestep_uses_directional_vof_cfl() {
    let config = VofConfig {
        cfl_number: 1.0,
        ..default_config()
    };
    let mut solver = VofSolver::create(config.clone(), 4, 4, 4, 1.0, 1.0, 1.0);
    solver.alpha_mut().fill(0.5);
    solver
        .set_velocity_field(vec![Vector3::new(1.0, 1.0, 1.0); 4 * 4 * 4])
        .expect("velocity field dimensions must match solver grid");

    let dt = solver.calculate_timestep();
    assert_relative_eq!(dt, 1.0 / 3.0, epsilon = 1e-15);
    solver
        .step(dt, &[], &[], &[])
        .expect("directional CFL timestep must satisfy geometric VOF advection");

    let mut unstable_solver = VofSolver::create(config, 4, 4, 4, 1.0, 1.0, 1.0);
    unstable_solver.alpha_mut().fill(0.5);
    unstable_solver
        .set_velocity_field(vec![Vector3::new(1.0, 1.0, 1.0); 4 * 4 * 4])
        .expect("velocity field dimensions must match solver grid");
    let norm_min_spacing_dt = 1.0 / 3.0f64.sqrt();
    assert!(
        unstable_solver
            .step(norm_min_spacing_dt, &[], &[], &[])
            .is_err(),
        "norm/min-spacing timestep must be rejected because summed CFL exceeds unity"
    );
}

/// **Boundary**: Completely empty domain (α=0 everywhere) → volume unchanged.
#[test]
fn test_empty_domain_no_volume_change() {
    let mut solver = make_solver(8, 8, 8, default_config());
    {
        solver.alpha_mut().fill(0.0);
    }
    let vol0: f64 = solver.alpha().iter().sum();

    let n = 8 * 8 * 8;
    let vel = vec![Vector3::new(0.5, 0.0, 0.0); n];
    for (idx, velocity) in vel.iter().copied().enumerate() {
        solver.set_velocity_at(idx, velocity);
    }

    for _ in 0..10 {
        solver.step(1e-3, &[], &[], &[]).ok();
    }

    let vol1: f64 = solver.alpha().iter().sum();
    assert_relative_eq!(vol0, vol1, epsilon = 1e-10);
}

// ─────────────────────────────────────────────────────────────────────────────
// Adversarial Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Adversarial**: NaN velocity → solver must not panic and must return Err or α ∈ [0,1].
#[test]
fn test_nan_velocity_no_panic() {
    let mut solver = make_solver(6, 6, 6, default_config());
    {
        solver.alpha_mut().fill(0.5);
    }
    solver.set_velocity_at(0, Vector3::new(f64::NAN, 0.0, 0.0));
    let err = solver
        .step(1e-4, &[], &[], &[])
        .expect_err("NaN velocity must be rejected before VOF transport");
    assert!(err.to_string().contains("velocity"));
}

/// **Adversarial**: Infinite velocity → solver must not panic.
#[test]
fn test_infinite_velocity_no_panic() {
    let mut solver = make_solver(6, 6, 6, default_config());
    {
        solver.alpha_mut().fill(0.5);
    }
    solver.set_velocity_at(5, Vector3::new(f64::INFINITY, 0.0, 0.0));
    let err = solver
        .step(1e-4, &[], &[], &[])
        .expect_err("infinite velocity must be rejected before VOF transport");
    assert!(err.to_string().contains("velocity"));
}

/// **Adversarial**: nonpositive time steps are outside explicit VOF transport physics.
#[test]
fn test_nonpositive_timestep_rejected() {
    let mut solver = make_solver(6, 6, 6, default_config());
    solver.alpha_mut().fill(0.5);

    let zero_dt = solver
        .step(0.0, &[], &[], &[])
        .expect_err("zero dt must be rejected");
    assert!(zero_dt.to_string().contains("time step"));

    let negative_dt = solver
        .step(-1.0e-4, &[], &[], &[])
        .expect_err("negative dt must be rejected");
    assert!(negative_dt.to_string().contains("time step"));
}

/// **Adversarial**: Initial α values clamped if outside [0,1] (robustness).
#[test]
fn test_out_of_bounds_alpha_clamped() {
    let mut solver = make_solver(6, 6, 6, default_config());
    {
        let alpha = solver.alpha_mut();
        alpha[0] = 1.5; // too large
        alpha[1] = -0.3; // negative
    }
    // After one step with zero velocity, values should be clamped to [0,1]
    let _ = solver.step(1e-6, &[], &[], &[]);
    for &a in solver.alpha() {
        assert!(
            (-1e-12..=1.0 + 1e-12).contains(&a),
            "Volume fraction must be in [0,1] after step, got {a}"
        );
    }
}

/// **Adversarial**: Very high velocity (CFL > 1) — solver must not panic.
#[test]
fn test_high_cfl_no_panic() {
    let mut solver = make_solver(8, 8, 8, default_config());
    {
        let alpha = solver.alpha_mut();
        for (i, a) in alpha.iter_mut().enumerate() {
            *a = if i < 256 { 1.0 } else { 0.0 };
        }
    }
    // CFL >> 1
    let n = 8 * 8 * 8;
    let vel = vec![Vector3::new(100.0, 0.0, 0.0); n];
    for (idx, velocity) in vel.iter().copied().enumerate() {
        solver.set_velocity_at(idx, velocity);
    }
    // Must not panic — may produce inaccurate results
    let _ = solver.step(1.0, &[], &[], &[]);
}

// ─────────────────────────────────────────────────────────────────────────────
// Property Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Property**: `volume_under_plane_3d` at C=0 gives zero volume.
#[test]
fn test_volume_formula_zero_at_c_equals_zero() {
    use cfd_3d::vof::volume_under_plane_3d;
    let n = Vector3::new(
        1.0f64 / 3.0f64.sqrt(),
        1.0 / 3.0f64.sqrt(),
        1.0 / 3.0f64.sqrt(),
    );
    let v = volume_under_plane_3d(n, 0.0, 1.0, 1.0, 1.0);
    assert!(v.abs() < 1e-14, "V(C=0) must be zero, got {v:.3e}");
}

/// **Property**: `volume_under_plane_3d` at C = n_sum gives full cell volume.
#[test]
fn test_volume_formula_full_at_c_equals_sum() {
    use cfd_3d::vof::volume_under_plane_3d;
    let dx = 0.1;
    let dy = 0.2;
    let dz = 0.3;
    let n = Vector3::new(
        1.0f64 / 3.0f64.sqrt(),
        1.0 / 3.0f64.sqrt(),
        1.0 / 3.0f64.sqrt(),
    );
    let c_max = n.x.abs() * dx + n.y.abs() * dy + n.z.abs() * dz;
    let v = volume_under_plane_3d(n, c_max, dx, dy, dz);
    let cell_vol = dx * dy * dz;
    assert_relative_eq!(v, cell_vol, epsilon = 1e-13);
}

/// **Property**: `volume_under_plane_3d` is monotonically increasing in C.
#[test]
fn test_volume_formula_monotone_in_c() {
    use cfd_3d::vof::volume_under_plane_3d;
    let n = Vector3::new(0.6f64, 0.6, 0.529150262);
    let n_unit = n / n.norm();
    let dx = 1.0;
    let dy = 1.0;
    let dz = 1.0;
    let c_max = n_unit.x.abs() + n_unit.y.abs() + n_unit.z.abs();
    let steps = 50;
    let mut prev_v = -1.0;
    for i in 0..=steps {
        let c = c_max * i as f64 / steps as f64;
        let v = volume_under_plane_3d(n_unit, c, dx, dy, dz);
        assert!(
            v >= prev_v - 1e-14,
            "V(C) must be monotone: V({:.3}) = {v:.6} < prev {prev_v:.6}",
            c
        );
        prev_v = v;
    }
}

/// **Property**: Reconstructed normals have unit magnitude in interface cells.
#[test]
fn test_reconstructed_normal_unit_magnitude() {
    let nx = 10usize;
    let mut solver = make_solver(nx, 6, 6, default_config());
    {
        let alpha = solver.alpha_mut();
        for (idx, a) in alpha.iter_mut().enumerate() {
            let i = idx % nx;
            *a = if i < nx / 2 { 1.0 } else { 0.0 };
        }
    }
    solver.reconstruct_interface();
    for (idx, &n) in solver.normals().iter().enumerate() {
        let mag = n.norm();
        if mag > 0.01 {
            assert!(
                (mag - 1.0).abs() < 1e-10,
                "Normal magnitude must be 1.0, got {mag:.6} at idx {idx}"
            );
        }
    }
}

/// Copy tangential ghost layers from the adjacent interior plane.
///
/// Advection leaves ghost cells unchanged. A y/z-uniform slab is an exact
/// discrete solution only when those ghosts carry the same column as the
/// interior; otherwise the Youngs stencil on the first interior plane sees
/// the initial slab and tilts the interface.
fn reflect_tangential_ghosts(solver: &mut VofSolver<f64>, nx: usize, ny: usize, nz: usize) {
    for k in 1..nz - 1 {
        for i in 0..nx {
            let low = solver.alpha()[solver.linear_index(i, 1, k)];
            let high = solver.alpha()[solver.linear_index(i, ny - 2, k)];
            let low_ghost = solver.linear_index(i, 0, k);
            let high_ghost = solver.linear_index(i, ny - 1, k);
            let alpha = solver.alpha_mut();
            alpha[low_ghost] = low;
            alpha[high_ghost] = high;
        }
    }
    for j in 0..ny {
        for i in 0..nx {
            let low = solver.alpha()[solver.linear_index(i, j, 1)];
            let high = solver.alpha()[solver.linear_index(i, j, nz - 2)];
            let low_ghost = solver.linear_index(i, j, 0);
            let high_ghost = solver.linear_index(i, j, nz - 1);
            let alpha = solver.alpha_mut();
            alpha[low_ghost] = low;
            alpha[high_ghost] = high;
        }
    }
}

/// A finite slab with both outward orientations must translate exactly in either
/// direction.
///
/// X-boundary ghosts stay at the prescribed empty inflow. Tangential ghosts are
/// symmetry images of the interior, refreshed before every step, which is the
/// boundary condition under which both interfaces remain one mixed cell each.
#[test]
fn plic_translates_finite_slab_in_both_directions() {
    let nx = 96;
    let ny = 6;
    let nz = 6;
    let steps: u32 = 50;
    let dt = 0.2_f64;
    for sign in [-1.0_f64, 1.0] {
        let mut solver = VofSolver::create(default_config(), nx, ny, nz, 1.0, 1.0, 1.0);
        let fraction = |i: usize, shift: f64| {
            ((i as f64 + 1.0).min(52.7 + shift) - (i as f64).max(20.4 + shift)).max(0.0)
        };
        for (idx, a) in solver.alpha_mut().iter_mut().enumerate() {
            *a = fraction(idx % nx, 0.0);
        }
        solver
            .set_velocity_field(vec![Vector3::new(sign, 0.0, 0.0); nx * ny * nz])
            .expect("velocity field matches grid dimensions");
        let mass0 = solver.alpha().iter().sum::<f64>();
        for _ in 0..steps {
            reflect_tangential_ghosts(&mut solver, nx, ny, nz);
            solver.advance(dt).expect("CFL is below one");
        }
        let mass = solver.alpha().iter().sum::<f64>();
        assert!(
            (mass - mass0).abs() < 1e-9,
            "sign {sign}, mass error {}",
            mass - mass0
        );
        let shift = sign * dt * f64::from(steps);
        for k in 1..nz - 1 {
            for j in 1..ny - 1 {
                let mut l1 = 0.0;
                let mut mixed = 0;
                for i in 1..nx - 1 {
                    let a = solver.alpha()[solver.linear_index(i, j, k)];
                    l1 += (a - fraction(i, shift)).abs();
                    if a > 1e-10 && a < 1.0 - 1e-10 {
                        mixed += 1;
                    }
                }
                assert!(l1 < 1e-9, "sign {sign}, j {j}, k {k}, L1 {l1}");
                assert_eq!(mixed, 2, "sign {sign}, j {j}, k {k}, mixed {mixed}");
            }
        }
    }
}
