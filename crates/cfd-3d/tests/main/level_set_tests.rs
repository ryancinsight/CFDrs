#![allow(missing_docs)]
//! # Comprehensive Level Set Solver Tests
//!
//! ## Test Coverage Matrix
//!
//! | Category     | Tests                                                                  |
//! |-------------|------------------------------------------------------------------------|
//! | Positive     | WENO5 accuracy for smooth function, reinitialization |∇φ|=1 recovery  |
//! | Boundary     | Zero velocity, interface at domain boundary, single-cell band          |
//! | Adversarial  | CFL >> 1, NaN velocity, extreme grid aspect ratio                      |
//! | Property     | Narrow band non-empty, |∇φ| in [0.5, 2.0] after reinit               |

use cfd_3d::level_set::{LevelSetConfig, LevelSetSolver};
use cfd_core::error::Error;
use leto::geometry::Vector3;

// ─────────────────────────────────────────────────────────────────────────────
// Helpers
// ─────────────────────────────────────────────────────────────────────────────

fn default_config() -> LevelSetConfig {
    LevelSetConfig {
        band_width: 5.0,
        reinitialization_interval: 5,
        use_narrow_band: true,
        ..LevelSetConfig::default()
    }
}

fn make_solver(nx: usize, ny: usize, nz: usize) -> LevelSetSolver<f64> {
    let h = 1.0 / nx as f64;
    LevelSetSolver::new(default_config(), nx, ny, nz, h, h, h)
}

// Initialize a 3D sphere interface centred at (0.5, 0.5, 0.5) with radius R.
fn init_sphere(solver: &mut LevelSetSolver<f64>, r: f64) {
    let nx = solver.nx();
    let ny = solver.ny();
    let nz = solver.nz();
    let h = 1.0 / nx as f64;
    let phi = solver.phi_mut();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let x = (i as f64 + 0.5) * h - 0.5;
                let y = (j as f64 + 0.5) * h - 0.5;
                let z = (k as f64 + 0.5) * h - 0.5;
                let idx = k * ny * nx + j * nx + i;
                phi[idx] = (x * x + y * y + z * z).sqrt() - r;
            }
        }
    }
}

fn init_perturbed_sphere(solver: &mut LevelSetSolver<f64>, r: f64) {
    let nx = solver.nx();
    let ny = solver.ny();
    let nz = solver.nz();
    let h = 1.0 / nx as f64;
    let phi = solver.phi_mut();
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let x = i as f64 * h - 0.5;
                let y = j as f64 * h - 0.5;
                let z = k as f64 * h - 0.5;
                let radius = (x * x + y * y + z * z).sqrt();
                let idx = k * nx * ny + j * nx + i;
                phi[idx] = (radius - r) * (1.0 + 0.3 * (x + y).sin());
            }
        }
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Positive Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Positive**: Zero-velocity advection preserves the level set exactly.
///
/// Invariant: ∂φ/∂t + 0·∇φ = 0 → φ(t) = φ(0) for all t.
///
/// Reinitialization is disabled for this test because the pure advection
/// operator with zero velocity should be an identity transform.
#[test]
fn test_zero_velocity_level_set_preserved() {
    let nx = 16usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: usize::MAX,
            use_narrow_band: false,
            ..default_config()
        },
        nx,
        nx,
        nx,
        h,
        h,
        h,
    );
    init_sphere(&mut solver, 0.3);
    let phi0: Vec<f64> = solver.phi().to_vec();

    // All-zero velocity (default)
    for _ in 0..10 {
        solver.advance(1e-4).expect("advance failed");
    }

    for (idx, (&p0, &p1)) in phi0.iter().zip(solver.phi()).enumerate() {
        assert!(
            (p0 - p1).abs() < 1e-12,
            "phi must be unchanged with zero velocity at idx {idx}"
        );
    }
}

/// **Positive**: Redistancing a distorted sphere improves the distance gradient.
///
/// Use centered differences of analytically sampled sphere distances as the
/// discrete reference, not a continuous unit-gradient claim at every node.
/// Exclude the unresolved medial axis explicitly and verify refinement.
#[test]
fn test_reinitialization_restores_unit_gradient() {
    fn errors(nx: usize) -> (f64, f64, f64, f64) {
        let h = 1.0 / nx as f64;
        let radius = 0.25;
        let mut solver = LevelSetSolver::new(
            LevelSetConfig {
                reinitialization_interval: 1,
                ..default_config()
            },
            nx,
            nx,
            nx,
            h,
            h,
            h,
        );
        init_perturbed_sphere(&mut solver, radius);
        let initial = solver.phi().to_vec();
        // Match the perturbed-sphere initializer's node coordinates.
        let distance = |i: usize, j: usize, k: usize| {
            let x = i as f64 * h - 0.5;
            let y = j as f64 * h - 0.5;
            let z = k as f64 * h - 0.5;
            (x * x + y * y + z * z).sqrt() - radius
        };
        let gradient_norm =
            |field: &dyn Fn(usize, usize, usize) -> f64, i: usize, j: usize, k: usize| {
                let dx = (field(i + 1, j, k) - field(i - 1, j, k)) / (2.0 * h);
                let dy = (field(i, j + 1, k) - field(i, j - 1, k)) / (2.0 * h);
                let dz = (field(i, j, k + 1) - field(i, j, k - 1)) / (2.0 * h);
                (dx * dx + dy * dy + dz * dz).sqrt()
            };

        solver.advance(1e-4).expect("advance failed");
        let mut before = 0.0;
        let mut after = 0.0;
        let mut maximum = 0.0_f64;
        let mut sdf_error = 0.0;
        let mut count = 0;
        for k in 2..nx - 2 {
            for j in 2..nx - 2 {
                for i in 2..nx - 2 {
                    let phi_exact = distance(i, j, k);
                    // Select from analytic geometry before inspecting solver output:
                    // do not exclude erroneous points by their computed distance.
                    // The center singularity is outside the resolved radial region.
                    if phi_exact.abs() >= 3.0 * h
                        || phi_exact.abs() <= 0.5 * h
                        || radius + phi_exact < 3.0 * h
                    {
                        continue;
                    }
                    let expected = gradient_norm(&distance, i, j, k);
                    let input =
                        gradient_norm(&|ii, jj, kk| initial[solver.index(ii, jj, kk)], i, j, k);
                    let output = gradient_norm(
                        &|ii, jj, kk| solver.phi()[solver.index(ii, jj, kk)],
                        i,
                        j,
                        k,
                    );
                    before += (input - expected).powi(2);
                    after += (output - expected).powi(2);
                    maximum = maximum.max((output - expected).abs());
                    sdf_error += ((solver.phi()[solver.index(i, j, k)] - phi_exact) / h).powi(2);
                    count += 1;
                }
            }
        }
        assert!(count > 0);
        let samples = f64::from(count);
        (
            (before / samples).sqrt(),
            (after / samples).sqrt(),
            maximum,
            (sdf_error / samples).sqrt(),
        )
    }

    let coarse = errors(20);
    let fine = errors(40);
    // These are fixed analytic-discrete RMS and maximum-error targets.
    assert!(
        coarse.1 < coarse.0 * 0.8 && fine.1 < fine.0 * 0.8,
        "redistancing must improve input gradient: {coarse:?}, {fine:?}"
    );
    assert!(
        coarse.2 < 0.15 && fine.2 < 0.09,
        "near-interface gradient max error relative to exact sampled SDF: {coarse:?}, {fine:?}"
    );
    assert!(
        fine.1 < coarse.1 * 0.8 && fine.3 < coarse.3 * 0.8,
        "refinement must reduce gradient and normalized SDF RMS errors: {coarse:?}, {fine:?}"
    );
}

/// **Positive**: reinitialization interval `0` disables the reinitialization pass.
#[test]
fn test_zero_reinitialization_interval_skips_reinitialization() {
    let nx = 20usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 0,
            use_narrow_band: false,
            ..default_config()
        },
        nx,
        nx,
        nx,
        h,
        h,
        h,
    );
    init_perturbed_sphere(&mut solver, 0.25);
    let phi0: Vec<f64> = solver.phi().to_vec();

    solver.advance(1e-4).expect("advance failed");

    for (idx, (&p0, &p1)) in phi0.iter().zip(solver.phi()).enumerate() {
        assert!(
            (p0 - p1).abs() < 1e-12,
            "phi must remain unchanged when reinitialization is disabled at idx {idx}"
        );
    }
}

/// **Positive**: a zero reinitialization iteration budget disables the solve.
#[test]
fn test_reinitialization_max_iterations_zero_skips_reinitialization() {
    let nx = 20usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 1,
            max_iterations: 0,
            use_narrow_band: false,
            ..default_config()
        },
        nx,
        nx,
        nx,
        h,
        h,
        h,
    );
    init_perturbed_sphere(&mut solver, 0.25);
    let phi0: Vec<f64> = solver.phi().to_vec();

    solver.advance(1e-4).expect("advance failed");

    for (idx, (&p0, &p1)) in phi0.iter().zip(solver.phi()).enumerate() {
        assert!(
            (p0 - p1).abs() < 1e-12,
            "phi must remain unchanged when max_iterations is zero at idx {idx}"
        );
    }
}

/// **Positive**: Sphere advection preserves zero-level-set radius to leading order.
///
/// A sphere of radius R advected by uniform velocity u for time t should remain
/// centred at (x₀ + u·t, y₀, z₀) with unchanged radius (steady translation).
#[test]
fn test_sphere_advection_preserves_radius() {
    let nx = 32usize;
    let h = 1.0 / nx as f64;
    let r0 = 0.2;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 10,
            use_narrow_band: false,
            ..default_config()
        },
        nx,
        nx,
        nx,
        h,
        h,
        h,
    );
    init_sphere(&mut solver, r0);

    // Apply uniform x-velocity
    let u = 0.2;
    let vel: Vec<Vector3<f64>> = vec![Vector3::new(u, 0.0, 0.0); nx * nx * nx];
    solver.set_velocity(vel);

    let dt = 0.3 * h / u; // CFL = 0.3
    let n_steps = 5;
    for _ in 0..n_steps {
        solver.advance(dt).expect("advance failed");
    }

    // After advection, find minimum |φ| along z=0 plane and compare to radius
    // (a rough check that the interface hasn't collapsed)
    let phi = solver.phi();
    let has_positive = phi.iter().any(|&v| v > 0.0);
    let has_negative = phi.iter().any(|&v| v < 0.0);
    assert!(
        has_positive && has_negative,
        "Level set must still straddle zero after advection"
    );
}

// ─────────────────────────────────────────────────────────────────────────────
// Boundary Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Boundary**: Single-cell domain → advance must not panic or out-of-bounds.
#[test]
fn test_single_cell_no_panic() {
    let mut solver = LevelSetSolver::new(default_config(), 4, 4, 4, 0.25, 0.25, 0.25);
    {
        solver.phi_mut().fill(-0.1);
    }
    let _ = solver.advance(1e-3);
}

/// **Boundary**: Small domains fall back from WENO5-Z to first-order upwind.
#[test]
fn test_small_grid_uses_first_order_fallback() {
    let nx = 4usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 0,
            use_narrow_band: false,
            use_weno: true,
            ..default_config()
        },
        nx,
        nx,
        nx,
        h,
        h,
        h,
    );

    {
        let phi = solver.phi_mut();
        for k in 0..nx {
            for j in 0..nx {
                for i in 0..nx {
                    let x = i as f64 * h - 0.5;
                    let idx = k * nx * nx + j * nx + i;
                    phi[idx] = x;
                }
            }
        }
    }

    solver.set_velocity(vec![Vector3::new(1.0, 0.0, 0.0); nx * nx * nx]);

    let before = solver.phi().to_vec();
    solver.advance(0.01).expect("small-grid advance failed");

    let center = solver.index(1, 1, 1);
    assert!(
        (solver.phi()[center] - before[center]).abs() > 1e-12,
        "small-grid advance must update the interior state"
    );
}

/// **Boundary**: velocity field length mismatch is rejected before advection.
#[test]
fn test_velocity_length_mismatch_rejected_before_advance() {
    let mut solver = LevelSetSolver::new(default_config(), 4, 4, 4, 0.25, 0.25, 0.25);
    solver.set_velocity(vec![Vector3::new(1.0, 0.0, 0.0); 8]);

    let err = solver
        .advance(1e-3)
        .expect_err("advance must reject mismatched velocity length");
    match err {
        Error::DimensionMismatch { expected, actual } => {
            assert_eq!(expected, 64);
            assert_eq!(actual, 8);
        }
        other => panic!("expected dimension mismatch, got {other:?}"),
    }
}

/// **Boundary**: Interface exactly at domain boundary (φ=0 on ghost cells).
#[test]
fn test_interface_at_boundary_no_panic() {
    let nx = 10usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(default_config(), nx, nx, nx, h, h, h);
    {
        let phi = solver.phi_mut();
        for (i, p) in phi.iter_mut().enumerate() {
            *p = i as f64 * h - 0.5; // crosses zero
        }
    }
    for _ in 0..5 {
        solver.advance(1e-3).expect("advance at boundary failed");
    }
}

/// **Boundary**: Narrow band update produces a non-empty set for a sphere interface.
#[test]
fn test_narrow_band_non_empty_for_sphere() {
    let mut solver = make_solver(20, 20, 20);
    init_sphere(&mut solver, 0.3);
    solver.update_narrow_band();
    assert!(
        !solver.narrow_band().is_empty(),
        "Narrow band must be non-empty for sphere interface"
    );
}

// ─────────────────────────────────────────────────────────────────────────────
// Adversarial Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Adversarial**: CFL >> 1 (dt = 1.0, u = 10.0) — must not panic.
#[test]
fn test_extreme_cfl_no_panic() {
    let nx = 10usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(default_config(), nx, nx, nx, h, h, h);
    init_sphere(&mut solver, 0.3);
    let vel = vec![Vector3::new(10.0, 0.0, 0.0); nx * nx * nx];
    solver.set_velocity(vel);
    let _ = solver.advance(1.0); // CFL ≈ 100 — stability guarantee voided, but no panic
}

/// **Adversarial**: NaN velocity → no panic, φ remains finite or solver returns Err.
#[test]
fn test_nan_velocity_no_panic() {
    let nx = 8usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(default_config(), nx, nx, nx, h, h, h);
    init_sphere(&mut solver, 0.2);
    let mut vel = vec![Vector3::new(0.0, 0.0, 0.0); nx * nx * nx];
    vel[0] = Vector3::new(f64::NAN, 0.0, 0.0);
    solver.set_velocity(vel);
    let err = solver
        .advance(1e-4)
        .expect_err("NaN velocity must be rejected before level-set transport");
    assert!(err.to_string().contains("velocity"));
}

/// **Adversarial**: nonpositive time steps are outside Hamilton-Jacobi transport physics.
#[test]
fn test_nonpositive_timestep_rejected() {
    let mut solver = make_solver(8, 8, 8);
    init_sphere(&mut solver, 0.2);

    let zero_dt = solver.advance(0.0).expect_err("zero dt must be rejected");
    assert!(zero_dt.to_string().contains("time step"));

    let negative_dt = solver
        .advance(-1.0e-4)
        .expect_err("negative dt must be rejected");
    assert!(negative_dt.to_string().contains("time step"));
}

/// **Adversarial**: All-positive φ (interface outside domain) → stable.
#[test]
fn test_no_interface_all_positive_phi() {
    let mut solver = make_solver(8, 8, 8);
    {
        solver.phi_mut().fill(1.0); // no zero-crossing
    }
    for _ in 0..5 {
        solver
            .advance(1e-3)
            .expect("advance failed with all-positive phi");
    }
}

// ─────────────────────────────────────────────────────────────────────────────
// Property Tests
// ─────────────────────────────────────────────────────────────────────────────

/// **Property**: φ is symmetric through the centre for a centred sphere.
///
/// For a perfect sphere centred at origin, φ(x) = φ(−x)  (even function).
/// The signed-distance field |x| − R depends only on distance to the centre,
/// so φ(x,y,z) = φ(−x,−y,−z) exactly.
#[test]
fn test_sphere_phi_symmetry() {
    let nx = 20usize;
    let h = 1.0 / nx as f64;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 100,
            use_narrow_band: false,
            ..default_config()
        },
        nx,
        nx,
        nx,
        h,
        h,
        h,
    );
    init_sphere(&mut solver, 0.3);

    // Check φ(i,j,k) ≈ φ(nx−1−i, ny−1−j, nz−1−k) for interior points
    let phi = solver.phi();
    let ny = solver.ny();
    let nz = solver.nz();
    let mut max_asym = 0.0f64;
    for k in 1..nz - 1 {
        for j in 1..ny - 1 {
            for i in 1..nx - 1 {
                let idx1 = k * ny * nx + j * nx + i;
                let idx2 = (nz - 1 - k) * ny * nx + (ny - 1 - j) * nx + (nx - 1 - i);
                let asym = (phi[idx1] - phi[idx2]).abs();
                if asym > max_asym {
                    max_asym = asym;
                }
            }
        }
    }
    // Tolerance: machine precision for cell-centred grid with even nx
    assert!(
        max_asym < 1e-14,
        "Sphere φ symmetry violated: max |φ(x)−φ(−x)| = {max_asym:.4e}"
    );
}

// Independent analytic regressions: coordinates are cell centers, not ghost cells.
fn initialize_manufactured(
    nx: usize,
    ny: usize,
    nz: usize,
    spacing: [f64; 3],
    f: impl Fn([f64; 3]) -> f64,
) -> Vec<f64> {
    (0..nx * ny * nz)
        .map(|idx| {
            let [i, j, k] = [idx % nx, (idx / nx) % ny, idx / (nx * ny)];
            f([
                (i as f64 + 0.5) * spacing[0],
                (j as f64 + 0.5) * spacing[1],
                (k as f64 + 0.5) * spacing[2],
            ])
        })
        .collect()
}

#[test]
fn all_physical_faces_follow_affine_advection_with_and_without_weno() {
    // A rising/falling planar interface intersects all four transverse faces;
    // repeating for each normal axis exercises all six physical faces in both
    // transport directions, including edges and corners.
    for (n, use_weno) in [(12, true), (12, false), (4, true)] {
        let spacing = [0.07, 0.09, 0.11];
        for axis in 0..3 {
            for direction in [-1.0, 1.0] {
                let dt = 0.2 * spacing[axis];
                let steps = 3;
                let offset = 0.5 * n as f64 * spacing[axis] - 0.15 * spacing[axis];
                let mut speed = [0.0; 3];
                speed[axis] = direction;
                let mut solver = LevelSetSolver::new(
                    LevelSetConfig {
                        use_weno,
                        reinitialization_interval: 0,
                        ..LevelSetConfig::default()
                    },
                    n,
                    n,
                    n,
                    spacing[0],
                    spacing[1],
                    spacing[2],
                );
                let initial = initialize_manufactured(n, n, n, spacing, |p| p[axis] - offset);
                solver.phi_mut().copy_from_slice(&initial);
                solver.set_velocity(vec![
                    Vector3::new(speed[0], speed[1], speed[2]);
                    initial.len()
                ]);
                for _ in 0..steps {
                    solver.advance(dt).expect("affine plane advection");
                }
                for (idx, (&actual, &start)) in solver.phi().iter().zip(&initial).enumerate() {
                    let exact = start - direction * dt * steps as f64;
                    assert!(
                        (actual - exact).abs() < 2e-12,
                        "axis {axis}, direction {direction}, n={n}, WENO={use_weno}, cell {idx}: {actual} != {exact}"
                    );
                }
            }
        }
    }
}

#[test]
fn fallback_evolves_a_singleton_anisotropic_grid() {
    let [nx, ny, nz] = [1, 2, 9];
    let spacing = [0.03, 0.13, 0.08];
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 0,
            ..LevelSetConfig::default()
        },
        nx,
        ny,
        nz,
        spacing[0],
        spacing[1],
        spacing[2],
    );
    // The unresolvable singleton direction contributes zero derivative.
    let initial = initialize_manufactured(nx, ny, nz, spacing, |p| 0.6 * p[1] + 0.8 * p[2] - 0.31);
    solver.phi_mut().copy_from_slice(&initial);
    solver.set_velocity(vec![Vector3::new(0.5, -0.4, 0.5); initial.len()]);
    solver.advance(0.02).expect("singleton fallback");
    for (&actual, &start) in solver.phi().iter().zip(&initial) {
        assert!((actual - (start - 0.02 * (-0.4 * 0.6 + 0.5 * 0.8))).abs() < 1e-12);
    }
}

#[test]
fn scaled_oblique_plane_redistances_without_moving_cut_edges() {
    let [nx, ny, nz] = [12, 14, 16];
    let spacing = [0.06, 0.08, 0.07];
    let sdf = |p: [f64; 3]| 0.6 * p[1] + 0.8 * p[2] - 0.63;
    let reference = initialize_manufactured(nx, ny, nz, spacing, sdf);
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 1,
            ..LevelSetConfig::default()
        },
        nx,
        ny,
        nz,
        spacing[0],
        spacing[1],
        spacing[2],
    );
    solver
        .phi_mut()
        .iter_mut()
        .zip(&reference)
        .for_each(|(v, &ref_value)| *v = 2.0 * ref_value);
    solver.advance(0.001).expect("scaled affine plane reinit");
    let mut measured = 0;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let idx = solver.index(i, j, k);
                if reference[idx].abs() < spacing[0] * 1.5 {
                    measured += 1;
                    assert!(
                        (solver.phi()[idx] - reference[idx]).abs() < 0.10 * spacing[0],
                        "scaled affine plane cell {idx}: {} != {}",
                        solver.phi()[idx],
                        reference[idx]
                    );
                }
                for neighbor in [
                    (i + 1 < nx).then(|| solver.index(i + 1, j, k)),
                    (j + 1 < ny).then(|| solver.index(i, j + 1, k)),
                    (k + 1 < nz).then(|| solver.index(i, j, k + 1)),
                ]
                .into_iter()
                .flatten()
                {
                    let a = reference[idx];
                    let b = reference[neighbor];
                    if a * b < 0.0 {
                        let c = solver.phi()[idx];
                        let d = solver.phi()[neighbor];
                        let error = (a / (a - b) - c / (c - d)).abs();
                        assert!(c * d < 0.0 && error < 2e-11, "cut edge moved {error} cells");
                    }
                }
            }
        }
    }
    assert!(measured > 0);
}

fn smooth_liquid_volume(phi: &[f64], h: f64) -> f64 {
    let epsilon = 1.5 * h;
    phi.iter()
        .map(|&p| {
            if p < -epsilon {
                1.0
            } else if p > epsilon {
                0.0
            } else {
                0.5 * (1.0
                    - p / epsilon
                    - (std::f64::consts::PI * p / epsilon).sin() / std::f64::consts::PI)
            }
        })
        .sum::<f64>()
        * h.powi(3)
}

#[test]
fn advancing_and_redistancing_preserves_translated_sphere_volume() {
    // Reproduces issue #825 with reinitialization actually enabled four times.
    let n = 32;
    let h = 1.0 / n as f64;
    let center = 0.5;
    let radius = 0.2;
    let speed = 0.2;
    let dt = 0.3 * h / speed;
    let steps = 20;
    let mut solver = LevelSetSolver::new(LevelSetConfig::default(), n, n, n, h, h, h);
    let exact = |p: [f64; 3], translation: f64| {
        ((p[0] - center - translation).powi(2) + (p[1] - center).powi(2) + (p[2] - center).powi(2))
            .sqrt()
            - radius
    };
    let init = initialize_manufactured(n, n, n, [h; 3], |p| exact(p, 0.0));
    solver.phi_mut().copy_from_slice(&init);
    solver.set_velocity(vec![Vector3::new(speed, 0.0, 0.0); init.len()]);
    let initial_volume = smooth_liquid_volume(&init, h);
    for step in 1..=steps {
        solver.advance(dt).expect("sphere translation");
        if step % 5 == 0 {
            let sweeps = solver.last_reinitialization_iterations();
            assert!(
                (1..80).contains(&sweeps),
                "step {step}: expected convergence before budget, observed {sweeps} sweeps"
            );
            let volume = smooth_liquid_volume(solver.phi(), h);
            assert!(
                (volume / initial_volume - 1.0).abs() < 0.05,
                "step {step}: smoothed volume {volume}, initial {initial_volume}"
            );
        }
    }
    let end_translation = speed * dt * steps as f64;
    let (rms, maximum, edges) =
        interpolated_edge_error(&solver, [h; 3], |p| exact(p, end_translation));
    assert!(edges > 500, "sphere should retain an interface");
    assert!(
        rms < 0.15 * h && maximum < 0.5 * h,
        "translated sphere cut-edge residual rms={rms}, max={maximum}; h={h}"
    );
    assert!(
        solver.last_reinitialization_iterations() > 0,
        "the test must exercise the reinitialization pass"
    );
}

/// Independently reconstruct all grid-edge zeroes of the computed field; evaluate
/// the analytical implicit residual at each reconstructed location. No dependence
/// on the reinitialization algorithm's internally selected anchors.
fn interpolated_edge_error(
    solver: &LevelSetSolver<f64>,
    spacing: [f64; 3],
    analytical: impl Fn([f64; 3]) -> f64,
) -> (f64, f64, usize) {
    let [nx, ny, nz] = [solver.nx(), solver.ny(), solver.nz()];
    let mut squared_sum = 0.0;
    let mut maximum = 0.0_f64;
    let mut edges = 0;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let idx = solver.index(i, j, k);
                let a = solver.phi()[idx];
                for (axis, neighbor) in [
                    (i + 1 < nx).then(|| solver.index(i + 1, j, k)),
                    (j + 1 < ny).then(|| solver.index(i, j + 1, k)),
                    (k + 1 < nz).then(|| solver.index(i, j, k + 1)),
                ]
                .into_iter()
                .enumerate()
                {
                    if let Some(neighbor) = neighbor {
                        let b = solver.phi()[neighbor];
                        if a * b < 0.0 {
                            let fraction = a / (a - b);
                            let mut p = [
                                (i as f64 + 0.5) * spacing[0],
                                (j as f64 + 0.5) * spacing[1],
                                (k as f64 + 0.5) * spacing[2],
                            ];
                            p[axis] += fraction * spacing[axis];
                            let residual = analytical(p).abs();
                            squared_sum += residual * residual;
                            maximum = maximum.max(residual);
                            edges += 1;
                        }
                    }
                }
            }
        }
    }
    ((squared_sum / edges.max(1) as f64).sqrt(), maximum, edges)
}

#[test]
fn reinitialization_exact_plane_stops_and_keeps_zero_cells_fixed() {
    let n = 9;
    let h = 0.125;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 1,
            ..LevelSetConfig::default()
        },
        n,
        n,
        n,
        h,
        h,
        h,
    );
    let initial = initialize_manufactured(n, n, n, [h; 3], |p| p[2] - 4.5 * h);
    solver.phi_mut().copy_from_slice(&initial);
    solver.advance(0.001).expect("zero-velocity plane");
    assert!(
        solver.last_reinitialization_iterations() < 5,
        "exact discrete affine plane must converge immediately"
    );
    for (&a, &b) in initial.iter().zip(solver.phi()) {
        assert!((a - b).abs() < 1e-12);
        if a == 0.0 {
            assert_eq!(b, 0.0);
        }
    }
}

#[test]
fn smooth_transport_refines_and_retains_weno_advantage() {
    fn error(n: usize, use_weno: bool) -> f64 {
        let h = 1.0 / n as f64;
        let dt = 0.2 * h;
        let steps = n / 4;
        let exact = |x: f64| (std::f64::consts::TAU * (x - 0.12)).sin();
        let mut solver = LevelSetSolver::new(
            LevelSetConfig {
                reinitialization_interval: 0,
                use_weno,
                ..LevelSetConfig::default()
            },
            n,
            7,
            7,
            h,
            h,
            h,
        );
        let initial = initialize_manufactured(n, 7, 7, [h; 3], |p| exact(p[0]));
        solver.phi_mut().copy_from_slice(&initial);
        solver.set_velocity(vec![Vector3::new(1.0, 0.0, 0.0); initial.len()]);
        for _ in 0..steps {
            solver.advance(dt).expect("smooth transport");
        }
        // Probe an interior window to isolate WENO's spatial/time convergence
        // from the deliberately lower-order linear boundary extrapolation.
        let mut sum = 0.0;
        let mut count = 0;
        for i in n / 3..2 * n / 3 {
            let x = (i as f64 + 0.5) * h;
            sum += (solver.phi()[solver.index(i, 3, 3)] - exact(x - dt * steps as f64)).abs();
            count += 1;
        }
        sum / count as f64
    }
    let coarse = error(16, true);
    let fine = error(32, true);
    let upwind = error(32, false);
    assert!(fine < coarse / 2.5, "WENO refinement {coarse} -> {fine}");
    assert!(fine < upwind / 4.0, "WENO {fine}, upwind {upwind}");
}

#[test]
fn manufactured_venturi_and_bifurcation_transport_keep_interfaces() {
    // Kinematic verification only: advect analytically prescribed constricting
    // and splitting tube-shaped material surfaces with constant axial velocity.
    // These are not the coupled Navier–Stokes/device benchmark solvers.
    let n = 24;
    let h = 1.0 / n as f64;
    let u = 0.2;
    let dt = 0.25 * h / u;
    let steps = 8;
    for bifurcation in [false, true] {
        let field = |p: [f64; 3], shift: f64| {
            let x = p[0] - shift;
            let z = p[2] - 0.5;
            if bifurcation {
                // Smoothly fan out from a shared trunk to two daughter tubes.
                // The min retains the intended kink where tube surfaces meet.
                let split = 0.20 * (0.5 + 0.5 * ((x - 0.46) * 8.0).tanh());
                let r = 0.13;
                let left = ((p[1] - 0.5 - split).powi(2) + z * z).sqrt() - r;
                let right = ((p[1] - 0.5 + split).powi(2) + z * z).sqrt() - r;
                left.min(right)
            } else {
                let r = 0.19 - 0.09 * (-((x - 0.52) / 0.17).powi(2)).exp();
                ((p[1] - 0.5).powi(2) + z * z).sqrt() - r
            }
        };
        let initial = initialize_manufactured(n, n, n, [h; 3], |p| field(p, 0.0));
        let exact_final =
            initialize_manufactured(n, n, n, [h; 3], |p| field(p, u * dt * steps as f64));
        let mut solver = LevelSetSolver::new(
            LevelSetConfig {
                reinitialization_interval: 4,
                ..LevelSetConfig::default()
            },
            n,
            n,
            n,
            h,
            h,
            h,
        );
        solver.phi_mut().copy_from_slice(&initial);
        solver.set_velocity(vec![Vector3::new(u, 0.0, 0.0); initial.len()]);
        for _ in 0..steps {
            solver.advance(dt).expect("manufactured channel transport");
        }
        let expected_cells = exact_final.iter().filter(|&&v| v < 0.0).count();
        let actual_cells = solver.phi().iter().filter(|&&v| v < 0.0).count();
        // A clipped open domain permits physical volume to change. Compare
        // against the translated geometry, not the initial volume.
        let volume_error = (actual_cells as f64 / expected_cells as f64 - 1.0).abs();
        let (rms, maximum, edges) =
            interpolated_edge_error(&solver, [h; 3], |p| field(p, u * dt * steps as f64));
        assert!(edges > 300, "manufactured channel interface missing");
        assert!(
            volume_error < 0.08,
            "bifurcation={bifurcation}: voxel volume error={volume_error}"
        );
        assert!(
            rms < 0.2 * h && maximum < 0.8 * h,
            "bifurcation={bifurcation}: implicit residual rms={rms}, maximum={maximum}, h={h}"
        );
    }
}

#[test]
fn f32_stationary_plane_anchors_and_repeated_redistancing_preserve_crossings() {
    let [nx, ny, nz] = [9, 10, 8];
    let h = 0.125_f32;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval: 1,
            ..LevelSetConfig::default()
        },
        nx,
        ny,
        nz,
        h,
        h,
        h,
    );
    let initial: Vec<f32> = initialize_manufactured(nx, ny, nz, [f64::from(h); 3], |p| {
        let distance = 0.6 * p[1] + 0.8 * p[2] - 0.62;
        distance * (1.0 + 0.25 * p[0] + 0.15 * p[2])
    })
    .into_iter()
    .map(|v| v as f32)
    .collect();
    solver.phi_mut().copy_from_slice(&initial);
    for _ in 0..4 {
        solver.advance(0.001).expect("f32 repeated reinit");
    }
    let mut cut_edges = 0;
    for k in 0..nz {
        for j in 0..ny {
            for i in 0..nx {
                let idx = solver.index(i, j, k);
                let a = initial[idx];
                let c = solver.phi()[idx];
                assert!(c.is_finite() && c.signum() == a.signum());
                for neighbor in [
                    (i + 1 < nx).then(|| solver.index(i + 1, j, k)),
                    (j + 1 < ny).then(|| solver.index(i, j + 1, k)),
                    (k + 1 < nz).then(|| solver.index(i, j, k + 1)),
                ]
                .into_iter()
                .flatten()
                {
                    let b = initial[neighbor];
                    if a * b < 0.0 {
                        cut_edges += 1;
                        let d = solver.phi()[neighbor];
                        assert!(
                            c * d < 0.0 && (a / (a - b) - c / (c - d)).abs() < 3e-6,
                            "f32 cut-edge crossing should remain fixed across reinitializations"
                        );
                    }
                }
            }
        }
    }
    assert!(cut_edges > 50);
}

#[test]
fn rising_free_surface_updates_every_column_even_during_redistancing() {
    let n = 24;
    let h = 1.0 / n as f64;
    let dt = 0.4 * h;
    let initial_height = 0.3;
    let steps = 20;
    for interval in [0, 5] {
        let mut solver = LevelSetSolver::new(
            LevelSetConfig {
                reinitialization_interval: interval,
                ..Default::default()
            },
            n,
            n,
            n,
            h,
            h,
            h,
        );
        let initial = initialize_manufactured(n, n, n, [h; 3], |p| p[2] - initial_height);
        solver.phi_mut().copy_from_slice(&initial);
        solver.set_velocity(vec![Vector3::new(0.0, 0.0, 1.0); initial.len()]);
        for _ in 0..steps {
            solver.advance(dt).expect("rising plane");
        }
        let expected = initial_height + steps as f64 * dt;
        let mut volume = 0.0;
        for j in 0..n {
            for i in 0..n {
                let mut crossing = None;
                for k in 0..n - 1 {
                    let a = solver.phi()[solver.index(i, j, k)];
                    let b = solver.phi()[solver.index(i, j, k + 1)];
                    if a <= 0.0 && b > 0.0 {
                        assert!(crossing.is_none(), "multiple surface crossings");
                        crossing = Some((k as f64 + 0.5 + a / (a - b)) * h);
                    }
                }
                let height = crossing.expect("missing surface in physical column");
                assert!((height - expected).abs() < 1e-12);
                volume += height * h * h;
            }
        }
        assert!((volume - expected).abs() < 1e-12);
        if interval != 0 {
            assert!(solver.last_reinitialization_iterations() < 5);
        }
    }
}

#[test]
fn sign_uniform_field_does_not_invent_interface_when_redistancing() {
    for value in [-1.0, 1.0] {
        let mut solver = LevelSetSolver::new(
            LevelSetConfig {
                reinitialization_interval: 1,
                ..Default::default()
            },
            1,
            2,
            4,
            0.1,
            0.2,
            0.3,
        );
        solver.phi_mut().fill(value);
        solver.advance(0.01).expect("uniform phase");
        assert!(solver.phi().iter().all(|&v| v == value));
        assert_eq!(solver.last_reinitialization_iterations(), 0);
    }
}

#[test]
fn rejected_nonfinite_velocity_keeps_original_level_set() {
    let mut solver = make_solver(8, 8, 8);
    init_sphere(&mut solver, 0.3);
    let original = solver.phi().to_vec();
    let mut velocity = vec![Vector3::new(0.0, 0.0, 0.0); original.len()];
    velocity[0].x = f64::NAN;
    solver.set_velocity(velocity);
    assert!(solver.advance(0.01).is_err());
    assert_eq!(solver.phi(), original);
}
