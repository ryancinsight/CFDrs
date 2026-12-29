//! Explicit GPU qualification. A missing adapter fails this test when selected.
#![cfg(feature = "gpu")]
#![allow(clippy::print_stderr)]
use cfd_core::compute::gpu::{GpuContext, GpuPoissonSolver, PoissonParams};

#[test]
fn poisson_abi() {
    fn pod<T: bytemuck::Pod + eunomia::Pod>() {}
    pod::<PoissonParams>();
    assert_eq!(std::mem::size_of::<PoissonParams>(), 20);
    assert_eq!(std::mem::align_of::<PoissonParams>(), 4);
    assert_eq!(std::mem::offset_of!(PoissonParams, omega), 16);
}
const NX: usize = 19;
const NY: usize = 13;
fn stencil(u: &[f64], i: usize) -> f64 {
    16. * (u[i - NY] + u[i + NY]) + 4. * (u[i - 1] + u[i + 1])
}
fn interior() -> impl Iterator<Item = usize> {
    (1..NX - 1).flat_map(|x| (1..NY - 1).map(move |y| x * NY + y))
}
#[test]
#[ignore = "requires a WGPU adapter, including software Vulkan"]
fn poisson_oracle() {
    let ctx = GpuContext::create().expect("required WGPU adapter");
    let solver = GpuPoissonSolver::from_context(&ctx, NX, NY, 0.25, 0.5).expect("compile");
    let initial: Vec<f32> = (0..NX * NY)
        .map(|i| ((i * 13 % 23) as f32 - 11.) / 16.)
        .collect();
    let rhs: Vec<f32> = (0..NX * NY)
        .map(|i| ((i * 11 % 17) as f32 - 7.) / 4.)
        .collect();
    assert!(
        solver
            .solve_jacobi(&mut initial.clone(), &rhs[1..], 1, 0.75)
            .is_err()
    );
    for rb in [false, true] {
        for iterations in [0, 1, 2, 5] {
            let mut expected: Vec<_> = initial.iter().copied().map(f64::from).collect();
            for _ in 0..iterations {
                for pass in 0..if rb { 2 } else { 1 } {
                    let before = expected.clone();
                    for i in interior() {
                        if rb && (i / NY + i % NY) % 2 != pass {
                            continue;
                        }
                        expected[i] = before[i]
                            + 0.75 * ((stencil(&before, i) - f64::from(rhs[i])) / 40. - before[i]);
                    }
                }
            }
            let mut actual = initial.clone();
            if rb {
                solver.solve_red_black(&mut actual, &rhs, iterations, 0.75)
            } else {
                solver.solve_jacobi(&mut actual, &rhs, iterations, 0.75)
            }
            .expect("solve");
            let mut worst = 0_f64;
            for (i, &a) in actual.iter().enumerate() {
                assert!(a.is_finite());
                if i / NY == 0 || i / NY == NX - 1 || i % NY == 0 || i % NY == NY - 1 {
                    assert_eq!(a.to_bits(), initial[i].to_bits());
                }
                worst = worst.max((f64::from(a) - expected[i]).abs());
            }
            eprintln!("red_black={rb} iterations={iterations} max_error={worst:e}");
            assert!(worst < 2e-6);
            let norm = interior()
                .map(|i| (stencil(&expected, i) - 40. * expected[i] - f64::from(rhs[i])).powi(2))
                .sum::<f64>()
                .sqrt();
            let observed = solver.calculate_residual(&actual, &rhs).expect("residual");
            assert!((f64::from(observed) - norm).abs() < 2e-5 * norm.max(1.));
        }
    }

    // Reuse the same slab across methods with different fields. A uniformly
    // constant field solves the homogeneous problem after every half-sweep.
    let pooled = GpuPoissonSolver::from_context(&ctx, 32, 16, 0.25, 0.5).expect("pooled");
    let zero = [0.0; 512];
    for value in [1.0, -3.0, 0.5] {
        let mut field = [value; 512];
        pooled
            .solve_jacobi(&mut field, &zero, 1, 0.75)
            .expect("odd sweep");
        assert_eq!(field, [value; 512]);
        field.fill(-value);
        pooled
            .solve_red_black(&mut field, &zero, 2, 0.75)
            .expect("both colors");
        assert_eq!(field, [-value; 512]);
    }
    assert!(
        pooled
            .solve_jacobi(&mut [0.; 512], &zero[1..], 0, 1.)
            .is_err()
    );
}
