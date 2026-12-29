//! Provider-independent manufactured solution and warm solve measurements.
//! Run this test binary alone with one test thread for allocation accounting.
#![allow(clippy::print_stderr)]
use cfd_math::linear_solver::{IterativeSolverConfig, krylov};
use leto::Array1;
use leto_ops::CsrMatrix;
use std::{
    alloc::{GlobalAlloc, Layout, System},
    sync::atomic::{AtomicUsize, Ordering::Relaxed},
    time::Instant,
};

struct Meter;
static BYTES: AtomicUsize = AtomicUsize::new(0);
static CALLS: AtomicUsize = AtomicUsize::new(0);
#[global_allocator]
static ALLOCATOR: Meter = Meter;
// SAFETY: all requests are forwarded to System with their original layouts.
// Default realloc and alloc_zeroed also route through alloc.
unsafe impl GlobalAlloc for Meter {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        BYTES.fetch_add(layout.size(), Relaxed);
        CALLS.fetch_add(1, Relaxed);
        unsafe { System.alloc(layout) }
    }
    unsafe fn dealloc(&self, p: *mut u8, layout: Layout) {
        unsafe { System.dealloc(p, layout) }
    }
}

fn reference(i: usize, n: usize) -> f64 {
    if i == 0 || i > n {
        0.0
    } else {
        ((i * 37 % 101) as f64 - 50.) / 51.
    }
}
fn problem(n: usize) -> (CsrMatrix<f64>, Array1<f64>) {
    let mut rp = vec![0];
    let mut col = Vec::new();
    let mut val = Vec::new();
    for i in 0..n {
        for j in i.saturating_sub(1)..=(i + 1).min(n - 1) {
            col.push(j);
            val.push(if j == i { 4. } else { -1. });
        }
        rp.push(col.len());
    }
    let rhs = Array1::from_shape_fn([n], |[i]| {
        4. * reference(i + 1, n) - reference(i, n) - reference(i + 2, n)
    });
    (
        CsrMatrix::from_parts(val, col, rp, n, n).expect("valid SPD matrix"),
        rhs,
    )
}
fn verify(x: &Array1<f64>, b: &Array1<f64>) -> (f64, f64) {
    let s = x.as_slice().expect("contiguous");
    let n = s.len();
    let mut err = 0_f64;
    let mut residual = 0.;
    for (i, &v) in s.iter().enumerate() {
        let left = if i == 0 { 0. } else { s[i - 1] };
        let r = 4. * v
            - left
            - s.get(i + 1).copied().unwrap_or_default()
            - b.as_slice().expect("contiguous")[i];
        assert!(v.is_finite());
        err = err.max((v - reference(i + 1, n)).abs());
        residual += r * r;
    }
    assert!(err < 1e-9 && residual.sqrt() < 1e-9, "{err} {residual}");
    (err, residual.sqrt())
}
#[test]
fn manufactured_krylov() {
    let (a, b) = problem(127);
    let config = IterativeSolverConfig::new(1e-10).with_max_iterations(160);
    for method in [
        krylov::SolverKind::ConjugateGradient,
        krylov::SolverKind::BiCgStab,
        krylov::SolverKind::Gmres { restart: 13 },
    ] {
        let mut x = Array1::zeros([127]);
        let outcome = krylov::interpret("independent", method.solve(&a, &b, &mut x, &config))
            .expect("valid solve");
        assert!(outcome.converged());
        let (err, residual) = verify(&x, &b);
        eprintln!("{method:?} max_error={err:e} residual_l2={residual:e}");
    }
}
#[test]
#[ignore = "measure paired builds serially on the same host"]
fn provider_cost() {
    for n in [1024, 16384] {
        let (a, b) = problem(n);
        let mut x = Array1::zeros([n]);
        let config = IterativeSolverConfig::new(1e-10).with_max_iterations(160);
        let mut samples = [0u128; 21];
        for i in 0..24 {
            x.as_slice_mut().expect("contiguous").fill(0.);
            let bytes = BYTES.load(Relaxed);
            let calls = CALLS.load(Relaxed);
            let start = Instant::now();
            let result = krylov::cg(&a, &b, &mut x, &config);
            let ns = start.elapsed().as_nanos();
            let allocated = BYTES.load(Relaxed) - bytes;
            let count = CALLS.load(Relaxed) - calls;
            assert!(
                krylov::interpret("timed", result)
                    .expect("valid solve")
                    .converged()
            );
            verify(&x, &b);
            if i >= 3 {
                samples[i - 3] = ns;
                assert!(
                    allocated <= 64 * n + 4096 && count <= 16,
                    "{allocated} bytes {count} calls"
                );
            }
            if i == 23 {
                samples.sort_unstable();
                eprintln!(
                    "cg n={n} median_ns={} bytes={allocated} calls={count}",
                    samples[10]
                );
            }
        }
    }
}

#[test]
fn workspace_rebinds_operator_and_resizes() {
    let mut cache = krylov::SolverCache::new();
    let config = IterativeSolverConfig::new(1e-10).with_max_iterations(160);
    for n in [127, 53, 127] {
        for method in [
            krylov::SolverKind::ConjugateGradient,
            krylov::SolverKind::BiCgStab,
            krylov::SolverKind::Gmres { restart: 13 },
            krylov::SolverKind::Gmres { restart: 24 },
        ] {
            for factor in [1., 2., 0.5] {
                let (mut a, mut b) = problem(n);
                for v in a.values_mut() {
                    *v *= factor;
                }
                for v in b.as_slice_mut().expect("dense") {
                    *v *= factor;
                }
                let mut fresh = Array1::from_elem([n], 0.125);
                let mut reused = fresh.clone();
                let exact = method.solve(&a, &b, &mut fresh, &config).expect("fresh");
                let actual = cache
                    .solve(method, &a, &b, &mut reused, &config)
                    .expect("reused");
                assert_eq!(actual.iterations, exact.iterations);
                assert_eq!(reused.as_slice(), fresh.as_slice());
                let (_, original) = problem(n);
                verify(&reused, &original);
            }
        }
    }
}

#[test]
#[ignore = "process-wide allocation counter requires one test thread"]
fn repeated_workspace_cost() {
    let config = IterativeSolverConfig::new(1e-10).with_max_iterations(160);
    for n in [1024, 16384] {
        let (a, b) = problem(n);
        for method in [
            krylov::SolverKind::ConjugateGradient,
            krylov::SolverKind::BiCgStab,
            krylov::SolverKind::Gmres { restart: 13 },
        ] {
            let mut x = Array1::zeros([n]);
            let mut cache = krylov::SolverCache::new();
            let mut samples = [0_u128; 21];
            for pass in 0..24 {
                x.as_slice_mut().expect("dense").fill(0.);
                let bytes = BYTES.load(Relaxed);
                let calls = CALLS.load(Relaxed);
                let start = Instant::now();
                let report = cache.solve(method, &a, &b, &mut x, &config);
                let ns = start.elapsed().as_nanos();
                let allocated = BYTES.load(Relaxed) - bytes;
                let count = CALLS.load(Relaxed) - calls;
                assert!(
                    krylov::interpret("cached", report)
                        .expect("solve")
                        .converged()
                );
                verify(&x, &b);
                if pass == 0 {
                    eprintln!("cold {method:?} n={n} bytes={allocated} calls={count}");
                }
                if pass >= 3 {
                    samples[pass - 3] = ns;
                    assert_eq!((allocated, count), (0, 0), "{method:?} n={n}");
                }
            }
            samples.sort_unstable();
            eprintln!(
                "cached {method:?} n={n} median_ns={} bytes=0 calls=0",
                samples[10]
            );
        }
    }
}

#[test]
fn gmres_upgrades_identity_storage_and_recovers_from_bad_input() {
    let mut cache = krylov::SolverCache::new();
    let cfg = IterativeSolverConfig::new(1e-10).with_max_iterations(160);
    let method = krylov::SolverKind::Gmres { restart: 13 };
    let (a, b) = problem(127);
    let jacobi = athena_leto::Jacobi::from_csr(&a).expect("diagonal");
    let mut x = Array1::zeros([127]);
    let success = |result| {
        assert!(
            krylov::interpret("reuse", result)
                .expect("valid solve")
                .converged()
        );
    };
    success(cache.solve(method, &a, &b, &mut x, &cfg));
    verify(&x, &b);
    let bad = Array1::zeros([126]);
    assert!(cache.solve(method, &a, &bad, &mut x, &cfg).is_err());
    for use_jacobi in [true, false, true] {
        x.fill(0.);
        let mut fresh = x.clone();
        if use_jacobi {
            success(cache.solve_preconditioned(method, &a, &b, &jacobi, &mut x, &cfg));
            success(method.solve_preconditioned(&a, &b, &jacobi, &mut fresh, &cfg));
        } else {
            success(cache.solve(method, &a, &b, &mut x, &cfg));
            success(method.solve(&a, &b, &mut fresh, &cfg));
        }
        assert_eq!(x.as_slice(), fresh.as_slice());
        verify(&x, &b);
    }
}
