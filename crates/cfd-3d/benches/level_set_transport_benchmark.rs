//! Release-mode transport and redistancing workloads for #824/#825.
//! These kinematic cases do not represent coupled device-flow workloads.

#![allow(missing_docs)]

use cfd_3d::level_set::{LevelSetConfig, LevelSetSolver};
use criterion::{BatchSize, BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use leto::geometry::Vector3;
use std::hint::black_box;

fn make_solver(n: usize, case: &str, reinitialization_interval: usize) -> LevelSetSolver<f64> {
    let h = 1.0 / n as f64;
    let mut solver = LevelSetSolver::new(
        LevelSetConfig {
            reinitialization_interval,
            ..LevelSetConfig::default()
        },
        n,
        n,
        n,
        h,
        h,
        h,
    );
    for (idx, value) in solver.phi_mut().iter_mut().enumerate() {
        let x = (idx % n) as f64 * h + 0.5 * h;
        let y = ((idx / n) % n) as f64 * h + 0.5 * h;
        let z = (idx / (n * n)) as f64 * h + 0.5 * h;
        let radial = ((y - 0.5).powi(2) + (z - 0.5).powi(2)).sqrt();
        *value = match case {
            "plane" => z - 0.3,
            "sphere" => ((x - 0.5).powi(2) + radial.powi(2)).sqrt() - 0.2,
            "venturi" => radial - (0.19 - 0.09 * (-((x - 0.52) / 0.17).powi(2)).exp()),
            "bifurcation" => {
                let split = 0.20 * (0.5 + 0.5 * ((x - 0.46) * 8.0).tanh());
                let a = ((y - 0.5 - split).powi(2) + (z - 0.5).powi(2)).sqrt();
                let b = ((y - 0.5 + split).powi(2) + (z - 0.5).powi(2)).sqrt();
                a.min(b) - 0.13
            }
            _ => unreachable!("benchmark case"),
        };
    }
    let velocity = if case == "plane" {
        Vector3::new(0.0, 0.0, 0.2)
    } else {
        Vector3::new(0.2, 0.0, 0.0)
    };
    solver.set_velocity(vec![velocity; n * n * n]);
    solver
}

fn benchmark(c: &mut Criterion) {
    let mut group = c.benchmark_group("level_set_transport");
    group.sample_size(10);
    for n in [24_usize, 32, 64] {
        let dt = 0.25 / n as f64 / 0.2;
        group.throughput(Throughput::Elements((n * n * n * 8) as u64));
        for case in ["plane", "sphere", "venturi", "bifurcation"] {
            for interval in [0, 4] {
                group.bench_function(
                    BenchmarkId::new(format!("{case}/reinit_{interval}"), n),
                    |b| {
                        b.iter_batched_ref(
                            || make_solver(n, case, interval),
                            |solver| {
                                for _ in 0..8 {
                                    solver.advance(dt).expect("valid manufactured transport");
                                }
                                black_box(solver.phi());
                            },
                            BatchSize::LargeInput,
                        );
                    },
                );
            }
        }
    }
    group.finish();
}

criterion_group!(benches, benchmark);
criterion_main!(benches);
