//! Matched reconstruction workloads for baseline/candidate comparison.
//!
//! These signed-distance initializations are performance workloads only, not
//! accuracy references. Set CFDRS_VOF_BENCH_LARGE=1 for 256³ (over 1 GiB of
//! solver fields in binary64). Initialization is outside timed iterations.

use cfd_3d::vof::{VofConfig, VofSolver};
use criterion::{BenchmarkId, Criterion, Throughput, criterion_group, criterion_main};
use std::hint::black_box;

fn bench_reconstruction(c: &mut Criterion) {
    let mut group = c.benchmark_group("vof_reconstruct");
    let sizes = if std::env::var_os("CFDRS_VOF_BENCH_LARGE").is_some_and(|v| v == "1") {
        &[64usize, 128, 256][..]
    } else {
        &[64usize, 128][..]
    };

    for &n in sizes {
        let d = 1.0 / n as f64;
        group.throughput(Throughput::Elements((n * n * n) as u64));
        for name in ["sphere_shell", "plane", "fragmented"] {
            let mut solver = VofSolver::create(VofConfig::default(), n, n, n, d, d, d);
            for (idx, a) in solver.alpha_mut().iter_mut().enumerate() {
                let x = (idx % n) as f64 * d + 0.5 * d;
                let y = ((idx / n) % n) as f64 * d + 0.5 * d;
                let z = (idx / (n * n)) as f64 * d + 0.5 * d;
                *a = match name {
                    "sphere_shell" => {
                        let r = ((x - 0.513).powi(2)
                            + (y - 0.487).powi(2)
                            + (z - 0.504).powi(2))
                        .sqrt();
                        (0.5 + (0.3 - r) / d).clamp(0.0, 1.0)
                    }
                    "plane" => (0.5 + (0.513 - x) / d).clamp(0.0, 1.0),
                    _ => match (idx % n) % 5 {
                        0 => 0.5,
                        1 | 2 => 1.0,
                        _ => 0.0,
                    },
                };
            }
            group.bench_function(BenchmarkId::new(name, n), |b| {
                b.iter(|| {
                    solver.reconstruct_interface();
                    black_box(solver.normals());
                    black_box(solver.curvature());
                });
            });
        }
    }
    group.finish();
}

criterion_group!(benches, bench_reconstruction);
criterion_main!(benches);
