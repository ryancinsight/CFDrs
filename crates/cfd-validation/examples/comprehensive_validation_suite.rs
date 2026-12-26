#![allow(missing_docs)]
#![expect(clippy::print_stdout, reason = "test/validation output")]
//! Comprehensive CFD Validation Suite Report
//!
//! Solves 2D and 3D benchmarks, compares each one with its reference and reports which of
//! them passed.

use cfd_validation::benchmarks::{
    BackwardFacingStep, Benchmark, BenchmarkConfig, BenchmarkRunner, LidDrivenCavity, VenturiFlow3D,
};
use cfd_validation::geometry::threed::Venturi3D;

fn main() {
    println!("CFD Validation: Comprehensive Suite Report");
    println!("==========================================");

    let benchmarks: Vec<Box<dyn Benchmark<f64>>> = vec![
        // Against the tables of Ghia et al. (1982)
        Box::new(LidDrivenCavity::new(1.0, 1.0, 100.0)),
        // Against the reattachment length of Armaly et al. (1983)
        Box::new(BackwardFacingStep::new(1.0, 2.0, 3.0, 7.0, 1.0)),
        // Against continuity and a one-dimensional model; lengths in metres
        Box::new(VenturiFlow3D::new(Venturi3D::new(
            5e-3, 2e-3, 10e-3, 10e-3, 5e-3, 10e-3, 10e-3,
        ))),
    ];
    let report = BenchmarkRunner::validate_suite(&benchmarks, &BenchmarkConfig::default());

    println!("Timestamp: {}", report.timestamp);
    for outcome in &report.outcomes {
        let verdict = if outcome.passed { "PASSED" } else { "FAILED" };
        println!("- {:<30} [{verdict}]", outcome.name);
        if let Some(error) = &outcome.error {
            println!("    {error}");
        }
        if let Some(result) = &outcome.result {
            if let Some(residual) = result.convergence.last() {
                println!("    - last residual: {residual:.1e}");
            }
            for (name, value) in &result.metrics {
                println!("    - {name}: {value:.6}");
            }
        }
    }
    println!("\n{}", report.summary);
}
