#![allow(missing_docs)]
#![expect(clippy::print_stdout, reason = "test/validation output")]
//! Comprehensive CFD Validation Suite Report
//!
//! Solves the benchmarks of the default suite and compares each one with its reference. Then
//! it lists the benchmarks outside the suite, with the reason why each one has not passed.

use cfd_core::physics::fluid::blood::CassonBlood;
use cfd_validation::benchmarks::{
    BackwardFacingStep, Benchmark, BenchmarkConfig, BenchmarkRunner, BifurcationFlow,
    BifurcationFlow3D, FlowOverCylinder, SerpentineFlow, SerpentineFlow3D, TrifurcationFlow,
    ValidationReport, VenturiFlow, VenturiFlow3D, Verdict,
};
use cfd_validation::geometry::threed::{Bifurcation3D, Serpentine3D, Venturi3D};

fn main() {
    println!("CFD Validation: Comprehensive Suite Report");
    println!("==========================================");
    let config = BenchmarkConfig::default();
    print_report(
        "Default suite",
        &BenchmarkRunner::validate_suite(&BenchmarkRunner::default_suite(), &config),
    );
    // The step passes with the default tolerance, because its iteration stops early (#661).
    let converged = BenchmarkConfig {
        tolerance: 1e-8,
        max_iterations: 5000,
        ..config
    };
    print_report(
        "Outside the suite",
        &BenchmarkRunner::validate_suite(&other_benchmarks(), &converged),
    );
}

/// The benchmarks that have no correct solution yet. The 3D lengths are in metres.
fn other_benchmarks() -> Vec<Box<dyn Benchmark<f64>>> {
    vec![
        Box::new(BackwardFacingStep::new(1.0, 2.0, 3.0, 7.0, 1.0)),
        Box::new(FlowOverCylinder::new(0.1, (2.2, 0.41), 1.0)),
        Box::new(BifurcationFlow::new(10.0, 50.0, 0.5)),
        Box::new(TrifurcationFlow::new(10.0, 50.0, 0.5)),
        Box::new(VenturiFlow::new(20.0, 10.0)),
        Box::new(SerpentineFlow::new(10.0, 5.0, 20.0, 3)),
        Box::new(BifurcationFlow3D::new(
            Bifurcation3D::symmetric(100e-6, 80e-6, 500e-6, 500e-6, 0.5),
            CassonBlood::normal_blood(),
        )),
        Box::new(SerpentineFlow3D::new(Serpentine3D::new(
            100e-6, 50e-6, 400e-6, 2,
        ))),
        Box::new(VenturiFlow3D::new(Venturi3D::new(
            5e-3, 2e-3, 10e-3, 10e-3, 5e-3, 10e-3, 10e-3,
        ))),
    ]
}

fn print_report(title: &str, report: &ValidationReport<f64>) {
    println!("\n{title}, {}", report.timestamp);
    for outcome in &report.outcomes {
        let verdict = match outcome.verdict {
            Verdict::Passed => "PASSED",
            Verdict::Failed => "FAILED",
            Verdict::NotValidated => "NOT VALIDATED",
        };
        println!("- {:<30} [{verdict}]", outcome.name);
        if let Some(error) = &outcome.error {
            println!("    {error}");
        }
        if let Some(result) = &outcome.result {
            if let Some(residual) = result.convergence.last() {
                println!("    - last residual: {residual:.1e}");
            }
            for (name, value) in &result.metrics {
                println!("    - {name}: {value:.4e}");
            }
        }
    }
    println!("{}", report.summary);
}
