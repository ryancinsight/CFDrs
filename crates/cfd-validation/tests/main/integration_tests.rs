#![allow(missing_docs)]
//! Integration tests for the CFD Validation Suite
//!
//! Verifies that the complete validation chain (Geometry -> Solver -> Benchmark -> Result)
//! works correctly for a representative 2D case.

use cfd_core::error::Result;
use cfd_validation::benchmarks::{Benchmark, BenchmarkConfig, LidDrivenCavity};

#[test]
fn test_lid_driven_cavity_integration() -> Result<()> {
    let re = 100.0_f64;
    let cavity = LidDrivenCavity::new(1.0_f64, 1.0_f64, re);

    let config = BenchmarkConfig {
        resolution: 32,
        tolerance: 1e-4_f64,
        max_iterations: 100,
        reynolds_number: re,
        time_step: None,
        parallel: false,
    };

    let result = cavity.run(&config)?;

    assert_eq!(result.name, "Lid-Driven Cavity");
    assert!(result.convergence.last().is_some_and(|&last| last < 1e-4));
    assert!(cavity.validate(&result)?);

    Ok(())
}
