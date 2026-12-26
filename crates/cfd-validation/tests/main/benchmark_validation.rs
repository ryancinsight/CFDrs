#![allow(missing_docs)]
//! Benchmark validation tests for CFD benchmark problems
//!
//! Tests the validation logic for standard CFD benchmarks:
//! - Backward-facing step (Gartling 1990)

use cfd_validation::benchmarks::{BackwardFacingStep, Benchmark, BenchmarkConfig, BenchmarkResult};

fn step_metrics() -> std::collections::HashMap<String, f64> {
    std::collections::HashMap::from([("reynolds_number".to_string(), 100.0)])
}

#[test]
fn test_backward_facing_step_reference_solution() {
    // Create benchmark with standard expansion ratio (ER=2.0)
    let step = BackwardFacingStep::<f64>::new(
        1.0, // step_height
        2.0, // channel_height
        3.0, // upstream_length
        7.0, // downstream_length
        1.0, // inlet_velocity
    );

    // Reference solution should be available
    let reference = step
        .reference_solution()
        .expect("Backward facing step reference solution should exist");
    assert_eq!(reference.name, "Backward Facing Step (Armaly Reference)");
    assert_eq!(
        reference.values.len(),
        1,
        "Should have one value (reattachment length)"
    );

    // Armaly's two-dimensional Re=100 reference is 2.84 step heights.
    let reattachment = reference.values[0];
    assert!(
        reattachment > 0.0 && reattachment < 20.0,
        "Reattachment length should be physically reasonable"
    );

    // The configured default case is Re=100.
    let normalized_reattachment = reattachment / 1.0; // Divide by step_height
    assert!(
        (normalized_reattachment - 2.84).abs() < 0.1,
        "Normalized reattachment should match the Armaly Re=100 reference"
    );
    assert_eq!(reference.errors, vec![0.13]);
}

#[test]
fn test_backward_facing_step_validation_success() {
    let step = BackwardFacingStep::<f64>::new(1.0, 2.0, 3.0, 7.0, 1.0);

    // Create a result that should pass validation
    // Reattachment length within the existing 30% finite-volume acceptance
    // band around the configured Armaly Re=100 reference.
    let result = BenchmarkResult {
        name: "Test Result".to_string(),
        values: vec![2.8], // Within 30% of 2.84
        errors: vec![],
        convergence: vec![1e-5], // Converged
        execution_time: 0.0,
        metrics: step_metrics(),
        metadata: std::collections::HashMap::new(),
    };

    let is_valid = step.validate(&result).expect("Validation should not error");
    assert!(
        is_valid,
        "Result within tolerance should validate successfully"
    );
}

#[test]
fn test_backward_facing_step_validation_tolerance() {
    let step = BackwardFacingStep::<f64>::new(1.0, 2.0, 3.0, 7.0, 1.0);

    // Test boundary of 30% tolerance
    // Reference is 2.84, so 30% tolerance means [1.988, 3.692]

    // Just inside lower bound
    let result_low = BenchmarkResult {
        name: "Low Bound".to_string(),
        values: vec![2.0], // Just above 1.988
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: step_metrics(),
        metadata: std::collections::HashMap::new(),
    };
    assert!(
        step.validate(&result_low).expect("expected value"),
        "Value just inside lower tolerance should pass"
    );

    // Just inside upper bound
    let result_high = BenchmarkResult {
        name: "High Bound".to_string(),
        values: vec![3.6], // Just below 3.692
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: step_metrics(),
        metadata: std::collections::HashMap::new(),
    };
    assert!(
        step.validate(&result_high).expect("expected value"),
        "Value just inside upper tolerance should pass"
    );

    // Just outside upper bound
    let result_too_high = BenchmarkResult {
        name: "Too High".to_string(),
        values: vec![3.8], // Outside tolerance
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: step_metrics(),
        metadata: std::collections::HashMap::new(),
    };
    assert!(
        !step.validate(&result_too_high).expect("expected value"),
        "Value outside tolerance should fail"
    );
}

#[test]
fn test_backward_facing_step_validation_failure_no_convergence() {
    let step = BackwardFacingStep::<f64>::new(1.0, 2.0, 3.0, 7.0, 1.0);

    // Result with poor convergence
    let result = BenchmarkResult {
        name: "No Convergence".to_string(),
        values: vec![2.84], // Good reattachment length
        errors: vec![],
        convergence: vec![0.1], // Did not converge
        execution_time: 0.0,
        metrics: step_metrics(),
        metadata: std::collections::HashMap::new(),
    };

    let is_valid = step.validate(&result).expect("expected value");
    assert!(
        !is_valid,
        "Result without convergence should fail validation"
    );
}

#[test]
fn test_backward_facing_step_validation_failure_unphysical() {
    let step = BackwardFacingStep::<f64>::new(1.0, 2.0, 3.0, 7.0, 1.0);

    // Unphysically large reattachment length
    let result = BenchmarkResult {
        name: "Unphysical".to_string(),
        values: vec![25.0], // Way too large (> 20 * step_height)
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: step_metrics(),
        metadata: std::collections::HashMap::new(),
    };

    let is_valid = step.validate(&result).expect("expected value");
    assert!(!is_valid, "Unphysical result should fail validation");
}

#[test]
fn test_benchmark_with_generic_types() {
    // Test that benchmarks work with f32 as well as f64
    let step_f32 = BackwardFacingStep::<f32>::new(1.0, 2.0, 3.0, 7.0, 1.0);
    let reference_f32 = step_f32
        .reference_solution()
        .expect("Backward facing step reference solution should work with f32");
    assert!(
        !reference_f32.name.is_empty(),
        "f32 path must yield real reference data"
    );
}

#[test]
fn test_benchmark_run_integration() {
    // Integration test: Run benchmark and validate results
    let step = BackwardFacingStep::<f64>::new(1.0, 2.0, 3.0, 7.0, 1.0);

    let config = BenchmarkConfig::<f64>::default();

    // Run the benchmark
    let result = step
        .run(&config)
        .expect("backward-facing-step solve should produce a wall-shear crossing");

    assert_eq!(
        result.values.len(),
        1,
        "Should have one reattachment length"
    );
    let reattachment = result.values[0];
    assert!(
        reattachment.is_finite() && reattachment > 0.0 && reattachment < step.channel_length,
        "Reattachment must be a finite downstream position, got {reattachment}"
    );
    let last_residual = result
        .convergence
        .last()
        .copied()
        .expect("solve should record a residual history");
    assert!(
        last_residual.is_finite(),
        "Residual history must remain finite, got {last_residual}"
    );

    let is_valid = step
        .validate(&result)
        .expect("backward-facing-step result validation should not error");
    assert!(
        is_valid,
        "computed reattachment should satisfy the benchmark contract: x_r={reattachment}, residual={last_residual}"
    );
}
