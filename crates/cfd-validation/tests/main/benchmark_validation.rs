#![allow(missing_docs)]
//! Benchmark validation tests for CFD benchmark problems
//!
//! Tests the validation logic for standard CFD benchmarks:
//! - Backward-facing step (Gartling 1990)
//! - Flow over cylinder (Schäfer & Turek 1996)
//! - The benchmarks that have no correct solution yet

use cfd_core::error::Error;
use cfd_core::physics::fluid::blood::CassonBlood;
use cfd_validation::benchmarks::{
    BackwardFacingStep, Benchmark, BenchmarkConfig, BenchmarkResult, BenchmarkRunner,
    BifurcationFlow, BifurcationFlow3D, FlowOverCylinder, SerpentineFlow, SerpentineFlow3D,
    TrifurcationFlow, VenturiFlow, VenturiFlow3D, Verdict,
};
use cfd_validation::geometry::threed::{Bifurcation3D, Serpentine3D, Venturi3D};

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
fn test_flow_over_cylinder_reference_solution() {
    // Create benchmark with standard parameters (Re=20 steady flow)
    let cylinder = FlowOverCylinder::<f64>::new(
        0.1,         // diameter
        (2.2, 0.41), // domain (length, height)
        1.0,         // inlet_velocity
    );

    // Reference solution should be available
    let reference = cylinder
        .reference_solution()
        .expect("Cylinder reference solution should exist");
    assert_eq!(
        reference.name,
        "Flow Over Cylinder (Schäfer & Turek 1996, Re=20)"
    );
    assert_eq!(reference.values.len(), 2, "Should have two values (Cd, Cl)");

    // Check reference values match Schäfer & Turek (1996)
    let cd = reference.values[0];
    let cl = reference.values[1];

    // Cd should be around 5.57 for Re=20
    assert!(
        (cd - 5.57).abs() < 0.01,
        "Reference Cd should match Schäfer & Turek (5.57 ± 0.01)"
    );

    // Cl should be near zero with small asymmetry (0.0106)
    assert!(
        cl.abs() < 0.02,
        "Reference Cl should be near zero for Re=20"
    );

    // Check that errors are provided
    assert_eq!(reference.errors.len(), 2, "Should have error estimates");
}

#[test]
fn test_flow_over_cylinder_validation_success() {
    let cylinder = FlowOverCylinder::<f64>::new(0.1, (2.2, 0.41), 1.0);

    // Create a result that should pass validation
    // Cd within 5% of reference (5.57), Cl near zero
    let result = BenchmarkResult {
        name: "Test Result".to_string(),
        values: vec![5.50, 0.02], // Cd close to 5.57, Cl small
        errors: vec![],
        convergence: vec![1e-5], // Converged
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };

    let is_valid = cylinder
        .validate(&result)
        .expect("Validation should not error");
    assert!(
        is_valid,
        "Result within tolerance should validate successfully"
    );
}

#[test]
fn test_flow_over_cylinder_validation_cd_tolerance() {
    let cylinder = FlowOverCylinder::<f64>::new(0.1, (2.2, 0.41), 1.0);

    // Test 5% tolerance on Cd
    // Reference is 5.57, so 5% tolerance means [5.29, 5.85]

    // Just inside lower bound
    let result_low = BenchmarkResult {
        name: "Low Cd".to_string(),
        values: vec![5.30, 0.01], // Just above 5.29
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };
    assert!(
        cylinder.validate(&result_low).expect("expected value"),
        "Cd just inside lower tolerance should pass"
    );

    // Just outside lower bound
    let result_too_low = BenchmarkResult {
        name: "Too Low Cd".to_string(),
        values: vec![5.20, 0.01], // Below 5.29
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };
    assert!(
        !cylinder.validate(&result_too_low).expect("expected value"),
        "Cd outside lower tolerance should fail"
    );
}

#[test]
fn test_flow_over_cylinder_validation_cl_tolerance() {
    let cylinder = FlowOverCylinder::<f64>::new(0.1, (2.2, 0.41), 1.0);

    // Test absolute tolerance on Cl (should be < 0.1)
    let result_good_cl = BenchmarkResult {
        name: "Good Cl".to_string(),
        values: vec![5.57, 0.05], // Cl within tolerance
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };
    assert!(
        cylinder.validate(&result_good_cl).expect("expected value"),
        "Small Cl should pass validation"
    );

    // Cl too large (symmetry breaking)
    let result_bad_cl = BenchmarkResult {
        name: "Bad Cl".to_string(),
        values: vec![5.57, 0.15], // Cl > 0.1
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };
    assert!(
        !cylinder.validate(&result_bad_cl).expect("expected value"),
        "Large Cl should fail validation"
    );
}

#[test]
fn test_flow_over_cylinder_validation_failure_no_convergence() {
    let cylinder = FlowOverCylinder::<f64>::new(0.1, (2.2, 0.41), 1.0);

    // Result with poor convergence
    let result = BenchmarkResult {
        name: "No Convergence".to_string(),
        values: vec![5.57, 0.01], // Good coefficients
        errors: vec![],
        convergence: vec![0.01], // Did not converge
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };

    let is_valid = cylinder.validate(&result).expect("expected value");
    assert!(
        !is_valid,
        "Result without convergence should fail validation"
    );
}

#[test]
fn test_flow_over_cylinder_validation_failure_unphysical_cd() {
    let cylinder = FlowOverCylinder::<f64>::new(0.1, (2.2, 0.41), 1.0);

    // Unphysically large drag coefficient
    let result = BenchmarkResult {
        name: "Unphysical Cd".to_string(),
        values: vec![25.0, 0.01], // Way too large
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };

    let is_valid = cylinder.validate(&result).expect("expected value");
    assert!(
        !is_valid,
        "Unphysical drag coefficient should fail validation"
    );
}

#[test]
fn test_flow_over_cylinder_validation_failure_unphysical_cl() {
    let cylinder = FlowOverCylinder::<f64>::new(0.1, (2.2, 0.41), 1.0);

    // Unphysically large lift coefficient
    let result = BenchmarkResult {
        name: "Unphysical Cl".to_string(),
        values: vec![5.57, 8.0], // Way too large for steady flow
        errors: vec![],
        convergence: vec![1e-5],
        execution_time: 0.0,
        metrics: std::collections::HashMap::new(),
        metadata: std::collections::HashMap::new(),
    };

    let is_valid = cylinder.validate(&result).expect("expected value");
    assert!(
        !is_valid,
        "Unphysical lift coefficient should fail validation"
    );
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

    let cylinder_f32 = FlowOverCylinder::<f32>::new(0.1, (2.2, 0.41), 1.0);
    let reference_cylinder_f32 = cylinder_f32
        .reference_solution()
        .expect("Cylinder reference solution should work with f32");
    assert!(
        !reference_cylinder_f32.name.is_empty(),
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

/// The benchmarks without a correct solution, with what each error must name: the issue, or
/// the fault if no issue covers it.
fn blocked_benchmarks() -> Vec<(Box<dyn Benchmark<f64>>, &'static str)> {
    let bifurcation = Bifurcation3D::symmetric(100e-6, 80e-6, 500e-6, 500e-6, 0.5);
    let serpentine = Serpentine3D::new(100e-6, 50e-6, 400e-6, 2);
    vec![
        (
            Box::new(FlowOverCylinder::new(0.1, (2.2, 0.41), 1.0)),
            "#707",
        ),
        (Box::new(BifurcationFlow::new(10.0, 50.0, 0.5)), "#650"),
        (Box::new(TrifurcationFlow::new(10.0, 50.0, 0.5)), "#650"),
        (Box::new(VenturiFlow::new(20.0, 10.0)), "#661"),
        (Box::new(SerpentineFlow::new(10.0, 5.0, 20.0, 3)), "#700"),
        (
            Box::new(BifurcationFlow3D::new(
                bifurcation,
                CassonBlood::normal_blood(),
            )),
            "no flow in the daughters",
        ),
        (Box::new(SerpentineFlow3D::new(serpentine)), "#749"),
    ]
}

/// The five stubs do not run, and the two 3D solvers do. None of the seven has a verdict, and
/// each error names the blocker.
#[test]
fn blocked_benchmarks_are_not_validated() {
    let (benchmarks, blockers): (Vec<_>, Vec<_>) = blocked_benchmarks().into_iter().unzip();
    let report = BenchmarkRunner::validate_suite(&benchmarks, &BenchmarkConfig::default());
    assert_eq!(
        report.summary,
        "0 of 7 benchmarks passed, 0 failed, 7 not validated"
    );
    for (outcome, blocker) in report.outcomes.iter().zip(blockers) {
        assert_eq!(outcome.verdict, Verdict::NotValidated, "{}", outcome.name);
        let error = outcome.error.as_deref().expect("a reason");
        assert!(error.contains(blocker), "{error}");
        assert_eq!(outcome.result.is_some(), outcome.name.starts_with("3D"));
    }
}

/// A result from elsewhere has no verdict either, except for the cylinder, where `validate`
/// compares the given coefficients.
#[test]
fn blocked_benchmarks_accept_no_result() {
    let mut converged = BenchmarkResult::new("converged");
    converged.convergence = vec![1e-12];
    converged.metrics = [
        ("dean_number", 1.0),
        ("Dean Number", 1.0),
        ("Murray Deviation", 0.0),
        ("Mass Conservation Error", 0.0),
    ]
    .map(|(name, value)| (name.to_string(), value))
    .into();
    for (benchmark, _) in &blocked_benchmarks()[1..] {
        let verdict = benchmark.validate(&converged);
        assert!(
            matches!(verdict, Err(Error::NotImplemented(_))),
            "{}: {verdict:?}",
            benchmark.name()
        );
    }
    let cylinder = FlowOverCylinder::new(0.1, (2.2, 0.41), 1.0);
    assert!(!cylinder.validate(&converged).expect("a verdict"));
}

#[test]
fn default_suite_has_no_blocked_benchmark() {
    let suite = BenchmarkRunner::default_suite::<f64>();
    let names: Vec<_> = suite.iter().map(|benchmark| benchmark.name()).collect();
    assert_eq!(names, ["Lid-Driven Cavity"]);
    // These have a verdict, but their converged solution is wrong.
    let step = BackwardFacingStep::<f64>::new(1.0, 2.0, 3.0, 7.0, 1.0);
    let geometry = Venturi3D::new(5e-3, 2e-3, 10e-3, 10e-3, 5e-3, 10e-3, 10e-3);
    let venturi = VenturiFlow3D::<f64>::new(geometry);
    assert!(!names.contains(&step.name()));
    assert!(!names.contains(&venturi.name()));
    for (benchmark, _) in &blocked_benchmarks() {
        assert!(!names.contains(&benchmark.name()));
    }
}
