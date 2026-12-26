# Example: comprehensive_validation_suite

<!-- generated-figure-start -->
![Figure 16.4 — Example: Comprehensive Validation Suite](../figures/ch16/fig04_example_comprehensive_validation_suite.svg)
*Figure 16.4 — Example: Comprehensive Validation Suite*
<!-- generated-figure-end -->

**Crate**: `cfd-validation`
**Run**: `cargo run -p cfd-validation --example comprehensive_validation_suite`
**Source**: [`crates/cfd-validation/examples/comprehensive_validation_suite.rs`](../../../crates/cfd-validation/examples/comprehensive_validation_suite.rs)

## What This Example Demonstrates

A single end-to-end runner that solves 2D and 3D benchmarks of `cfd-validation`,
compares each one with its reference and reports which of them passed.

| Benchmark | Dimension | Solver | Reference |
|---|---|---|---|
| LidDrivenCavity | 2D | vorticity and stream function | centreline velocities of Ghia et al. (1982), Re = 100 |
| BackwardFacingStep | 2D | SIMPLE on a staggered grid | reattachment length of Armaly et al. (1983), Re = 100 |
| VenturiFlow3D | 3D | finite elements, Carreau-Yasuda blood | continuity and a one-dimensional pressure drop |

## Key Code Snippet

```rust,ignore
use cfd_validation::benchmarks::{
    BackwardFacingStep, Benchmark, BenchmarkConfig, BenchmarkRunner, LidDrivenCavity,
};

let benchmarks: Vec<Box<dyn Benchmark<f64>>> = vec![
    Box::new(LidDrivenCavity::new(1.0, 1.0, 100.0)),
    Box::new(BackwardFacingStep::new(1.0, 2.0, 3.0, 7.0, 1.0)),
    // ... VenturiFlow3D ...
];
let report = BenchmarkRunner::validate_suite(&benchmarks, &BenchmarkConfig::default());

for outcome in &report.outcomes {
    let verdict = if outcome.passed { "PASSED" } else { "FAILED" };
    println!("- {:<30} [{verdict}]", outcome.name);
}
println!("{}", report.summary);
```

## Validation Criteria

A benchmark passes if its solution is converged and agrees with the reference:

- **Cavity**: the root mean square deviation from Ghia's tables is at most 2% of the lid
  velocity on both centrelines. The convection of the solver is first order, so
  Re = 400 and 1000 need much finer grids than Re = 100.
- **Backward-facing step**: the reattachment length is within 30% of the measured one.
- **Venturi**: the outflow differs from the inflow by at most 10%, the peak velocity in
  the throat is one to two times the mean velocity from continuity, and the pressure drop
  is within 30% of that of Hagen and Poiseuille plus the acceleration. The mesh is coarse.

A benchmark that cannot run or has no reference counts as failed, with the reason.

## Book Chapter

[← Validation Suite](../crate_validation.md)
