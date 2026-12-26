# Example: comprehensive_validation_suite

<!-- generated-figure-start -->
![Figure 16.4 — Example: Comprehensive Validation Suite](../figures/ch16/fig04_example_comprehensive_validation_suite.svg)
*Figure 16.4 — Example: Comprehensive Validation Suite*
<!-- generated-figure-end -->

**Crate**: `cfd-validation`
**Run**: `cargo run -p cfd-validation --example comprehensive_validation_suite`
**Source**: [`crates/cfd-validation/examples/comprehensive_validation_suite.rs`](../../../crates/cfd-validation/examples/comprehensive_validation_suite.rs)

## What This Example Demonstrates

A single end-to-end runner that solves the benchmarks of the default suite of
`cfd-validation`, compares each one with its reference and reports which of them passed. At
present the suite has one benchmark, the lid-driven cavity at Re = 100. It is solved with
the vorticity and the stream function, and compared with the centreline velocities of Ghia
et al. (1982).

Then the example lists the benchmarks that are not in the suite, because no solver gives a
correct solution for them yet:

| Benchmark | Report | Why |
|---|---|---|
| BackwardFacingStep | failed | the convection of the SIMPLE solver is wrong (#661): the converged reattachment length is 30% too short |
| FlowOverCylinder | not validated | the 2D immersed boundary method (#707) and the convection of the SIMPLE solver (#661) are wrong |
| BifurcationFlow, TrifurcationFlow | not validated | the outlets of the 2D solver close with refinement (#650) |
| VenturiFlow | not validated | the convection of the SIMPLE solver is wrong (#661) |
| SerpentineFlow | not validated | the channel of the 2D solver is open at every bend (#700) |
| BifurcationFlow3D | not validated | the mesh of the solver does not label the outlets, so it finds no flow in the daughters; it also reports the configured pressure (#749) |
| SerpentineFlow3D | not validated | the solver reports the configured pressure (#749) |
| VenturiFlow3D | failed | the solver prescribes no velocity at the rim of the inlet, and 26% of the configured flow is missing on this mesh |

## Key Code Snippet

```rust,ignore
use cfd_validation::benchmarks::{BenchmarkConfig, BenchmarkRunner};

let suite = BenchmarkRunner::default_suite::<f64>();
let report = BenchmarkRunner::validate_suite(&suite, &BenchmarkConfig::default());

for outcome in &report.outcomes {
    // Passed, Failed or NotValidated
    println!("- {:<30} [{:?}]", outcome.name, outcome.verdict);
}
println!("{}", report.summary);
```

## Validation Criteria

A benchmark passes if its solution is converged and agrees with the reference:

- **Cavity**: the root mean square deviation from Ghia's tables is at most 2% of the lid
  velocity on both centrelines. The convection of the solver is first order, so
  Re = 400 and 1000 need much finer grids than Re = 100.
- **Backward-facing step**: the reattachment length is within 30% of the measured one,
  which is 2.84 ± 0.13 step heights. This limit is too wide, and the solution is still at
  its edge: on 33 to 128 cells the converged length is 29% to 35% too short. With the
  default tolerance of `1e-6` the iteration stops early, at 22%, and the benchmark passes.
  The example uses `1e-8`.
- **3D venturi**: the flow rate is the configured one and conserved, both within 1%. The
  peak velocity in the throat is one to two times the mean velocity from continuity. The
  pressure drop is that of a developed flow plus the acceleration, within the uncertainty
  of this model, which is 9% here.

A benchmark that is not implemented or has no reference is not validated. It is neither
passed nor failed, and a report that contains one is not a success.

## Book Chapter

[← Validation Suite](../crate_validation.md)
