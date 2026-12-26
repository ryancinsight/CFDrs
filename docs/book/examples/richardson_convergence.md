# Example: richardson_convergence

<!-- generated-figure-start -->
![Figure 16.5 — Example: Richardson Convergence](../figures/ch16/fig05_example_richardson_convergence.svg)
*Figure 16.5 — Example: Richardson Convergence*
<!-- generated-figure-end -->

**Crate**: `cfd-validation`
**Run**: `cargo run -p cfd-validation --example richardson_convergence`
**Source**: [`crates/cfd-validation/examples/richardson_convergence.rs`](../../../crates/cfd-validation/examples/richardson_convergence.rs)

## What This Example Demonstrates

Richardson extrapolation on the lid-driven cavity benchmark at `Re = 100` with 17, 33
and 65 nodes per side. The velocity `u` in the middle of the cavity gives the observed
order of accuracy `p`, the extrapolated value and the Grid Convergence Index (GCI).

| Quantity | Definition |
|---|---|
| Observed order `p` | `ln(|(f3 − f2) / (f2 − f1)|) / ln(r)` |
| Extrapolated exact | `f_rich = f1 + (f1 − f2) / (r^p − 1)` |
| GCI | `1.25 · |f1 − f2| / (|f1| · (r^p − 1))` |
| Refinement ratio `r` | `2.0` (the spacing is `1/(n − 1)`) |

## Key Code Snippet

```rust,ignore
use cfd_validation::benchmarks::{Benchmark, BenchmarkConfig, LidDrivenCavity};

let cavity = LidDrivenCavity::new(1.0, 1.0, 100.0);
let centre = |nodes: usize| -> Result<f64> {
    let config = BenchmarkConfig { resolution: nodes, ..Default::default() };
    // The values start with `u` along the vertical centreline.
    Ok(cavity.run(&config)?.values[(nodes - 1) / 2])
};

let (f3, f2, f1) = (centre(17)?, centre(33)?, centre(65)?);
let r = 2.0_f64;
let p = ((f3 - f2) / (f2 - f1)).abs().ln() / r.ln();
let f_rich = f1 + (f1 - f2) / (r.powf(p) - 1.0);
let gci = 1.25 * ((f1 - f2) / f1).abs() / (r.powf(p) - 1.0);
```

## Physics Background

Richardson extrapolation (Richardson & Glauert, 1927; later formalized by Roache
as the Grid Convergence Index) combines solutions from three uniformly-refined
grids to estimate both the *observed* order of accuracy and the continuum value
the finite-difference solution is converging toward. The GCI with the safety
factor 1.25 (Roache, 1994) provides a conservative asymptotic bound on the
discretization error. The solver of this benchmark has second-order diffusion and
first-order upwind convection. In the middle of the cavity at `Re = 100` diffusion
dominates on these grids, and the observed `p` is 2.3. It approaches 1 on much finer
grids.

## Generated Figure


## Book Chapter

[← Validation Suite](../crate_validation.md)
