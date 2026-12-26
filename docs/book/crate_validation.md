# Chapter 18 — Validation Suite

<!-- generated-figure-start -->
![Figure 18.1 — Validation Suite](figures/ch18/fig01_18_validation_suite.svg)
*Figure 18.1 — Validation Suite*
<!-- generated-figure-end -->

CFDrs ships three crate-level validation examples that run inside `cfd-validation`.
Together they confirm solver accuracy, convergence order, and haemodynamic physics.

| Example | Validates |
|---------|-----------|
| `comprehensive_validation_suite` | Lid-driven cavity and backward-facing step against published data; lists the benchmarks without a verdict |
| `richardson_convergence` | Grid convergence of the lid-driven cavity via Richardson extrapolation |
| `blood_poiseuille_2d` | 2D Poiseuille blood-flow against Hagen-Poiseuille analytical solution |

Run all three with:
```bash
cargo run -p cfd-validation --example comprehensive_validation_suite
cargo run -p cfd-validation --example richardson_convergence
cargo run -p cfd-validation --example blood_poiseuille_2d
```text
