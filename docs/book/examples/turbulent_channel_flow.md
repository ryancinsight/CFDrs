# Example: turbulent_channel_flow

<!-- generated-figure-start -->
![Figure 5.5 — Example: Turbulent Channel Flow](../figures/ch05/fig05_example_turbulent_channel_flow.svg)
*Figure 5.5 — Example: Turbulent Channel Flow*
<!-- generated-figure-end -->

**Crate**: `cfd-suite` (workspace root)  
**Run**: `cargo run --example turbulent_channel_flow`  
**Source**: [`examples/turbulent_channel_flow.rs`](../../../examples/turbulent_channel_flow.rs)

## What This Example Demonstrates

Fully-developed turbulent channel flow using the k-ω SST turbulence closure,
validated against DNS data of Moser, Kim & Mansour (1999) at Re_τ = 395.

| Concept | API |
|---|---|
| k-ω SST model creation | `KOmegaSSTModel::new(nx, ny)` |
| Near-wall k, ω initialization | Manual log-law initialisation |
| Model name introspection | `sst_model.name()` |

## Key Code Snippet

```rust,ignore
use cfd_2d::physics::turbulence::{KOmegaSSTModel, TurbulenceModel};

// Re_τ = u_τ · h / ν = 395  (DNS benchmark)
let re_tau = 395.0;
let h = 1.0; // half-height [m]
let nu = 1.5e-5; // kinematic viscosity [m²/s]
let u_tau = re_tau * nu / h;

let sst_model = KOmegaSSTModel::new(10, 100);
println!("Model: {}", sst_model.name());
```

## Physics Background

The **k-ω SST** (Shear Stress Transport) model blends the k-ω formulation in
the near-wall region with the k-ε model in the free stream:

```text
Dk/Dt  = P_k − β*kω + ∇·[(ν + σ_k νt) ∇k]
Dω/Dt  = γ P_k/νt − β ω² + ∇·[(ν + σ_ω νt) ∇ω] + 2(1 − F₁) σ_ω2 ∇k·∇ω/ω
νt     = a₁k / max(a₁ω, S F₂),   P_k = min(νt S², 10 β*kω)
```

Every term is per unit mass, so the fluid density does not appear. The
cross-diffusion term is active where `F₁ < 1`, and it can have either sign.  
References: Menter (1994), AIAA J. 32(8), 1598–1605; Menter, Kuntz & Langtry
(2003), Turbulence, Heat and Mass Transfer 4, 625–632.

## Generated Figure


## Book Chapter

[← Turbulence Models and Cavitation](../turbulence_multiphase.md)
