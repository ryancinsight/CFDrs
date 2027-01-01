# cfd-optim

Design-space search for millifluidic layouts, part of the
[CFDrs](https://github.com/ryancinsight/CFDrs) simulation suite.

It takes a `cfd-schematics` blueprint, generates and scores candidate variants
against physical and manufacturing constraints, and reports the evidence behind the
selection.

## What it provides

- **`constraints`** — the public constraint set, including literature-anchored limits
  such as shear-induced platelet activation thresholds.
- Objectives, orchestration, and search strategies re-exported from the crate root:
  deterministic sweeps, a genetic search with explicit mutation operators, and an
  evaluated candidate pool.
- `robustness_sweep_blueprint` with `STANDARD_PERTURBATIONS` for sensitivity analysis.
- Reporting: evidence records, figure manifests, and narrative generation, so a
  design decision ships with its supporting artifacts rather than a bare score.

Stratified sampling is backed by `tyche` for reproducible design draws.

## Specific cavitation energy

For positive flow Q and pressure drop Δp, hydraulic power is Δp Q. Over time t,
captured work η Δp Q t divided by processed volume Q t gives η Δp in J/m³.
The report converts that value to J/mL with Aequitas. A 100 kPa drop with
10% capture yields 0.01 J/mL regardless of residence time.

Regenerate earlier reports that used the residence-time formula. Loading a
saved record preserves the stored `specific_cavitation_energy_j_ml` value.

## Documentation

- [CFDrs book](https://ryancinsight.github.io/CFDrs/)
- [Workspace README](https://github.com/ryancinsight/CFDrs#readme)

## License

MIT OR Apache-2.0
