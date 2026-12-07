# CFDrs Atlas v1 release handoffs

Atlas audited [`14ac2715`](https://github.com/ryancinsight/CFDrs/commit/14ac2715dd8c7afcc87488d41fc2853f58b02521) on 2026-12-02. Default [`d3400819`](https://github.com/ryancinsight/CFDrs/commit/d3400819462e639c0af1ee84dc1ee4aaee7d5077) is a separate candidate (build(release): Declare sibling versions). Compare its manifest changes before moving Atlas. Start with **0.3.x → 0.4.x** and choose exact package candidate numbers through the local release plan.

[Atlas provider and consumer contracts](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/README.md#provider-changes-and-consumer-acceptance) · [Atlas patch sprint checklist](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md) · [Full crate dependency inventory](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/dependencies.tsv)

## Dependency backlog

- Incoming gates **F02, F04, F07, F08, F09, F10, F11, F12, F13, F14, F15, F16, F20, F22**. Inspect the actual dependency version, source and activated feature before changing a product path.
- Outgoing gates **F23**. Reproduce CFDrs 1D with the same Electra 0.9.4 revision as Driver, run CFDrs 2D through Harmonia rollback and registry admission, and capture real AMD ROCm Laplacian evidence separately.

## Release checklist

- [ ] Select the next local patch or an existing artifact for evidence-only work. Record the source, resolved crate graph and acceptance target for typed network, solver recovery, coupled 2D and native 3D lanes.
- [ ] Close the required incoming gates for the selected crate and run the normal product path. Record native target/device, independent oracle and clean consumer evidence where required.
- [ ] Close the named outgoing handoffs. Record the reviewed artifact or Git revision, consumer lock, enabled feature and acceptance output. Repeat when a dependency or support claim changes.
- [ ] Close the next local minor gate with the compatible provider adoption and publish rehearsal where applicable. Record an individual row for each additional patch sprint and use the local release ledger for the package version.
- [ ] At beta freeze the supported crate, file, binding or application contracts. At RC rerun required consumer and platform paths against the exact release artifacts. Promote the stable line when its local and Atlas handoff exits pass.

## Atlas sprint checkpoints

Use these integration sprint numbers when recording cross-repo evidence. Add the actual local package version, exact revision and target in the same record. The member’s release ladder determines which local patch or minor carries each change.

| Atlas sprint | Deliverable or consumer proof |
| --- | --- |
| [v0.1.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v01x--establish-the-scope-exact-baseline-and-owners) | Check Atlas pin vs local release branch and record any source or manifest drift. |
| [v0.2.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v02x--freeze-the-first-provider-contracts) | Qualify Aequitas native dimension algebra and affine boundary conversions (F02). |
| [v0.3.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Athena LSQR/MINRES and rectangular operator contracts on the selected numerical cohort (F07). |
| [v0.3.3](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Hephaestus core/host queue, ownership and adapter contracts (F08). |
| [v0.3.4](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Apollo FFT, DCT/DST, NUFFT and SHT on enabled product features against references (F09). |
| [v0.3.5](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Horae rejection, convergence order and civil/elapsed time boundaries (F13). |
| [v0.3.6](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Proteus material ranges and Prometheus rate, conservation and integration laws (F14/F23). |
| [v0.3.7](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v03x--qualify-numerical-and-scientific-provider-increments) | Prove Gaia clipping/topology, unit and boundary identity through mesh consumers (F12). |
| [v0.4.0](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Select the Moirai runtime/parallel/sync and host/transport cohorts (F04/F05). |
| [v0.4.2](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Verify Consus archive filter order, format tolerance and malformed-input handling (F11). |
| [v0.4.3](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Qualify the Coeus CPU package spine, autograd and physical typed migration (F10). |
| [v0.4.7](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v04x--qualify-runtime-data-and-tensor-adoption) | Rehearse Tyche stream and retained-state replay through scheduler and persistence (F22). |
| [v0.5.0](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v05x--release-the-contracts-currently-holding-downstream-products) | Run a full Harmonia structural window with Ares and a CFDrs 2D restart/rollback replay (F15). |
| [v0.5.3](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v05x--release-the-contracts-currently-holding-downstream-products) | Qualify Electra 0.9.4 artifact identity and Windows capacity and replay CFDrs 1D adoption (F20). |
| [v0.5.6](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v05x--release-the-contracts-currently-holding-downstream-products) | Qualify Iris coordinates, field stride/order and unit readback in Metis, RITK and Electra (F16). |
| [v0.7.1](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v07x--qualify-cross-product-interoperability-and-distribution) | Dry-run the exact publishable package closure or rebuild the declared Git source from an external checkout. |
| [v0.9.3](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v09x--prepare-stable-candidates-and-the-graph-freeze) | Compare the supported public API and file compatibility against the local release baseline. |
| [v0.9.4](https://github.com/ryancinsight/atlas/blob/a126c0e81cb5838f98be61808035f0dcd23b8423/docs/coordination/v1-release/sprints.md#v09x--prepare-stable-candidates-and-the-graph-freeze) | Install the declared artifacts independently and retain consumer feature, version and source evidence. |

## Crates at the audited pin

| Package | Version | Publication setting | Local required dependencies |
| --- | --- | --- | --- |
| [`cfd-1d`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-1d/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-core`, `cfd-math`, `cfd-schematics` |
| [`cfd-2d`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-2d/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-1d`, `cfd-core`, `cfd-io`, `cfd-math`, `cfd-schematics` |
| [`cfd-3d`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-3d/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-1d`, `cfd-2d`, `cfd-core`, `cfd-io`, `cfd-math`, `cfd-schematic-mesh`, `cfd-schematics` |
| [`cfd-core`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-core/Cargo.toml) | 0.3.0 | publish permitted by manifest | — |
| [`cfd-io`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-io/Cargo.toml) | 0.3.0 | publish permitted by manifest | — |
| [`cfd-math`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-math/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-core` |
| [`cfd-optim`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-optim/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-1d`, `cfd-2d`, `cfd-3d`, `cfd-core`, `cfd-math`, `cfd-schematics`, `cfd-validation` |
| [`cfd-python`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-python/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-1d`, `cfd-2d`, `cfd-3d`, `cfd-core`, `cfd-validation` |
| [`cfd-schematic-mesh`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-schematic-mesh/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-schematics` |
| [`cfd-schematics`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-schematics/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-core` |
| [`cfd-validation`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/crates/cfd-validation/Cargo.toml) | 0.3.0 | publish permitted by manifest | `cfd-1d`, `cfd-2d`, `cfd-3d`, `cfd-core`, `cfd-io`, `cfd-math`, `cfd-schematic-mesh`, `cfd-schematics` |
| [`xtask`](https://github.com/ryancinsight/CFDrs/blob/14ac2715dd8c7afcc87488d41fc2853f58b02521/xtask/Cargo.toml) | 0.1.0 | publish=false | — |
