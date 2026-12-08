// ── Constraint helpers ────────────────────────────────────────────────────────

/// Smooth sigmoid penalty based on a signed feasibility margin.
///
/// Returns `1.0` when the margin is `≥ +0.1` (well inside the feasible region),
/// `0.5` at the boundary (`margin = 0`), and `0.0` when margin `≤ −0.1`
/// (deeply infeasible).
///
/// # Theorem
/// `sigmoid_penalty(m)` is bounded and monotone:
/// 1. `0 ≤ sigmoid_penalty(m) ≤ 1` for all real `m`
/// 2. if `m1 ≤ m2`, then `sigmoid_penalty(m1) ≤ sigmoid_penalty(m2)`
///
/// **Proof sketch**
/// The function is affine (`0.5 + 5m`) followed by `clamp(0, 1)`.
/// Clamping maps all inputs into `\[0,1]` and preserves monotonicity because
/// both the affine map and clamp are monotone non-decreasing.
#[inline]
#[must_use]
pub fn sigmoid_penalty(margin: f64) -> f64 {
    (0.5 + margin * 5.0).clamp(0.0, 1.0)
}

/// Hemolysis index gate `1 / (1 + r⁴)` with `r = HI / limit`.
///
/// Shared by the `HardConstraint` per-pass HI gate and the cumulative
/// 15-minute gate so the documented contract holds at every point, not only
/// at the limit. Anchors: `r = 0 → 1.0`, `r = 0.5 → 0.941`, `r = 1 → 0.5`,
/// `r = 1.5 → 0.165`, `r = 2 → 0.059`, `r = 3 → 0.012`. The fourth power
/// preserves near-full credit below half the limit while suppressing designs
/// far above it (a square would leave 0.20 — 3.4× too lenient — at `r = 2`).
#[inline]
#[must_use]
pub fn hi_gate(r: f64) -> f64 {
    1.0 / (1.0 + r.powi(4))
}

/// Cumulative-hemolysis gate reaching exactly `0` at twice the limit.
///
/// Hill `hi_gate(r)` for `r ≤ 1` (anchors `1.0 → 0.5`), then linear
/// `(2 − r) / 2` through `(1, 0.5)` down to `0` at `r = 2`. The junction is
/// value-continuous, the gate is monotone decreasing, and it is exactly `0`
/// for `r ≥ 2` as documented.
#[inline]
#[must_use]
pub fn cumulative_hi_gate(r: f64) -> f64 {
    if r <= 1.0 {
        hi_gate(r)
    } else {
        ((2.0 - r) / 2.0).clamp(0.0, 1.0)
    }
}
