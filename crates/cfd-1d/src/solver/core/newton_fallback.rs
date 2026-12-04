//! JFNK fallback for stalled Anderson-accelerated Picard iteration.
//!
//! # Theorem — Newton-Krylov globalization of non-contractive Picard maps
//!
//! A fixed-point iteration `x_{k+1} = G(x_k)` converges linearly with rate
//! `ρ(G'(x*))` when `ρ < 1` (Banach). When `ρ ≥ 1` along the limit cycle, the
//! Picard iterate oscillates in a bounded envelope without decay and
//! Anderson acceleration — a rank-`m` secant mixing of past iterates — cannot
//! escape the limit cycle because rank-m mixing of cyclic history *is* the
//! cycle. This is the documented failure mode for `NetworkSolver` on
//! ill-conditioned network blueprints with large `R_eff` spread:
//! the *linear* residual `‖Ax − b‖ / ‖b‖` falls to machine ε by iter ~8, but
//! the *fixed-point map* `‖Δx‖ / ‖x‖` hovers at `~1e-3` indefinitely.
//!
//! Newton's iteration `x_{k+1} = x_k − J_F(x_k)^{-1} F(x_k)` with
//! `F(x) := G(x) − x` converges **quadratically** in the basin of any regular
//! root (Kantorovich 1948), and its convergence condition (`det J_F(x*) ≠ 0`)
//! is strictly weaker than the Picard condition (`ρ(G'(x*)) < 1`):
//! a non-contractive Picard map can have a nearby fixed point whose Newton
//! iterate still converges. The Jacobian-free variant (Brown & Saad 1990;
//! Knoll & Keyes 2004) replaces the explicit `J_F` with directional
//! finite-difference products `J v ≈ [F(x + ε v) − F(x)] / ε` solved by an
//! inner Krylov solver, eliminating `O(n²)` storage on large networks.
//!
//! # Fallback trigger: bounded-amplitude stagnation
//!
//! The Picard trajectory enters the JFNK fallback when the recent
//! `solution_change_norm` history shows a non-decaying cycle: amplitude
//! `max/min ≤ stall_ratio` over `stall_window` iterations. This is the
//! Walker & Ni (2011, §3.4) restart criterion restricted to fixed-amplitude
//! cycles — strictly tighter than a residual-only check, since the linear
//! residual stays at machine ε throughout the limit cycle.
//!
//! # Budget discipline
//!
//! `JfnkConfig.max_newton_iterations` and `max_krylov_iterations` are
//! chosen so `warmup + newton × krylov ≤ picard_budget`. The fallback is
//! therefore a *trajectory change* in the exhausted iteration budget, not a
//! budget raise — `tolerance`, `max_iterations`, and the `has_converged_dual`
//! gate are unchanged. `atol := tolerance` makes the JFNK convergence
//! `‖F(x)‖ < tolerance` equivalent in spirit to the Picard dual gate
//! `‖Δx‖ / ‖x‖ < tolerance` once `‖x‖ ≈ O(1)` near the root.
//!
//! # References
//!
//! - Brown, P.N. & Saad, Y. (1990). Hybrid Krylov methods for nonlinear systems
//!   of equations. *SIAM J. Sci. Stat. Comput.* 11(3):450–481.
//! - Eisenstat, S.C. & Walker, H.F. (1996). Choosing the forcing terms in an
//!   inexact Newton method. *SIAM J. Sci. Comput.* 17(1):16–32.
//! - Kantorovich, L.V. (1948). On Newton's method for functional equations.
//!   *Doklady Akademii Nauk SSSR* 59(7):1237–1240.
//! - Knoll, D.A. & Keyes, D.E. (2004). Jacobian-free Newton-Krylov methods:
//!   a survey. *J. Comput. Phys.* 193(2):357–397.
//! - Walker, H.F. & Ni, P. (2011). Anderson acceleration of fixed-point
//!   iteration. *SIAM J. Numer. Anal.* 49(3):809–828.

use aequitas::systems::si::quantities::VolumetricFlowRate;
use cfd_core::error::{ConvergenceErrorKind, Error, Result};
use cfd_math::nonlinear_solver::{JfnkConfig, JfnkSolver};
use eunomia::{FloatElement, NumericElement};
use leto::Array1;

use super::linear_system::{LinearSolverMethod, LinearSystemSolver};
use super::matrix_assembly::MatrixAssembler;
use super::workspace::SolverWorkspace;
use crate::domain::network::Network;
use cfd_core::CfdScalar;
use cfd_core::physics::fluid::FluidTrait;

/// Configuration for the JFNK fallback.
///
/// All defaults preserve the outer `SolverConfig` budget: the fallback is a
/// trajectory change inside the existing iteration budget, never a budget
/// raise or tolerance relaxation.
#[derive(Copy, Clone, Debug)]
pub(super) struct FallbackBudget {
    /// Number of Picard iterations before the stagnation test is consulted.
    /// Lets the limit cycle become well-characterised before judging it
    /// non-decaying.
    pub(super) warmup_iterations: usize,
    /// Window of recent `solution_change_norm` samples used for the
    /// fixed-amplitude test (`max/min ≤ stall_ratio ⟹ stalled`).
    pub(super) stall_window: usize,
    /// Upper bound on the ratio of max-to-min `solution_change_norm` within
    /// `stall_window` that classifies the trajectory as a stalled limit
    /// cycle. Walker & Ni 2011 §3.4 recommend values in `[5, 20]`; 10 is
    /// conservative and well within the band.
    pub(super) stall_ratio: f64,
    /// Maximum outer Newton iterations in the fallback solve. Quadratic
    /// convergence from a Picard-warmed basin needs `~10`; 30 is generous
    /// headroom.
    pub(super) max_newton_iterations: usize,
    /// Maximum inner Krylov (GMRES) iterations per Newton step: the
    /// configured ceiling bounded by the Newton state dimension and the outer
    /// budget (see [`FallbackBudget::for_max_iterations`]).
    pub(super) max_krylov_iterations: usize,
    /// Maximum iterations of the linear solve inside each Picard step.
    pub(super) max_linear_iterations: usize,
}

/// Configured ceiling on the Krylov iterations one Newton step may spend.
const CONFIGURED_KRYLOV_ITERATIONS: usize = 50;

impl Default for FallbackBudget {
    fn default() -> Self {
        // These values are the recovery defaults. `for_max_iterations` derives
        // the active Newton/Krylov limits from the caller's outer budget.
        Self {
            warmup_iterations: 200,
            stall_window: 64,
            stall_ratio: 10.0,
            max_newton_iterations: 30,
            max_krylov_iterations: CONFIGURED_KRYLOV_ITERATIONS,
            max_linear_iterations: CONFIGURED_KRYLOV_ITERATIONS,
        }
    }
}

impl FallbackBudget {
    /// Derive a recovery budget that fits inside the configured outer budget.
    ///
    /// The warm-up and the bounded Newton/Krylov work are counted as one
    /// recovery trajectory. This prevents the fallback from silently turning
    /// a finite solver budget into an unbounded second attempt.
    ///
    /// # Krylov charge per Newton step
    ///
    /// A Newton step solves `J δ = -F` for a state of dimension
    /// `state_dimension = d`. In exact arithmetic GMRES returns the exact
    /// solution for a nonsingular `J` within `d` iterations (Saad & Schultz
    /// 1986, SIAM J. Sci. Stat. Comput. 7(3):856–869, stated in §2.1 of
    /// arXiv:2009.00371). The matrix-free solve restarts at `min(restart, d)`,
    /// so a cycle is full GMRES and a step never needs more than `d`
    /// iterations: charging `min(CONFIGURED_KRYLOV_ITERATIONS, d)` is the work
    /// the step can use. Finite-difference products and a singular `J` leave
    /// the guarantee approximate.
    pub(super) fn for_max_iterations(max_iterations: usize, state_dimension: usize) -> Self {
        let defaults = Self::default();
        let warmup_iterations = defaults
            .warmup_iterations
            .min(max_iterations.saturating_sub(1));
        let remaining = max_iterations.saturating_sub(warmup_iterations).max(1);
        let max_krylov_iterations = defaults
            .max_krylov_iterations
            .min(state_dimension.max(1))
            .min(remaining);
        let max_newton_iterations = (remaining / max_krylov_iterations)
            .max(1)
            .min(defaults.max_newton_iterations);
        Self {
            warmup_iterations,
            max_newton_iterations,
            max_krylov_iterations,
            max_linear_iterations: defaults.max_linear_iterations.min(remaining),
            ..defaults
        }
    }

    /// Stagnation detector: bounded fixed-amplitude cycle on
    /// `solution_change_norm`.
    ///
    /// Returns `true` once `history` has at least `stall_window` non-trivial
    /// entries whose max-to-min ratio is at most `stall_ratio`. Zero or
    /// non-finite samples are skipped, so a transient NaN or genuinely
    /// converging tail (whose min drops to ε-mach) does not falsely trigger.
    pub(super) fn is_stalling(&self, history: &[f64]) -> bool {
        if history.len() < self.stall_window {
            return false;
        }
        let tail = &history[history.len() - self.stall_window..];
        let mut lo = f64::INFINITY;
        let mut hi = 0.0_f64;
        for &value in tail {
            if value > 0.0 && value.is_finite() {
                lo = lo.min(value);
                hi = hi.max(value);
            }
        }
        if lo == 0.0 || !lo.is_finite() || hi == 0.0 || !hi.is_finite() {
            return false;
        }
        // Walker & Ni 2011 §3.4: a sustained fixed-amplitude envelope with
        // bounded max/min ratio indicates a non-contractive Picard map.
        // The Picard iteration cannot break out of this cycle on its own;
        // a Newton-Krylov globalization reaches the root via `J_F^{-1} F`.
        hi / lo <= self.stall_ratio
    }
}

/// Pressures and edge flows that JFNK recovery installs together.
///
/// The next assembly linearizes each edge with its lagged flow `|Q|`, so
/// pressures alone would leave the pre-jump flows in a different map than the
/// one whose root was found.
#[derive(Clone, Debug)]
pub(super) struct RecoveredState<T> {
    /// Nodal pressures at the recovered root.
    pub(super) pressures: Array1<T>,
    /// Edge flows at the recovered root, in edge-index order.
    pub(super) flow_rates: Vec<T>,
}

/// Install `flow_rates` as the lagged flows of `network` and refresh the
/// flow-dependent edge coefficients, as the end of a Picard update does.
pub(super) fn install_flow_rates<T, F>(network: &mut Network<T, F>, flow_rates: &[T]) -> Result<()>
where
    T: CfdScalar,
    F: FluidTrait<T> + Clone,
{
    let edges: Vec<_> = network.graph.edge_indices().collect();
    for (&edge, &flow_rate) in edges.iter().zip(flow_rates) {
        network.set_flow_rate(edge, VolumetricFlowRate::from_base(flow_rate));
    }
    network.update_resistances()
}

/// Secant resistance `R + k |Q|` of every edge at the network's lagged flows.
///
/// It converts a flow to the pressure drop the edge carries at that flow, so
/// the flow block of the recovery state has the units of the pressure block.
fn secant_resistances<T, F>(network: &Network<T, F>) -> Result<Vec<T>>
where
    T: CfdScalar,
    F: FluidTrait<T> + Clone,
{
    network.validate_coefficients()?;
    let epsilon = T::default_epsilon();
    network
        .graph
        .edge_weights()
        .enumerate()
        .map(|(edge, weight)| {
            let secant = weight.resistance.into_base()
                + weight.quad_coeff.into_base()
                    * <T as NumericElement>::abs(weight.flow_rate.into_base());
            if secant.is_finite() && secant > epsilon {
                Ok(secant)
            } else {
                Err(Error::InvalidConfiguration(format!(
                    "Edge {edge} has invalid secant resistance: {secant}"
                )))
            }
        })
        .collect()
}

/// Run JFNK on `F(y) = s ∘ (Q⁺(y) − Q(y))` starting from the stalled state.
///
/// One Picard iteration assembles with the lagged edge flows `Q`, solves for
/// the pressures `p⁺`, and refreshes the flows `Q⁺` from `p⁺`. The pressures
/// are an output, so the recovery state is the flows alone, scaled to
/// `y = s ∘ Q` by the snapshot's secant resistances `s` so that one `atol` and
/// one finite-difference step apply to every component. A root of `F` is a
/// fixed point of the loop's own map.
///
/// The closure clones `network_snapshot` per evaluation: JFNK samples
/// `F(y + ε v)` and `F(y)` independently in each Jacobian-vector product, and
/// the allocation stays on the cold recovery path.
///
/// # Errors
///
/// Returns `ConvergenceErrorKind::MaxIterationsExceeded` if JFNK did not
/// drive `‖F‖` below `tolerance` within `max_newton_iterations`.
/// `tolerance` is not modified: pass the same value as the failing Picard
/// gate so the Newton state satisfies `‖F‖ < tolerance`.
pub(super) fn jfnk_fallback<T, F>(
    assembler: &MatrixAssembler<T>,
    network_snapshot: &Network<T, F>,
    dirichlet_values: Vec<Option<T>>,
    neumann_sources: Vec<Option<T>>,
    linear_method: LinearSolverMethod,
    tolerance: T,
    fallback: &FallbackBudget,
    warm_solution: &Array1<T>,
) -> Result<RecoveredState<T>>
where
    T: CfdScalar,
    F: FluidTrait<T> + Clone,
{
    let n = network_snapshot.node_count();
    if warm_solution.shape()[0] != n {
        return Err(Error::InvalidConfiguration(format!(
            "JFNK warm-start length {} does not match network node count {n}",
            warm_solution.shape()[0]
        )));
    }
    if let Some(node) = warm_solution
        .iter()
        .position(|pressure| !<T as NumericElement>::is_finite(*pressure))
    {
        return Err(Error::InvalidConfiguration(format!(
            "JFNK warm-start pressure at node {node} is not finite"
        )));
    }
    let secant = secant_resistances(network_snapshot)?;
    let m = secant.len();

    // Pre-allocated workspace and solver reused across all F-evaluations.
    // The boundary-condition classification is constant once the outer
    // loop has assembled it; pass through without re-classifying.
    let mut workspace = SolverWorkspace::new(n);
    workspace.dirichlet_values = dirichlet_values;
    workspace.neumann_sources = neumann_sources;
    let inner_solver = LinearSystemSolver::new()
        .with_method(linear_method)
        .with_tolerance(tolerance)
        .with_max_iterations(fallback.max_linear_iterations);

    let mut picard_step = |y: &Array1<T>| -> Result<(Array1<T>, Vec<T>)> {
        let flow_rates: Vec<T> = (0..m).map(|edge| y[[edge]] / secant[edge]).collect();
        let mut net = network_snapshot.clone();
        install_flow_rates(&mut net, &flow_rates)?;
        let matrix = assembler.assemble_into(&net, &mut workspace)?;
        let mut pressures = warm_solution.clone();
        let pressures =
            inner_solver.solve_with_initial_guess(&matrix, &workspace.rhs, &mut pressures)?;
        net.update_from_solution(&pressures)?;
        let refreshed = net
            .graph
            .edge_weights()
            .map(|weight| weight.flow_rate.into_base())
            .collect();
        Ok((pressures, refreshed))
    };

    let mut warm_state = Array1::from_elem([m], T::ZERO);
    for (edge, weight) in network_snapshot.graph.edge_weights().enumerate() {
        warm_state[[edge]] = secant[edge] * weight.flow_rate.into_base();
    }

    // atol := tolerance: `‖F‖ < atol` bounds the Picard map's own step in
    // pressure units, so no relaxation of the primary gate is implied.
    let jfnk_config = JfnkConfig {
        max_newton_iterations: fallback.max_newton_iterations,
        atol: tolerance,
        rtol: tolerance,
        max_krylov_iterations: fallback.max_krylov_iterations,
        krylov_restart: fallback.max_krylov_iterations,
        inner_tol_init: <T as FloatElement>::from_f64(0.5),
        eta_min: <T as FloatElement>::from_f64(1e-4),
        eta_max: <T as FloatElement>::from_f64(0.9),
    };
    let jfnk = JfnkSolver::new(jfnk_config);
    let residual = |y: &Array1<T>| -> Result<Array1<T>> {
        let (_, refreshed) = picard_step(y)?;
        let mut f = Array1::from_elem([m], T::ZERO);
        for edge in 0..m {
            f[[edge]] = secant[edge] * refreshed[edge] - y[[edge]];
        }
        Ok(f)
    };
    let (state, convergence) = jfnk.solve_checked(residual, warm_state)?;
    if !convergence.converged {
        return Err(Error::Convergence(
            ConvergenceErrorKind::MaxIterationsExceeded {
                max: fallback.max_newton_iterations,
            },
        ));
    }
    let (pressures, _) = picard_step(&state)?;
    let flow_rates = (0..m).map(|edge| state[[edge]] / secant[edge]).collect();
    Ok(RecoveredState {
        pressures,
        flow_rates,
    })
}

#[cfg(test)]
mod tests;
