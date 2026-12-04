//! Solver-level witnesses for the bounded JFNK recovery.
//!
//! Network: inlet 100 Pa, edge A (`R = 0.2`, `k = 1`), junction, edge B
//! (`R = 0.1`, `k = 0`), outlet 0 Pa.
//!
//! # Derived: the lagged Picard map alternates slowly
//!
//! Each edge is linearized as `r = R + k |Q_prev|`. One assembly gives the
//! divider `p = 100 r_B / (r_A + r_B)` and both edges the flow
//! `Q = 100 / (r_A + r_B)`, so `Q_{m+1} = 100 / (0.3 + Q_m)` with fixed point
//! `Q* = 9.851`, `p* = Q* / 10 = 0.985` and multiplier
//! `ρ = -Q* / (0.3 + Q*) = -0.9704`: the iterates alternate and shrink by only
//! 3 % per step. The loop state is the lagged flow; the pressures are an
//! output of each step.
//!
//! # Observed, not derived
//!
//! The loop also mixes iterates (Anderson, then damping), so its decay is not
//! the undamped multiplier. At `tolerance = 1e-8`, `max_iterations = 300` the
//! pressure change norm is 3.34e-2 at iteration 136 and 7.63e-3 at iteration
//! 199: a window ratio of 4.4, below `stall_ratio = 10`, so the detector fires
//! at iteration 199 after 200 iterations. No analytic window bound is claimed.
//!
//! # Derived: what recovery must leave behind
//!
//! Recovery finds a root of `F(y) = s ∘ (Q⁺(y) - Q(y))`, the Picard step of the
//! lagged flows `Q = y / s`, so the root is a fixed point of the loop's own
//! map: `Q* = 100 / (0.3 + Q*)`. Installing the root flows with their
//! pressures lets the next iteration reproduce them, change below the
//! tolerance, and the solve ends at iteration 201. A root of the earlier
//! pressure-only residual froze the lagged flows and left them at their
//! pre-jump alternation (`ATLAS-CFDRS-JFNK-RECOVERY-110`).
//!
//! # Derived and observed: Newton steps
//!
//! `FallbackBudget::for_max_iterations(n)` gives `warmup = min(200, n - 1)`,
//! `remaining = n - warmup`, `krylov = min(50, remaining)` and
//! `newton = max(1, remaining / krylov)`: two Newton steps for `n = 300` and
//! three for `n = 350`. Newton's error recursion is quadratic, `e' = C e²`.
//! The observed residual norms at `n = 1000` are 4.02, 4.05e-2 and 4.11e-6
//! (`C ≈ 2.5e-3`), so the third step reaches `C (4.11e-6)² ≈ 4e-14`, below
//! `atol`; two steps stop at 4.11e-6, above it. The residual is the pressure
//! scaled flow mismatch `s ∘ (Q⁺ - Q)`, whose initial norm is set by the flow
//! alternation amplitude that the mixed iterates hide from the pressure change
//! norm.

use aequitas::systems::si::quantities::{
    HydraulicResistance, Pressure, QuadraticHydraulicResistance,
};
use cfd_1d::domain::network::{Edge, EdgeType, Network, NetworkBuilder};
use cfd_1d::{NetworkProblem, NetworkSolver, PrimarySolveError, SolveFailureReason, SolverConfig};
use cfd_core::error::{ConvergenceErrorKind, Error};
use cfd_core::physics::fluid::newtonian::ConstantPropertyFluid;

/// Tolerance of the stalled solve; also JFNK's `atol`.
const TOLERANCE: f64 = 1.0e-8;

/// Picard iterations run when the detector fires at iteration 199.
const STALLED_ITERATIONS: usize = 200;

fn stalling_chain() -> Network<f64, ConstantPropertyFluid<f64>> {
    let mut builder = NetworkBuilder::<f64>::new();
    let inlet = builder.add_inlet("inlet".to_string());
    let junction = builder.add_junction("junction".to_string());
    let outlet = builder.add_outlet("outlet".to_string());
    let first = builder.add_edge(
        inlet,
        junction,
        Edge::new("first".to_string(), EdgeType::Pipe),
    );
    let second = builder.add_edge(
        junction,
        outlet,
        Edge::new("second".to_string(), EdgeType::Pipe),
    );
    let graph = builder.build().expect("series graph is valid");
    let fluid = ConstantPropertyFluid::<f64>::water_20c().expect("water properties are valid");
    let mut network = Network::new(graph, fluid);
    for (edge, resistance, quadratic) in [(first, 0.2, 1.0), (second, 0.1, 0.0)] {
        let weight = network
            .graph
            .edge_weight_mut(edge)
            .expect("series edge exists");
        weight.resistance = HydraulicResistance::from_base(resistance);
        weight.quad_coeff = QuadraticHydraulicResistance::from_base(quadratic);
    }
    network.set_pressure(inlet, Pressure::from_base(100.0));
    network.set_pressure(outlet, Pressure::from_base(0.0));
    network
}

/// Solve the stalling chain, which converges in no budget used here.
fn failed_solve(max_iterations: usize, tolerance: f64) -> PrimarySolveError {
    let solver = NetworkSolver::<f64, ConstantPropertyFluid<f64>>::with_config(SolverConfig {
        tolerance,
        max_iterations,
        require_flow_convergence: true,
    });
    match solver.solve_network_with_diagnostics(&NetworkProblem::new(stalling_chain())) {
        Ok((_, diagnostics)) => panic!("the chain must not converge: {diagnostics:?}"),
        Err(error) => error,
    }
}

fn source_error(error: &PrimarySolveError) -> &Error {
    std::error::Error::source(error)
        .and_then(|source| source.downcast_ref::<Error>())
        .expect("primary solve error carries a cfd-core error source")
}

/// Outer budget with three Newton steps: warm-up 200 plus 3 x 50 Krylov.
const THREE_NEWTON_STEPS: usize = 350;

/// Outer budget with two Newton steps: warm-up 200 plus 2 x 50 Krylov.
const TWO_NEWTON_STEPS: usize = 300;

/// Fixed point `Q*` of `Q = 100 / (0.3 + Q)`, the positive root of
/// `Q^2 + 0.3 Q - 100 = 0`.
fn fixed_point_flow() -> f64 {
    (-0.3 + (0.3_f64 * 0.3 + 400.0).sqrt()) / 2.0
}

/// A converged JFNK trajectory installs the flows with the pressures, so the
/// loop ends at the next iteration on the nonlinear fixed point.
///
/// The final gate admits a pressure change of `tolerance * ||p||`, and a
/// Picard step contracts by `|rho| = Q* / (0.3 + Q*)`, so the distance to the
/// fixed point is below `tolerance * ||p|| / (1 - |rho|)`; a flow follows its
/// pressure through the `R = 0.1` edge, dividing by `0.1`.
#[test]
fn recovered_flows_and_pressures_are_the_nonlinear_fixed_point() {
    let solver = NetworkSolver::<f64, ConstantPropertyFluid<f64>>::with_config(SolverConfig {
        tolerance: TOLERANCE,
        max_iterations: THREE_NEWTON_STEPS,
        require_flow_convergence: true,
    });
    let (network, diagnostics) = solver
        .solve_network_with_diagnostics(&NetworkProblem::new(stalling_chain()))
        .expect("a converged JFNK trajectory ends the stalled solve");

    let flow = fixed_point_flow();
    let junction_pressure = flow / 10.0;
    let contraction = flow / (0.3 + flow);
    let pressure_bound = TOLERANCE * 100.0_f64.hypot(junction_pressure) / (1.0 - contraction);
    let flow_bound = pressure_bound / 0.1;

    assert!(diagnostics.fallback_used);
    assert_eq!(diagnostics.picard_iterations, STALLED_ITERATIONS + 1);
    let pressures = network.pressures();
    assert_eq!(pressures[0].into_base(), 100.0);
    assert!((pressures[1].into_base() - junction_pressure).abs() < pressure_bound);
    assert_eq!(pressures[2].into_base(), 0.0);
    for flow_rate in network.flow_rates() {
        assert!((flow_rate.into_base() - flow).abs() < flow_bound);
    }
}

/// Two Newton steps leave the residual at 4.11e-6 (observed; quadratic
/// recursion derived above), above `atol`: the solve fails at the stall
/// iteration with that budget in the typed source.
#[test]
fn two_newton_steps_do_not_reach_the_tolerance() {
    let error = failed_solve(TWO_NEWTON_STEPS, TOLERANCE);

    assert_eq!(error.reason, SolveFailureReason::MaxIterationsExceeded);
    assert!(error.diagnostics.fallback_used);
    assert_eq!(error.diagnostics.picard_iterations, STALLED_ITERATIONS);
    assert!(matches!(
        source_error(&error),
        Error::Convergence(ConvergenceErrorKind::MaxIterationsExceeded { max: 2 })
    ));
}

/// An exhausted one-step Newton budget fails the solve at the stall iteration
/// with that budget in the typed source (observed: one step does not reach
/// the `1e-13` tolerance).
#[test]
fn exhausted_jfnk_budget_fails_the_solve_at_the_stall_iteration() {
    let error = failed_solve(250, 1.0e-13);

    assert_eq!(error.reason, SolveFailureReason::MaxIterationsExceeded);
    assert!(error.diagnostics.fallback_used);
    assert_eq!(error.diagnostics.picard_iterations, STALLED_ITERATIONS);
    assert!(matches!(
        source_error(&error),
        Error::Convergence(ConvergenceErrorKind::MaxIterationsExceeded { max: 1 })
    ));
}
