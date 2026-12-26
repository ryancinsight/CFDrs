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
//! lagged flows `Q = y / s`: a fixed point `Q* = 100 / (0.3 + Q*)` of the
//! loop's own map. Installing the root flows with their pressures lets the next
//! iteration reproduce them, so the solve ends at iteration 201. A root of the
//! earlier pressure-only residual left the lagged flows at their pre-jump
//! alternation (`ATLAS-CFDRS-JFNK-RECOVERY-110`).
//!
//! # Derived and observed: Newton steps
//!
//! The recovery state is the two edge flows, so a Newton step is charged
//! `min(50, 2) = 2` Krylov iterations (GMRES is exact within the state
//! dimension) and `FallbackBudget::for_max_iterations(n, 2)` gives
//! `newton = min(30, (n - warmup) / 2)`: two steps for `n = 204`, thirty for
//! `n = 300`. Newton's recursion is quadratic, `e' = C e²`; the observed
//! residual norms 4.02, 4.05e-2, 4.11e-6 give `C ≈ 2.5e-3`, so two steps stop
//! above `atol` and a third reaches `C (4.11e-6)² ≈ 4e-14`.
//!
//! # Observed: a converged jump can leave the primary loop short of its gate
//!
//! JFNK stops at `max(atol, rtol ‖F(y0)‖)`, a bound on the flow mismatch in
//! pressure units, while the primary gate bounds the relative pressure change.
//! On the stiff chain `k = 1000` the jump leaves a Picard step that is still
//! slowly alternating (multiplier near `-0.999`): the loop continues with the
//! fallback latched off and ends `Ok` at iteration 1617, or with the typed
//! `MaxIterationsExceeded` when the budget is shorter.

use aequitas::systems::si::quantities::{
    HydraulicResistance, Pressure, QuadraticHydraulicResistance,
};
use cfd_1d::domain::network::{Edge, Network, NetworkBuilder};
use cfd_1d::{NetworkProblem, NetworkSolver, PrimarySolveError, SolveFailureReason, SolverConfig};
use cfd_core::error::{ConvergenceErrorKind, Error};
use cfd_core::physics::fluid::newtonian::ConstantPropertyFluid;
use cfd_schematics::domain::model::EdgeKind;

/// Tolerance of the stalled solve; also JFNK's `atol`.
const TOLERANCE: f64 = 1.0e-8;

/// Picard iterations run when the detector fires at iteration 199.
const STALLED_ITERATIONS: usize = 200;

fn stalling_chain() -> Network<f64, ConstantPropertyFluid<f64>> {
    scaled_chain(100.0, 1.0)
}

fn scaled_chain(inlet_pressure: f64, quad: f64) -> Network<f64, ConstantPropertyFluid<f64>> {
    let mut builder = NetworkBuilder::<f64>::new();
    let inlet = builder.add_inlet("inlet".to_string());
    let junction = builder.add_junction("junction".to_string());
    let outlet = builder.add_outlet("outlet".to_string());
    let first = builder.add_edge(
        inlet,
        junction,
        Edge::new("first".to_string(), EdgeKind::Pipe),
    );
    let second = builder.add_edge(
        junction,
        outlet,
        Edge::new("second".to_string(), EdgeKind::Pipe),
    );
    let graph = builder.build().expect("series graph is valid");
    let fluid = ConstantPropertyFluid::<f64>::water_20c().expect("water properties are valid");
    let mut network = Network::new(graph, fluid);
    for (edge, resistance, quadratic) in [(first, 0.2, quad), (second, 0.1, 0.0)] {
        let weight = network
            .graph
            .edge_weight_mut(edge)
            .expect("series edge exists");
        weight.resistance = HydraulicResistance::from_base(resistance);
        weight.quad_coeff = QuadraticHydraulicResistance::from_base(quadratic);
    }
    network.set_pressure(inlet, Pressure::from_base(inlet_pressure));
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

/// Outer budget of the item oracle: warm-up 200, then 100 iterations.
const ORACLE_ITERATIONS: usize = 300;

/// Outer budget with two Newton steps: warm-up 200 plus 2 x 2 Krylov.
const TWO_NEWTON_STEPS: usize = 204;

/// Stiff chain: `k = 1000` makes the lagged map's multiplier about `-0.999`.
const STIFF_QUADRATIC_COEFFICIENT: f64 = 1000.0;

/// Fixed point `Q*` of `Q = 100 / (0.3 + k Q)`, the positive root of
/// `k Q^2 + 0.3 Q - 100 = 0`.
fn fixed_point_flow(quad: f64) -> f64 {
    (-0.3 + (0.3_f64 * 0.3 + 400.0 * quad).sqrt()) / (2.0 * quad)
}

/// A converged JFNK trajectory installs the flows with the pressures, so the
/// loop ends on the nonlinear fixed point (item oracle: `Ok` at tolerance
/// `1e-8`, 300 iterations).
///
/// The final gate admits a pressure change of `tolerance * ||p||` and a Picard
/// step contracts by `|rho| = Q* / (0.3 + Q*)`, so the distance to the fixed
/// point is below `tolerance * ||p|| / (1 - |rho|)`; a flow is that over `0.1`.
#[test]
fn recovered_flows_and_pressures_are_the_nonlinear_fixed_point() {
    let solver = NetworkSolver::<f64, ConstantPropertyFluid<f64>>::with_config(SolverConfig {
        tolerance: TOLERANCE,
        max_iterations: ORACLE_ITERATIONS,
        require_flow_convergence: true,
    });
    let (network, diagnostics) = solver
        .solve_network_with_diagnostics(&NetworkProblem::new(stalling_chain()))
        .expect("a converged JFNK trajectory ends the stalled solve");

    let flow = fixed_point_flow(1.0);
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

/// Solver for the stiff chain with `max_iterations` outer iterations.
fn stiff_solver(max_iterations: usize) -> NetworkSolver<f64, ConstantPropertyFluid<f64>> {
    NetworkSolver::<f64, ConstantPropertyFluid<f64>>::with_config(SolverConfig {
        tolerance: TOLERANCE,
        max_iterations,
        require_flow_convergence: true,
    })
}

/// Stiff chain: the quadratic loss coefficient is `STIFF_QUADRATIC_COEFFICIENT`.
fn stiff_problem() -> NetworkProblem<f64, ConstantPropertyFluid<f64>> {
    NetworkProblem::new(scaled_chain(100.0, STIFF_QUADRATIC_COEFFICIENT))
}

/// The fallback runs once. After a converged jump the stiff chain keeps
/// alternating slowly, so the stall window refills; re-entering recovery
/// there would end the solve within about a window of the jump, and the
/// latched loop instead runs to the budget and fails with the typed error.
#[test]
fn latched_fallback_is_not_reentered_on_a_second_stall() {
    let budget = 1_000;
    let error = stiff_solver(budget)
        .solve_network_with_diagnostics(&stiff_problem())
        .expect_err("the latched Picard crawl needs more iterations");

    assert_eq!(error.reason, SolveFailureReason::MaxIterationsExceeded);
    assert!(error.diagnostics.fallback_used);
    assert_eq!(error.diagnostics.picard_iterations, budget);
    assert!(matches!(
        source_error(&error),
        Error::Convergence(ConvergenceErrorKind::MaxIterationsExceeded { max: 1_000 })
    ));
}

/// A converged jump does not by itself satisfy the primary gate: the loop
/// continues by Picard with the fallback latched off. Given enough budget it
/// ends `Ok` on the nonlinear fixed point; the 1000-iteration budget above is
/// short of it.
///
/// The final gate admits a pressure change of `tolerance * ||p||` and a
/// Picard step contracts by `|rho| = k Q* / (0.3 + k Q*)`, so the junction
/// pressure `0.1 Q*` lies within `tolerance * ||p|| / (1 - |rho|)` of it.
#[test]
fn primary_check_after_a_converged_jump_continues_by_picard() {
    let (network, _) = stiff_solver(3_000)
        .solve_network_with_diagnostics(&stiff_problem())
        .expect("the Picard crawl converges within 3000 iterations");

    let flow = fixed_point_flow(STIFF_QUADRATIC_COEFFICIENT);
    let junction_pressure = 0.1 * flow;
    let stiffness = STIFF_QUADRATIC_COEFFICIENT * flow;
    let contraction = stiffness / (0.3 + stiffness);
    let pressure_bound = TOLERANCE * 100.0_f64.hypot(junction_pressure) / (1.0 - contraction);
    let pressures = network.pressures();
    assert_eq!(pressures[0].into_base(), 100.0);
    assert!((pressures[1].into_base() - junction_pressure).abs() < pressure_bound);
    assert_eq!(pressures[2].into_base(), 0.0);
}
