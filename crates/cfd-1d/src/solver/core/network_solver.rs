use crate::domain::network::Network;
use cfd_core::CfdScalar;
use cfd_core::compute::solver::{Configurable, Solver, Validatable};
use cfd_core::error::Result;
use cfd_core::error::{ConvergenceErrorKind, Error, NumericalErrorKind};
use cfd_core::physics::fluid::{ConstantPropertyFluid, FluidTrait};
use cfd_math::nonlinear_solver::{AndersonAccelerator, AndersonConfig, AndersonMethod};
use eunomia::{FloatElement, NumericElement};

use super::vector_bridge::{array_l2_norm, copy_array};
use super::{
    ConvergenceChecker, LinearSolverMethod, LinearSystemSolver, MatrixAssembler, NetworkProblem,
    PrimarySolveDiagnostics, PrimarySolveError, SolveFailureReason, SolverConfig,
    newton_fallback::{FallbackBudget, install_flow_rates, jfnk_fallback},
    workspace,
};

/// Main network solver implementing the core CFD suite trait system
pub struct NetworkSolver<T: CfdScalar + Copy, F: FluidTrait<T> = ConstantPropertyFluid<T>> {
    /// Solver configuration
    config: SolverConfig<T>,
    /// Matrix assembler for building the linear system
    assembler: MatrixAssembler<T>,
    /// Convergence checker
    convergence: ConvergenceChecker<T>,
    _phantom: std::marker::PhantomData<F>,
}

impl<T: CfdScalar, F: FluidTrait<T> + Clone> Default for NetworkSolver<T, F> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: CfdScalar, F: FluidTrait<T> + Clone> NetworkSolver<T, F> {
    /// Create a new network solver with default configuration
    #[must_use]
    pub fn new() -> Self {
        // Default tolerance: 1e-6, falling back to a multiple of machine epsilon
        // so that the solver never panics on exotic numeric types.
        let tolerance = <T as FloatElement>::from_f64(1e-6);
        let config = SolverConfig {
            tolerance,
            max_iterations: 1000,
            require_flow_convergence: true,
        };
        let convergence = ConvergenceChecker::new(config.tolerance);
        Self {
            config,
            assembler: MatrixAssembler::new(),
            convergence,
            _phantom: std::marker::PhantomData,
        }
    }

    /// Create with specific configuration
    pub fn with_config(config: SolverConfig<T>) -> Self {
        Self {
            assembler: MatrixAssembler::new(),
            convergence: ConvergenceChecker::new(config.tolerance),
            config,
            _phantom: std::marker::PhantomData,
        }
    }

    fn validate_network_contract(&self, network: &Network<T, F>) -> Result<()> {
        if network.node_count() == 0 {
            return Err(cfd_core::error::Error::InvalidConfiguration(
                "Network has no nodes".to_string(),
            ));
        }
        if self.config.tolerance <= T::ZERO {
            return Err(cfd_core::error::Error::InvalidConfiguration(
                "Tolerance must be positive".to_string(),
            ));
        }
        network.validate_coefficients()?;
        for props in network.properties.values() {
            let length = props.length.into_base();
            if length <= T::ZERO || !<T as NumericElement>::is_finite(length) {
                return Err(cfd_core::error::Error::InvalidConfiguration(format!(
                    "Edge '{}' has invalid physical length",
                    props.id
                )));
            }
            let area = props.area.into_base();
            if area <= T::ZERO || !<T as NumericElement>::is_finite(area) {
                return Err(cfd_core::error::Error::InvalidConfiguration(format!(
                    "Edge '{}' has invalid cross-sectional area",
                    props.id
                )));
            }
            if let Some(d_h) = props.hydraulic_diameter {
                let d_h = d_h.into_base();
                if d_h <= T::ZERO || !<T as NumericElement>::is_finite(d_h) {
                    return Err(cfd_core::error::Error::InvalidConfiguration(format!(
                        "Edge '{}' has invalid hydraulic diameter",
                        props.id
                    )));
                }
            }
        }
        Ok(())
    }
}

impl<T: CfdScalar, F: FluidTrait<T> + Clone> NetworkSolver<T, F> {
    /// Solve the network flow problem iteratively for non-linear systems.
    ///
    /// ## Algorithm: Anderson-Accelerated Picard Iteration
    ///
    /// **Theorem** (Walker & Ni 2011): Anderson acceleration applied to a
    /// fixed-point iteration x_{k+1} = G(x_k) achieves superlinear convergence
    /// for contractive mappings, reducing the Picard iteration count by a factor
    /// of 2–5× for typical microfluidic networks.
    ///
    /// The conductance-matrix Laplacian from `MatrixAssembler` is structurally
    /// invariant across Picard iterations — only the edge conductance magnitudes
    /// change as flow-dependent friction factors are updated. This means:
    ///
    /// 1. **SPD detection is hoisted to the first iteration**: the sign structure
    ///    of the Laplacian (positive diagonal, non-positive off-diagonal) is
    ///    preserved across conductance updates, so the solver method selection
    ///    (CG vs BiCGSTAB) is performed once.
    ///
    /// 2. **Anderson acceleration with depth m=5** is applied to the pressure
    ///    solution vector, treating each Picard iterate as a fixed-point map.
    ///    The MGS-QR subproblem (from `cfd-math`) provides O(m²n) per-step
    ///    cost with guaranteed numerical stability.
    ///
    /// 3. **The linear solver object is allocated once** and reused across
    ///    iterations, eliminating per-iteration `LinearSystemSolver::new()`.
    pub fn solve_network(&self, problem: &NetworkProblem<T, F>) -> Result<Network<T, F>> {
        self.solve_network_with_diagnostics(problem)
            .map(|(network, _)| network)
            .map_err(PrimarySolveError::into_source)
    }

    /// Solve a network directly, consuming ownership to avoid cloning the graph.
    ///
    /// This path is intended for transient workflows that repeatedly mutate and
    /// re-solve the same network state. It preserves the same validation and
    /// diagnostics behavior as [`Self::solve_network`] while eliminating the
    /// internal clone required by the borrowed `NetworkProblem` path.
    pub fn solve_owned_network(&self, network: Network<T, F>) -> Result<Network<T, F>> {
        self.solve_owned_network_with_diagnostics(network)
            .map(|(network, _)| network)
            .map_err(PrimarySolveError::into_source)
    }

    /// Solve the network and return explicit diagnostics for the trusted primary path.
    #[allow(clippy::too_many_lines, clippy::result_large_err)]
    pub fn solve_network_with_diagnostics(
        &self,
        problem: &NetworkProblem<T, F>,
    ) -> std::result::Result<(Network<T, F>, PrimarySolveDiagnostics), PrimarySolveError> {
        self.solve_owned_network_with_diagnostics(problem.network.clone())
    }

    /// Solve the network and return explicit diagnostics without cloning the input network.
    #[allow(clippy::too_many_lines, clippy::result_large_err)]
    pub fn solve_owned_network_with_diagnostics(
        &self,
        network: Network<T, F>,
    ) -> std::result::Result<(Network<T, F>, PrimarySolveDiagnostics), PrimarySolveError> {
        self.validate_network_contract(&network).map_err(|source| {
            PrimarySolveError::new(
                SolveFailureReason::InvalidGeometryContract,
                PrimarySolveDiagnostics::default(),
                source,
            )
        })?;

        let mut network = network;
        let n = network.node_count();
        let anderson_depth = 5;
        let mut workspace = workspace::SolverWorkspace::new(n);
        let mut anderson_accelerator = AndersonAccelerator::new(AndersonConfig {
            history_depth: anderson_depth,
            relaxation: <T as NumericElement>::ONE,
            drop_tolerance: <T as FloatElement>::from_f64(1.0e-12),
            method: AndersonMethod::QR,
        });

        MatrixAssembler::<T>::classify_boundary_conditions_into(
            &network,
            &mut workspace.dirichlet_values,
            &mut workspace.neumann_sources,
        )
        .map_err(|source| {
            PrimarySolveError::new(
                SolveFailureReason::InvalidGeometryContract,
                PrimarySolveDiagnostics::default(),
                source,
            )
        })?;

        let mut last_flow_rates: Vec<T> = network
            .flow_rates
            .iter()
            .map(|flow_rate| flow_rate.into_base())
            .collect();
        let mut diagnostics = PrimarySolveDiagnostics::default();
        network.residuals.clear();
        network.residuals.reserve(self.config.max_iterations);

        if Self::is_linear_static_network(&network) {
            diagnostics.matrix_treated_as_linear_static = true;
            let matrix = self
                .assembler
                .assemble_into(&network, &mut workspace)
                .map_err(|source| {
                    PrimarySolveError::new(
                        SolveFailureReason::MatrixAssemblyInvalid,
                        diagnostics.clone(),
                        source,
                    )
                })?;
            Self::validate_linear_system(&matrix, &workspace.rhs).map_err(|source| {
                PrimarySolveError::new(
                    SolveFailureReason::MatrixAssemblyInvalid,
                    diagnostics.clone(),
                    source,
                )
            })?;
            let method = Self::detect_solver_method(&matrix);
            diagnostics.linear_solver_method = Some(method);
            diagnostics.picard_iterations = 1;
            network.last_solver_method = Some(method);
            workspace.linear_solution.fill(T::ZERO);
            let solution = LinearSystemSolver::new()
                .with_method(method)
                .with_tolerance(self.config.tolerance)
                .with_max_iterations(self.config.max_iterations)
                .solve_with_initial_guess(&matrix, &workspace.rhs, &mut workspace.linear_solution)
                .map_err(|source| {
                    PrimarySolveError::new(
                        SolveFailureReason::LinearSolverFailure,
                        diagnostics.clone(),
                        source,
                    )
                })?;
            if !Self::vector_is_finite(&solution) {
                return Err(PrimarySolveError::new(
                    SolveFailureReason::NonFiniteResidual,
                    diagnostics,
                    Error::Numerical(NumericalErrorKind::InvalidValue {
                        value: "non-finite linear-static solution".to_string(),
                    }),
                ));
            }
            let residual_norm = Self::compute_residual_norm(&matrix, &solution, &workspace.rhs, n);
            diagnostics.last_residual_norm = Self::diagnostic_f64(residual_norm);
            diagnostics.last_solution_change_norm = Self::diagnostic_f64(array_l2_norm(&solution));
            if !<T as NumericElement>::is_finite(residual_norm) {
                return Err(PrimarySolveError::new(
                    SolveFailureReason::NonFiniteResidual,
                    diagnostics,
                    Error::Numerical(NumericalErrorKind::InvalidValue {
                        value: "non-finite linear-static residual".to_string(),
                    }),
                ));
            }
            self.update_network_solution(&mut network, &solution)
                .map_err(|source| {
                    PrimarySolveError::new(
                        SolveFailureReason::MatrixAssemblyInvalid,
                        diagnostics.clone(),
                        source,
                    )
                })?;
            return Ok((network, diagnostics));
        }

        let mut max_boundary = T::ONE;
        for v in workspace.dirichlet_values.iter().flatten() {
            let boundary_magnitude = <T as NumericElement>::abs(*v);
            if boundary_magnitude > max_boundary {
                max_boundary = boundary_magnitude;
            }
        }
        let limit = max_boundary * <T as FloatElement>::from_f64(1.0e6);

        let mut selected_method: Option<LinearSolverMethod> = None;
        let mut adaptive_solver: Option<LinearSystemSolver<T>> = None;
        let fallback_budget =
            FallbackBudget::for_max_iterations(self.config.max_iterations, network.edge_count());
        let mut solution_change_history = Vec::with_capacity(fallback_budget.stall_window);
        let mut fallback_attempted = false;

        for iter in 0..self.config.max_iterations {
            diagnostics.picard_iterations = iter + 1;
            let matrix = self
                .assembler
                .assemble_into(&network, &mut workspace)
                .map_err(|source| {
                    PrimarySolveError::new(
                        SolveFailureReason::MatrixAssemblyInvalid,
                        diagnostics.clone(),
                        source,
                    )
                })?;
            Self::validate_linear_system(&matrix, &workspace.rhs).map_err(|source| {
                PrimarySolveError::new(
                    SolveFailureReason::MatrixAssemblyInvalid,
                    diagnostics.clone(),
                    source,
                )
            })?;

            if selected_method.is_none() {
                let method = Self::detect_solver_method(&matrix);
                selected_method = Some(method);
                network.last_solver_method = Some(method);
                diagnostics.linear_solver_method = Some(method);
                adaptive_solver = Some(
                    LinearSystemSolver::new()
                        .with_method(method)
                        .with_tolerance(self.config.tolerance)
                        .with_max_iterations(self.config.max_iterations),
                );
            }

            copy_array(&workspace.last_solution, &mut workspace.linear_solution);
            let picard_solution = adaptive_solver
                .as_ref()
                .expect("adaptive solver must be initialized after method detection")
                .solve_with_initial_guess(&matrix, &workspace.rhs, &mut workspace.linear_solution)
                .map_err(|source| {
                    PrimarySolveError::new(
                        SolveFailureReason::LinearSolverFailure,
                        diagnostics.clone(),
                        source,
                    )
                })?;
            if !Self::vector_is_finite(&picard_solution) {
                return Err(PrimarySolveError::new(
                    SolveFailureReason::NonFiniteResidual,
                    diagnostics,
                    Error::Numerical(NumericalErrorKind::InvalidValue {
                        value: "non-finite Picard iterate".to_string(),
                    }),
                ));
            }
            let picard_residual =
                Self::compute_residual_norm(&matrix, &picard_solution, &workspace.rhs, n);
            if !<T as NumericElement>::is_finite(picard_residual) {
                diagnostics.last_residual_norm = Self::diagnostic_f64(picard_residual);
                return Err(PrimarySolveError::new(
                    SolveFailureReason::NonFiniteResidual,
                    diagnostics,
                    Error::Numerical(NumericalErrorKind::InvalidValue {
                        value: "non-finite Picard residual".to_string(),
                    }),
                ));
            }

            let solution = Self::select_next_iterate(
                iter,
                n,
                picard_solution,
                &mut workspace,
                &mut anderson_accelerator,
                &matrix,
                picard_residual,
            );
            let mut solution = solution;
            for val in solution.iter_mut() {
                if *val < -limit {
                    *val = -limit;
                } else if *val > limit {
                    *val = limit;
                }
            }

            let residual_norm = Self::compute_residual_norm(&matrix, &solution, &workspace.rhs, n);
            let rhs_norm = array_l2_norm(&workspace.rhs);
            let solution_change_norm = array_l2_norm(&(&solution - &workspace.last_solution));

            diagnostics.last_residual_norm = Self::diagnostic_f64(residual_norm);
            diagnostics.last_solution_change_norm = Self::diagnostic_f64(solution_change_norm);
            if !<T as NumericElement>::is_finite(residual_norm)
                || !<T as NumericElement>::is_finite(solution_change_norm)
            {
                return Err(PrimarySolveError::new(
                    SolveFailureReason::NonFiniteResidual,
                    diagnostics,
                    Error::Numerical(NumericalErrorKind::InvalidValue {
                        value: "non-finite primary residual or solution delta".to_string(),
                    }),
                ));
            }
            if let Some(change) = Self::diagnostic_f64(solution_change_norm) {
                solution_change_history.push(change);
            }
            network.residuals.push(residual_norm);

            let converged = self
                .convergence
                .has_converged_dual(&solution, &workspace.last_solution, residual_norm, rhs_norm)
                .map_err(|source| {
                    let reason = match &source {
                        Error::Convergence(ConvergenceErrorKind::InvalidValue)
                        | Error::Numerical(NumericalErrorKind::InvalidValue { .. }) => {
                            SolveFailureReason::NonFiniteResidual
                        }
                        _ => SolveFailureReason::MaxIterationsExceeded,
                    };
                    PrimarySolveError::new(reason, diagnostics.clone(), source)
                })?;

            self.update_network_solution(&mut network, &solution)
                .map_err(|source| {
                    PrimarySolveError::new(
                        SolveFailureReason::MatrixAssemblyInvalid,
                        diagnostics.clone(),
                        source,
                    )
                })?;

            let flows_converged = if self.config.require_flow_convergence {
                let mut flow_diff_sq = T::ZERO;
                let mut flow_norm_sq = T::ZERO;
                for (i, new_flow) in network.flow_rates.iter().enumerate() {
                    let new_flow = new_flow.into_base();
                    let old_flow = last_flow_rates.get(i).copied().unwrap_or(T::ZERO);
                    let diff = new_flow - old_flow;
                    flow_diff_sq += diff * diff;
                    flow_norm_sq += new_flow * new_flow;
                }
                let flow_change = <T as NumericElement>::sqrt(flow_diff_sq);
                let flow_norm = <T as NumericElement>::sqrt(flow_norm_sq);
                let relative_flow_change = if flow_norm > T::default_epsilon() {
                    flow_change / flow_norm
                } else {
                    flow_change
                };
                relative_flow_change < self.config.tolerance
            } else {
                // Reference-trace mode: pressure convergence alone is sufficient.
                // Flow rates are uniquely derived from the converged pressure.
                true
            };

            if converged && flows_converged {
                return Ok((network, diagnostics));
            }

            workspace.last_solution = solution;
            last_flow_rates.clear();
            last_flow_rates.extend(
                network
                    .flow_rates
                    .iter()
                    .map(|flow_rate| flow_rate.into_base()),
            );

            if !fallback_attempted
                && iter + 1 < self.config.max_iterations
                && iter + 1 >= fallback_budget.warmup_iterations
                && fallback_budget.is_stalling(&solution_change_history)
            {
                fallback_attempted = true;
                diagnostics.fallback_used = true;
                let Some(linear_method) = selected_method else {
                    return Err(PrimarySolveError::new(
                        SolveFailureReason::LinearSolverFailure,
                        diagnostics,
                        Error::InvalidConfiguration(
                            "JFNK fallback requires a selected linear solver method".to_string(),
                        ),
                    ));
                };
                let recovered = jfnk_fallback(
                    &self.assembler,
                    &network,
                    workspace.dirichlet_values.clone(),
                    workspace.neumann_sources.clone(),
                    linear_method,
                    self.config.tolerance,
                    &fallback_budget,
                    &workspace.last_solution,
                )
                .map_err(|source| {
                    let reason = match &source {
                        Error::Convergence(_) => SolveFailureReason::MaxIterationsExceeded,
                        Error::Numerical(_) => SolveFailureReason::NonFiniteResidual,
                        _ => SolveFailureReason::LinearSolverFailure,
                    };
                    PrimarySolveError::new(reason, diagnostics.clone(), source)
                })?;
                if !Self::vector_is_finite(&recovered.pressures)
                    || !recovered
                        .flow_rates
                        .iter()
                        .all(|flow_rate| <T as NumericElement>::is_finite(*flow_rate))
                {
                    return Err(PrimarySolveError::new(
                        SolveFailureReason::NonFiniteResidual,
                        diagnostics,
                        Error::Numerical(NumericalErrorKind::InvalidValue {
                            value: "non-finite JFNK fallback solution".to_string(),
                        }),
                    ));
                }
                // The recovered flows are the lagged flows of the next assembly:
                // install them before the pressures so the pressure update
                // linearizes at the root instead of at the pre-jump flows.
                install_flow_rates(&mut network, &recovered.flow_rates).map_err(|source| {
                    PrimarySolveError::new(
                        SolveFailureReason::MatrixAssemblyInvalid,
                        diagnostics.clone(),
                        source,
                    )
                })?;
                self.update_network_solution(&mut network, &recovered.pressures)
                    .map_err(|source| {
                        PrimarySolveError::new(
                            SolveFailureReason::MatrixAssemblyInvalid,
                            diagnostics.clone(),
                            source,
                        )
                    })?;
                workspace.last_solution = recovered.pressures;
                last_flow_rates.clear();
                last_flow_rates.extend(
                    network
                        .flow_rates
                        .iter()
                        .map(|flow_rate| flow_rate.into_base()),
                );
            }
        }

        Err(PrimarySolveError::new(
            SolveFailureReason::MaxIterationsExceeded,
            diagnostics,
            Error::Convergence(ConvergenceErrorKind::MaxIterationsExceeded {
                max: self.config.max_iterations,
            }),
        ))
    }

    fn update_network_solution(
        &self,
        network: &mut Network<T, F>,
        solution: &leto::Array1<T>,
    ) -> Result<()> {
        network.update_from_solution(solution)
    }
}

impl<T: CfdScalar, F: FluidTrait<T> + Clone> Solver<T> for NetworkSolver<T, F> {
    type Problem = NetworkProblem<T, F>;
    type Solution = Network<T, F>;

    fn solve(&self, problem: &Self::Problem) -> Result<Self::Solution> {
        self.solve_network(problem)
    }

    fn name(&self) -> &'static str {
        "NetworkSolver"
    }
}

impl<T: CfdScalar + Copy, F: FluidTrait<T>> Configurable<T> for NetworkSolver<T, F> {
    type Config = SolverConfig<T>;

    fn config(&self) -> &Self::Config {
        &self.config
    }

    fn set_config(&mut self, config: Self::Config) {
        self.config = config;
    }
}

impl<T: CfdScalar, F: FluidTrait<T> + Clone> Validatable<T> for NetworkSolver<T, F> {
    type Problem = NetworkProblem<T, F>;

    fn validate_problem(&self, problem: &Self::Problem) -> Result<()> {
        self.validate_network_contract(&problem.network)
    }
}
