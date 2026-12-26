//! Pressure correction equation assembly and solution
//!
//! Assembles the discrete Laplacian system from the momentum-predicted velocity
//! field and dispatches to the configured linear solver.
//!
//! # Theorem (Pressure Poisson Equation — Patankar 1980)
//!
//! For incompressible flows, substituting the velocity correction into the
//! continuity constraint `∇·u = 0` yields the pressure correction equation:
//!
//! ```text
//! ∇·(d ∇p') = ∇·u*
//! ```
//!
//! where `d = Vol / a_P` is the pressure-gradient coefficient and `u*` is the
//! momentum-predicted velocity. This is a symmetric positive-definite Poisson
//! equation on the fluid domain, guaranteeing existence and uniqueness of `p'`
//! up to an additive constant (fixed by a reference-pressure cell).
//!
//! **Proof sketch**: Diagonal dominance of the momentum matrix ensures `a_P > 0`,
//! so `d > 0` everywhere. The discrete Laplacian `∇·(d ∇·)` with homogeneous
//! Neumann BCs is then SPD on the complement of the null-space spanned by the
//! constant vector. Pinning one cell removes this null-space, yielding a unique
//! solution.

use super::config::PressureLinearSolver;
use super::pressure::PressureCorrectionSolver;
use crate::grid::array2d::Array2D;
use crate::scalar;
use athena_leto::AlgebraicMultigrid;
use cfd_core::CfdScalar;
use cfd_math::linear_solver::krylov::{self, KrylovResult};
use eunomia::FloatElement;
use leto::Array1;
use leto_ops::{Scalar as LetoScalar, norm_l2};
use std::fmt::Debug;

/// Largest pressure system for which default AMG setup stays within the
/// committed validation-test runtime budget on the supported CPU path.
const AMG_SETUP_MATRIX_SIZE_LIMIT: usize = 10_000;

impl<T: CfdScalar + Copy + Debug + FloatElement + LetoScalar> PressureCorrectionSolver<T> {
    /// Dispatch a linear solve to the configured solver backend
    pub(super) fn dispatch_solve(
        &self,
        amg_cache: &mut Option<AlgebraicMultigrid<T>>,
        amg_matrix_values: &mut Option<Vec<T>>,
        matrix: &cfd_math::sparse::SparseMatrix<T>,
        rhs: &Array1<T>,
        solution: &mut Array1<T>,
    ) -> cfd_core::error::Result<()> {
        // Phase 8: Deep Optimization & AMG Caching
        //
        // Theorem — Sparse Galerkin Caching (Ruge & Stüben 1987)
        // Re-computing algebraic multigrid transfer operators (R, P) takes O(N) but with a large constant.
        // For pressure Poisson equations on fixed grid topologies, the non-zero pattern remains invariant
        // while coefficients change slowly. We exactly recompute A_c = R A_f P without graph re-coarsening.
        let matrix_values_unchanged = amg_cache.is_some()
            && amg_matrix_values
                .as_deref()
                .is_some_and(|cached| cached == matrix.values());
        let amg_setup_allowed = matrix.nrows() < AMG_SETUP_MATRIX_SIZE_LIMIT;
        if !amg_setup_allowed {
            tracing::debug!(
                matrix_size = matrix.nrows(),
                setup_limit = AMG_SETUP_MATRIX_SIZE_LIMIT,
                "Using the configured iterative solver without AMG because setup exceeds the runtime budget"
            );
        }
        if amg_setup_allowed && !matrix_values_unchanged {
            if amg_cache.is_none() {
                let config = athena_leto::AMGConfig::default();
                // Initialize the AMG preconditioner and cache it.
                if let Ok(amg) = AlgebraicMultigrid::new(matrix, config) {
                    *amg_cache = Some(amg);
                }
            } else {
                // Hot-path optimization: A_c = R A_f P. Recalculate coarse
                // matrices only when the fine-grid coefficients changed.
                amg_cache
                    .as_mut()
                    .expect("invariant: non-empty AMG cache checked above")
                    .recompute(matrix)
                    .map_err(|error| {
                        cfd_core::error::Error::Solver(format!("AMG recompute failed: {error}"))
                    })?;
            }
            if amg_cache.is_some() {
                *amg_matrix_values = Some(matrix.values().to_vec());
            }
        }

        let amg_preconditioner: Option<&AlgebraicMultigrid<T>> = amg_cache.as_ref();

        // One dispatch over the closed solver set, then one preconditioner
        // policy. The three recurrences previously repeated the same
        // solve-then-retry logic verbatim; the retry exists because an AMG
        // hierarchy built for a stale stencil can break the recurrence down,
        // and the unpreconditioned operator is still solvable.
        let solve_with = |preconditioner: Option<&AlgebraicMultigrid<T>>,
                          solution: &mut Array1<T>|
         -> KrylovResult<T> {
            match (self.solver_type, preconditioner) {
                (PressureLinearSolver::ConjugateGradient, Some(amg)) => krylov::cg_preconditioned(
                    matrix,
                    rhs,
                    amg,
                    solution,
                    &self.linear_solver_config,
                ),
                (PressureLinearSolver::ConjugateGradient, None) => {
                    krylov::cg(matrix, rhs, solution, &self.linear_solver_config)
                }
                (PressureLinearSolver::BiCGSTAB, Some(amg)) => krylov::bicgstab_preconditioned(
                    matrix,
                    rhs,
                    amg,
                    solution,
                    &self.linear_solver_config,
                ),
                (PressureLinearSolver::BiCGSTAB, None) => {
                    krylov::bicgstab(matrix, rhs, solution, &self.linear_solver_config)
                }
                (PressureLinearSolver::GMRES { restart_dim }, Some(amg)) => {
                    krylov::gmres_preconditioned(
                        matrix,
                        rhs,
                        amg,
                        solution,
                        &self.linear_solver_config,
                        restart_dim,
                    )
                }
                (PressureLinearSolver::GMRES { restart_dim }, None) => krylov::gmres(
                    matrix,
                    rhs,
                    solution,
                    &self.linear_solver_config,
                    restart_dim,
                ),
            }
        };

        let mut outcome = krylov::interpret(
            "pressure correction",
            solve_with(amg_preconditioner, solution),
        )?;
        if matches!(outcome, krylov::SolveOutcome::BrokenDown(_)) && amg_preconditioner.is_some() {
            tracing::debug!("Pressure correction broke down under AMG; retrying unpreconditioned");
            solution.fill(<T as eunomia::NumericElement>::ZERO);
            outcome = krylov::interpret("pressure correction", solve_with(None, solution))?;
        }
        match outcome {
            krylov::SolveOutcome::Converged(_) => {}
            krylov::SolveOutcome::Stalled(report) => {
                tracing::warn!(
                    solver = ?self.solver_type,
                    max_iterations = report.iterations,
                    "Pressure solve stalled; keeping last iterate as approximate solution"
                );
            }
            krylov::SolveOutcome::BrokenDown(_) => {
                tracing::warn!(
                    solver = ?self.solver_type,
                    "Pressure solve breakdown; keeping last iterate as approximate solution"
                );
            }
        }
        Ok(())
    }

    /// Solve pressure correction equation from cell-centred velocities
    ///
    /// The pressure correction equation is derived from the continuity equation:
    /// `∇²p' = ρ/Δt · ∇·u*`
    pub fn solve_pressure_correction(
        &self,
        fields: &crate::fields::SimulationFields<T>,
        dt: T,
        rho: T,
        boundary_conditions: Option<
            &std::collections::HashMap<String, cfd_core::physics::boundary::BoundaryCondition<T>>,
        >,
        _rebuild_matrix: bool,
        output_correction: &mut Array2D<T>,
    ) -> cfd_core::error::Result<()> {
        let nx = self.grid.nx;
        let ny = self.grid.ny;
        let dx = self.grid.dx;
        let dy = self.grid.dy;

        let n = (nx - 2) * (ny - 2);
        if n <= 1 {
            for i in 0..nx {
                for j in 0..ny {
                    output_correction[(i, j)] = scalar::zero::<T>();
                }
            }
            return Ok(());
        }

        let is_dirichlet = |side: &str| -> bool {
            if let Some(bcs) = boundary_conditions
                && let Some(bc) = bcs.get(side)
            {
                return matches!(
                    bc,
                    cfd_core::physics::boundary::BoundaryCondition::PressureOutlet { .. }
                        | cfd_core::physics::boundary::BoundaryCondition::PressureInlet { .. }
                        | cfd_core::physics::boundary::BoundaryCondition::CharacteristicOutlet { .. }
                );
            }
            false
        };

        let has_dirichlet = is_dirichlet("west")
            || is_dirichlet("east")
            || is_dirichlet("south")
            || is_dirichlet("north");
        let dirichlet_sides = [
            is_dirichlet("west"),
            is_dirichlet("east"),
            is_dirichlet("south"),
            is_dirichlet("north"),
        ];

        let (system_size, reference_idx) = if has_dirichlet {
            (n, None)
        } else {
            let ref_idx = (1..nx - 1)
                .flat_map(|i| (1..ny - 1).map(move |j| (i, j)))
                .enumerate()
                .find(|(_, (i, j))| fields.mask.at(*i, *j))
                .map_or(0usize, |(idx, _)| idx);
            (n - 1, Some(ref_idx))
        };

        let map_index = |idx: usize| -> Option<usize> {
            if let Some(ref_idx) = reference_idx {
                match idx.cmp(&ref_idx) {
                    std::cmp::Ordering::Equal => None,
                    std::cmp::Ordering::Less => Some(idx),
                    std::cmp::Ordering::Greater => Some(idx - 1),
                }
            } else {
                Some(idx)
            }
        };

        self.cache
            .enter(|cache| -> cfd_core::error::Result<()> {
                let rhs = match &mut cache.rhs {
                    Some(vector) if vector.shape()[0] == system_size => vector,
                    slot => slot.insert(Array1::from_elem([system_size], scalar::zero::<T>())),
                };
                rhs.fill(scalar::zero::<T>());

                let coeff = rho / dt;

                let two = <T as FloatElement>::from_f64(
                    cfd_core::physics::constants::mathematical::numeric::TWO,
                );

                let mask = fields.mask.as_slice();
                let matrix_cache_valid = cache.laplacian.is_some()
                    && cache
                        .face_matrix_mask
                        .as_deref()
                        .is_some_and(|cached| cached == mask)
                    && cache
                        .face_matrix_dirichlet
                        .is_some_and(|cached| cached == dirichlet_sides);

                if !matrix_cache_valid {
                    let builder = super::pressure::PressureSolverCache::reset_matrix_builder_mut(
                        &mut cache.matrix_builder,
                        system_size,
                        system_size,
                    );
                    let dx2_inv = scalar::one::<T>() / (dx * dx);
                    let dy2_inv = scalar::one::<T>() / (dy * dy);

                    for i in 1..nx - 1 {
                        for j in 1..ny - 1 {
                            let idx = (i - 1) * (ny - 2) + (j - 1);
                            if Some(idx) == reference_idx {
                                continue;
                            }
                            let row_idx = map_index(idx).expect("row index must exist");

                            if !fields.mask.at(i, j) {
                                builder.add_entry(row_idx, row_idx, scalar::one::<T>())?;
                                continue;
                            }

                            let mut ap = scalar::zero::<T>();

                            // West neighbour
                            if i > 1 && fields.mask.at(i - 1, j) {
                                ap += dx2_inv;
                                let ni = idx - (ny - 2);
                                if let Some(ci) = map_index(ni) {
                                    builder.add_entry(row_idx, ci, -dx2_inv)?;
                                }
                            } else if i == 1 && dirichlet_sides[0] {
                                ap += dx2_inv;
                            }
                            // East neighbour
                            if i < nx - 2 && fields.mask.at(i + 1, j) {
                                ap += dx2_inv;
                                let ni = idx + (ny - 2);
                                if let Some(ci) = map_index(ni) {
                                    builder.add_entry(row_idx, ci, -dx2_inv)?;
                                }
                            } else if i == nx - 2 && dirichlet_sides[1] {
                                ap += dx2_inv;
                            }
                            // South neighbour
                            if j > 1 && fields.mask.at(i, j - 1) {
                                ap += dy2_inv;
                                let ni = idx - 1;
                                if let Some(ci) = map_index(ni) {
                                    builder.add_entry(row_idx, ci, -dy2_inv)?;
                                }
                            } else if j == 1 && dirichlet_sides[2] {
                                ap += dy2_inv;
                            }
                            // North neighbour
                            if j < ny - 2 && fields.mask.at(i, j + 1) {
                                ap += dy2_inv;
                                let ni = idx + 1;
                                if let Some(ci) = map_index(ni) {
                                    builder.add_entry(row_idx, ci, -dy2_inv)?;
                                }
                            } else if j == ny - 2 && dirichlet_sides[3] {
                                ap += dy2_inv;
                            }

                            builder.add_entry(row_idx, row_idx, ap)?;
                        }
                    }

                    let matrix = builder.build_reuse()?;
                    cache.laplacian = Some(matrix);
                    cache.face_matrix_mask = Some(mask.to_vec());
                    cache.face_matrix_dirichlet = Some(dirichlet_sides);
                }

                for i in 1..nx - 1 {
                    for j in 1..ny - 1 {
                        let idx = (i - 1) * (ny - 2) + (j - 1);
                        if Some(idx) == reference_idx || !fields.mask.at(i, j) {
                            continue;
                        }
                        let row_idx = map_index(idx).expect("row index must exist");
                        let div_u = (fields.u.at(i + 1, j) - fields.u.at(i - 1, j)) / (two * dx)
                            + (fields.v.at(i, j + 1) - fields.v.at(i, j - 1)) / (two * dy);
                        rhs[row_idx] = -coeff * div_u;
                    }
                }

                let rhs_norm = norm_l2(&rhs.view())
                    .expect("invariant: pressure RHS Leto vector has a valid layout");
                tracing::debug!(
                    cached = matrix_cache_valid,
                    system_size,
                    rhs_norm = ?rhs_norm,
                    "Pressure Solve"
                );
                let p_correction_vec = match &mut cache.solution {
                    Some(vector) if vector.shape()[0] == system_size => vector,
                    slot => slot.insert(Array1::from_elem([system_size], scalar::zero::<T>())),
                };
                p_correction_vec.fill(scalar::zero::<T>());
                let matrix = cache
                    .laplacian
                    .as_ref()
                    .expect("invariant: pressure matrix is cached after assembly");
                self.dispatch_solve(
                    &mut cache.amg_preconditioner,
                    &mut cache.amg_matrix_values,
                    matrix,
                    rhs,
                    p_correction_vec,
                )?;

                self.scatter_correction(
                    p_correction_vec,
                    reference_idx,
                    &map_index,
                    boundary_conditions,
                    output_correction,
                )?;

                Ok(())
            })
            .map_err(|_| {
                cfd_core::error::Error::InvalidConfiguration(
                    "re-entrant pressure solver access".to_string(),
                )
            })
            .and_then(|res| res)
    }
}
