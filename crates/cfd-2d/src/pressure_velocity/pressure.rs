//! Pressure correction solver — struct definition and field corrections
//!
//! # Theorem (Pressure-Velocity Coupling — Patankar & Spalding 1972)
//!
//! For a fixed linearization of the momentum equations, solving the anchored
//! pressure-correction Poisson problem and applying the corresponding velocity
//! update enforces discrete mass conservation on each control volume to the
//! linear-solver tolerance:
//!
//! ```text
//! u = u* − (Vol / a_P) ∇p'   (velocity correction)
//! p = p  + α_p · p'           (pressure correction)
//! ```
//!
//! See the correction module for the matrix assembly and solve details.

use super::config::PressureLinearSolver;
use crate::fields::Field2D;
use crate::grid::StructuredGrid2D;
use crate::grid::array2d::Array2D;
use crate::scalar;
use athena_leto::AlgebraicMultigrid;
use cfd_core::CfdScalar;
use cfd_math::linear_solver::IterativeSolverConfig;
use cfd_math::sparse::SparseMatrixBuilder;
use eunomia::FloatElement;
use leto::{Array1, geometry::Vector2};
use std::fmt::Debug;

/// Reusable workspaces and cached linear-operator state for
/// [`PressureCorrectionSolver`], gated by a single panic-safe
/// [`melinoe::GuardedCell`].
pub(super) struct PressureSolverCache<T: CfdScalar + Copy> {
    pub(super) krylov: cfd_math::linear_solver::krylov::SolverCache<T>,
    pub(super) face_stencil: bool,
    pub(super) amg_preconditioner: Option<AlgebraicMultigrid<T>>,
    pub(super) laplacian: Option<leto_ops::CsrMatrix<T>>,
    pub(super) rhs: Option<Array1<T>>,
    pub(super) solution: Option<Array1<T>>,
    pub(super) matrix_builder: Option<SparseMatrixBuilder<T>>,
    pub(super) face_matrix_mask: Option<Vec<bool>>,
    pub(super) face_matrix_dirichlet: Option<[bool; 4]>,
}

impl<T: CfdScalar + Copy> Default for PressureSolverCache<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: CfdScalar + Copy> PressureSolverCache<T> {
    pub(super) const fn new() -> Self {
        Self {
            krylov: cfd_math::linear_solver::krylov::SolverCache::new(),
            face_stencil: false,
            amg_preconditioner: None,
            laplacian: None,
            rhs: None,
            solution: None,
            matrix_builder: None,
            face_matrix_mask: None,
            face_matrix_dirichlet: None,
        }
    }

    pub(super) fn reset_matrix_builder_mut(
        slot: &mut Option<SparseMatrixBuilder<T>>,
        rows: usize,
        cols: usize,
    ) -> &mut SparseMatrixBuilder<T> {
        let builder = slot.get_or_insert_with(|| SparseMatrixBuilder::new(rows, cols));
        builder.reset(rows, cols);
        builder
    }
}

/// Pressure correction solver supporting multiple linear solver backends
pub struct PressureCorrectionSolver<T: CfdScalar + Copy> {
    pub(super) grid: StructuredGrid2D<T>,
    pub(super) solver_type: PressureLinearSolver,
    /// Linear solver configuration.
    ///
    /// Athena solvers are stateless markers with caller-owned workspaces, so
    /// the three stored solver objects collapse to the configuration they all
    /// carried; `solver_type` still selects the recurrence.
    pub(super) linear_solver_config: IterativeSolverConfig<T>,
    pub(super) cache: melinoe::GuardedCell<PressureSolverCache<T>>,
}

impl<T: CfdScalar + Copy + Debug + FloatElement> PressureCorrectionSolver<T> {
    /// Create new pressure correction solver with specified linear solver
    ///
    /// ## Recommended Solver Selection
    ///
    /// - **GMRES**: Industry standard for SIMPLE/PISO (default).
    ///   Reference: Saad (2003), Patankar (1980).
    /// - **BiCGSTAB**: Good alternative for non-symmetric systems.
    /// - **CG**: Only for symmetric systems.
    pub fn new(
        grid: StructuredGrid2D<T>,
        solver_type: PressureLinearSolver,
    ) -> cfd_core::error::Result<Self> {
        let linear_solver_config = IterativeSolverConfig::new(<T as FloatElement>::from_f64(1e-3))
            .with_max_iterations(200);

        Ok(Self {
            grid,
            solver_type,
            linear_solver_config,
            cache: melinoe::GuardedCell::new(PressureSolverCache::new()),
        })
    }

    /// Correct velocity field using pressure correction gradient
    pub fn correct_velocity(
        &self,
        u_star: &mut Array2D<Vector2<T>>,
        p_correction: &Array2D<T>,
        ap_u: &Field2D<T>,
        ap_v: &Field2D<T>,
        _rho: T,
        alpha: T,
        fields: &crate::fields::SimulationFields<T>,
    ) {
        let nx = self.grid.nx;
        let ny = self.grid.ny;
        let dx = self.grid.dx;
        let dy = self.grid.dy;
        let volume = dx * dy;
        let two =
            <T as FloatElement>::from_f64(cfd_core::physics::constants::mathematical::numeric::TWO);

        for i in 1..nx - 1 {
            for j in 1..ny - 1 {
                if !fields.mask.at(i, j) {
                    u_star[(i, j)][0] = scalar::zero::<T>();
                    u_star[(i, j)][1] = scalar::zero::<T>();
                    continue;
                }

                let left_fluid = fields.mask.at(i - 1, j);
                let right_fluid = fields.mask.at(i + 1, j);
                let dp_dx = if left_fluid && right_fluid {
                    (p_correction[(i + 1, j)] - p_correction[(i - 1, j)]) / (two * dx)
                } else if right_fluid {
                    (p_correction[(i + 1, j)] - p_correction[(i, j)]) / (two * dx)
                } else if left_fluid {
                    (p_correction[(i, j)] - p_correction[(i - 1, j)]) / (two * dx)
                } else {
                    scalar::zero::<T>()
                };

                let south_fluid = fields.mask.at(i, j - 1);
                let north_fluid = fields.mask.at(i, j + 1);
                let dp_dy = if south_fluid && north_fluid {
                    (p_correction[(i, j + 1)] - p_correction[(i, j - 1)]) / (two * dy)
                } else if north_fluid {
                    (p_correction[(i, j + 1)] - p_correction[(i, j)]) / (two * dy)
                } else if south_fluid {
                    (p_correction[(i, j)] - p_correction[(i, j - 1)]) / (two * dy)
                } else {
                    scalar::zero::<T>()
                };

                let factor_u = volume / ap_u.at(i, j);
                let factor_v = volume / ap_v.at(i, j);

                u_star[(i, j)][0] -= alpha * factor_u * dp_dx;
                u_star[(i, j)][1] -= alpha * factor_v * dp_dy;
            }
        }
    }

    /// Correct pressure field with under-relaxation
    pub fn correct_pressure(&self, p: &mut Array2D<T>, p_correction: &Array2D<T>, alpha: T) {
        let nx = self.grid.nx;
        let ny = self.grid.ny;
        for i in 0..nx {
            for j in 0..ny {
                p[(i, j)] += alpha * p_correction[(i, j)];
            }
        }
    }
}
