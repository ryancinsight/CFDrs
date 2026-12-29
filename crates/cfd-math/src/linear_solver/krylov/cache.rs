//! Caller-owned, single-entry storage for repeated solves.
use super::{
    BiCgStab, BiCgStabWorkspace, BorrowedCsrOperator, Cg, CgWorkspace, CsrMatrix, FloatElement,
    Identity, IterativeSolverConfig, KrylovResult, KrylovWorkspace, LetoBackend, Preconditioner,
    RealField, RealScalar, SolveError, SolverKind, convergence_policy,
};
use leto::Array1;

/// Reusable scratch for one solver at a time. No matrix, right-hand side or
/// initial guess is retained. A change in dimension, recurrence or restart
/// replaces the old buffers. Drop the cache to release its high-water storage.
pub struct SolverCache<T: RealScalar + RealField> {
    entry: Option<Box<Entry<T>>>,
}

struct Entry<T: RealScalar + RealField> {
    method: SolverKind,
    len: usize,
    preconditioned: bool,
    storage: Storage<T>,
}

enum Storage<T: RealScalar + RealField> {
    Cg(CgWorkspace<LetoBackend<T>>),
    BiCgStab(BiCgStabWorkspace<LetoBackend<T>>),
    Gmres(Box<KrylovWorkspace<T>>),
}

impl<T: RealScalar + RealField> Default for SolverCache<T> {
    fn default() -> Self {
        Self::new()
    }
}

impl<T: RealScalar + RealField + FloatElement> SolverCache<T> {
    /// Start empty. Storage is allocated on the first valid solve.
    #[must_use]
    pub const fn new() -> Self {
        Self { entry: None }
    }

    /// Solve with the identity preconditioner, reusing the current workspace.
    ///
    /// # Errors
    /// Returns operator, workspace, policy or backend failures.
    pub fn solve(
        &mut self,
        method: SolverKind,
        matrix: &CsrMatrix<T>,
        rhs: &Array1<T>,
        solution: &mut Array1<T>,
        config: &IterativeSolverConfig<T>,
    ) -> KrylovResult<T> {
        self.solve_preconditioned(method, matrix, rhs, &Identity, solution, config)
    }

    /// Reuse prepared reductions while binding the current operator and preconditioner.
    /// An identity-only GMRES workspace is upgraded before using a preconditioner.
    ///
    /// # Errors
    /// Returns operator, workspace, policy or backend failures.
    pub fn solve_preconditioned<P: Preconditioner<LetoBackend<T>>>(
        &mut self,
        method: SolverKind,
        matrix: &CsrMatrix<T>,
        rhs: &Array1<T>,
        preconditioner: &P,
        solution: &mut Array1<T>,
        config: &IterativeSolverConfig<T>,
    ) -> KrylovResult<T> {
        let operator = BorrowedCsrOperator::new(matrix).map_err(SolveError::Backend)?;
        let policy = convergence_policy(config)?;
        let len = matrix.nrows();
        let backend = LetoBackend::<T>::default();
        let preconditioned =
            matches!(method, SolverKind::Gmres { .. }) && !preconditioner.is_identity();
        if self.entry.as_ref().is_some_and(|e| {
            e.len != len || e.method != method || (preconditioned && !e.preconditioned)
        }) {
            // Release the previous basis before reserving the next one.
            self.entry = None;
        }
        let entry = match &mut self.entry {
            Some(e) => e,
            slot => {
                let storage = match method {
                    SolverKind::ConjugateGradient => {
                        Storage::Cg(CgWorkspace::new(&backend, len).map_err(SolveError::Backend)?)
                    }
                    SolverKind::BiCgStab => Storage::BiCgStab(
                        BiCgStabWorkspace::new(&backend, len).map_err(SolveError::Backend)?,
                    ),
                    SolverKind::Gmres { restart } => {
                        let ws = if preconditioned {
                            KrylovWorkspace::new(restart, len)
                        } else {
                            KrylovWorkspace::new_unpreconditioned(restart, len)
                        };
                        Storage::Gmres(Box::new(ws.map_err(SolveError::Backend)?))
                    }
                };
                slot.insert(Box::new(Entry {
                    method,
                    len,
                    preconditioned,
                    storage,
                }))
            }
        };
        match &mut entry.storage {
            Storage::Cg(ws) => Cg::<LetoBackend<T>>::solve_into(
                &backend,
                &operator,
                preconditioner,
                rhs,
                solution,
                ws,
                policy,
            ),
            Storage::BiCgStab(ws) => BiCgStab::<LetoBackend<T>>::solve_into(
                &backend,
                &operator,
                preconditioner,
                rhs,
                solution,
                ws,
                policy,
            ),
            Storage::Gmres(ws) => ws.solve(&operator, preconditioner, rhs, solution, policy),
        }
    }
}
