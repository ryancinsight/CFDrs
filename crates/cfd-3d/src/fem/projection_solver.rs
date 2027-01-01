//! # Pressure Projection Solver for Incompressible Flow
//!
//! Implements Chorin's projection method (also known as fractional step method)
//! for solving incompressible Navier-Stokes equations. This method decouples
//! the velocity and pressure, avoiding the ill-conditioned saddle-point system.
//!
//! # Theorem — Chorin Projection (Chorin 1968)
//!
//! Any vector field $\mathbf{u}^*$ can be decomposed as
//!
//! ```text
//! u* = u + (Δt/ρ) ∇p
//! ```
//!
//! where $\nabla \cdot \mathbf{u} = 0$ (Helmholtz–Hodge decomposition).
//! Taking the divergence yields a Poisson equation for pressure:
//!
//! ```text
//! ∇²p = (ρ/Δt) ∇·u*
//! ```
//!
//! The corrected divergence-free velocity is then $\mathbf{u}^{n+1} = \mathbf{u}^*
//! - (\Delta t / \rho) \nabla p$.
//!
//! **Theorem (Splitting Error).** The projection method introduces a temporal
//! splitting error of $O(\Delta t)$ in the $L^2$ pressure norm. The velocity
//! convergence is first-order in time and optimal in space (matching the FE
//! interpolation order).
//!
//! **Proof sketch.** See Guermond, Minev & Shen (2006), Theorem 3.1.
//!
//! # Algorithm
//!
//! For each time step:
//! 1. **Momentum Prediction**: Solve for intermediate velocity without pressure:
//!    ```text
//!    μ∇²u* - u·∇u* = f  (with BCs)
//!    ```
//!
//! 2. **Pressure Poisson**: Enforce incompressibility by solving for pressure:
//!    ```text
//!    ∇²p = ρ∇·u* / Δt
//!    ```
//!
//! 3. **Velocity Correction**: Update velocity to be divergence-free:
//!    ```text
//!    u^(n+1) = u* - Δt/ρ ∇p
//!    ```
//!
//! # References
//!
//! 1. Chorin, A. J. (1968): "Numerical solution of the Navier-Stokes equations"
//! 2. Temam, R. (1969): foundational convergence analysis for numerical Navier-Stokes schemes.
//! 3. Guermond, Minev & Shen (2006): "An overview of projection methods"
//!
//! # Generalised-Newtonian Extension
//!
//! When `problem.element_viscosities` is populated (e.g. from a Picard
//! iteration over a Carreau-Yasuda model), the momentum prediction step
//! uses per-element viscosity $\mu_e$ instead of `problem.fluid.viscosity`.
//! This extends the Chorin projection to non-Newtonian fluids
//! (Guermond et al., 2006, §5.3). The Poisson pressure step and velocity
//! correction are viscosity-independent and require no modification.

use cfd_core::error::{Error, Result};
use cfd_core::physics::boundary::BoundaryCondition;
use cfd_math::linear_solver::krylov;
use cfd_math::sparse::SparseMatrixBuilder;
use eunomia::{FloatElement, NumericElement};
use leto::{Array1, Vector3};
use leto_ops::CsrMatrix;
use std::collections::HashSet;

use crate::fem::leto_bridge::build_with_vector_rhs;
use crate::fem::mesh_utils::compute_mesh_scale;
use crate::fem::quadrature::TetrahedronQuadrature;
use crate::fem::shape_functions::LagrangeTet10;
use crate::fem::solver::extract_vertex_indices;
use crate::fem::{FemConfig, StokesFlowProblem, StokesFlowSolution};
use crate::linalg::{
    array1_len, array2_column3, matrix3_determinant, matrix3_from_columns, matrix3_try_inverse,
    matrix3x4_column, reference_tet_gradients, vector3_from_indexed,
};
use crate::scalar;
use cfd_core::CfdScalar;

/// Pressure projection solver for incompressible Stokes/Navier-Stokes equations
pub struct ProjectionSolver<T: CfdScalar + cfd_mesh::domain::core::Scalar> {
    _config: FemConfig<T>,
    /// Time step for transient simulations
    dt: T,
    /// Cached momentum matrix builder to avoid reallocation
    momentum_builder: Option<SparseMatrixBuilder<T>>,
    /// Cached momentum RHS vector
    momentum_rhs: Option<Array1<T>>,
    /// Cached pressure matrix builder
    pressure_builder: Option<SparseMatrixBuilder<T>>,
    /// Cached pressure RHS vector
    pressure_rhs: Option<Array1<T>>,
}

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar + FloatElement> ProjectionSolver<T> {
    /// Create new projection solver with default time step.
    ///
    /// The default `dt = 1e-3` is finite and positive, so no validation
    /// error is possible at construction time.
    #[must_use]
    pub fn new(config: FemConfig<T>) -> Self {
        Self {
            _config: config,
            dt: <T as FloatElement>::from_f64(0.001),
            momentum_builder: None,
            momentum_rhs: None,
            pressure_builder: None,
            pressure_rhs: None,
        }
    }

    /// Create projection solver with the specified time step.
    ///
    /// # Panics
    /// Panics if `dt` is non-finite or non-positive (see [`Self::try_with_timestep`]).
    #[must_use]
    pub fn with_timestep(config: FemConfig<T>, dt: T) -> Self {
        Self::try_with_timestep(config, dt).unwrap_or_else(|error| {
            panic!("ProjectionSolver::with_timestep called with invalid dt: {error}");
        })
    }

    /// Create projection solver with the specified time step, validating
    /// `dt`.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `dt` is non-finite or
    /// non-positive — Chorin's projection divides by `dt` (lines 399, 473,
    /// 567 in this file), so a degenerate time step silently produces
    /// `inf`/`NaN` mass coefficients and a divergent projection.
    pub fn try_with_timestep(config: FemConfig<T>, dt: T) -> Result<Self> {
        if !<T as NumericElement>::is_finite(dt) || dt <= <T as NumericElement>::ZERO {
            return Err(Error::InvalidConfiguration(format!(
                "ProjectionSolver::try_with_timestep: dt must be finite and positive, got {dt:?}"
            )));
        }
        Ok(Self {
            _config: config,
            dt,
            momentum_builder: None,
            momentum_rhs: None,
            pressure_builder: None,
            pressure_rhs: None,
        })
    }

    /// Solve using projection method
    pub fn solve(
        &mut self,
        problem: &StokesFlowProblem<T>,
        previous_solution: Option<&StokesFlowSolution<T>>,
    ) -> Result<StokesFlowSolution<T>> {
        tracing::debug!(dt = ?self.dt, "Starting Chorin's projection method");

        let n_nodes = problem.mesh.vertex_count();
        let n_corner_nodes = problem.n_corner_nodes;
        let n_velocity_dof = n_nodes * 3;

        // Step 1: Momentum prediction (solve for u*)
        tracing::debug!("Projection step 1: momentum prediction");
        let (momentum_matrix, momentum_rhs) = self.assemble_momentum_system(problem)?;

        let mut u_star = if let Some(sol) = previous_solution {
            sol.velocity.to_array()
        } else {
            Array1::zeros([n_velocity_dof])
        };

        // Use GMRES for momentum (non-symmetric due to convection)
        let gmres_config = cfd_math::linear_solver::IterativeSolverConfig {
            max_iterations: 10000,
            tolerance: <T as FloatElement>::from_f64(1e-10),
            ..cfd_math::linear_solver::IterativeSolverConfig::default()
        };

        let momentum_report = krylov::converged_or_none(
            "projection momentum",
            krylov::gmres(
                &momentum_matrix,
                &momentum_rhs,
                &mut u_star,
                &gmres_config,
                100,
            ),
        );
        let (momentum_iterations, momentum_residual) = momentum_report
            .map(|r| (r.iterations, r.final_residual_norm))
            .ok_or_else(|| Error::Solver("Momentum solve failed to converge".to_string()))?;

        tracing::debug!(
            iter = momentum_iterations,
            residual = ?momentum_residual,
            "Momentum solve converged"
        );

        // Step 2: Pressure Poisson equation
        tracing::debug!("Projection step 2: pressure Poisson equation");
        let (pressure_matrix, pressure_rhs) = self.assemble_pressure_poisson(problem, &u_star)?;

        let mut pressure = if let Some(sol) = previous_solution {
            sol.pressure.to_array()
        } else {
            Array1::zeros([n_corner_nodes])
        };

        // Use Conjugate Gradient for pressure (symmetric positive definite after pinning)
        let pressure_report = krylov::converged_or_none(
            "projection pressure",
            krylov::cg(
                &pressure_matrix,
                &pressure_rhs,
                &mut pressure,
                &gmres_config,
            ),
        );
        let (pressure_iterations, pressure_residual) = pressure_report
            .map(|r| (r.iterations, r.final_residual_norm))
            .ok_or_else(|| Error::Solver("Pressure solve failed to converge".to_string()))?;

        tracing::debug!(
            iter = pressure_iterations,
            residual = ?pressure_residual,
            "Pressure solve converged"
        );

        // Step 3: Velocity correction (project onto divergence-free space)
        tracing::debug!("Projection step 3: velocity correction");
        let velocity = self.correct_velocity(problem, &u_star, &pressure)?;

        // Compute divergence for verification
        let max_div = self.compute_max_divergence(problem, &velocity)?;
        tracing::debug!(max_div = ?max_div, "Max divergence after correction");

        tracing::debug!("Projection method complete");

        Ok(StokesFlowSolution::new_with_corners(
            velocity,
            pressure,
            n_nodes,
            n_corner_nodes,
        ))
    }

    /// Assemble momentum system: (ρ/Δt)u* + μ∇²u - ρ(u·∇)u* = f + (ρ/Δt)u^n (without pressure gradient)
    fn assemble_momentum_system(
        &mut self,
        problem: &StokesFlowProblem<T>,
    ) -> Result<(CsrMatrix<T>, Array1<T>)> {
        let n_nodes = problem.mesh.vertex_count();
        let n_velocity_dof = n_nodes * 3;

        if self
            .momentum_builder
            .as_ref()
            .is_none_or(|b| b.num_rows() != n_velocity_dof)
        {
            self.momentum_builder = Some(SparseMatrixBuilder::new(n_velocity_dof, n_velocity_dof));
        } else {
            self.momentum_builder
                .as_mut()
                .expect("checked Some above")
                .clear();
        }

        if self
            .momentum_rhs
            .as_ref()
            .is_none_or(|r| array1_len(r) != n_velocity_dof)
        {
            self.momentum_rhs = Some(Array1::zeros([n_velocity_dof]));
        } else {
            self.momentum_rhs
                .as_mut()
                .expect("checked Some above")
                .fill(scalar::zero::<T>());
        }

        let mut builder = self
            .momentum_builder
            .take()
            .expect("momentum_builder initialized above");
        let mut rhs_out = self
            .momentum_rhs
            .take()
            .expect("momentum_rhs initialized above");

        let vertex_positions: Vec<Vector3<T>> = problem
            .mesh
            .vertices
            .iter()
            .map(|v| vector3_from_indexed(v.1.position.coords()))
            .collect();

        tracing::debug!(
            n_cells = problem.mesh.cells.len(),
            "Assembling momentum matrix"
        );

        // Assemble viscous + transient terms (no pressure gradient)
        for (i, cell) in problem.mesh.cells.iter().enumerate() {
            let viscosity = problem
                .element_viscosities
                .as_ref()
                .map_or(problem.fluid.viscosity.into_base(), |v| v[i]);
            let idxs = extract_vertex_indices(cell, &problem.mesh, problem.n_corner_nodes)?;
            let positions: Vec<Vector3<T>> =
                idxs.iter().map(|&idx| vertex_positions[idx]).collect();

            self.assemble_element_momentum(
                &mut builder,
                &mut rhs_out,
                &idxs,
                &positions,
                viscosity,
                problem.fluid.density.into_base(),
                n_nodes,
            )?;
        }

        // Apply boundary conditions
        self.apply_velocity_boundary_conditions(&mut builder, &mut rhs_out, problem)?;
        let (matrix, rhs_out) = build_with_vector_rhs(builder, rhs_out, "projection momentum RHS")?;

        Ok((matrix, rhs_out))
    }

    /// Assemble pressure Poisson equation: ∇²p = (ρ/Δt)∇·u*
    fn assemble_pressure_poisson(
        &mut self,
        problem: &StokesFlowProblem<T>,
        u_star: &Array1<T>,
    ) -> Result<(CsrMatrix<T>, Array1<T>)> {
        let n_corner_nodes = problem.n_corner_nodes;

        if self
            .pressure_builder
            .as_ref()
            .is_none_or(|b| b.num_rows() != n_corner_nodes)
        {
            self.pressure_builder = Some(SparseMatrixBuilder::new(n_corner_nodes, n_corner_nodes));
        } else {
            self.pressure_builder
                .as_mut()
                .expect("checked Some above")
                .clear();
        }

        if self
            .pressure_rhs
            .as_ref()
            .is_none_or(|r| array1_len(r) != n_corner_nodes)
        {
            self.pressure_rhs = Some(Array1::zeros([n_corner_nodes]));
        } else {
            self.pressure_rhs
                .as_mut()
                .expect("checked Some above")
                .fill(scalar::zero::<T>());
        }

        let mut builder = self
            .pressure_builder
            .take()
            .expect("pressure_builder initialized above");
        let mut rhs_out = self
            .pressure_rhs
            .take()
            .expect("pressure_rhs initialized above");

        let vertex_positions: Vec<Vector3<T>> = problem
            .mesh
            .vertices
            .iter()
            .map(|v| vector3_from_indexed(v.1.position.coords()))
            .collect();

        tracing::debug!("Assembling pressure Poisson matrix");

        // Assemble Laplacian for pressure using P1 elements
        for cell in &problem.mesh.cells {
            let idxs = extract_vertex_indices(cell, &problem.mesh, problem.n_corner_nodes)?;
            let positions: Vec<Vector3<T>> =
                idxs.iter().map(|&idx| vertex_positions[idx]).collect();

            // Pressure uses only corner nodes (P1 elements)
            let corner_idxs: Vec<usize> = idxs.iter().take(4).copied().collect();

            self.assemble_element_pressure_laplacian(
                &mut builder,
                &mut rhs_out,
                &corner_idxs,
                &positions,
                problem.fluid.density.into_base(),
                u_star,
            )?;
        }

        // Pin one pressure DOF to remove null space
        self.pin_pressure_reference(&mut builder, &mut rhs_out)?;
        let (matrix, rhs_out) = build_with_vector_rhs(builder, rhs_out, "projection pressure RHS")?;

        Ok((matrix, rhs_out))
    }

    /// Correct velocity to enforce incompressibility: u = u* - (Δt/ρ) ∇p
    fn correct_velocity(
        &self,
        problem: &StokesFlowProblem<T>,
        u_star: &Array1<T>,
        pressure: &Array1<T>,
    ) -> Result<Array1<T>> {
        let vertex_positions: Vec<Vector3<T>> = problem
            .mesh
            .vertices
            .iter()
            .map(|v| vector3_from_indexed(v.1.position.coords()))
            .collect();

        let mut velocity = u_star.clone();
        let dt_over_rho = self.dt / problem.fluid.density.into_base();

        // For each element, compute pressure gradient and correct velocity
        for cell in &problem.mesh.cells {
            let idxs = extract_vertex_indices(cell, &problem.mesh, problem.n_corner_nodes)?;
            let positions: Vec<Vector3<T>> =
                idxs.iter().map(|&idx| vertex_positions[idx]).collect();

            let corner_idxs: Vec<usize> = idxs.iter().take(4).copied().collect();

            // Get pressure gradient at element center (constant for P1 elements)
            let pressure_grad =
                self.compute_pressure_gradient(&corner_idxs, &positions, pressure)?;

            // Correct velocities at all nodes of the element
            for &node_idx in &idxs {
                for d in 0..3 {
                    let vel_idx = node_idx * 3 + d;
                    velocity[vel_idx] -= dt_over_rho * pressure_grad[d];
                }
            }
        }

        // Re-apply velocity boundary conditions after correction
        self.apply_velocity_correction_bcs(problem, &mut velocity)?;

        Ok(velocity)
    }

    /// Assemble element contribution to momentum matrix (viscous + mass terms)
    ///
    /// For the momentum prediction step:
    /// (ρ/Δt) ∫ N_i N_j dV + μ ∫ ∇N_i · ∇N_j dV
    fn assemble_element_momentum(
        &self,
        builder: &mut SparseMatrixBuilder<T>,
        _rhs: &mut Array1<T>,
        indices: &[usize],
        positions: &[Vector3<T>],
        viscosity: T,
        density: T,
        n_nodes: usize,
    ) -> Result<()> {
        // Use quadrature for accurate integration
        let quad = TetrahedronQuadrature::keast_degree_3();

        // Compute element Jacobian transformation
        let v0 = positions[0];
        let v1 = positions[1];
        let v2 = positions[2];
        let v3 = positions[3];

        let j_mat = matrix3_from_columns(v1 - v0, v2 - v0, v3 - v0);
        let det_j = matrix3_determinant(&j_mat);
        let abs_det = NumericElement::abs(det_j);

        if abs_det < <T as FloatElement>::from_f64(1e-20) {
            return Err(Error::Solver(
                "Near-zero element volume in momentum assembly".to_string(),
            ));
        }

        let j_inv_t = matrix3_try_inverse(&j_mat)
            .ok_or_else(|| Error::Solver("Singular Jacobian in momentum assembly".to_string()))?
            .transpose();

        // P1 gradients in reference space
        let grad_ref_p1 = reference_tet_gradients();

        // Transform to physical space
        let p1_gradients_phys = j_inv_t * grad_ref_p1;
        let shape = LagrangeTet10::new(p1_gradients_phys);

        let v_offset = n_nodes;
        let mass_coeff = density / self.dt;

        // Integrate using quadrature
        for (qp, &qw) in quad.points().iter().zip(quad.weights().iter()) {
            let weight = qw * abs_det;
            let l = [scalar::one::<T>() - qp.x - qp.y - qp.z, qp.x, qp.y, qp.z];

            // P2 shape function values and gradients
            let n_p2 = shape.values(&l);
            let grad_p2 = shape.gradients(&l);

            // Assemble for each velocity component
            for d in 0..3 {
                for i in 0..indices.len().min(10) {
                    let gi = indices[i];
                    let dof_i = gi + d * v_offset;
                    let grad_i = array2_column3(&grad_p2, i);

                    for j in 0..indices.len().min(10) {
                        let gj = indices[j];
                        let dof_j = gj + d * v_offset;
                        let grad_j = array2_column3(&grad_p2, j);

                        // Mass matrix term: (ρ/Δt) N_i N_j
                        let mass_term = mass_coeff * n_p2[i] * n_p2[j] * weight;

                        // Viscous term: μ ∇N_i · ∇N_j
                        let visc_term = viscosity * grad_i.dot(grad_j) * weight;

                        builder.add_entry(dof_i, dof_j, mass_term + visc_term)?;
                    }
                }
            }
        }

        Ok(())
    }

    /// Assemble element Laplacian for pressure Poisson equation
    ///
    /// ∫ ∇N_i · ∇N_j dV for pressure (P1 elements)
    /// RHS: (ρ/Δt) ∫ N_i ∇·u* dV
    fn assemble_element_pressure_laplacian(
        &self,
        builder: &mut SparseMatrixBuilder<T>,
        rhs: &mut Array1<T>,
        corner_indices: &[usize],
        positions: &[Vector3<T>],
        density: T,
        u_star: &Array1<T>,
    ) -> Result<()> {
        // Compute element volume
        let v0 = positions[0];
        let v1 = positions[1];
        let v2 = positions[2];
        let v3 = positions[3];

        let j_mat = matrix3_from_columns(v1 - v0, v2 - v0, v3 - v0);
        let det_j = matrix3_determinant(&j_mat);
        let abs_det = NumericElement::abs(det_j);

        if abs_det < <T as FloatElement>::from_f64(1e-20) {
            return Err(Error::Solver(
                "Near-zero element volume in pressure assembly".to_string(),
            ));
        }

        let j_inv_t = matrix3_try_inverse(&j_mat)
            .ok_or_else(|| Error::Solver("Singular Jacobian in pressure assembly".to_string()))?
            .transpose();

        // P1 gradients in reference space
        let grad_ref_p1 = reference_tet_gradients();

        // Transform to physical space (constant for P1)
        let grad_p1_phys = j_inv_t * grad_ref_p1;

        // For P1 elements, the Laplacian matrix is constant over the element
        // K_ij = ∫ ∇N_i · ∇N_j dV = (∇N_i · ∇N_j) * V/4
        // Using exact integration for linear elements
        let vol = abs_det / <T as FloatElement>::from_f64(6.0);

        for i in 0..4 {
            let grad_i = matrix3x4_column(&grad_p1_phys, i);
            for j in 0..4 {
                let grad_j = matrix3x4_column(&grad_p1_phys, j);
                let laplacian_term = grad_i.dot(grad_j) * vol;
                builder.add_entry(corner_indices[i], corner_indices[j], laplacian_term)?;
            }
        }

        // RHS: (ρ/Δt) ∫ N_i ∇·u* dV
        // For P1, N_i is linear, so we use quadrature
        let quad = TetrahedronQuadrature::keast_degree_3();
        let rho_over_dt = density / self.dt;

        for (qp, &qw) in quad.points().iter().zip(quad.weights().iter()) {
            let weight = qw * abs_det;
            let l = [scalar::one::<T>() - qp.x - qp.y - qp.z, qp.x, qp.y, qp.z];

            // Compute divergence of u* at this quadrature point
            let div_u =
                self.compute_divergence_at_quad_point(corner_indices, &grad_p1_phys, u_star);

            for i in 0..4 {
                rhs[corner_indices[i]] += rho_over_dt * l[i] * div_u * weight;
            }
        }

        Ok(())
    }

    /// Compute divergence at a quadrature point using velocity gradient
    fn compute_divergence_at_quad_point(
        &self,
        corner_indices: &[usize],
        grad_p1_phys: &crate::linalg::Matrix3x4<T>,
        velocity: &Array1<T>,
    ) -> T {
        let mut div = scalar::zero::<T>();

        // ∇·u = Σ (∂u_x/∂x + ∂u_y/∂y + ∂u_z/∂z)
        // For P1 interpolation: u = Σ N_i u_i
        // ∇u = Σ u_i ⊗ ∇N_i
        // ∇·u = Σ u_i · ∇N_i (sum over components)

        for (i, &node_idx) in corner_indices.iter().enumerate() {
            let grad_n = matrix3x4_column(grad_p1_phys, i);

            // Get velocity at this node
            let u_x = velocity[node_idx * 3];
            let u_y = velocity[node_idx * 3 + 1];
            let u_z = velocity[node_idx * 3 + 2];

            // Contribution to divergence: u · ∇N = u_x * ∂N/∂x + u_y * ∂N/∂y + u_z * ∂N/∂z
            // But we need ∂u_x/∂x + ∂u_y/∂y + ∂u_z/∂z
            // = Σ u_x_i * ∂N_i/∂x + Σ u_y_i * ∂N_i/∂y + Σ u_z_i * ∂N_i/∂z
            div += u_x * grad_n.x + u_y * grad_n.y + u_z * grad_n.z;
        }

        div
    }

    /// Compute pressure gradient from nodal pressures (P1 elements)
    ///
    /// For P1 elements, pressure gradient is constant within element:
    /// ∇p = Σ p_i ∇N_i
    fn compute_pressure_gradient(
        &self,
        corner_indices: &[usize],
        positions: &[Vector3<T>],
        pressure: &Array1<T>,
    ) -> Result<Vector3<T>> {
        let v0 = positions[0];
        let v1 = positions[1];
        let v2 = positions[2];
        let v3 = positions[3];

        let j_mat = matrix3_from_columns(v1 - v0, v2 - v0, v3 - v0);
        let j_inv_t = matrix3_try_inverse(&j_mat)
            .ok_or_else(|| Error::Solver("Singular Jacobian in pressure gradient".to_string()))?
            .transpose();

        // P1 gradients in reference space
        let grad_ref_p1 = reference_tet_gradients();

        let grad_p1_phys = j_inv_t * grad_ref_p1;

        // ∇p = Σ p_i ∇N_i
        let mut grad_p = Vector3::zeros();

        for (i, &node_idx) in corner_indices.iter().enumerate() {
            if node_idx < array1_len(pressure) {
                let p_i = pressure[node_idx];
                let grad_n = matrix3x4_column(&grad_p1_phys, i);
                grad_p += grad_n * p_i;
            }
        }

        Ok(grad_p)
    }

    /// Apply velocity boundary conditions to the momentum system
    fn apply_velocity_boundary_conditions(
        &self,
        builder: &mut SparseMatrixBuilder<T>,
        rhs: &mut Array1<T>,
        problem: &StokesFlowProblem<T>,
    ) -> Result<()> {
        let n_nodes = problem.mesh.vertex_count();
        let v_offset = n_nodes;

        // Compute mesh scale for diagonal scaling
        let mesh_scale = compute_mesh_scale(&problem.mesh);
        let diag_scale = problem.fluid.viscosity.into_base() * mesh_scale;

        let mut applied_bcs = HashSet::new();

        let mut sorted_bcs: Vec<_> = problem.boundary_conditions.iter().collect();
        sorted_bcs.sort_unstable_by_key(|entry| *entry.0);

        for (node_idx, bc) in sorted_bcs {
            let node_idx = *node_idx;
            match bc {
                BoundaryCondition::VelocityInlet { velocity } => {
                    for d in 0..3 {
                        let dof = node_idx + d * v_offset;
                        if !applied_bcs.contains(&dof) {
                            builder.set_dirichlet_row(dof, diag_scale, velocity[d]);
                            rhs[dof] = velocity[d] * diag_scale;
                            applied_bcs.insert(dof);
                        }
                    }
                }
                BoundaryCondition::Wall { .. } => {
                    for d in 0..3 {
                        let dof = node_idx + d * v_offset;
                        if !applied_bcs.contains(&dof) {
                            builder.set_dirichlet_row(dof, diag_scale, scalar::zero::<T>());
                            rhs[dof] = scalar::zero::<T>();
                            applied_bcs.insert(dof);
                        }
                    }
                }
                BoundaryCondition::Dirichlet {
                    value,
                    component_values,
                } => {
                    if let Some(comps) = component_values {
                        for d in 0..3 {
                            if let Some(Some(val)) = comps.get(d) {
                                let dof = node_idx + d * v_offset;
                                if !applied_bcs.contains(&dof) {
                                    builder.set_dirichlet_row(dof, diag_scale, *val);
                                    rhs[dof] = *val * diag_scale;
                                    applied_bcs.insert(dof);
                                }
                            }
                        }
                    } else {
                        for d in 0..3 {
                            let dof = node_idx + d * v_offset;
                            if !applied_bcs.contains(&dof) {
                                builder.set_dirichlet_row(dof, diag_scale, *value);
                                rhs[dof] = *value * diag_scale;
                                applied_bcs.insert(dof);
                            }
                        }
                    }
                }
                _ => {
                    // PressureOutlet, PressureInlet, etc. are handled in pressure solve
                }
            }
        }

        Ok(())
    }

    /// Apply velocity boundary conditions after pressure correction
    fn apply_velocity_correction_bcs(
        &self,
        problem: &StokesFlowProblem<T>,
        velocity: &mut Array1<T>,
    ) -> Result<()> {
        let mut sorted_bcs: Vec<_> = problem.boundary_conditions.iter().collect();
        sorted_bcs.sort_unstable_by_key(|entry| *entry.0);

        for (node_idx, bc) in sorted_bcs {
            let node_idx = *node_idx;
            match bc {
                BoundaryCondition::VelocityInlet {
                    velocity: inlet_vel,
                } => {
                    for d in 0..3 {
                        velocity[node_idx * 3 + d] = inlet_vel[d];
                    }
                }
                BoundaryCondition::Wall { .. } => {
                    for d in 0..3 {
                        velocity[node_idx * 3 + d] = scalar::zero::<T>();
                    }
                }
                BoundaryCondition::Dirichlet {
                    value,
                    component_values,
                } => {
                    if let Some(comps) = component_values {
                        for d in 0..3 {
                            if let Some(Some(val)) = comps.get(d) {
                                velocity[node_idx * 3 + d] = *val;
                            }
                        }
                    } else {
                        for d in 0..3 {
                            velocity[node_idx * 3 + d] = *value;
                        }
                    }
                }
                _ => {}
            }
        }
        Ok(())
    }

    /// Pin reference pressure to remove null space
    fn pin_pressure_reference(
        &self,
        builder: &mut SparseMatrixBuilder<T>,
        rhs: &mut Array1<T>,
    ) -> Result<()> {
        let n_dof = array1_len(rhs);
        if n_dof == 0 {
            return Ok(());
        }

        // Compute diagonal scale for pressure DOF
        let diag_scale = scalar::one::<T>();

        // Pin first pressure DOF to zero
        builder.set_dirichlet_row(0, diag_scale, scalar::zero::<T>());
        rhs[0] = scalar::zero::<T>();

        tracing::debug!("Pinned pressure DOF 0 to zero (reference pressure)");

        Ok(())
    }

    /// Compute maximum divergence over all elements for verification
    fn compute_max_divergence(
        &self,
        problem: &StokesFlowProblem<T>,
        velocity: &Array1<T>,
    ) -> Result<T> {
        let vertex_positions: Vec<Vector3<T>> = problem
            .mesh
            .vertices
            .iter()
            .map(|v| vector3_from_indexed(v.1.position.coords()))
            .collect();

        let mut max_div = scalar::zero::<T>();

        for cell in &problem.mesh.cells {
            let idxs = extract_vertex_indices(cell, &problem.mesh, problem.n_corner_nodes)?;
            let positions: Vec<Vector3<T>> =
                idxs.iter().map(|&idx| vertex_positions[idx]).collect();

            let corner_idxs: Vec<usize> = idxs.iter().take(4).copied().collect();

            // Compute element Jacobian
            let v0 = positions[0];
            let v1 = positions[1];
            let v2 = positions[2];
            let v3 = positions[3];

            let j_mat = matrix3_from_columns(v1 - v0, v2 - v0, v3 - v0);
            let j_inv_t = match matrix3_try_inverse(&j_mat) {
                Some(inv) => inv.transpose(),
                None => continue,
            };

            // P1 gradients
            let grad_ref_p1 = reference_tet_gradients();
            let grad_p1_phys = j_inv_t * grad_ref_p1;

            // Compute divergence at element center
            let div = self.compute_divergence_at_quad_point(&corner_idxs, &grad_p1_phys, velocity);

            let abs_div = NumericElement::abs(div);
            if abs_div > max_div {
                max_div = abs_div;
            }
        }

        Ok(max_div)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_projection_solver_creation() {
        let config = FemConfig::default();
        let _solver = ProjectionSolver::<f64>::new(config);
    }

    #[test]
    fn test_projection_solver_with_timestep() {
        let config = FemConfig::default();
        let solver = ProjectionSolver::with_timestep(config, 0.01);
        assert!(solver.dt > 0.0);
    }

    /// **Positive**: `try_with_timestep` accepts valid `dt`.
    #[test]
    fn projection_solver_try_with_timestep_accepts_valid_dt() {
        let config = FemConfig::default();
        let solver =
            ProjectionSolver::try_with_timestep(config, 0.01).expect("positive dt must succeed");
        assert!(solver.dt > 0.0);
    }

    /// **Adversarial**: zero `dt` is rejected.
    #[test]
    fn projection_solver_try_with_timestep_rejects_zero_dt() {
        let config = FemConfig::default();
        match ProjectionSolver::try_with_timestep(config, 0.0) {
            Err(e) => assert!(e.to_string().contains("dt"), "error must mention dt: {e}"),
            Ok(_) => panic!("zero dt must be rejected"),
        }
    }

    /// **Adversarial**: negative `dt` is rejected.
    #[test]
    fn projection_solver_try_with_timestep_rejects_negative_dt() {
        let config = FemConfig::default();
        match ProjectionSolver::try_with_timestep(config, -1e-3) {
            Err(e) => assert!(e.to_string().contains("dt"), "error must mention dt: {e}"),
            Ok(_) => panic!("negative dt must be rejected"),
        }
    }

    /// **Adversarial**: NaN `dt` is rejected.
    #[test]
    fn projection_solver_try_with_timestep_rejects_nan_dt() {
        let config = FemConfig::default();
        match ProjectionSolver::try_with_timestep(config, f64::NAN) {
            Err(e) => assert!(e.to_string().contains("dt"), "error must mention dt: {e}"),
            Ok(_) => panic!("NaN dt must be rejected"),
        }
    }

    /// **Boundary**: `with_timestep` panics on invalid `dt` (thin wrapper contract).
    #[test]
    #[should_panic(expected = "dt")]
    fn projection_solver_with_timestep_panics_on_invalid_dt() {
        let config = FemConfig::default();
        let _ = ProjectionSolver::with_timestep(config, 0.0);
    }
}
