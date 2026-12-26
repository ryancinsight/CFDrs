use crate::scalar;
use crate::solvers::ns_fvm::boundary::{BloodModel, BoundaryCondition};
use crate::solvers::ns_fvm::config::SolveResult;
use crate::solvers::ns_fvm::solver::NavierStokesSolver2D;
use crate::solvers::ns_fvm::solver::monitoring::MAX_FLOW_ERROR;
use crate::solvers::ns_fvm::solver::types::InletProfile;
use cfd_core::CfdScalar;
use cfd_core::error::Error;
use eunomia::{FloatElement, NumericElement};

impl<T: CfdScalar + Copy + FloatElement> NavierStokesSolver2D<T> {
    /// Drive the SIMPLE loop to steady state.
    ///
    /// # Convergence
    ///
    /// The solution is converged if both conditions hold:
    /// - The residual is below [`SIMPLEConfig::tolerance`]. It is the root mean square of the
    ///   mass imbalance of the cells, divided by the mass flow through the inlet, or the
    ///   relative change of `k` and `ω` in the last iteration if that is larger. Without
    ///   inflow the imbalance keeps its unit, kg/(m·s).
    /// - The mass flow through every section, from inlet to outlet, differs from the inflow
    ///   by at most 1%.
    ///
    /// The residual of a cell shrinks with the grid spacing. On `N` fluid cells the residual
    /// `r` admits an error of the flow of about `N r`: 0.4% for `r = 1e-6` on 100 × 40 cells,
    /// and more than the bound of 1% on more than 10⁴ cells.
    ///
    /// A converged solution conserves mass, so flow rates and mean velocities are reliable. The
    /// residual of the momentum equations is not tested. The pressure, and everything derived
    /// from it, can be far off, even in sign, most of all at low Reynolds numbers on fine grids.
    /// Local quantities such as the wall shear or a reattachment length can still change too.
    ///
    /// For a pressure drop, reduce the tolerance until the pressure drop stops changing. Start
    /// well below `1e-6`: looser tolerances can stop at the same iteration, because of the
    /// bound of 1%.
    ///
    /// [`SIMPLEConfig::tolerance`]: crate::solvers::ns_fvm::SIMPLEConfig::tolerance
    pub fn solve(&mut self, u_inlet: T) -> Result<SolveResult<T>, Error> {
        self.validate_grid_for_solve()?;
        self.inlet_profile = InletProfile::Uniform;
        self.parabolic_inlet.clear();
        self.solve_with_inlet_profile(u_inlet)
    }

    /// Drive the SIMPLE loop with a parabolic inlet on the fluid mask.
    ///
    /// Solid cells at the inlet remain zero. This is the provider-owned
    /// boundary mode used by geometry-specific expansion and step solvers.
    pub fn solve_parabolic_inlet(&mut self, u_inlet: T) -> Result<SolveResult<T>, Error> {
        self.validate_grid_for_solve()?;
        self.inlet_profile = InletProfile::Parabolic;
        self.prepare_parabolic_inlet(u_inlet);
        self.solve_with_inlet_profile(u_inlet)
    }

    fn validate_grid_for_solve(&self) -> Result<(), Error> {
        self.grid.validate_geometry()?;
        if (self.a_p_u.rows(), self.a_p_u.cols()) != (self.grid.nx + 1, self.grid.ny) {
            return Err(Error::InvalidInput(
                "SIMPLE grid dimensions differ from the allocated solver workspace".into(),
            ));
        }
        Ok(())
    }

    fn solve_with_inlet_profile(&mut self, u_inlet: T) -> Result<SolveResult<T>, Error> {
        self.initialize_viscosity();

        if matches!(self.inlet_profile, InletProfile::Parabolic) {
            self.apply_parabolic_inlet();
        }

        let mut last_residual: T = <T as FloatElement>::from_f64(1e10);
        let zero: T = scalar::zero();
        let max_flow_error = <T as FloatElement>::from_f64(MAX_FLOW_ERROR);

        let bc_inlet =
            BoundaryCondition::velocity_inlet(leto::geometry::Vector3::new(u_inlet, zero, zero));
        let bc_outlet = BoundaryCondition::pressure_outlet(zero);
        let bc_wall_noslip = BoundaryCondition::wall_no_slip();
        let newtonian_blood = matches!(&self.blood, BloodModel::Newtonian(_));
        if let Some(turbulence) = &mut self.turbulence {
            turbulence.prepare(&self.grid, &self.field, u_inlet)?;
        }

        for iteration in 0..self.config.max_iterations {
            self.solve_u_momentum(&bc_inlet, &bc_outlet, u_inlet)?;
            if matches!(self.inlet_profile, InletProfile::Parabolic) {
                self.apply_parabolic_inlet();
            }
            self.solve_v_momentum(&bc_wall_noslip, &bc_wall_noslip)?;

            // Execute PISO pressure correction loops (n_correctors = 1 for SIMPLE, >1 for PISO)
            for _ in 0..self.config.n_correctors {
                self.solve_pressure_correction()?;
            }

            // Global mass-flux correction is intentionally not applied: forcing
            // Q_outlet = Q_inlet exactly scales the outlet face velocities and
            // interferes with the pressure field while the flow is still
            // establishing (Versteeg & Malalasekera 2007, §11.9).

            // One sweep of the k and omega transport equations, and nu_t from them.
            let turbulence_change = match &mut self.turbulence {
                Some(turbulence) => turbulence.update(&self.grid, &mut self.field, self.density)?,
                None => zero,
            };

            // Update viscosity with under-relaxation (alpha_mu) to prevent
            // oscillation in non-Newtonian SIMPLE iterations.
            if !newtonian_blood && iteration % self.config.viscosity_update_interval == 0 {
                self.field
                    .update_viscosity(&self.grid, &self.blood, self.config.alpha_mu);
            }

            let continuity = self.continuity_error();
            // The guard against divergence takes the imbalance in kg/(m·s): relative to an
            // inflow that has almost stopped, a sound field can have any imbalance.
            let largest_imbalance = continuity.largest;
            let continuity = continuity.relative();
            last_residual = continuity.rms.max_scalar(turbulence_change);

            if tracing::enabled!(tracing::Level::DEBUG) {
                let mut max_u: T = scalar::zero();
                let mut max_v: T = scalar::zero();
                let mut max_p: T = scalar::zero();
                for i in 0..=self.grid.nx {
                    for j in 0..self.grid.ny {
                        let val = <T as NumericElement>::abs(self.field.u[(i, j)]);
                        if val > max_u {
                            max_u = val;
                        }
                    }
                }
                for i in 0..self.grid.nx {
                    for j in 0..=self.grid.ny {
                        let val = <T as NumericElement>::abs(self.field.v[(i, j)]);
                        if val > max_v {
                            max_v = val;
                        }
                    }
                }
                for i in 0..self.grid.nx {
                    for j in 0..self.grid.ny {
                        let val = <T as NumericElement>::abs(self.field.p[(i, j)]);
                        if val > max_p {
                            max_p = val;
                        }
                    }
                }

                tracing::debug!(
                    iteration,
                    cont = <T as NumericElement>::to_f64(continuity.rms),
                    cont_l1 = <T as NumericElement>::to_f64(continuity.mean),
                    max_pointwise = <T as NumericElement>::to_f64(continuity.largest),
                    flow_error = <T as NumericElement>::to_f64(continuity.flow),
                    max_u = <T as NumericElement>::to_f64(max_u),
                    max_v = <T as NumericElement>::to_f64(max_v),
                    max_p = <T as NumericElement>::to_f64(max_p),
                    turbulence_change = <T as NumericElement>::to_f64(turbulence_change),
                    "SIMPLE residuals"
                );
            }

            if self.check_divergence() || !<T as NumericElement>::is_finite(last_residual) {
                return Err(Error::Solver(
                    "SIMPLE solver diverged: NaN or Inf detected in velocity field".to_string(),
                ));
            }
            // Residual growth guard: after the startup transient, a very large
            // pointwise residual usually indicates oscillation or divergence.
            // Skip this check during the initial flow establishment phase so
            // high-Re or highly branched cases can settle before being judged.
            if iteration > 50 {
                let growth_limit: T = <T as FloatElement>::from_f64(1e6);
                if largest_imbalance > growth_limit {
                    return Err(Error::Solver(format!(
                        "SIMPLE solver diverged: max pointwise residual {} exceeds limit",
                        <T as NumericElement>::to_f64(largest_imbalance)
                    )));
                }
            }

            if last_residual < self.config.tolerance && continuity.flow <= max_flow_error {
                if newtonian_blood {
                    self.field.update_shear_rate(&self.grid);
                }
                return Ok(SolveResult {
                    iterations: iteration + 1,
                    residual: last_residual,
                    converged: true,
                });
            }
        }

        if newtonian_blood {
            self.field.update_shear_rate(&self.grid);
        }
        Ok(SolveResult {
            iterations: self.config.max_iterations,
            residual: last_residual,
            converged: false,
        })
    }

    fn prepare_parabolic_inlet(&mut self, u_inlet: T) {
        let ny = self.grid.ny;
        let zero: T = scalar::zero();
        let mut profile = vec![zero; ny];
        let mut y_min = zero;
        let mut y_max = zero;
        let mut first_dy = zero;
        let mut last_dy = zero;
        let mut has_fluid = false;
        for j in 0..ny {
            if self.field.mask[(0, j)] {
                let y = self.grid.y_center(j);
                let dy = self.grid.dy_at(j);
                if has_fluid {
                    y_min = y_min.min_scalar(y);
                    y_max = y_max.max_scalar(y);
                } else {
                    y_min = y;
                    y_max = y;
                    first_dy = dy;
                    has_fluid = true;
                }
                last_dy = dy;
            }
        }
        if !has_fluid {
            self.parabolic_inlet = profile;
            return;
        }
        let half: T = <T as FloatElement>::from_f64(0.5);
        let h = y_max - y_min + (first_dy + last_dy) * half;
        let six: T = <T as FloatElement>::from_f64(6.0);
        let one: T = scalar::one();
        let mut discrete_sum: T = zero;
        for j in 0..ny {
            if self.field.mask[(0, j)] {
                let dy_j = self.grid.dy_at(j);
                let y_local = (self.grid.y_center(j) - y_min) + half * dy_j;
                let y_frac = y_local / h;
                let u_val = six * u_inlet * y_frac * (one - y_frac);
                profile[j] = u_val;
                discrete_sum += u_val * dy_j;
            }
        }
        let target_sum = u_inlet * h;
        let tiny: T = <T as FloatElement>::from_f64(1e-30);
        if discrete_sum > tiny {
            let normalize_factor = target_sum / discrete_sum;
            for value in &mut profile {
                *value *= normalize_factor;
            }
        }
        self.parabolic_inlet = profile;
    }

    fn apply_parabolic_inlet(&mut self) {
        for (j, value) in self.parabolic_inlet.iter().copied().enumerate() {
            self.field.u[(0, j)] = value;
        }
    }
}
