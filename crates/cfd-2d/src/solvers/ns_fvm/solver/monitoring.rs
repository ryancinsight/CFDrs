use crate::scalar;
use crate::solvers::ns_fvm::solver::NavierStokesSolver2D;
use cfd_core::CfdScalar;
use eunomia::{FloatElement, NumericElement};

/// Largest difference between the flow through a section and the inflow, relative to the
/// inflow, in a converged solution.
///
/// The tolerance applies to the imbalance of a cell, and the imbalances of `N` cells add up
/// to `N` times as much flow. This bound holds on every grid.
pub(super) const MAX_FLOW_ERROR: f64 = 0.01;

/// Violation of continuity by the velocity field.
pub(super) struct ContinuityError<T> {
    /// Root mean square of the mass imbalance of the fluid cells.
    pub(super) rms: T,
    /// Mean magnitude of the imbalance.
    pub(super) mean: T,
    /// Largest magnitude of the imbalance.
    pub(super) largest: T,
    /// Largest difference between the mass flow through a section and the inflow.
    pub(super) flow: T,
    /// Mass flow through the inlet.
    inflow: T,
}

impl<T: CfdScalar + Copy + FloatElement> ContinuityError<T> {
    /// The errors divided by the inflow. Without inflow there is no scale: the imbalances
    /// keep their unit, kg/(m·s), and the error of the flow is zero.
    pub(super) fn relative(self) -> Self {
        let inflow = <T as NumericElement>::abs(self.inflow);
        if inflow > scalar::zero() {
            Self {
                rms: self.rms / inflow,
                mean: self.mean / inflow,
                largest: self.largest / inflow,
                flow: self.flow / inflow,
                inflow: scalar::one(),
            }
        } else {
            Self {
                flow: scalar::zero(),
                ..self
            }
        }
    }
}

impl<T: CfdScalar + Copy + FloatElement> NavierStokesSolver2D<T> {
    /// Mass imbalance of the fluid cells per unit depth, in kg/(m·s).
    ///
    /// Returns the root mean square, the mean magnitude and the largest magnitude. The
    /// convergence test of [`Self::solve`] divides them by the mass flow through the inlet.
    pub fn compute_residuals(&self) -> (T, T, T) {
        let error = self.continuity_error();
        (error.rms, error.mean, error.largest)
    }

    pub(super) fn continuity_error(&self) -> ContinuityError<T> {
        let (grid, field, rho) = (&self.grid, &self.field, self.density);
        let abs = <T as NumericElement>::abs;
        let zero: T = scalar::zero();
        let inflow = (0..grid.ny)
            .filter(|&j| field.mask[(0, j)])
            .fold(zero, |flow, j| flow + rho * field.u[(0, j)] * grid.dy_at(j));

        let (mut squares, mut magnitudes) = (zero, zero);
        let (mut largest, mut flow_error) = (zero, zero);
        let mut cells = 0_usize;
        for i in 0..grid.nx {
            let mut outflow = zero;
            for j in 0..grid.ny {
                if !field.mask[(i, j)] {
                    continue;
                }
                cells += 1;
                let dy = grid.dy_at(j);
                let imbalance = rho
                    * ((field.u[(i + 1, j)] - field.u[(i, j)]) * dy
                        + (field.v[(i, j + 1)] - field.v[(i, j)]) * grid.dx);
                squares += imbalance * imbalance;
                magnitudes += abs(imbalance);
                largest = largest.max_scalar(abs(imbalance));
                outflow += rho * field.u[(i + 1, j)] * dy;
            }
            flow_error = flow_error.max_scalar(abs(outflow - inflow));
        }

        let count: T = scalar::from_usize(cells.max(1));
        ContinuityError {
            rms: <T as NumericElement>::sqrt(squares / count),
            mean: magnitudes / count,
            largest,
            flow: flow_error,
            inflow,
        }
    }

    /// Check for NaN/Inf in the velocity field (divergence guard).
    pub fn check_divergence(&self) -> bool {
        let nx = self.grid.nx;
        let ny = self.grid.ny;
        for i in 0..=nx {
            for j in 0..ny {
                let u = self.field.u[(i, j)];
                if !<T as NumericElement>::is_finite(u) {
                    return true;
                }
            }
        }
        for i in 0..nx {
            for j in 0..=ny {
                let v = self.field.v[(i, j)];
                if !<T as NumericElement>::is_finite(v) {
                    return true;
                }
            }
        }
        false
    }
}

#[cfg(test)]
mod tests {
    use super::MAX_FLOW_ERROR;
    use crate::solvers::ns_fvm::{BloodModel, NavierStokesSolver2D, SIMPLEConfig, StaggeredGrid2D};
    use eunomia::assert_relative_eq;

    /// A channel with a constriction of half its height, in units of its height. The faces of
    /// the solid cells are closed, because their default coefficient has a fixed unit.
    fn constricted_channel(
        [length, density, viscosity]: [f64; 3],
        config: SIMPLEConfig<f64>,
    ) -> NavierStokesSolver2D<f64> {
        let (nx, ny) = (30, 16);
        let grid = StaggeredGrid2D::new(nx, ny, 3.0 * length, length);
        let blood = BloodModel::Newtonian(viscosity);
        let mut solver = NavierStokesSolver2D::new(grid, blood, density, config);
        solver.enforce_no_penetration_at_masked_faces();
        for i in nx / 3..2 * nx / 3 {
            for j in (0..ny / 4).chain(3 * ny / 4..ny) {
                solver.field.mask[(i, j)] = false;
            }
        }
        solver
    }

    /// Imbalances of a hand-made field: cells of 1 m × 0.5 m, a density of 2 kg/m³ and an
    /// inflow of 2 · 3 · (0.5 + 0.5) = 6 kg/(m·s).
    #[test]
    fn residuals_are_relative_to_the_inflow() {
        let grid = StaggeredGrid2D::new(2, 2, 2.0, 1.0);
        let blood = BloodModel::Newtonian(1.0);
        let mut solver = NavierStokesSolver2D::new(grid, blood, 2.0, SIMPLEConfig::default());
        for i in 0..=2 {
            for j in 0..2 {
                solver.field.u[(i, j)] = 3.0;
            }
        }
        // The first cell of the second column gains 1 kg/(m·s), the other one loses 3.
        solver.field.u[(2, 0)] = 4.0;
        solver.field.u[(2, 1)] = 0.0;
        let (rms, mean, largest) = solver.compute_residuals();
        assert_relative_eq!(rms, (10.0_f64 / 4.0).sqrt(), epsilon = 1e-14);
        assert_relative_eq!(mean, 1.0, epsilon = 1e-14);
        assert_relative_eq!(largest, 3.0, epsilon = 1e-14);

        let error = solver.continuity_error().relative();
        assert_relative_eq!(error.rms, rms / 6.0, epsilon = 1e-14);
        assert_relative_eq!(error.mean, mean / 6.0, epsilon = 1e-14);
        assert_relative_eq!(error.largest, largest / 6.0, epsilon = 1e-14);
        assert_relative_eq!(error.flow, 2.0 / 6.0, epsilon = 1e-14);

        // Without inflow the imbalance keeps its unit.
        for j in 0..2 {
            solver.field.u[(0, j)] = 0.0;
        }
        let (rms, ..) = solver.compute_residuals();
        let error = solver.continuity_error().relative();
        assert_eq!(error.rms.to_bits(), rms.to_bits());
        assert_eq!(error.flow, 0.0);
    }

    /// Two flows at the same Reynolds number are the same solution in other units, so the
    /// solver stops after the same number of iterations.
    #[test]
    fn convergence_does_not_depend_on_the_units() {
        let results = [
            ([1.0, 1.0, 0.1], 1.0),
            ([1e-4, 1000.0, 1e-3], 1e-1),
            ([1e-2, 1e-3, 1e-5], 1e1),
        ]
        .map(|(scales, velocity)| {
            let [length, density, viscosity] = scales;
            assert_relative_eq!(
                density * velocity * length / viscosity,
                10.0,
                epsilon = 1e-12
            );
            let result = constricted_channel(scales, SIMPLEConfig::default())
                .solve(velocity)
                .expect("the solver must not diverge");
            assert!(result.converged);
            result
        });
        for result in &results {
            assert_eq!(result.iterations, results[0].iterations);
            assert_relative_eq!(result.residual, results[0].residual, epsilon = 1e-12);
        }
    }

    /// A flow that almost stops leaves an imbalance far above its inflow, which is not a
    /// divergence. Network channels are solved again from their old field in this way, with
    /// relaxation factors like these.
    #[test]
    fn a_flow_that_almost_stops_does_not_count_as_diverged() {
        let config = SIMPLEConfig {
            alpha_u: 0.35,
            alpha_p: 0.1,
            max_iterations: 8000,
            ..SIMPLEConfig::default()
        };
        let grid = StaggeredGrid2D::new(40, 16, 5e-3, 1e-3);
        let blood = BloodModel::Newtonian(3.5e-3);
        let mut solver = NavierStokesSolver2D::new(grid, blood, 1000.0, config);
        let flowing = solver.solve_parabolic_inlet(0.1).expect("the full flow");
        assert!(flowing.converged);
        solver
            .solve_parabolic_inlet(1e-11)
            .expect("the solver must not report a divergence");
    }

    /// A loose tolerance has the effect of a fine grid: the mean imbalance of a cell meets
    /// it long before the flow through the constriction is that of the inlet.
    #[test]
    fn a_converged_solution_has_the_flow_of_the_inlet() {
        let config = SIMPLEConfig {
            tolerance: 1e-2,
            ..SIMPLEConfig::default()
        };
        let mut solver = constricted_channel([1.0, 1.0, 0.1], config);
        let result = solver.solve(1.0).expect("the solver must not diverge");
        assert!(result.converged && result.residual < 1e-2);
        assert!(solver.continuity_error().relative().flow <= MAX_FLOW_ERROR);
    }
}
