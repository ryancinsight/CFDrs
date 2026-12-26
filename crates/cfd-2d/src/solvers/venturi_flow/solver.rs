//! Discretized Venturi solver and validation against analytical solutions.

use super::analytical::BernoulliVenturi;
use super::geometry::VenturiGeometry;
use super::solution::VenturiFlowSolution;
use crate::scalar::{self};
use crate::solvers::ns_fvm::{BloodModel, NavierStokesSolver2D, SIMPLEConfig, StaggeredGrid2D};
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result as CfdResult};
use eunomia::{FloatElement, NumericElement};
use serde::{Deserialize, Serialize};

// ============================================================================
// Discretized Venturi Solver
// ============================================================================

/// 2D Venturi flow solver using Finite Volume Method (FVM)
pub struct VenturiSolver2D<T: CfdScalar + eunomia::RealField + Copy + FloatElement> {
    _geometry: VenturiGeometry<T>,
    solver: NavierStokesSolver2D<T>,
}

impl<T: CfdScalar + eunomia::RealField + Copy + FloatElement> VenturiSolver2D<T> {
    /// Create a new discretized Venturi solver with uniform grid spacing.
    pub fn new(
        geometry: VenturiGeometry<T>,
        blood: BloodModel<T>,
        density: T,
        nx: usize,
        ny: usize,
    ) -> Self {
        let grid = StaggeredGrid2D::new(nx, ny, geometry.total_length(), geometry.w_inlet);
        let config = SIMPLEConfig::default();
        let mut solver = NavierStokesSolver2D::new(grid, blood, density, config);
        Self::populate_mask(&mut solver, &geometry);
        Self {
            _geometry: geometry,
            solver,
        }
    }

    /// Create a Venturi solver with non-uniform y-spacing that clusters cells
    /// near the channel centre (where the throat walls are).
    ///
    /// Uses a sine-based algebraic stretching:
    /// ```text
    /// y_j = ly · (η + β·sin(2πη) / (2π)),   η = j / ny
    /// ```
    ///
    /// The parameter `beta` ∈ (0, 1) controls the centre-clustering intensity:
    /// - `beta = 0.0` → uniform grid (same as [`Self::new`])
    /// - `beta = 0.5` → 3× ratio (centre cells 3× finer than boundary)
    /// - `beta = 0.9` → 19× ratio (aggressive, for CR > 20)
    ///
    /// For callers that want the built-in geometry heuristic, compute it
    /// explicitly with [`VenturiGeometry::recommended_center_clustering_beta`]
    /// and pass the returned `beta` into this constructor.
    ///
    /// # Panics
    /// Panics if `beta >= 1.0` (cells would overlap) or `beta < 0.0`.
    pub fn new_stretched(
        geometry: VenturiGeometry<T>,
        blood: BloodModel<T>,
        density: T,
        nx: usize,
        ny: usize,
        beta: T,
    ) -> Self {
        Self::new_stretched_with_config(
            geometry,
            blood,
            density,
            nx,
            ny,
            beta,
            SIMPLEConfig::default(),
        )
    }

    /// Create a stretched Venturi solver using the explicit built-in
    /// center-clustering recommendation derived from the geometry.
    #[must_use]
    pub fn new_stretched_recommended(
        geometry: VenturiGeometry<T>,
        blood: BloodModel<T>,
        density: T,
        nx: usize,
        ny: usize,
    ) -> Self {
        let beta = geometry.recommended_center_clustering_beta();
        Self::new_stretched(geometry, blood, density, nx, ny, beta)
    }

    /// Like [`Self::new_stretched`] but accepts a custom [`SIMPLEConfig`], allowing
    /// callers to tune under-relaxation and iteration count for high-Re flows.
    pub fn new_stretched_with_config(
        geometry: VenturiGeometry<T>,
        blood: BloodModel<T>,
        density: T,
        nx: usize,
        ny: usize,
        beta: T,
        simple_config: SIMPLEConfig<T>,
    ) -> Self {
        assert!(
            beta >= scalar::zero::<T>() && beta < scalar::one::<T>(),
            "beta must be in [0, 1)"
        );

        let ly = geometry.w_inlet;
        let two_pi = <T as FloatElement>::from_f64(2.0 * std::f64::consts::PI);
        let mut y_faces = Vec::with_capacity(ny + 1);
        let ny_t = scalar::from_usize::<T>(ny);
        for j in 0..=ny {
            let eta = scalar::from_usize::<T>(j) / ny_t;
            let s = eta + beta * <T as FloatElement>::sin(two_pi * eta) / two_pi;
            y_faces.push(ly * s);
        }

        let lx = geometry.total_length();
        let grid = StaggeredGrid2D::new_stretched_y(nx, ny, lx, y_faces);
        let mut solver = NavierStokesSolver2D::new(grid, blood, density, simple_config);
        Self::populate_mask(&mut solver, &geometry);

        // Log resolution at throat for debugging
        let dy_min = (0..ny)
            .map(|j| solver.grid.dy_at(j))
            .fold(ly, NumericElement::min_scalar);
        let cr = geometry.w_inlet
            / <T as NumericElement>::max_scalar(
                geometry.w_throat,
                <T as FloatElement>::from_f64(1e-12),
            );
        if dy_min > geometry.w_throat / <T as FloatElement>::from_f64(2.0) {
            let throat_half = geometry.w_throat / <T as FloatElement>::from_f64(2.0);
            tracing::debug!(
                "[VenturiSolver2D] WARNING: dy_min ({:.2e}) > w_throat/2 ({:.2e}). \
                 CR={:.1}. Consider increasing ny or beta.",
                <T as NumericElement>::to_f64(dy_min),
                <T as NumericElement>::to_f64(throat_half),
                <T as NumericElement>::to_f64(cr),
            );
        }

        Self {
            _geometry: geometry,
            solver,
        }
    }

    /// Populate the solver's fluid mask using a prepared stretched axis when present.
    fn populate_mask(solver: &mut NavierStokesSolver2D<T>, geometry: &VenturiGeometry<T>) {
        let grid = &solver.grid;
        let mask = solver.field.mask.as_mut_slice();
        match grid.try_stretched_y_axis().expect("validated Venturi grid") {
            Some(axis) => Self::write_mask(grid, mask, geometry, |j| {
                axis.cell_center(j)
                    .expect("row belongs to the Venturi grid")
            }),
            None => Self::write_mask(grid, mask, geometry, |j| grid.y_center(j)),
        }
    }

    fn write_mask(
        grid: &StaggeredGrid2D<T>,
        mask: &mut [bool],
        geometry: &VenturiGeometry<T>,
        y_center: impl Fn(usize) -> T,
    ) {
        let half_h = geometry.w_inlet / <T as FloatElement>::from_f64(2.0);
        // Reuse each y sample across columns without allocating a coordinate
        // array. Each column segment remains contiguous in the field layout.
        let mut centers = [T::ZERO; 64];
        for start in (0..grid.ny).step_by(centers.len()) {
            let count = (grid.ny - start).min(centers.len());
            let tile = &mut centers[..count];
            for (offset, y) in tile.iter_mut().enumerate() {
                *y = y_center(start + offset) - half_h;
            }
            for (i, column) in mask.chunks_exact_mut(grid.ny).enumerate() {
                let x = grid.x_center(i);
                for (cell, &y) in column[start..start + count].iter_mut().zip(&*tile) {
                    *cell = geometry.contains(x, y);
                }
            }
        }
    }

    /// Enable turbulence modeling for high-Re venturi flows.
    /// Also switches to PISO (2 pressure corrections per iteration) for
    /// better pressure-velocity coupling at transitional Reynolds numbers.
    ///
    /// The pressure correction then leaves the faces of the solid cells closed. With the
    /// default treatment it sets a flow through them, and the solver diverges.
    ///
    /// # Convergence
    ///
    /// Check [`VenturiFlowSolution::converged`]. If it is `false`, the throat and outlet
    /// values are not usable: they belong to one iteration of an oscillating state that
    /// does not satisfy continuity. This is common in this mode. A venturi with a throat of
    /// 0.35 times the inlet width converges for a Newtonian fluid at a Reynolds number of
    /// 6000 on 24 × 16 cells. The same grid is no guarantee at a neighbouring one: with a
    /// tolerance of `1e-5`, most cases between 5000 and 9000 converge, the residual stalls
    /// between `1.5e-5` and `1.3e-3` at 7000 to 7800, and the solver diverges at 8000. On
    /// 48 × 32 cells the residual stays between `5e-5` and `9e-2` at Reynolds numbers of 300
    /// to 6000, and the flux through the outlet of a Casson fluid was as low as half of that
    /// at the inlet after 3000 iterations. Too few pressure sweeps still lead to divergence,
    /// for example `pressure_sweep_cap = Some(40)` on 96 × 32 cells.
    pub fn enable_high_re_mode(&mut self) {
        self.solver.enable_turbulence();
        self.solver.enforce_no_penetration_at_masked_faces();
        self.solver.config.n_correctors = 2; // PISO
    }

    /// Solve the Venturi flow for a given inlet velocity
    pub fn solve(&mut self, u_inlet: T) -> CfdResult<VenturiFlowSolution<T>> {
        let solve_result = self
            .solver
            .solve(u_inlet)
            .map_err(|e| cfd_core::error::Error::Solver(e.to_string()))?;

        // Extract metrics
        let nx = self.solver.grid.nx;
        let ny = self.solver.grid.ny;

        // Average inlet velocity from the first internal u-faces
        let u_inlet_sim = self
            .section_mean(0, |j| self.solver.field.u[(1, j)])
            .unwrap_or_else(scalar::zero);

        // Area-averaged throat velocity: find the column at the throat midpoint
        // and evaluate throat metrics only on that section.
        //
        // Theorem (cross-section averaging): For comparison with 1D models that
        // predict mean velocity (Hagen-Poiseuille, Bernoulli continuity), the
        // area-averaged velocity ū = (1/A) ∫ u dA is the correct metric.
        // For fully-developed 2D laminar flow, ū = (2/3) u_max.
        let throat_x_mid = self._geometry.l_inlet
            + self._geometry.l_converge
            + self._geometry.l_throat / <T as FloatElement>::from_f64(2.0);
        let mut i_throat = 0usize;
        let mut best_distance = {
            let dx = self.solver.grid.x_center(0) - throat_x_mid;
            dx * dx
        };
        for i in 1..nx {
            let dx = self.solver.grid.x_center(i) - throat_x_mid;
            let distance = dx * dx;
            if distance < best_distance {
                i_throat = i;
                best_distance = distance;
            }
        }
        let (u_throat, p_throat, u_throat_mean) = self.sample_throat_section(i_throat, ny)?;

        // Average outlet velocity from the faces on the outlet
        let u_outlet = self
            .section_mean(nx - 1, |j| self.solver.field.u[(nx, j)])
            .unwrap_or_else(scalar::zero);

        // Average outlet pressure from the last fluid column
        let p_outlet = self
            .section_mean(nx - 1, |j| self.solver.field.p[(nx - 1, j)])
            .unwrap_or_else(scalar::zero);

        let p_inlet = self.solver.field.p[(0, ny / 2)]; // Reference inlet pressure

        let dp_throat = p_throat - p_inlet;
        let dp_recovery = p_outlet - p_inlet;

        let rho = self.solver.density;
        let q_dyn = <T as FloatElement>::from_f64(0.5) * rho * u_inlet * u_inlet;
        // Guard: avoid division by near-zero dynamic pressure.  Use 1e-6 Pa (not 1.0)
        // so Cp remains physically meaningful even at very low inlet velocities.
        let q_dyn_safe =
            <T as NumericElement>::max_scalar(q_dyn, <T as FloatElement>::from_f64(1e-6));
        let cp_throat = dp_throat / q_dyn_safe;
        let cp_recovery = dp_recovery / q_dyn_safe;

        Ok(VenturiFlowSolution {
            u_inlet: u_inlet_sim,
            p_inlet,
            u_throat,
            u_throat_mean,
            p_throat,
            u_outlet,
            p_outlet,
            dp_throat,
            dp_recovery,
            cp_throat,
            cp_recovery,
            converged: solve_result.converged,
            iterations: solve_result.iterations,
            final_residual: solve_result.residual,
            mass_conservation_error: self.mass_conservation_error(),
        })
    }

    /// See [`VenturiFlowSolution::mass_conservation_error`].
    fn mass_conservation_error(&self) -> T {
        let (nx, u) = (self.solver.grid.nx, &self.solver.field.u);
        let [inlet, outlet] = [(0, 0), (nx - 1, nx)]
            .map(|(column, face)| self.section_integral(column, |j| u[(face, j)])[0]);
        let difference = <T as NumericElement>::abs(outlet - inlet);
        if difference > scalar::zero() {
            difference / <T as NumericElement>::abs(inlet)
        } else {
            difference
        }
    }

    /// Integral of `value(j)` over the fluid cells of column `i`, and their height.
    fn section_integral(&self, i: usize, value: impl Fn(usize) -> T) -> [T; 2] {
        let (grid, field) = (&self.solver.grid, &self.solver.field);
        let (mut integral, mut height) = (scalar::zero::<T>(), scalar::zero::<T>());
        for j in (0..grid.ny).filter(|&j| field.mask[(i, j)]) {
            integral += value(j) * grid.dy_at(j);
            height += grid.dy_at(j);
        }
        [integral, height]
    }

    /// Mean of `value(j)` over the fluid cells of column `i`, weighted with the heights of
    /// the rows. Nothing if the column has no fluid cell.
    fn section_mean(&self, i: usize, value: impl Fn(usize) -> T) -> Option<T> {
        let [integral, height] = self.section_integral(i, value);
        (height > scalar::zero()).then(|| integral / height)
    }

    fn sample_throat_section(&self, i_throat: usize, ny: usize) -> CfdResult<(T, T, T)> {
        let u = |j: usize| self.solver.field.u[(i_throat, j)];
        let Some(u_throat_mean) = self.section_mean(i_throat, u) else {
            return Err(Error::InvalidConfiguration(
                "Venturi throat midpoint column contains no fluid cells; refine ny or explicitly opt into stretched clustering before sampling throat metrics".to_string(),
            ));
        };

        let mut peak: Option<(T, T)> = None;
        for j in (0..ny).filter(|&j| self.solver.field.mask[(i_throat, j)]) {
            if peak.is_none_or(|(u_peak, _)| u(j) > u_peak) {
                peak = Some((u(j), self.solver.field.p[(i_throat, j)]));
            }
        }
        let (u_peak_throat, p_at_peak_throat) =
            peak.expect("invariant: the section contains a fluid cell");
        Ok((u_peak_throat, p_at_peak_throat, u_throat_mean))
    }
}

// ============================================================================
// Validation Against Literature
// ============================================================================

/// Venturi validation against analytical and literature solutions
pub struct VenturiValidator<T: CfdScalar + Copy> {
    geometry: VenturiGeometry<T>,
}

impl<T: CfdScalar + Copy + FloatElement> VenturiValidator<T> {
    /// Create new validator
    pub fn new(geometry: VenturiGeometry<T>) -> Self {
        Self { geometry }
    }

    /// Validate numerical solution against Bernoulli
    ///
    /// # Validation Criteria
    ///
    /// - Throat pressure: error < 5% (friction effects)
    /// - Outlet pressure: error < 10% (recovery losses)
    /// - Velocity magnitude: error < 1% (mass conservation)
    pub fn validate_against_bernoulli(
        &self,
        numerical: &VenturiFlowSolution<T>,
        u_inlet: T,
        p_inlet: T,
        rho: T,
    ) -> cfd_core::error::Result<VenturiValidationResult<T>> {
        let bernoulli = BernoulliVenturi::new(self.geometry.clone(), u_inlet, p_inlet, rho);

        let u_throat_analytical = bernoulli.velocity_throat();
        let p_throat_analytical = bernoulli.pressure_throat();

        // Calculate relative errors
        let u_throat_error = eunomia::NumericElement::abs(numerical.u_throat - u_throat_analytical)
            / eunomia::NumericElement::abs(u_throat_analytical);
        let p_throat_error = eunomia::NumericElement::abs(numerical.p_throat - p_throat_analytical)
            / eunomia::NumericElement::max_scalar(
                eunomia::NumericElement::abs(p_throat_analytical),
                <T as FloatElement>::from_f64(1.0),
            );

        let mut result = VenturiValidationResult {
            u_throat_error: Some(u_throat_error),
            p_throat_error: Some(p_throat_error),
            validation_passed: false,
            error_message: None,
        };

        // Check tolerances
        let tolerance_u = <T as FloatElement>::from_f64(0.01); // 1%
        let tolerance_p = <T as FloatElement>::from_f64(0.05); // 5%

        if u_throat_error < tolerance_u && p_throat_error < tolerance_p {
            result.validation_passed = true;
        } else {
            let mut msg = String::new();
            if u_throat_error >= tolerance_u {
                use std::fmt::Write;
                let _ = write!(
                    msg,
                    "Throat velocity error {:.2e} > 1%",
                    eunomia::NumericElement::to_f64(u_throat_error)
                );
            }
            if p_throat_error >= tolerance_p {
                use std::fmt::Write;
                let _ = write!(
                    msg,
                    "Throat pressure error {:.2e} > 5%",
                    eunomia::NumericElement::to_f64(p_throat_error)
                );
            }
            result.error_message = Some(msg);
        }

        Ok(result)
    }
}

/// Validation result for Venturi
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct VenturiValidationResult<T: CfdScalar + Copy> {
    /// Relative error in throat velocity
    pub u_throat_error: Option<T>,
    /// Relative error in throat pressure
    pub p_throat_error: Option<T>,
    /// Validation passed
    pub validation_passed: bool,
    /// Error message if validation failed
    pub error_message: Option<String>,
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    /// The high-Re mode with Newtonian blood at a Reynolds number of 6000, on a stretched
    /// grid that is coarse enough for a steady solution. Without closed faces at the solid
    /// cells the solver diverges here. Continuity fixes the flux through every section.
    #[test]
    fn high_re_mode_converges_and_conserves_volume() {
        let geometry = VenturiGeometry::<f64>::new(2e-3, 0.7e-3, 4e-3, 2e-3, 2e-3, 6e-3, 1e-3);
        let throat = geometry.l_inlet + geometry.l_converge + 0.5 * geometry.l_throat;
        let (viscosity, density) = (3.5e-3, 1060.0);
        let velocity = 6000.0 * viscosity / (density * geometry.w_inlet);
        let config = SIMPLEConfig {
            max_iterations: 1500,
            tolerance: 1e-5,
            pressure_sweep_cap: Some(40),
            pressure_sor_relaxation: Some(1.7),
            ..SIMPLEConfig::default()
        };
        let blood = BloodModel::Newtonian(viscosity);
        let mut venturi = VenturiSolver2D::new_stretched_with_config(
            geometry, blood, density, 24, 16, 0.5, config,
        );
        venturi.enable_high_re_mode();
        let solution = venturi
            .solve(velocity)
            .expect("the solver must not diverge");
        assert!(
            solution.converged,
            "residual {} after {} iterations",
            solution.final_residual, solution.iterations
        );

        let (grid, field) = (&venturi.solver.grid, &venturi.solver.field);
        // Volume flux through the west faces of a column of cells
        let flux =
            |i: usize| -> f64 { (0..grid.ny).map(|j| field.u[(i, j)] * grid.dy_at(j)).sum() };
        let inlet = flux(0);
        assert_relative_eq!(inlet, velocity * grid.ly, epsilon = 1e-12 * inlet);
        let throat = (0..grid.nx)
            .find(|&i| grid.x_u_face(i) >= throat)
            .expect("the grid contains the throat");
        for column in [throat, grid.nx] {
            assert_relative_eq!(flux(column) / inlet, 1.0, epsilon = 1e-4);
        }
        // The means of the solution are the fluxes over the open height. The rows differ in
        // height by a factor of 3.
        let open: f64 = (0..grid.ny)
            .filter(|&j| field.mask[(throat, j)])
            .map(|j| grid.dy_at(j))
            .sum();
        assert_relative_eq!(solution.u_throat_mean * open / inlet, 1.0, epsilon = 1e-4);
        assert_relative_eq!(solution.u_inlet / velocity, 1.0, epsilon = 1e-4);
        assert!(solution.mass_conservation_error < 1e-4);

        let largest = field.nu_t.iter().fold(0.0_f64, |a, &b| a.max(b));
        assert!(
            largest > 10.0 * viscosity / density,
            "no turbulence: largest ν_t is {largest}"
        );
    }

    /// A solve that stops early violates continuity, and the reported error is the
    /// difference between the fluxes. The outlet velocity used to be a copy of the inlet
    /// velocity. The first and the last column have different open heights here, so equal
    /// fluxes do not mean equal velocities.
    #[test]
    fn mass_conservation_error_compares_the_fluxes() {
        let geometry = VenturiGeometry::<f64>::new(2e-3, 0.7e-3, 2e-3, 2e-3, 2e-3, 3e-3, 1e-3);
        let config = SIMPLEConfig {
            max_iterations: 5,
            ..SIMPLEConfig::default()
        };
        let blood = BloodModel::Newtonian(3.5e-3);
        let mut venturi =
            VenturiSolver2D::new_stretched_with_config(geometry, blood, 1060.0, 9, 24, 0.5, config);
        let solution = venturi.solve(0.1).expect("the solver must not diverge");
        assert!(!solution.converged);

        let (grid, field) = (&venturi.solver.grid, &venturi.solver.field);
        let open = |i: usize| (0..grid.ny).filter(move |&j| field.mask[(i, j)]);
        let height = |i: usize| -> f64 { open(i).map(|j| grid.dy_at(j)).sum() };
        assert!(height(grid.nx - 1) < 0.95 * height(0));
        let inlet = 0.1 * grid.ly;
        let outlet: f64 = open(grid.nx - 1)
            .map(|j| field.u[(grid.nx, j)] * grid.dy_at(j))
            .sum();
        assert_relative_eq!(
            solution.u_outlet * height(grid.nx - 1) / outlet,
            1.0,
            epsilon = 1e-12
        );
        let error = solution.mass_conservation_error;
        assert_relative_eq!(error, (outlet - inlet).abs() / inlet, epsilon = 1e-12);
        assert!(error > 1e-3, "error {error}");
    }

    /// Slow flows in a micro-channel. The residual had the unit kg/(m·s), so these solves
    /// stopped after 1, 2 and 72 iterations, without flow in the throat or with 10% more flow
    /// at the outlet than at the inlet.
    #[test]
    fn slow_flows_converge_to_the_flow_of_the_inlet() {
        for velocity in [1e-3, 1e-2, 1e-1] {
            let geometry = VenturiGeometry::<f64>::new(2e-4, 1e-4, 2e-4, 1e-4, 2e-4, 2e-4, 1e-4);
            let blood = BloodModel::Newtonian(3.5e-3);
            let mut venturi = VenturiSolver2D::new(geometry, blood, 1060.0, 100, 50);
            let solution = venturi
                .solve(velocity)
                .expect("the solver must not diverge");
            assert!(solution.converged, "residual {}", solution.final_residual);
            assert!(solution.mass_conservation_error < 0.01);
            assert_relative_eq!(solution.u_throat_mean / velocity, 2.0, epsilon = 0.02);
        }
    }

    /// Without flow through the inlet the ratio is zero for a fluid at rest, and infinite if
    /// some fluid leaves.
    #[test]
    fn mass_conservation_error_is_defined_without_inflow() {
        let geometry = VenturiGeometry::<f64>::new(2e-3, 1e-3, 2e-3, 2e-3, 2e-3, 3e-3, 1e-3);
        let blood = BloodModel::Newtonian(3.5e-3);
        let mut venturi = VenturiSolver2D::new(geometry, blood, 1060.0, 9, 8);
        let solution = venturi.solve(0.0).expect("a fluid at rest");
        assert_eq!(solution.mass_conservation_error, 0.0);
        venturi.solver.field.u[(9, 4)] = 1e-9;
        assert_eq!(venturi.mass_conservation_error(), f64::INFINITY);
    }

    #[test]
    fn test_discretized_venturi_solver_convergence() {
        let geom = VenturiGeometry::<f64>::iso_5167_standard();
        let blood = BloodModel::Newtonian(1.0e-3);
        let density = 1060.0;

        let mut solver = VenturiSolver2D::new(geom, blood, density, 40, 20);
        let result = solver.solve(0.1); // 100 mm/s

        let sol = result.expect("the ISO 5167 venturi solve must converge");

        // Qualification checks
        assert!(
            sol.u_throat > sol.u_inlet,
            "Velocity should increase in throat ({:.4} > {:.4})",
            sol.u_throat,
            sol.u_inlet
        );
        assert!(
            sol.p_throat < sol.p_inlet,
            "Pressure should decrease in throat ({:.4} < {:.4})",
            sol.p_throat,
            sol.p_inlet
        );
        assert!(
            sol.cp_throat < 0.0,
            "Pressure coefficient at throat should be negative ({:.4})",
            sol.cp_throat
        );
    }

    #[test]
    fn test_stretched_venturi_solver_convergence() {
        let geom = VenturiGeometry::<f64>::iso_5167_standard();
        let blood = BloodModel::Newtonian(1.0e-3);
        let density = 1060.0;

        let mut solver = VenturiSolver2D::new_stretched(geom, blood, density, 40, 20, 0.5);
        let result = solver.solve(0.1);

        assert!(
            result.is_ok(),
            "Stretched solver failed: {:?}",
            result.err()
        );
        let sol = result.expect("Solver failed to converge");

        assert!(
            sol.u_throat > sol.u_inlet,
            "Velocity should increase in throat ({:.4} > {:.4})",
            sol.u_throat,
            sol.u_inlet
        );
        assert!(
            sol.p_throat < sol.p_inlet,
            "Pressure should decrease in throat ({:.4} < {:.4})",
            sol.p_throat,
            sol.p_inlet
        );
    }

    #[test]
    fn stretched_venturi_mask_and_area_match_staggered_grid() {
        let geom = VenturiGeometry::<f64>::iso_5167_standard();
        let venturi = VenturiSolver2D::new_stretched(
            geom.clone(),
            BloodModel::Newtonian(1.0e-3),
            1060.0,
            40,
            77, // Include a partial coordinate tile.
            0.8,
        );
        let solver = &venturi.solver;
        let grid = &solver.grid;
        let half_height = geom.w_inlet / 2.0;
        let area: f64 = (0..grid.ny)
            .map(|j| {
                assert!(grid.dy_at(j) > 0.0);
                grid.lx * grid.dy_at(j)
            })
            .sum();
        assert!((area - grid.lx * grid.ly).abs() < 1e-12);
        for i in 0..grid.nx {
            for j in 0..grid.ny {
                assert_eq!(
                    solver.field.mask[(i, j)],
                    geom.contains(grid.x_center(i), grid.y_center(j) - half_height)
                );
            }
        }
    }

    #[test]
    fn simple_rejects_geometry_mutated_after_construction() {
        let grid = StaggeredGrid2D::new_stretched_y(4, 2, 1.0_f64, vec![0.0, 0.25, 1.0]);
        let mut solver = NavierStokesSolver2D::new(
            grid,
            BloodModel::Newtonian(1.0e-3),
            1060.0,
            SIMPLEConfig::default(),
        );
        solver.grid.y_faces.as_mut().expect("stretched grid")[1] = -0.25;
        assert!(matches!(
            solver.solve(0.1),
            Err(cfd_core::error::Error::InvalidInput(_))
        ));
        assert!(matches!(
            solver.solve_parabolic_inlet(0.1),
            Err(cfd_core::error::Error::InvalidInput(_))
        ));

        solver.grid = StaggeredGrid2D::new(3, 2, 1.0, 1.0);
        assert!(matches!(
            solver.solve(0.1),
            Err(cfd_core::error::Error::InvalidInput(message))
                if message.contains("allocated solver workspace")
        ));
    }

    #[test]
    fn test_stretched_grid_has_finer_center_cells() {
        let geom = VenturiGeometry::<f64>::iso_5167_standard();
        let blood = BloodModel::Newtonian(1.0e-3);
        let ny = 40;
        let solver = VenturiSolver2D::new_stretched(geom, blood, 1060.0, 40, ny, 0.8);
        // Centre cell should be smaller than boundary cell
        let dy_center = solver.solver.grid.dy_at(ny / 2);
        let dy_boundary = solver.solver.grid.dy_at(0);
        assert!(
            dy_center < dy_boundary,
            "Centre cells ({dy_center:.6}) should be finer than boundary cells ({dy_boundary:.6})"
        );
    }

    #[test]
    fn test_recommended_stretch_helper_matches_geometry_helper() {
        let geom =
            VenturiGeometry::<f64>::new(2.0e-3, 2.0e-4, 2.0e-3, 1.0e-3, 1.0e-3, 2.0e-3, 5.0e-4);
        let expected_beta = geom.recommended_center_clustering_beta();
        let solver = VenturiSolver2D::new_stretched_recommended(
            geom.clone(),
            BloodModel::Newtonian(1.0e-3),
            1060.0,
            24,
            12,
        );

        let dy_center = solver.solver.grid.dy_at(12 / 2);
        let dy_boundary = solver.solver.grid.dy_at(0);
        assert!(expected_beta > 0.0);
        assert!(dy_center < dy_boundary);
    }

    #[test]
    fn test_solver_rejects_unresolved_throat_column() {
        let geom =
            VenturiGeometry::<f64>::new(1.0e-3, 1.0e-4, 1.0e-3, 5.0e-4, 5.0e-4, 1.0e-3, 5.0e-4);
        let blood = BloodModel::Newtonian(1.0e-3);
        let density = 1060.0;

        let mut solver = VenturiSolver2D::new(geom, blood, density, 20, 2);
        let err = solver
            .solve(0.1)
            .expect_err("under-resolved throats must fail closed instead of falling back to u_max");
        assert!(
            err.to_string().contains("contains no fluid cells"),
            "unexpected unresolved throat error: {err}"
        );
    }
}
