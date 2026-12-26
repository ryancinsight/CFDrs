//! Lid-Driven Cavity benchmark problem
//!
//! Standard CFD validation case for incompressible flow.
//! Reference: Ghia et al. (1982) "High-Re solutions for incompressible flow
//! using the Navier-Stokes equations and a multigrid method"
//!
//! # Solver
//!
//! [`VorticityStreamSolver`] of `cfd-2d`, marched to the steady state. In the unknowns `ψ`
//! and `ω` continuity holds by construction, and there is no pressure to couple. The
//! convection is upwind and first order in the grid spacing: 33 × 33 nodes reproduce Ghia's
//! centrelines at Re = 100 to about 1% of the lid velocity, while Re = 400 and 1000 need
//! much finer grids.

use super::{Benchmark, BenchmarkConfig, BenchmarkResult};
use cfd_2d::grid::StructuredGrid2D;
use cfd_2d::grid::array2d::Array2D;
use cfd_2d::physics::VorticityStreamSolver;
use cfd_2d::physics::vorticity_stream::VorticityStreamConfig;
use cfd_core::CfdScalar;
use cfd_core::compute::solver::SolverConfig;
use cfd_core::error::{Error, Result};
use eunomia::{FloatElement, NumericElement, RealField};
use leto::geometry::Vector2;
use std::time::Instant;

/// Largest root mean square deviation of a centreline from Ghia's table, relative to the lid
/// velocity, in a valid result.
pub(super) const GHIA_TOLERANCE: f64 = 0.02;

/// Largest change of the velocity in one unit of time, relative to the lid velocity, in a
/// result that counts as steady.
pub(super) const STEADY_TOLERANCE: f64 = 1e-3;

/// Time step as a fraction of the stability limit of the explicit scheme.
const STEP_FRACTION: f64 = 0.8;

/// Metric with the Reynolds number of a result.
const REYNOLDS_METRIC: &str = "reynolds_number";

/// Lid-driven cavity benchmark
pub struct LidDrivenCavity<T: RealField + Copy> {
    /// Cavity size (L)
    pub size: T,
    /// Lid velocity (U)
    pub lid_velocity: T,
    /// Reynolds number
    pub reynolds: T,
}

const GHIA_REYNOLDS: [f64; 3] = [100.0, 400.0, 1000.0];

// Ghia et al. (1982), Table I, p. 396: u/U along x/L = 0.5.
// Each row is [y/L, Re=100, Re=400, Re=1000].
const GHIA_U_CENTERLINE_TABLE: &[(f64, [f64; 3])] = &[
    (1.0000, [1.00000, 1.00000, 1.00000]),
    (0.9766, [0.84123, 0.75837, 0.65928]),
    (0.9688, [0.78871, 0.68439, 0.57492]),
    (0.9609, [0.73722, 0.61756, 0.51117]),
    (0.9531, [0.68717, 0.55892, 0.46604]),
    (0.8516, [0.23151, 0.29093, 0.33304]),
    (0.7344, [0.00332, 0.16256, 0.18719]),
    (0.6172, [-0.13641, 0.02135, 0.05702]),
    (0.5000, [-0.20581, -0.11477, -0.06080]),
    (0.4531, [-0.21090, -0.17119, -0.10648]),
    (0.2813, [-0.15662, -0.32726, -0.27805]),
    (0.1719, [-0.10150, -0.24299, -0.38289]),
    (0.1016, [-0.06434, -0.14612, -0.29730]),
    (0.0703, [-0.04775, -0.10338, -0.22220]),
    (0.0625, [-0.04192, -0.09266, -0.20196]),
    (0.0547, [-0.03717, -0.08186, -0.18109]),
    (0.0000, [0.00000, 0.00000, 0.00000]),
];

// Ghia et al. (1982), Table II, p. 398: v/U along y/L = 0.5.
// Each row is [x/L, Re=100, Re=400, Re=1000].
//
// Two cells are published exactly as printed in the paper and are kept as
// such: (0.9063, Re=400) = -0.23827 carries the table's own footnote
// ("probably wrong" — it breaks the monotone approach to the -0.44993
// neighbor), and (0.9063, Re=1000) = -0.51550, which the paper's own
// printing and independent reproductions (Roache's FVV deck) give as
// -0.51550 while some secondary transcriptions carry -0.51500.
const GHIA_V_CENTERLINE_TABLE: &[(f64, [f64; 3])] = &[
    (1.0000, [0.00000, 0.00000, 0.00000]),
    (0.9688, [-0.05906, -0.12146, -0.21388]),
    (0.9609, [-0.07391, -0.15663, -0.27669]),
    (0.9531, [-0.08864, -0.19254, -0.33714]),
    (0.9453, [-0.10313, -0.22847, -0.39188]),
    (0.9063, [-0.16914, -0.23827, -0.51550]),
    (0.8594, [-0.22445, -0.44993, -0.42665]),
    (0.8047, [-0.24533, -0.38598, -0.31966]),
    (0.5000, [0.05454, 0.05186, 0.02526]),
    (0.2344, [0.17527, 0.30174, 0.32235]),
    (0.2266, [0.17507, 0.30203, 0.33075]),
    (0.1563, [0.16077, 0.28124, 0.37095]),
    (0.0938, [0.12317, 0.22965, 0.32627]),
    (0.0781, [0.10890, 0.20920, 0.30353]),
    (0.0703, [0.10091, 0.19713, 0.29012]),
    (0.0625, [0.09233, 0.18360, 0.27485]),
    (0.0000, [0.00000, 0.00000, 0.00000]),
];

impl<T: RealField + Copy + FloatElement> LidDrivenCavity<T> {
    /// Column index into the canonical Ghia tables for `re`, if supported.
    fn ghia_column(re_f64: f64) -> Option<usize> {
        GHIA_REYNOLDS
            .iter()
            .position(|reference| (re_f64 - reference).abs() < 1.0)
    }

    /// Whether `re` matches one of the tabulated Ghia Reynolds numbers
    /// (100, 400, 1000), using the same tolerance as the centerline lookups.
    pub fn has_ghia_reference(re: T) -> bool {
        Self::ghia_column(<T as NumericElement>::to_f64(re)).is_some()
    }

    /// Create a new lid-driven cavity benchmark
    pub fn new(size: T, lid_velocity: T, reynolds: T) -> Self {
        Self {
            size,
            lid_velocity,
            reynolds,
        }
    }

    /// Get Ghia et al. (1982) Table I data for u-velocity along x/L = 0.5.
    ///
    /// The supported Reynolds numbers are 100, 400, and 1000. The returned
    /// stations are the non-uniform y/L values published in Table I, ordered
    /// from the moving lid toward the stationary wall.
    pub fn ghia_u_centerline(&self, re: T) -> Vec<(T, T)> {
        let re_f64 = <T as NumericElement>::to_f64(re);
        let Some(column) = Self::ghia_column(re_f64) else {
            return Vec::new();
        };

        GHIA_U_CENTERLINE_TABLE
            .iter()
            .map(|(y, values)| {
                let u = values
                    .get(column)
                    .copied()
                    .expect("invariant: every supported Ghia column has a value");
                (
                    <T as FloatElement>::from_f64(*y),
                    <T as FloatElement>::from_f64(u),
                )
            })
            .collect()
    }

    /// Get Ghia et al. (1982) Table II data for v-velocity along y/L = 0.5.
    ///
    /// The supported Reynolds numbers are 100, 400, and 1000. The returned
    /// stations are the non-uniform x/L values published in Table II, ordered
    /// from the moving lid toward the stationary wall.
    pub fn ghia_v_centerline(&self, re: T) -> Vec<(T, T)> {
        let re_f64 = <T as NumericElement>::to_f64(re);
        let Some(column) = Self::ghia_column(re_f64) else {
            return Vec::new();
        };

        GHIA_V_CENTERLINE_TABLE
            .iter()
            .map(|(x, values)| {
                let v = values
                    .get(column)
                    .copied()
                    .expect("invariant: every supported Ghia column has a value");
                (
                    <T as FloatElement>::from_f64(*x),
                    <T as FloatElement>::from_f64(v),
                )
            })
            .collect()
    }

    /// DEPRECATED: use ghia_u_centerline or ghia_v_centerline
    pub fn ghia_reference_data(&self, re: T) -> BenchmarkResult<T> {
        let mut result = BenchmarkResult::new("Ghia et al. Reference");
        let data = self.ghia_u_centerline(re);
        result.values = data.into_iter().map(|(_, u)| u).collect();
        result
    }
}

/// Largest change of a velocity component. Not finite if a value is not.
fn largest_change<T: CfdScalar + Copy>(
    current: &Array2D<Vector2<T>>,
    previous: &Array2D<Vector2<T>>,
) -> T {
    let mut largest = T::ZERO;
    for (current, previous) in current.iter().zip(previous.iter()) {
        for component in 0..2 {
            let change = <T as NumericElement>::abs(current[component] - previous[component]);
            if change > largest || !<T as NumericElement>::is_finite(change) {
                largest = change;
            }
        }
    }
    largest
}

/// Linear interpolation of equidistant `samples` on `[0, 1]`.
fn interpolate<T: RealField + Copy + FloatElement>(samples: &[T], position: f64) -> T {
    let scaled = position * (samples.len() - 1) as f64;
    let node = (scaled as usize).min(samples.len() - 2);
    let weight = <T as FloatElement>::from_f64(scaled - node as f64);
    samples[node] + weight * (samples[node + 1] - samples[node])
}

impl<T: RealField + Copy + FloatElement> LidDrivenCavity<T> {
    /// Root mean square deviations of `u` and `v` on the two centrelines from Ghia's tables,
    /// relative to the lid velocity.
    ///
    /// `values` has the layout of [`Benchmark::run`]. Returns `None` without a table for
    /// `reynolds`, or if `values` has fewer than two nodes per centreline.
    pub fn ghia_deviation(&self, reynolds: T, values: &[T]) -> Option<[T; 2]> {
        let nodes = values.len() / 2;
        if !Self::has_ghia_reference(reynolds) || nodes < 2 || values.len() % 2 != 0 {
            return None;
        }
        let deviation = |computed: &[T], table: Vec<(T, T)>| {
            let count = <T as FloatElement>::from_f64(table.len() as f64);
            let squares = table.iter().fold(T::ZERO, |sum, &(position, expected)| {
                let position = <T as NumericElement>::to_f64(position);
                let error = interpolate(computed, position) / self.lid_velocity - expected;
                sum + error * error
            });
            <T as NumericElement>::sqrt(squares / count)
        };
        let (u, v) = values.split_at(nodes);
        Some([
            deviation(u, self.ghia_u_centerline(reynolds)),
            deviation(v, self.ghia_v_centerline(reynolds)),
        ])
    }
}

impl<T: CfdScalar + Copy + FloatElement> LidDrivenCavity<T> {
    /// Number of time steps per unit of time `L/U`, from the time step of `config` or from
    /// the stability limit.
    ///
    /// The scheme is explicit, with upwind convection and central diffusion. No velocity
    /// exceeds that of the lid, so `Δt (4/(Re h²) + 2/h) ≤ 1` is sufficient if all terms are at
    /// one level of time, in units of `L` and `U`. The solver mixes the levels in the
    /// convection (#740), for which this is not a proof. The mixture does not change the
    /// steady solution, and `run` returns an error if the solution diverges.
    fn steps_per_unit(&self, config: &BenchmarkConfig<T>, spacing: f64) -> Result<usize> {
        let f64_of = <T as NumericElement>::to_f64;
        let diffusion = 4.0 / (f64_of(self.reynolds) * spacing * spacing);
        let limit = 1.0 / (diffusion + 2.0 / spacing);
        let step = config.time_step.map_or(STEP_FRACTION * limit, |step| {
            f64_of(step * self.lid_velocity / self.size)
        });
        if !(step > 0.0 && step <= limit) {
            return Err(Error::InvalidConfiguration(format!(
                "lid-driven cavity: the time step must be positive and at most {limit:e} L/U on this grid, got {step:e} L/U"
            )));
        }
        Ok((1.0 / step).ceil() as usize)
    }
}

impl<T: CfdScalar + Copy + FloatElement> Benchmark<T> for LidDrivenCavity<T> {
    fn name(&self) -> &'static str {
        "Lid-Driven Cavity"
    }

    fn description(&self) -> &'static str {
        "2D incompressible flow in a square cavity with a moving lid"
    }

    /// Solve the flow, starting from rest.
    ///
    /// An iteration covers one unit of time `L/U`, which is as many time steps as the
    /// stability of the grid needs. The residual of an iteration is the largest change of a
    /// velocity component, relative to the lid velocity. The run ends when it is below
    /// `tolerance`, or after `max_iterations`.
    ///
    /// * `resolution` is the number of nodes on each side, with those on the walls.
    /// * `reynolds_number` must be that of the benchmark.
    /// * `time_step` is optional and must be stable.
    /// * `parallel` has no effect, the solver is serial.
    ///
    /// `values` holds `u` at the nodes of the vertical centreline from bottom to top, and
    /// then `v` at the nodes of the horizontal centreline from left to right. `errors` holds
    /// the result of [`LidDrivenCavity::ghia_deviation`] if there is one.
    ///
    /// # Errors
    /// Rejects a size, a lid velocity or a Reynolds number that is not positive and finite,
    /// a configuration for another Reynolds number, and a time step that is not stable.
    /// Returns an error if the solution diverges.
    fn run(&self, config: &BenchmarkConfig<T>) -> Result<BenchmarkResult<T>> {
        let positive = |value: T| <T as NumericElement>::is_finite(value) && value > T::ZERO;
        if ![self.size, self.lid_velocity, self.reynolds]
            .into_iter()
            .all(positive)
        {
            return Err(Error::InvalidConfiguration(format!(
                "lid-driven cavity: size, lid velocity and Reynolds number must be positive and finite, got {:?}, {:?} and {:?}",
                self.size, self.lid_velocity, self.reynolds
            )));
        }
        if config.reynolds_number != self.reynolds {
            return Err(Error::InvalidConfiguration(format!(
                "lid-driven cavity: the benchmark has the Reynolds number {:?} and the configuration {:?}",
                self.reynolds, config.reynolds_number
            )));
        }

        // The solver works in units of the cavity and of the lid velocity.
        let nodes = config.resolution;
        let grid = StructuredGrid2D::<T>::unit_square(nodes, nodes)?;
        let steps = self.steps_per_unit(config, <T as NumericElement>::to_f64(grid.dx))?;
        let time_step = <T as FloatElement>::from_f64(1.0 / steps as f64);
        // Optimal relaxation of the Poisson equation on a square (Young, 1954)
        let relaxation = 2.0 / (1.0 + (std::f64::consts::PI / (nodes - 1) as f64).sin());
        let solver_config = VorticityStreamConfig {
            base: SolverConfig::builder()
                .max_iterations(10 * nodes)
                .tolerance(config.tolerance)
                .time_step(time_step)
                .build(),
            time_step,
            stream_tolerance: config.tolerance,
            vorticity_tolerance: config.tolerance,
            sor_omega: <T as FloatElement>::from_f64(relaxation),
        };
        let mut solver = VorticityStreamSolver::try_new(solver_config, &grid, self.reynolds)?;
        solver.initialize_lid_driven_cavity(T::ONE)?;

        let start = Instant::now();
        let mut convergence = Vec::new();
        let mut previous = solver.velocity_field().clone();
        for _ in 0..config.max_iterations {
            for _ in 0..steps {
                solver.step()?;
            }
            let change = largest_change(solver.velocity_field(), &previous);
            if !<T as NumericElement>::is_finite(change) {
                return Err(Error::Solver(
                    "lid-driven cavity: the solution diverged".to_string(),
                ));
            }
            convergence.push(change);
            if change < config.tolerance {
                break;
            }
            previous.copy_from(solver.velocity_field());
        }

        // An even number of nodes has two next to the centreline.
        let velocity = solver.velocity_field();
        let (before, after) = ((nodes - 1) / 2, nodes / 2);
        let mean = |a: T, b: T| <T as FloatElement>::from_f64(0.5) * (a + b) * self.lid_velocity;
        let mut result = BenchmarkResult::new(self.name());
        result.values = (0..nodes)
            .map(|j| mean(velocity[(before, j)][0], velocity[(after, j)][0]))
            .chain((0..nodes).map(|i| mean(velocity[(i, before)][1], velocity[(i, after)][1])))
            .collect();
        result.convergence = convergence;
        result.execution_time = start.elapsed().as_secs_f64();
        result
            .metrics
            .insert(REYNOLDS_METRIC.to_string(), self.reynolds);
        if let Some([u, v]) = self.ghia_deviation(self.reynolds, &result.values) {
            result.errors = vec![u, v];
        }
        Ok(result)
    }

    /// Ghia's tables for the Reynolds number of the benchmark: `u` at the stations of
    /// [`LidDrivenCavity::ghia_u_centerline`], then `v` at those of
    /// [`LidDrivenCavity::ghia_v_centerline`].
    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        if !Self::has_ghia_reference(self.reynolds) {
            return None;
        }
        let mut result = BenchmarkResult::new("Ghia et al. (1982)");
        result.values = self
            .ghia_u_centerline(self.reynolds)
            .into_iter()
            .chain(self.ghia_v_centerline(self.reynolds))
            .map(|(_, value)| value * self.lid_velocity)
            .collect();
        result
            .metrics
            .insert(REYNOLDS_METRIC.to_string(), self.reynolds);
        Some(result)
    }

    /// Whether the result is steady and both centrelines agree with Ghia's tables, with a
    /// root mean square deviation of at most 2% of the lid velocity.
    ///
    /// # Errors
    /// Returns an error if there is no table for the Reynolds number of the result.
    fn validate(&self, result: &BenchmarkResult<T>) -> Result<bool> {
        let reynolds = result
            .metrics
            .get(REYNOLDS_METRIC)
            .copied()
            .unwrap_or(self.reynolds);
        if !Self::has_ghia_reference(reynolds) {
            return Err(Error::InvalidInput(format!(
                "lid-driven cavity: Ghia et al. have no table for the Reynolds number {reynolds:?}"
            )));
        }
        let steady = result
            .convergence
            .last()
            .is_some_and(|&change| change <= <T as FloatElement>::from_f64(STEADY_TOLERANCE));
        let accurate = self
            .ghia_deviation(reynolds, &result.values)
            .is_some_and(|deviations| {
                let limit = <T as FloatElement>::from_f64(GHIA_TOLERANCE);
                deviations.into_iter().all(|deviation| deviation <= limit)
            });
        Ok(steady && accurate)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    fn config(resolution: usize) -> BenchmarkConfig<f64> {
        BenchmarkConfig {
            resolution,
            tolerance: 1e-5,
            max_iterations: 100,
            ..BenchmarkConfig::default()
        }
    }

    /// The solution approaches Ghia's tables with the grid. The coarse one is not valid.
    #[test]
    fn solution_agrees_with_ghia_at_reynolds_100() {
        let cavity = LidDrivenCavity::<f64>::new(1.0, 1.0, 100.0);
        let [coarse, fine] = [9, 33].map(|nodes| cavity.run(&config(nodes)).expect("a solution"));
        for result in [&coarse, &fine] {
            assert!(result.convergence.last().is_some_and(|&last| last < 1e-5));
        }
        assert!(fine.convergence.len() < 40);
        assert!(
            fine.errors[0] < 0.012 && fine.errors[1] < 0.008,
            "{:?}",
            fine.errors
        );
        assert!(
            coarse.errors[0] > 3.0 * fine.errors[0],
            "{:?}",
            coarse.errors
        );
        assert!(cavity.validate(&fine).expect("a table for Re = 100"));
        assert!(!cavity.validate(&coarse).expect("a table for Re = 100"));
    }

    /// A valid result is not valid any more after one of its parts is wrong.
    #[test]
    fn validation_checks_steadiness_and_both_centrelines() {
        let cavity = LidDrivenCavity::<f64>::new(1.0, 1.0, 100.0);
        let valid = |result: &BenchmarkResult<f64>| cavity.validate(result).expect("a table");
        let nodes = 33;
        let solution = cavity.run(&config(nodes)).expect("a solution");
        assert!(valid(&solution));

        for change in [2.0 * STEADY_TOLERANCE, f64::NAN] {
            let mut unsteady = solution.clone();
            unsteady.convergence.push(change);
            assert!(!valid(&unsteady), "last change {change}");
        }
        let mut without_history = solution.clone();
        without_history.convergence.clear();
        assert!(!valid(&without_history));

        for (centreline, range) in [("u", 0..nodes), ("v", nodes..2 * nodes)] {
            let mut wrong = solution.clone();
            for value in &mut wrong.values[range] {
                *value += 2.0 * GHIA_TOLERANCE;
            }
            assert!(!valid(&wrong), "{centreline}");
        }
    }

    /// A time step of the configuration replaces that of the stability limit, and it is a time
    /// in the units of the cavity.
    #[test]
    fn time_step_of_the_configuration_has_an_effect() {
        // The first unit of time, which depends on the time step
        let start = |cavity: LidDrivenCavity<f64>, time_step| {
            let config = BenchmarkConfig {
                time_step,
                max_iterations: 1,
                ..config(17)
            };
            cavity.run(&config).expect("a stable time step").convergence[0]
        };
        let unit = || LidDrivenCavity::<f64>::new(1.0, 1.0, 100.0);
        let [automatic, coarse, fine] =
            [None, Some(1.0 / 53.0), Some(1.0 / 200.0)].map(|step| start(unit(), step));
        // 0.8 of the limit 0.0237 gives 53 steps.
        assert_relative_eq!(automatic, coarse, epsilon = 1e-14);
        assert!((fine - coarse).abs() > 1e-4, "{fine} and {coarse}");
        // Here the unit of time is 4 ms.
        let scaled = LidDrivenCavity::<f64>::new(1e-3, 0.25, 100.0);
        assert_relative_eq!(start(scaled, Some(4e-3 / 200.0)), fine, epsilon = 1e-12);
    }

    /// The fields of a cavity at rest, which this benchmark used to return and to accept, and
    /// a flow that is not steady are not valid.
    #[test]
    fn wrong_results_are_not_valid() {
        let cavity = LidDrivenCavity::<f64>::new(1.0, 1.0, 100.0);
        let mut at_rest = BenchmarkResult::new("at rest");
        at_rest.values = vec![0.0; 66];
        at_rest.convergence = vec![0.0];
        assert!(!cavity.validate(&at_rest).expect("a table for Re = 100"));
        at_rest.values.clear();
        assert!(!cavity.validate(&at_rest).expect("a table for Re = 100"));

        let limited = BenchmarkConfig {
            max_iterations: 2,
            ..config(17)
        };
        let result = cavity.run(&limited).expect("a solution");
        assert_eq!(result.convergence.len(), 2);
        assert!(result.convergence[1] > 1e-3);
        assert!(!cavity.validate(&result).expect("a table for Re = 100"));

        // No table, so nothing to compare with
        let cavity = LidDrivenCavity::<f64>::new(1.0, 1.0, 250.0);
        assert!(cavity.reference_solution().is_none());
        assert!(cavity.validate(&at_rest).is_err());
    }

    /// The Reynolds number alone determines the flow in units of the lid velocity.
    #[test]
    fn solution_scales_with_the_lid_velocity() {
        let unit = LidDrivenCavity::<f64>::new(1.0, 1.0, 100.0);
        let scaled = LidDrivenCavity::<f64>::new(1e-3, 0.25, 100.0);
        let [unit, scaled] = [unit, scaled].map(|cavity| cavity.run(&config(9)).expect("valid"));
        assert_eq!(unit.convergence.len(), scaled.convergence.len());
        for (unit, scaled) in unit.values.iter().zip(&scaled.values) {
            assert_relative_eq!(0.25 * unit, *scaled, epsilon = 1e-14);
        }
        assert_relative_eq!(unit.errors[0], scaled.errors[0], epsilon = 1e-12);
    }

    #[test]
    fn invalid_configurations_are_rejected() {
        let cavity = LidDrivenCavity::<f64>::new(1.0, 1.0, 100.0);
        // The limit of 17 nodes is 1/(4/(100/16²) + 2 · 16) = 0.0237.
        for step in [0.0, -1e-3, f64::NAN, 0.024] {
            let config = BenchmarkConfig {
                time_step: Some(step),
                ..config(17)
            };
            assert!(cavity.run(&config).is_err(), "time step {step}");
        }
        let other_reynolds = BenchmarkConfig {
            reynolds_number: 400.0,
            ..config(17)
        };
        assert!(cavity.run(&other_reynolds).is_err());
        assert!(cavity.run(&config(2)).is_err());
        for (size, velocity, reynolds) in [(0.0, 1.0, 100.0), (1.0, -1.0, 100.0), (1.0, 1.0, 0.0)] {
            let config = BenchmarkConfig {
                reynolds_number: reynolds,
                ..config(17)
            };
            let cavity = LidDrivenCavity::new(size, velocity, reynolds);
            assert!(cavity.run(&config).is_err());
        }
    }
}
