//! 3D Serpentine flow benchmark with Dean vortex validation
//!
//! Runs `SerpentineSolver3D`. Its solution is not validated: the solver reports the
//! configured pressure drop as that of the solution, and computes the Dean number from the
//! configuration (#749).

use super::super::{Benchmark, BenchmarkConfig, BenchmarkResult, not_implemented};
use crate::geometry::threed::Serpentine3D;
use cfd_3d::serpentine::{SerpentineConfig3D, SerpentineSolver3D};
use cfd_core::CfdScalar;
use cfd_core::physics::fluid::blood::CarreauYasudaBlood;
use cfd_mesh::SerpentineMeshBuilder;
use eunomia::NumericElement;

/// Why the solution of this flow cannot be validated yet
const BLOCKER: &str =
    "the 3D serpentine solver reports the configured pressure drop as that of the solution (#749)";

/// 3D Serpentine Flow benchmark
///
/// [`run`](Benchmark::run) solves the flow with `SerpentineSolver3D`, but
/// [`validate`](Benchmark::validate) returns an error (#749): both metrics follow from the
/// configuration, not from the solution.
pub struct SerpentineFlow3D<T: CfdScalar + cfd_mesh::domain::core::Scalar> {
    /// The 3D serpentine geometry
    pub geometry: Serpentine3D<T>,
}

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar> SerpentineFlow3D<T> {
    /// Create a new 3D serpentine flow benchmark
    pub fn new(geometry: Serpentine3D<T>) -> Self {
        Self { geometry }
    }
}

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar> Benchmark<T> for SerpentineFlow3D<T> {
    fn name(&self) -> &'static str {
        "3D Serpentine Micromixer Flow"
    }

    fn description(&self) -> &'static str {
        "3D Serpentine Micromixer flow with Dean vortices and blood rheology. Not validated (#749)."
    }

    fn run(&self, _config: &BenchmarkConfig<T>) -> cfd_core::error::Result<BenchmarkResult<T>> {
        let mut result = BenchmarkResult::new(self.name());

        // 1. Setup Mesh Builder
        let builder = SerpentineMeshBuilder::new(
            <T as NumericElement>::to_f64(self.geometry.diameter),
            <T as NumericElement>::to_f64(self.geometry.amplitude),
            <T as NumericElement>::to_f64(self.geometry.wavelength),
        )
        .with_periods(self.geometry.num_periods);

        // 2. Setup Solver
        let solver_config = SerpentineConfig3D {
            resolution: (80, 6),
            ..SerpentineConfig3D::default()
        };

        let solver = SerpentineSolver3D::new(builder, solver_config);

        // 3. Run
        let blood = CarreauYasudaBlood::<T>::normal_blood();
        let solution = solver.solve(blood)?;

        result
            .metrics
            .insert("Total Pressure Drop".to_string(), solution.dp_total);
        result
            .metrics
            .insert("Dean Number".to_string(), solution.dean_number);

        Ok(result)
    }

    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        None
    }

    /// # Errors
    /// Always returns [`Error::NotImplemented`](cfd_core::error::Error::NotImplemented).
    fn validate(&self, _result: &BenchmarkResult<T>) -> cfd_core::error::Result<bool> {
        Err(not_implemented(self.name(), BLOCKER))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use cfd_core::error::Error;

    /// The solver runs, and its result has no verdict.
    #[test]
    fn solution_is_not_validated() {
        let geometry = Serpentine3D::new(100e-6, 50e-6, 400e-6, 2);
        let benchmark = SerpentineFlow3D::new(geometry);
        let result = benchmark
            .run(&BenchmarkConfig::default())
            .expect("3D serpentine solve failed");
        let error = benchmark.validate(&result).expect_err("no verdict");
        assert!(matches!(&error, Error::NotImplemented(reason) if reason.contains("#749")));
    }
}
