//! 2D Trifurcation Flow benchmark with non-Newtonian blood rheology
//!
//! Not implemented: the outlets of the 2D branching solver close with refinement (#650).

use super::{Benchmark, BenchmarkConfig, BenchmarkResult, not_implemented};
use crate::geometry::Trifurcation2D;
use cfd_core::CfdScalar;
use cfd_core::error::Result;
use eunomia::{FloatElement, RealField};

/// Why there is no solution of this flow yet
const BLOCKER: &str = "the outlets of the 2D branching solver close with refinement (#650)";

/// 2D Trifurcation Flow benchmark
///
/// There is no solution of this flow yet. The former one had neither an inflow nor a
/// viscosity, so the fluid was at rest. `cfd_2d::solvers::NFurcationSolver2D` solves the
/// flow, but the outlets of its angled daughters close with refinement (#650).
pub struct TrifurcationFlow<T: RealField + Copy> {
    name: String,
    geometry: Trifurcation2D<T>,
}

impl<T: CfdScalar + std::fmt::LowerExp> TrifurcationFlow<T>
where
    T: FloatElement,
{
    /// Create a new trifurcation flow benchmark
    pub fn new(width: T, length: T, angle: T) -> Self {
        // Extended Murray's Law: D_parent^3 = 3 * D_daughter^3
        // D_daughter = D_parent / 3^(1/3) ≈ 0.693 * D_parent
        let murray_factor = <T as FloatElement>::from_f64(0.69336127435);
        let daughter_width = width * murray_factor;

        Self {
            name: "2D Trifurcation Flow".to_string(),
            geometry: Trifurcation2D::new_symmetric(
                width,
                length,
                daughter_width,
                length * <T as FloatElement>::from_f64(1.5),
                angle,
            ),
        }
    }

    /// The channel of the benchmark
    pub fn geometry(&self) -> &Trifurcation2D<T> {
        &self.geometry
    }
}

impl<T: CfdScalar + std::fmt::LowerExp> Benchmark<T> for TrifurcationFlow<T>
where
    T: FloatElement,
{
    fn name(&self) -> &str {
        &self.name
    }

    fn description(&self) -> &'static str {
        "Symmetric 2D trifurcation flow of Casson blood. Not implemented (#650)."
    }

    /// # Errors
    /// Always returns [`Error::NotImplemented`](cfd_core::error::Error::NotImplemented).
    fn run(&self, _config: &BenchmarkConfig<T>) -> Result<BenchmarkResult<T>> {
        Err(not_implemented(&self.name, BLOCKER))
    }

    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        None
    }

    /// # Errors
    /// Always returns [`Error::NotImplemented`](cfd_core::error::Error::NotImplemented).
    fn validate(&self, _result: &BenchmarkResult<T>) -> Result<bool> {
        Err(not_implemented(&self.name, BLOCKER))
    }
}
