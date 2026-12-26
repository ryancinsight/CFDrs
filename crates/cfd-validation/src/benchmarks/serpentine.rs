//! 2D Serpentine Flow benchmark with non-Newtonian blood rheology
//!
//! Not implemented: the channel of the 2D serpentine solver is open at every bend (#700).

use super::{Benchmark, BenchmarkConfig, BenchmarkResult, not_implemented};
use crate::geometry::Serpentine2D;
use cfd_core::CfdScalar;
use cfd_core::error::Result;
use eunomia::{FloatElement, RealField};

/// Why there is no solution of this flow yet
const BLOCKER: &str = "the channel of the 2D serpentine solver is open at every bend (#700)";

/// 2D Serpentine Flow benchmark
///
/// There is no solution of this flow yet. The former one had neither an inflow nor a
/// viscosity, so the fluid was at rest. `cfd_2d::solvers::SerpentineSolver2D` opens the
/// channel to the edges of the domain in every cycle (#700).
pub struct SerpentineFlow<T: RealField + Copy> {
    name: String,
    geometry: Serpentine2D<T>,
}

impl<T: CfdScalar + std::fmt::LowerExp> SerpentineFlow<T>
where
    T: FloatElement,
{
    /// Create a new Serpentine flow benchmark
    pub fn new(width: T, amplitude: T, period_length: T, periods: usize) -> Self {
        Self {
            name: "2D Serpentine Flow".to_string(),
            geometry: Serpentine2D::new(width, amplitude, period_length, periods),
        }
    }

    /// The channel of the benchmark
    pub fn geometry(&self) -> &Serpentine2D<T> {
        &self.geometry
    }
}

impl<T: CfdScalar + std::fmt::LowerExp> Benchmark<T> for SerpentineFlow<T>
where
    T: FloatElement,
{
    fn name(&self) -> &str {
        &self.name
    }

    fn description(&self) -> &'static str {
        "2D serpentine flow of Carreau-Yasuda blood. Not implemented (#700)."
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
