//! 2D Bifurcation Flow benchmark with non-Newtonian blood rheology
//!
//! Not implemented: the outlets of the 2D bifurcation solver close with refinement (#650).

use super::{Benchmark, BenchmarkConfig, BenchmarkResult, not_implemented};
use crate::geometry::Bifurcation2D;
use cfd_core::CfdScalar;
use cfd_core::error::Result;
use eunomia::{FloatElement, RealField};

/// Why there is no solution of this flow yet
const BLOCKER: &str = "the outlets of the 2D bifurcation solver close with refinement (#650)";

/// 2D Bifurcation Flow benchmark
///
/// There is no solution of this flow yet. The former one had neither an inflow nor a
/// viscosity, so the fluid was at rest. `cfd_2d::solvers::BifurcationSolver2D` solves the
/// flow, but the outlets of its angled daughters close with refinement (#650).
pub struct BifurcationFlow<T: RealField + Copy> {
    name: String,
    geometry: Bifurcation2D<T>,
}

impl<T: CfdScalar + std::fmt::LowerExp> BifurcationFlow<T>
where
    T: FloatElement,
{
    /// Create a new bifurcation flow benchmark
    pub fn new(width: T, length: T, angle: T) -> Self {
        // Use Murray's law for optimal daughter diameters: D_daughter = D_parent / 2^(1/3) ≈ 0.7937 * D_parent
        let murray_factor = <T as FloatElement>::from_f64(0.79370052598);
        let daughter_width = width * murray_factor;

        Self {
            name: "2D Bifurcation Flow".to_string(),
            geometry: Bifurcation2D::new_symmetric(
                width,
                length,
                daughter_width,
                length * <T as FloatElement>::from_f64(1.5),
                angle,
            ),
        }
    }

    /// The channel of the benchmark
    pub fn geometry(&self) -> &Bifurcation2D<T> {
        &self.geometry
    }
}

impl<T: CfdScalar + std::fmt::LowerExp> Benchmark<T> for BifurcationFlow<T>
where
    T: FloatElement,
{
    fn name(&self) -> &str {
        &self.name
    }

    fn description(&self) -> &'static str {
        "Symmetric 2D bifurcation flow of Casson blood. Not implemented (#650)."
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
