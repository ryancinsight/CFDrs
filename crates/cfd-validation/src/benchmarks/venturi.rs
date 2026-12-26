//! 2D Venturi Flow benchmark with cavitation inception
//!
//! Not implemented: the momentum equations of the 2D SIMPLE solver count the convection
//! across the stream twice (#661).

use super::{Benchmark, BenchmarkConfig, BenchmarkResult, not_implemented};
use crate::geometry::Venturi2D;
use cfd_core::CfdScalar;
use cfd_core::error::Result;
use cfd_core::physics::constants::physics::thermo::P_ATM;
use cfd_core::physics::fluid::blood::constants::BLOOD_DENSITY;
use eunomia::{FloatElement, RealField};

/// Why there is no solution of this flow yet
const BLOCKER: &str = "the momentum equations of the 2D SIMPLE solver count the convection across the stream twice (#661)";

/// Vapour pressure of water at 20 °C in Pa
const VAPOR_PRESSURE: f64 = 2339.0;

/// 2D Venturi Flow benchmark
///
/// There is no solution of this flow yet. The former one had neither an inflow nor a
/// viscosity, so the fluid was at rest. `cfd_2d::solvers::VenturiSolver2D` solves the flow,
/// but its momentum equations count the convection across the stream twice (#661).
pub struct VenturiFlow<T: RealField + Copy> {
    name: String,
    geometry: Venturi2D<T>,
}

impl<T: CfdScalar + std::fmt::LowerExp> VenturiFlow<T>
where
    T: FloatElement,
{
    /// Create a new Venturi flow benchmark
    pub fn new(inlet_width: T, throat_width: T) -> Self {
        Self {
            name: "2D Venturi Flow".to_string(),
            geometry: Venturi2D::new(
                inlet_width,
                throat_width,
                inlet_width * <T as FloatElement>::from_f64(1.5), // Converge length
                throat_width * <T as FloatElement>::from_f64(1.0), // Throat length
                inlet_width * <T as FloatElement>::from_f64(3.0), // Diverge length (longer for recovery)
            ),
        }
    }

    /// The channel of the benchmark
    pub fn geometry(&self) -> &Venturi2D<T> {
        &self.geometry
    }
}

impl<T: CfdScalar + std::fmt::LowerExp> Benchmark<T> for VenturiFlow<T>
where
    T: FloatElement,
{
    fn name(&self) -> &str {
        &self.name
    }

    fn description(&self) -> &'static str {
        "2D venturi flow of Casson blood. Not implemented (#661)."
    }

    /// # Errors
    /// Always returns [`Error::NotImplemented`](cfd_core::error::Error::NotImplemented).
    fn run(&self, _config: &BenchmarkConfig<T>) -> Result<BenchmarkResult<T>> {
        Err(not_implemented(&self.name, BLOCKER))
    }

    /// Mean velocity and cavitation number in the throat, for a mean velocity of 1 m/s at the
    /// inlet and atmospheric pressure, from continuity in a plane channel and Bernoulli's
    /// equation.
    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        let half = <T as FloatElement>::from_f64(0.5);
        let ratio = self.geometry.inlet_width / self.geometry.throat_width;
        let dynamic_pressure =
            half * <T as FloatElement>::from_f64(BLOOD_DENSITY.into_base()) * ratio * ratio;
        let pressure = <T as FloatElement>::from_f64(P_ATM - VAPOR_PRESSURE)
            - dynamic_pressure * (T::ONE - T::ONE / (ratio * ratio));
        let mut reference = BenchmarkResult::new(&self.name);
        reference
            .metrics
            .insert("throat_velocity_analytic".to_string(), ratio);
        reference
            .metrics
            .insert("cavitation_number".to_string(), pressure / dynamic_pressure);
        Some(reference)
    }

    /// # Errors
    /// Always returns [`Error::NotImplemented`](cfd_core::error::Error::NotImplemented).
    fn validate(&self, _result: &BenchmarkResult<T>) -> Result<bool> {
        Err(not_implemented(&self.name, BLOCKER))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The throat of half the width doubles the velocity. The former value was four times that
    /// of the inlet, for a tube.
    #[test]
    fn reference_is_that_of_a_plane_channel() {
        let reference = VenturiFlow::<f64>::new(20.0, 10.0)
            .reference_solution()
            .expect("a reference");
        assert!((reference.metrics["throat_velocity_analytic"] - 2.0).abs() < 1e-12);
        // (101325 - 2339 - 1060/2 (2² - 1)) / (1060/2 · 2²)
        let expected = (P_ATM - 2339.0 - 530.0 * 3.0) / (530.0 * 4.0);
        assert!((reference.metrics["cavitation_number"] - expected).abs() < 1e-9);
    }
}
