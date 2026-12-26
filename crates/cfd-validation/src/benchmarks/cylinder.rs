//! Flow over cylinder benchmark problem
//!
//! Reference: Schäfer & Turek (1996) "Benchmark computations of laminar flow
//! around a cylinder"
//!
//! The solution is not implemented: the forces of the 2D immersed boundary method are wrong
//! (#707), and the momentum equations of the 2D SIMPLE solver count the convection across the
//! stream twice (#661).

use super::{Benchmark, BenchmarkConfig, BenchmarkResult, not_implemented};
use crate::scalar;
use cfd_core::error::Result;
use eunomia::{FloatElement, RealField};

/// Why there is no solution of this flow yet
const BLOCKER: &str = "the 2D immersed boundary method spreads wrong forces (#707) and the SIMPLE solver counts the convection across the stream twice (#661)";

/// Flow over cylinder benchmark
///
/// There is no solution of this flow yet (#661, #707): [`run`](Benchmark::run) returns an
/// error. It used to return a drag coefficient of 1 without solving anything.
/// [`validate`](Benchmark::validate) compares coefficients from elsewhere with the reference.
pub struct FlowOverCylinder<T: RealField + Copy> {
    /// Cylinder diameter
    pub diameter: T,
    /// Domain dimensions (length, height)
    pub domain: (T, T),
    /// Inlet velocity
    pub inlet_velocity: T,
}

impl<T: RealField + Copy> FlowOverCylinder<T> {
    /// Create a new flow over cylinder benchmark
    pub fn new(diameter: T, domain: (T, T), inlet_velocity: T) -> Self {
        Self {
            diameter,
            domain,
            inlet_velocity,
        }
    }

    /// Calculate Strouhal number from vortex shedding frequency
    pub fn calculate_strouhal(&self, frequency: T) -> T {
        // St = f*D/U
        frequency * self.diameter / self.inlet_velocity
    }
}

impl<T: RealField + Copy + FloatElement> Benchmark<T> for FlowOverCylinder<T> {
    fn name(&self) -> &'static str {
        "Flow Over Cylinder"
    }

    fn description(&self) -> &'static str {
        "2D laminar flow around a circular cylinder"
    }

    /// # Errors
    /// Always returns [`Error::NotImplemented`](cfd_core::error::Error::NotImplemented).
    fn run(&self, _config: &BenchmarkConfig<T>) -> Result<BenchmarkResult<T>> {
        Err(not_implemented(self.name(), BLOCKER))
    }

    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        // Reference values from Schäfer & Turek (1996)
        // "Benchmark computations of laminar flow around a cylinder"
        //
        // Benchmark 2D-1 (steady flow, Re=20):
        // - Drag coefficient Cd: 5.57 ± 0.01
        // - Lift coefficient Cl: 0.0106 ± 0.0001 (asymmetry effects)
        // - Pressure difference: 0.117 ± 0.001
        //
        // Benchmark 2D-2 (unsteady flow, Re=100):
        // - Drag coefficient Cd: 3.22 ± 0.05 (mean)
        // - Lift coefficient Cl: ±1.0 ± 0.05 (amplitude)
        // - Strouhal number St: 0.295 ± 0.005
        //
        // For general implementation, we provide Re=20 steady reference
        // as the baseline validation case

        let reference_cd = <T as FloatElement>::from_f64(5.57);
        let reference_cl = <T as FloatElement>::from_f64(0.0106);

        Some(BenchmarkResult {
            name: "Flow Over Cylinder (Schäfer & Turek 1996, Re=20)".to_string(),
            values: vec![reference_cd, reference_cl],
            errors: vec![
                <T as FloatElement>::from_f64(0.01),   // Cd uncertainty
                <T as FloatElement>::from_f64(0.0001), // Cl uncertainty
            ],
            convergence: vec![],
            execution_time: 0.0,
            metrics: std::collections::HashMap::new(),
            metadata: std::collections::HashMap::new(),
        })
    }

    /// Whether the drag coefficient is within 5% of the reference for Re = 20, the lift
    /// coefficient below 0.1, and the solution converged. `values` holds both coefficients.
    fn validate(&self, result: &BenchmarkResult<T>) -> Result<bool> {
        // Validate against Schäfer & Turek reference drag and lift coefficients
        if result.values.len() < 2 {
            return Ok(false);
        }

        let computed_cd = result.values[0];
        let computed_cl = result.values[1];

        // Get reference solution. Reference lift is near-zero for Re=20,
        // so only drag is validated against it.
        if let Some(reference) = self.reference_solution() {
            let reference_cd = reference.values[0];

            // Validation criteria based on Schäfer & Turek benchmark tolerances
            // Allow 5% error for drag coefficient (robust for different numerical schemes)
            let cd_tolerance = <T as FloatElement>::from_f64(0.05); // 5% relative error
            let cd_relative_error = scalar::abs(computed_cd - reference_cd) / reference_cd;
            let cd_valid = cd_relative_error <= cd_tolerance;

            // For lift coefficient at Re=20, expect near-zero with absolute tolerance
            // (symmetry breaking is minimal at low Re)
            let cl_tolerance = <T as FloatElement>::from_f64(0.1); // Absolute tolerance for near-zero value
            let cl_valid = scalar::abs(computed_cl) < cl_tolerance;

            // Additional sanity checks
            let cd_physically_reasonable = computed_cd > scalar::zero::<T>()
                && computed_cd < <T as FloatElement>::from_f64(20.0);
            let cl_physically_reasonable =
                scalar::abs(computed_cl) < <T as FloatElement>::from_f64(5.0);

            // Check convergence occurred
            let converged = if let Some(last_residual) = result.convergence.last() {
                scalar::abs(*last_residual) < <T as FloatElement>::from_f64(1e-4)
            } else {
                false
            };

            return Ok(cd_valid
                && cl_valid
                && cd_physically_reasonable
                && cl_physically_reasonable
                && converged);
        }

        // Fallback: basic sanity checks without reference
        let cd_physically_reasonable =
            computed_cd > scalar::zero::<T>() && computed_cd < <T as FloatElement>::from_f64(20.0);
        let cl_physically_reasonable =
            scalar::abs(computed_cl) < <T as FloatElement>::from_f64(5.0);

        // Check convergence
        let converged = if let Some(last_residual) = result.convergence.last() {
            scalar::abs(*last_residual) < <T as FloatElement>::from_f64(1e-4)
        } else {
            false
        };

        Ok(cd_physically_reasonable && cl_physically_reasonable && converged)
    }
}
