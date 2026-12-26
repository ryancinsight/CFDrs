//! Validation tools for 3D Serpentine channel simulations
//!
//! Provides validation for Dean flow physics and mass conservation in
//! curved serpentine channels.
//!
//! # Theorem — Dean Instability Criterion (Dean 1927)
//!
//! Secondary (Dean) vortices form when the Dean number exceeds a
//! critical threshold:
//!
//! ```text
//! De = Re · √(D / 2R) > De_cr ≈ 36
//! ```
//!
//! For $De < De_{cr}$, axial flow remains unidirectional. For $De > De_{cr}$,
//! a pair of counter-rotating vortices appears in the cross-section. The
//! transition is validated by checking secondary velocity magnitude.

use super::solver::{SerpentineConfig3D, SerpentineSolution3D};
use crate::scalar;
use cfd_core::error::Error;
use cfd_mesh::SerpentineMeshBuilder;
use eunomia::FloatElement;
use eunomia::RealField;
use serde::{Deserialize, Serialize};
use std::marker::PhantomData;

// ============================================================================
// Serpentine Validator
// ============================================================================

/// Validator for 3D serpentine channel flow results
pub struct SerpentineValidator3D<
    T: cfd_mesh::domain::core::Scalar + RealField + FloatElement + Copy,
> {
    /// Mesh builder holding serpentine geometry parameters
    pub mesh_builder: SerpentineMeshBuilder,
    _marker: PhantomData<T>,
}

impl<T: cfd_mesh::domain::core::Scalar + RealField + FloatElement + Copy> SerpentineValidator3D<T> {
    /// Create a new validator from the serpentine mesh builder
    pub fn new(mesh_builder: SerpentineMeshBuilder) -> Self {
        Self {
            mesh_builder,
            _marker: PhantomData,
        }
    }

    /// Validate Serpentine flow results using strictly analytical constraints
    pub fn validate_flow(
        &self,
        solution: &SerpentineSolution3D<T>,
        config: &SerpentineConfig3D<T>,
        fluid_density: T,
        fluid_viscosity: T,
    ) -> Result<SerpentineValidationResult3D<T>, Error> {
        let diameter = <T as FloatElement>::from_f64(self.mesh_builder.diameter);
        let wavelength = <T as FloatElement>::from_f64(self.mesh_builder.wavelength);
        let amplitude = <T as FloatElement>::from_f64(self.mesh_builder.amplitude);
        let k = <T as FloatElement>::from_f64(2.0 * std::f64::consts::PI) / wavelength;

        // 1. Mathematically Exact Maximum Dean Number Analysis
        // For y = A sin(kx), exact curvature kappa = |y''| / (1 + y'^2)^(3/2)
        // Max curvature occurs at peaks where y' = 0, so kappa_max = |y''| = A k^2
        let max_curvature = amplitude * k * k;
        let min_radius_of_curvature = scalar::one::<T>() / max_curvature;

        // Area for mean velocity
        let area = if config.circular {
            <T as FloatElement>::from_f64(std::f64::consts::PI / 4.0) * diameter * diameter
        } else {
            diameter * diameter
        };
        let u_mean = config.inlet_flow_rate / area;

        // Exact Reynolds number
        let kinematic_viscosity = fluid_viscosity / fluid_density;
        let reynolds_num = u_mean * diameter / kinematic_viscosity;

        // Exact Maximum Dean Number calculation
        let de_exact_max = reynolds_num
            * scalar::sqrt(
                diameter / (<T as FloatElement>::from_f64(2.0) * min_radius_of_curvature),
            );

        // Ensure the solver's calculated Dean number aligns with our analytical maximum
        let de_calc = solution.dean_number;
        let de_tolerance = de_exact_max * <T as FloatElement>::from_f64(0.05); // 5% max deviation allowance for local averaging
        let de_valid = scalar::abs(de_calc - de_exact_max) < de_tolerance;

        // 2. Analytical Pressure Continuity Bounds
        // Curved pipe minimum pressure drop is strictly bounded below by the Hagen-Poiseuille
        // straight-pipe flow projected over the exact mathematical arc length.
        let straight_length = wavelength * scalar::from_usize::<T>(self.mesh_builder.num_periods);

        let exact_straight_dp = if config.circular {
            <T as FloatElement>::from_f64(32.0) * fluid_viscosity * straight_length * u_mean
                / (diameter * diameter)
        } else {
            // Exact infinite series solution for square duct yields f*Re ≈ 56.91
            <T as FloatElement>::from_f64(28.455) * fluid_viscosity * straight_length * u_mean
                / (diameter * diameter)
                * <T as FloatElement>::from_f64(2.0)
        };

        let dp_actual = scalar::abs(solution.dp_total);
        let strictly_dissipative = dp_actual > exact_straight_dp;

        let mut result =
            SerpentineValidationResult3D::new("Serpentine Flow Validation".to_string());
        result.dp_straight = Some(exact_straight_dp);
        result.validation_passed = strictly_dissipative && de_valid;

        if !result.validation_passed {
            let mut msg = String::new();
            if !strictly_dissipative {
                use std::fmt::Write;
                let _ = write!(
                    msg,
                    "Pressure drop analytically bounded below Straight limit: Actual {dp_actual:?} vs Minimum {exact_straight_dp:?}; "
                );
            }
            if !de_valid {
                use std::fmt::Write;
                let _ = write!(
                    msg,
                    "Dean number analytical deviation failure: Solver {de_calc:?} vs Exact Max {de_exact_max:?}; "
                );
            }
            result.error_message = Some(msg);
        }

        Ok(result)
    }
}

/// Results of serpentine flow validation against analytical bounds
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct SerpentineValidationResult3D<T: cfd_mesh::domain::core::Scalar + RealField + Copy> {
    /// Name of the validation test
    pub test_name: String,
    /// Analytical straight-pipe pressure drop lower bound \[Pa]
    pub dp_straight: Option<T>,
    /// Whether all validation checks passed
    pub validation_passed: bool,
    /// Detailed error message when validation fails
    pub error_message: Option<String>,
}

impl<T: cfd_mesh::domain::core::Scalar + RealField + Copy> SerpentineValidationResult3D<T> {
    /// Create a new (default-failing) validation result with the given test name
    pub fn new(test_name: String) -> Self {
        Self {
            test_name,
            dp_straight: None,
            validation_passed: false,
            error_message: None,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::super::solver::SerpentineSolver3D;
    use super::*;
    use cfd_core::physics::fluid::traits::Fluid;

    /// Only a Dean number within 5% of the analytical one is valid. Every positive one was.
    #[test]
    fn dean_number_must_agree_with_the_geometry() {
        // sqrt(D A k²/2) = π/3 and Re = 20/π, so De = 20/3.
        let builder = SerpentineMeshBuilder::new(200e-6, 100e-6, 600e-6).with_periods(2);
        let config = SerpentineConfig3D::<f64> {
            inlet_flow_rate: 1e-9,
            circular: true,
            ..SerpentineConfig3D::default()
        };
        let validator = SerpentineValidator3D::new(builder);
        let passes = |dean_number: f64| {
            // The pressure drop of the straight pipe is 31 Pa.
            let solution = SerpentineSolution3D {
                u_inlet: 0.0318,
                p_inlet: 100.0,
                p_outlet: 0.0,
                dp_total: 100.0,
                dean_number,
            };
            validator
                .validate_flow(&solution, &config, 1000.0, 1e-3)
                .expect("a verdict")
                .validation_passed
        };
        let exact = 20.0 / 3.0;
        for ratio in [1.0, 0.96, 1.04] {
            assert!(passes(ratio * exact), "{ratio}");
        }
        for ratio in [0.94, 1.06, 10.0, 1e-9, 0.0, -1.0, f64::NAN] {
            assert!(!passes(ratio * exact), "{ratio}");
        }
    }

    #[test]
    fn test_serpentine_blood_flow() {
        // High curvature serpentine
        let d = 200e-6; // 200 microns
        let amp = 100e-6;
        let wavelength = 600e-6;

        let builder = SerpentineMeshBuilder::new(d, amp, wavelength)
            .with_periods(2)
            .with_resolution(20, 6)
            .with_circular(true);

        // Config
        let mut config = SerpentineConfig3D::default();
        config.inlet_flow_rate = 1e-10; // slow
        config.resolution = (40, 6); // Not used by builder here but by solver if re-building
        config.circular = true;
        config.max_nonlinear_iterations = 10;
        config.nonlinear_tolerance = 1e-3;

        let solver = SerpentineSolver3D::new(builder.clone(), config.clone());
        let fluid = cfd_core::physics::fluid::blood::CassonBlood::normal_blood();

        let solution = solver.solve(fluid).expect("Solver failed"); // Pass by value

        let fluid_props = fluid.properties_at(310.0, 100.0).expect("expected value");
        let validator = SerpentineValidator3D::new(builder);
        let result = validator
            .validate_flow(
                &solution,
                &config,
                fluid_props.density.into_base(),
                fluid_props.dynamic_viscosity.into_base(),
            )
            .expect("Validation failed");

        tracing::debug!(
            dp_total = ?solution.dp_total,
            dp_straight = ?result.dp_straight,
            dean_number = ?solution.dean_number,
            "Serpentine flow validation diagnostics"
        );

        assert!(
            result.validation_passed,
            "Validation failed: {:?}",
            result.error_message
        );
    }
}
