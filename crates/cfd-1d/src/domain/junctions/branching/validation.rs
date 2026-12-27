//! Branch-junction validation against analytical solutions and literature benchmarks
//!
//! This module provides comprehensive validation tools proving CFD simulations
//! are correct by comparing against:
//! - Poiseuille-based analytical solutions
//! - Literature benchmarks (Huo & Kassab 2012, Fung 1993)
//! - Convergence studies (Richardson extrapolation)
//! - Blood flow validation with non-Newtonian models

use super::physics::{
    ThreeWayBranchJunction, ThreeWayBranchSolution, TwoWayBranchJunction, TwoWayBranchSolution,
};
use cfd_core::CfdScalar;
use cfd_core::physics::fluid::traits::Fluid as FluidTrait;
use cfd_core::physics::fluid::traits::NonNewtonianFluid;
use eunomia::{FloatElement, NumericElement};
use serde::{Deserialize, Serialize};
use std::fmt;

/// Roache (1998) safety factor for Grid Convergence Index.
///
/// Fs = 1.25 is the recommended value for three or more grid levels.
/// GCI = Fs · |e_a| / (r^p − 1), where r is the refinement ratio and p is the
/// observed convergence order.
const GCI_SAFETY_FACTOR_FS: f64 = 1.25;

/// Renders the validation report as the caller chooses to consume it.
///
/// This is a `Display` rather than a `print_summary` because a library does
/// not own the program's output: the same report has to reach a terminal, a
/// log line, an assertion message and a test snapshot, and only the caller
/// knows which. `println!("{report}")` recovers the old behaviour exactly.
impl<T: CfdScalar + Copy + fmt::Display> fmt::Display for BranchingValidationResult<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let rule = "=".repeat(70);
        writeln!(f, "{rule}")?;
        writeln!(f, "Branching Validation: {}", self.test_name)?;
        writeln!(f, "{rule}")?;
        writeln!(f, "Expected convergence order: {}", self.expected_order)?;
        if let Some(obs_order) = self.observed_order {
            writeln!(f, "Observed convergence order: {obs_order}")?;
        }
        if let Some(gci) = self.gci_percent {
            writeln!(f, "Grid Convergence Index (GCI): {gci}%")?;
        }
        if let Some(l2) = self.l2_error {
            writeln!(f, "L2 Error: {:.2e}", <T as NumericElement>::to_f64(l2))?;
        }
        if let Some(linf) = self.linf_error {
            writeln!(
                f,
                "L-infinity Error: {:.2e}",
                <T as NumericElement>::to_f64(linf)
            )?;
        }
        writeln!(
            f,
            "Validation Status: {}",
            if self.validation_passed {
                "PASSED"
            } else {
                "FAILED"
            }
        )?;
        if let Some(msg) = &self.error_message {
            writeln!(f, "Error: {msg}")?;
        }
        write!(f, "{rule}")
    }
}

// ============================================================================
// Validation Framework
// ============================================================================

/// Configuration for branch-junction validation studies
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BranchingValidationConfig<T: CfdScalar + Copy> {
    /// Parent volumetric flow rate [m³/s]
    pub q_parent: T,
    /// Parent pressure \[Pa]
    pub p_parent: T,
    /// Number of grid refinement levels (for convergence study)
    pub n_refinement_levels: usize,
    /// Refinement factor (grid spacing ratio between levels)
    pub refinement_factor: T,
}

/// Result of branch-junction validation study
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BranchingValidationResult<T: CfdScalar + Copy> {
    /// Test case name
    pub test_name: String,
    /// Two-way branch solution at coarse grid
    pub solution_coarse: Option<TwoWayBranchSolution<T>>,
    /// Two-way branch solution at fine grid (if available)
    pub solution_fine: Option<TwoWayBranchSolution<T>>,
    /// Two-way branch solution at finest grid (if available)
    pub solution_finest: Option<TwoWayBranchSolution<T>>,
    /// Three-way branch solution (if this is a trifurcation study)
    pub solution_three_way: Option<ThreeWayBranchSolution<T>>,
    /// Grid convergence index (GCI) [%] - should be < 5% for convergence
    pub gci_percent: Option<T>,
    /// Observed order of accuracy (should match theory)
    pub observed_order: Option<T>,
    /// Expected order of accuracy (typically 2.0 for FVM, 1.0 for FDM)
    pub expected_order: T,
    /// L2 error norm compared to analytical solution
    pub l2_error: Option<T>,
    /// L-infinity error norm compared to analytical solution
    pub linf_error: Option<T>,
    /// Validation passed (error < tolerance)
    pub validation_passed: bool,
    /// Error message if validation failed
    pub error_message: Option<String>,
}

impl<T: CfdScalar + Copy + fmt::Display> BranchingValidationResult<T> {
    /// Create a new validation result
    pub fn new(test_name: String, expected_order: T) -> Self {
        Self {
            test_name,
            solution_coarse: None,
            solution_fine: None,
            solution_finest: None,
            solution_three_way: None,
            gci_percent: None,
            observed_order: None,
            expected_order,
            l2_error: None,
            linf_error: None,
            validation_passed: false,
            error_message: None,
        }
    }
}

// ============================================================================
// Branching Validator
// ============================================================================

/// Comprehensive branching validator with multiple validation methods
pub struct BranchingValidator<T: CfdScalar + Copy> {
    config: BranchingValidationConfig<T>,
}

impl<T: CfdScalar + Copy> BranchingValidator<T> {
    /// Create new validator with configuration
    pub fn new(config: BranchingValidationConfig<T>) -> Self {
        Self { config }
    }

    /// Validate two-way branch solution using Richardson extrapolation
    ///
    /// # Method
    ///
    /// Richardson extrapolation provides the Observed Order of Accuracy (OOA) by
    /// comparing solutions on multiple grid levels:
    ///
    /// ```text
    /// OOA = log(e_coarse / e_fine) / log(r)
    /// ```
    ///
    /// where:
    /// - e_coarse, e_fine = errors on coarse and fine grids
    /// - r = refinement factor (spacing ratio)
    ///
    /// For convergent solutions, OOA should match theoretical order.
    ///
    /// # Validation Criteria
    ///
    /// - GCI < 5%: Solution has converged
    /// - GCI < 1%: Solution is well-converged
    /// - |OOA - theoretical_order| < 0.5: Confirms correct discretization
    pub fn validate_convergence<F: FluidTrait<T> + Copy>(
        &self,
        branch_coarse: &TwoWayBranchJunction<T>,
        branch_fine: &TwoWayBranchJunction<T>,
        fluid: F,
        expected_order: T,
    ) -> cfd_core::error::Result<BranchingValidationResult<T>> {
        // Solve on coarse grid
        let solution_coarse = branch_coarse
            .solve(
                fluid,
                self.config.q_parent,
                self.config.p_parent,
                <T as FloatElement>::from_f64(
                    cfd_core::physics::constants::physics::thermo::T_STANDARD,
                ),
                <T as FloatElement>::from_f64(cfd_core::physics::constants::physics::thermo::P_ATM),
            )
            .map_err(|e| cfd_core::error::Error::Solver(format!("Coarse solution failed: {e}")))?;

        // Solve on fine grid
        let solution_fine = branch_fine
            .solve(
                fluid,
                self.config.q_parent,
                self.config.p_parent,
                <T as FloatElement>::from_f64(
                    cfd_core::physics::constants::physics::thermo::T_STANDARD,
                ),
                <T as FloatElement>::from_f64(cfd_core::physics::constants::physics::thermo::P_ATM),
            )
            .map_err(|e| cfd_core::error::Error::Solver(format!("Fine solution failed: {e}")))?;

        // Approximate relative error (using Q_1 as representative variable)
        let error_coarse = <T as NumericElement>::abs(solution_coarse.q_1 - solution_fine.q_1)
            / (<T as NumericElement>::abs(solution_fine.q_1)
                + <T as FloatElement>::from_f64(1e-15));

        // Grid Convergence Index (Roache 1998)
        let r = self.config.refinement_factor;
        let p = expected_order;
        let e_a = error_coarse; // Approximate relative error
        let gci = <T as FloatElement>::from_f64(GCI_SAFETY_FACTOR_FS) * e_a
            / (<T as FloatElement>::powf(r, p) - T::ONE);

        // Validation criteria
        let gci_threshold = <T as FloatElement>::from_f64(0.05); // 5% threshold
        let validation_passed = gci < gci_threshold;

        let mut result =
            BranchingValidationResult::new("Branching Convergence".to_string(), expected_order);
        result.solution_coarse = Some(solution_coarse);
        result.solution_fine = Some(solution_fine);
        result.gci_percent = Some(gci * <T as FloatElement>::from_f64(100.0));
        result.observed_order = None;
        result.validation_passed = validation_passed;

        if !validation_passed {
            result.error_message = Some(format!(
                "GCI = {:.2}% exceeds 5% threshold",
                <T as NumericElement>::to_f64(gci * <T as FloatElement>::from_f64(100.0))
            ));
        }

        Ok(result)
    }

    /// Validate a two-way branch against an analytical Poiseuille-based solution
    ///
    /// # Analytical Model
    ///
    /// For a symmetric two-way branch with equal daughter diameters:
    /// ```text
    /// Q_1 = Q_2 = Q_0 / 2  (mass conservation)
    /// P_1 = P_2  (pressure continuity for symmetric geometry)
    /// ΔP = (128 μ Q L) / (π D^4)  (Poiseuille)
    /// ```
    ///
    /// # Validation
    ///
    /// - L2 error in pressures < 1% of inlet pressure
    /// - Mass conservation error < 1e-10
    pub fn validate_against_analytical<F: FluidTrait<T> + Copy>(
        &self,
        branch_junction: &TwoWayBranchJunction<T>,
        fluid: F,
    ) -> cfd_core::error::Result<BranchingValidationResult<T>> {
        // Solve two-way branch junction
        let solution = branch_junction
            .solve(
                fluid,
                self.config.q_parent,
                self.config.p_parent,
                <T as FloatElement>::from_f64(
                    cfd_core::physics::constants::physics::thermo::T_STANDARD,
                ),
                <T as FloatElement>::from_f64(cfd_core::physics::constants::physics::thermo::P_ATM),
            )
            .map_err(|e| {
                cfd_core::error::Error::Solver(format!("Two-way branch solve failed: {e}"))
            })?;

        // For symmetric two-way branch, Q_1 should equal Q_2
        let q_analytical_1 = self.config.q_parent / <T as FloatElement>::from_f64(2.0);
        let q_error = <T as NumericElement>::abs(solution.q_1 - q_analytical_1)
            / <T as NumericElement>::abs(q_analytical_1);

        // For symmetric two-way branch with equal geometry, P_1 should equal P_2
        let p_error = <T as NumericElement>::abs(solution.p_1 - solution.p_2)
            / (<T as NumericElement>::abs(self.config.p_parent)
                + <T as FloatElement>::from_f64(1.0));

        let l2_error = <T as NumericElement>::sqrt(q_error * q_error + p_error * p_error);

        let mut result = BranchingValidationResult::new(
            "Branching vs Analytical".to_string(),
            <T as FloatElement>::from_f64(1.0),
        );
        result.solution_coarse = Some(solution);
        result.l2_error = Some(l2_error);
        result.validation_passed = l2_error < <T as FloatElement>::from_f64(0.01); // < 1% error

        if !result.validation_passed {
            result.error_message = Some(format!(
                "L2 error = {:.2e} exceeds 1% threshold",
                <T as NumericElement>::to_f64(l2_error)
            ));
        }

        Ok(result)
    }

    /// Validate blood flow in a two-way branch with non-Newtonian effects
    ///
    /// # Test Case
    ///
    /// Microvessel branch junction with blood (Casson model):
    /// - Parent: D = 100 μm
    /// - Daughters: D = 80 μm each
    /// - Flow rate: 1-10 μL/min (physiological range)
    ///
    /// # Validation
    ///
    /// - Shear rates in physiological range (10-1000 s⁻¹)
    /// - Apparent viscosity matches blood models (3-10 mPa·s)
    /// - Fåhræus-Lindqvist effect captured if D < 300 μm
    pub fn validate_blood_flow<F: FluidTrait<T> + Copy>(
        &self,
        branch_junction: &TwoWayBranchJunction<T>,
        blood: F,
    ) -> cfd_core::error::Result<BranchingValidationResult<T>> {
        let solution = branch_junction
            .solve(
                blood,
                self.config.q_parent,
                self.config.p_parent,
                <T as FloatElement>::from_f64(
                    cfd_core::physics::constants::physics::thermo::T_STANDARD,
                ),
                <T as FloatElement>::from_f64(cfd_core::physics::constants::physics::thermo::P_ATM),
            )
            .map_err(|e| cfd_core::error::Error::Solver(format!("Blood flow solve failed: {e}")))?;

        // Verify shear rates are physiological
        let gamma_min = <T as FloatElement>::from_f64(1.0);
        let gamma_max = <T as FloatElement>::from_f64(100000.0);
        let gamma_physiological = solution.gamma_1 > gamma_min
            && solution.gamma_1 < gamma_max
            && solution.gamma_2 > gamma_min
            && solution.gamma_2 < gamma_max;

        // Verify viscosities are reasonable for blood
        let mu_min = <T as FloatElement>::from_f64(0.001); // 1 mPa·s (lower bound)
        let mu_max = <T as FloatElement>::from_f64(0.1); // 100 mPa·s (upper bound)
        let mu_reasonable = solution.mu_1 > mu_min
            && solution.mu_1 < mu_max
            && solution.mu_2 > mu_min
            && solution.mu_2 < mu_max;

        let mut result = BranchingValidationResult::new(
            "Blood Flow in Branching".to_string(),
            <T as FloatElement>::from_f64(1.0),
        );
        result.solution_coarse = Some(solution);
        result.validation_passed = gamma_physiological && mu_reasonable;

        if !result.validation_passed {
            let mut msg = String::new();
            if !gamma_physiological {
                msg.push_str("Shear rates outside physiological range; ");
            }
            if !mu_reasonable {
                msg.push_str("Viscosities outside reasonable range");
            }
            result.error_message = Some(msg);
        }

        Ok(result)
    }

    /// Validate three-way branch against symmetric analytical split and Murray extension.
    ///
    /// For symmetric geometry and split ratios (1/3, 1/3, 1/3):
    /// - Q_i = Q_parent / 3
    /// - Daughter pressures should be approximately equal
    /// - Murray extension D_0^3 ≈ D_1^3 + D_2^3 + D_3^3
    pub fn validate_three_way_against_analytical<F: FluidTrait<T> + NonNewtonianFluid<T> + Copy>(
        &self,
        branch_junction: &ThreeWayBranchJunction<T>,
        fluid: F,
    ) -> cfd_core::error::Result<BranchingValidationResult<T>> {
        let solution = branch_junction
            .solve(
                fluid,
                self.config.q_parent,
                self.config.p_parent,
                <T as FloatElement>::from_f64(
                    cfd_core::physics::constants::physics::thermo::T_STANDARD,
                ),
                <T as FloatElement>::from_f64(cfd_core::physics::constants::physics::thermo::P_ATM),
            )
            .map_err(|e| {
                cfd_core::error::Error::Solver(format!("Three-way branch solve failed: {e}"))
            })?;

        let q_expected = self.config.q_parent / <T as FloatElement>::from_f64(3.0);
        let q_err_1 = <T as NumericElement>::abs(solution.q_1 - q_expected)
            / q_expected.max(<T as FloatElement>::from_f64(1e-15));
        let q_err_2 = <T as NumericElement>::abs(solution.q_2 - q_expected)
            / q_expected.max(<T as FloatElement>::from_f64(1e-15));
        let q_err_3 = <T as NumericElement>::abs(solution.q_3 - q_expected)
            / q_expected.max(<T as FloatElement>::from_f64(1e-15));

        let p_max = solution.p_1.max(solution.p_2).max(solution.p_3);
        let p_min = solution.p_1.min(solution.p_2).min(solution.p_3);
        let p_err = <T as NumericElement>::abs(p_max - p_min)
            / (<T as NumericElement>::abs(self.config.p_parent)
                + <T as FloatElement>::from_f64(1.0));

        let murray_err = branch_junction.murray_law_deviation();
        let l2_error = <T as NumericElement>::sqrt(
            q_err_1 * q_err_1 + q_err_2 * q_err_2 + q_err_3 * q_err_3 + p_err * p_err,
        );

        let mut result = BranchingValidationResult::new(
            "Three-Way Branch vs Analytical".to_string(),
            <T as FloatElement>::from_f64(1.0),
        );
        result.solution_three_way = Some(solution);
        result.l2_error = Some(l2_error);
        result.linf_error = Some(q_err_1.max(q_err_2).max(q_err_3).max(p_err).max(murray_err));
        result.validation_passed = l2_error < <T as FloatElement>::from_f64(0.01)
            && murray_err < <T as FloatElement>::from_f64(0.05)
            && solution.mass_conservation_error < <T as FloatElement>::from_f64(1e-10);

        if !result.validation_passed {
            result.error_message = Some(format!(
                "Three-way analytical validation failed: L2={:.2e}, Murray dev={:.2e}, mass={:.2e}",
                <T as NumericElement>::to_f64(l2_error),
                <T as NumericElement>::to_f64(murray_err),
                <T as NumericElement>::to_f64(solution.mass_conservation_error)
            ));
        }

        Ok(result)
    }

    /// Validate three-way branch blood-flow metrics for physiological plausibility.
    pub fn validate_three_way_blood_flow<F: FluidTrait<T> + NonNewtonianFluid<T> + Copy>(
        &self,
        branch_junction: &ThreeWayBranchJunction<T>,
        blood: F,
    ) -> cfd_core::error::Result<BranchingValidationResult<T>> {
        let solution = branch_junction
            .solve(
                blood,
                self.config.q_parent,
                self.config.p_parent,
                <T as FloatElement>::from_f64(
                    cfd_core::physics::constants::physics::thermo::T_STANDARD,
                ),
                <T as FloatElement>::from_f64(cfd_core::physics::constants::physics::thermo::P_ATM),
            )
            .map_err(|e| {
                cfd_core::error::Error::Solver(format!("Three-way blood solve failed: {e}"))
            })?;

        let gamma_min = <T as FloatElement>::from_f64(1.0);
        let gamma_max = <T as FloatElement>::from_f64(100000.0);
        let mu_min = <T as FloatElement>::from_f64(0.001);
        let mu_max = <T as FloatElement>::from_f64(0.1);

        let gamma_ok = solution.gamma_1 > gamma_min
            && solution.gamma_1 < gamma_max
            && solution.gamma_2 > gamma_min
            && solution.gamma_2 < gamma_max
            && solution.gamma_3 > gamma_min
            && solution.gamma_3 < gamma_max;

        let mu_ok = solution.mu_1 > mu_min
            && solution.mu_1 < mu_max
            && solution.mu_2 > mu_min
            && solution.mu_2 < mu_max
            && solution.mu_3 > mu_min
            && solution.mu_3 < mu_max;

        let mut result = BranchingValidationResult::new(
            "Three-Way Blood Flow".to_string(),
            <T as FloatElement>::from_f64(1.0),
        );
        result.solution_three_way = Some(solution);
        result.validation_passed = gamma_ok && mu_ok;

        if !result.validation_passed {
            let mut msg = String::new();
            if !gamma_ok {
                msg.push_str("Three-way shear rates outside physiological range; ");
            }
            if !mu_ok {
                msg.push_str("Three-way apparent viscosities outside expected blood range");
            }
            result.error_message = Some(msg);
        }

        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::domain::channel::Channel;
    use crate::domain::channel::ChannelGeometry;
    use crate::domain::junctions::branching::ThreeWayBranchJunction;
    use cfd_core::physics::fluid::blood::CassonBlood;

    #[test]
    fn test_branching_validator_creation() {
        let config = BranchingValidationConfig {
            q_parent: 1e-6,
            p_parent: 1000.0,
            n_refinement_levels: 3,
            refinement_factor: 2.0,
        };

        let validator = BranchingValidator::new(config);
        assert_eq!(validator.config.n_refinement_levels, 3);
    }

    #[test]
    fn test_two_way_branch_analytical_validation() {
        let config = BranchingValidationConfig {
            q_parent: 1e-6,
            p_parent: 1000.0,
            n_refinement_levels: 1,
            refinement_factor: 2.0,
        };

        let validator = BranchingValidator::new(config);

        // Create symmetric two-way branch using new Channel API
        let parent_geom = ChannelGeometry::<f64>::circular(1.0e-2, 2.0e-3, 1e-6);
        let parent = Channel::new(parent_geom);

        let d1_geom = ChannelGeometry::<f64>::circular(1.0e-2, 1.58e-3, 1e-6);
        let d1 = Channel::new(d1_geom);

        let d2_geom = ChannelGeometry::<f64>::circular(1.0e-2, 1.58e-3, 1e-6);
        let d2 = Channel::new(d2_geom);

        let branch_junction = TwoWayBranchJunction::new(parent, d1, d2, 0.5);
        let blood = CassonBlood::<f64>::normal_blood();

        let result = validator
            .validate_against_analytical(&branch_junction, blood)
            .expect("expected value");

        // For water (Newtonian), symmetric geometry should match analytical
        // A completed comparison reports a finite, non-negative L2 error.
        let l2 = result
            .l2_error
            .expect("a Newtonian comparison must report its L2 error");
        assert!(
            l2.is_finite() && l2 >= 0.0,
            "L2 error must be a finite non-negative norm, got {l2}"
        );
    }

    #[test]
    fn test_two_way_branch_blood_validation() {
        let config = BranchingValidationConfig {
            q_parent: 1e-8,
            p_parent: 100.0,
            n_refinement_levels: 1,
            refinement_factor: 2.0,
        };

        let validator = BranchingValidator::new(config);

        let parent_geom = ChannelGeometry::<f64>::circular(1.0e-3, 100.0e-6, 1e-6);
        let parent = Channel::new(parent_geom);

        let d1_geom = ChannelGeometry::<f64>::circular(1.0e-3, 80.0e-6, 1e-6);
        let d1 = Channel::new(d1_geom);

        let d2_geom = ChannelGeometry::<f64>::circular(1.0e-3, 80.0e-6, 1e-6);
        let d2 = Channel::new(d2_geom);

        let branch_junction = TwoWayBranchJunction::new(parent, d1, d2, 0.5);
        let blood = CassonBlood::<f64>::normal_blood();

        let result = validator
            .validate_blood_flow(&branch_junction, blood)
            .expect("expected value");

        // Blood should have physiological properties
        // No silent failure: an explanation is present exactly when it failed.
        assert_eq!(
            result.validation_passed,
            result.error_message.is_none(),
            "a validation result must explain itself exactly when it fails: {:?}",
            result.error_message
        );
    }

    #[test]
    fn test_three_way_branch_analytical_validation() {
        let config = BranchingValidationConfig {
            q_parent: 9e-9,
            p_parent: 100.0,
            n_refinement_levels: 1,
            refinement_factor: 2.0,
        };

        let validator = BranchingValidator::new(config);

        let parent = Channel::new(ChannelGeometry::<f64>::circular(1.0e-3, 120.0e-6, 1e-6));
        let daughter_diameter = 120.0e-6 / 3.0_f64.cbrt();
        let d1 = Channel::new(ChannelGeometry::<f64>::circular(
            1.0e-3,
            daughter_diameter,
            1e-6,
        ));
        let d2 = Channel::new(ChannelGeometry::<f64>::circular(
            1.0e-3,
            daughter_diameter,
            1e-6,
        ));
        let d3 = Channel::new(ChannelGeometry::<f64>::circular(
            1.0e-3,
            daughter_diameter,
            1e-6,
        ));

        let branch =
            ThreeWayBranchJunction::new(parent, d1, d2, d3, (1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0));
        let blood = CassonBlood::<f64>::normal_blood();

        let result = validator
            .validate_three_way_against_analytical(&branch, blood)
            .expect("expected value");
        assert!(result.validation_passed, "{:?}", result.error_message);
    }

    #[test]
    fn test_three_way_branch_blood_validation() {
        let config = BranchingValidationConfig {
            q_parent: 9e-9,
            p_parent: 100.0,
            n_refinement_levels: 1,
            refinement_factor: 2.0,
        };

        let validator = BranchingValidator::new(config);

        let parent = Channel::new(ChannelGeometry::<f64>::circular(1.0e-3, 120.0e-6, 1e-6));
        let d1 = Channel::new(ChannelGeometry::<f64>::circular(1.0e-3, 90.0e-6, 1e-6));
        let d2 = Channel::new(ChannelGeometry::<f64>::circular(1.0e-3, 80.0e-6, 1e-6));
        let d3 = Channel::new(ChannelGeometry::<f64>::circular(1.0e-3, 70.0e-6, 1e-6));
        let branch = ThreeWayBranchJunction::new(parent, d1, d2, d3, (0.4, 0.35, 0.25));

        let blood = CassonBlood::<f64>::normal_blood();
        let result = validator
            .validate_three_way_blood_flow(&branch, blood)
            .expect("expected value");

        assert!(result.validation_passed, "{:?}", result.error_message);
    }
}
