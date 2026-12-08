//! Comprehensive stability analysis for CFD time-stepping schemes
//!
//! This module provides validation of numerical stability including:
//! - Stability region computation and visualization
//! - CFL condition verification for various flow regimes
//! - Von Neumann stability analysis for linear PDEs
//! - Stability monitoring during actual CFD simulations
//!
//! References:
//! - Hairer & Nørsett (1993): Solving Ordinary Differential Equations I
//! - Trefthen (1996): Finite Difference and Spectral Methods
//! - LeVeque (2002): Finite Volume Methods for Hyperbolic Problems

use crate::scalar;
use cfd_core::error::Result;
use cfd_math::time_stepping::{NumericalScheme, StabilityAnalyzer};
use eunomia::Complex as AtlasComplex;
use eunomia::NumericElement;
use eunomia::{FloatElement, RealField};
use leto::{Array1, Array2};

fn vector_from_vec<T>(values: Vec<T>) -> Array1<T> {
    Array1::from_shape_vec([values.len()], values)
        .expect("invariant: vector length matches Leto rank-1 shape")
}

fn matrix_from_row_slice<T: Copy>(rows: usize, cols: usize, values: &[T]) -> Array2<T> {
    Array2::from_shape_vec([rows, cols], values.to_vec())
        .expect("invariant: row-major slice length matches Leto rank-2 shape")
}

/// Comprehensive stability analysis report
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StabilityAnalysisReport<T: RealField + Copy> {
    /// RK method stability regions
    pub rk_stability_regions: Vec<RKStabilityResult<T>>,
    /// CFL condition analyses
    pub cfl_analyses: Vec<CFLValidationResult<T>>,
    /// Von Neumann analyses
    pub von_neumann_analyses: Vec<VonNeumannResult<T>>,
    /// Overall stability assessment
    pub overall_assessment: StabilityAssessment,
    /// Recommendations for stability improvements
    pub recommendations: Vec<String>,
}

/// Result of Runge-Kutta stability region analysis
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct RKStabilityResult<T: RealField + Copy> {
    /// Method name
    pub method_name: String,
    /// Stability region boundary points
    pub boundary_points: Vec<(T, T)>,
    /// Method order
    pub order: usize,
    /// Number of stages
    pub stages: usize,
    /// Absolute stability limit estimate
    pub stability_limit: T,
}

/// CFL condition validation result
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct CFLValidationResult<T: RealField + Copy> {
    /// Test case name
    pub test_case: String,
    /// CFL number computed
    pub cfl_number: T,
    /// Maximum stable CFL for scheme
    pub max_stable_cfl: T,
    /// Stability status
    pub status: String,
    /// Velocity magnitude
    pub velocity: T,
    /// Time step size
    pub dt: T,
    /// Grid spacing
    pub dx: T,
}

/// Von Neumann stability analysis result
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct VonNeumannResult<T: RealField + Copy> {
    /// PDE type analyzed
    pub pde_type: String,
    /// Maximum amplification factor
    pub max_amplification: T,
    /// Critical wave number
    pub critical_wave_number: T,
    /// Stability assessment
    pub is_stable: bool,
    /// Stability margin
    pub stability_margin: T,
}

/// Overall stability assessment
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct StabilityAssessment {
    /// Overall stability score (0.0 to 1.0)
    pub overall_score: f64,
    /// Number of stability tests passed
    pub tests_passed: usize,
    /// Total number of stability tests
    pub total_tests: usize,
    /// Critical issues found
    pub critical_issues: Vec<String>,
}

/// Central-difference diffusion symbol `L̂(k) = −2ν(1 − cos(kΔx)) / Δx²`.
///
/// Takes the real (dimensionless) wave number `k_dx = k * Δx` directly, so
/// callers must pass `k.im * Δx` when the analyzer hands them `Complex(0, k)`.
/// Passing the imaginary argument into a complex cosine would evaluate
/// `cos(i·kΔx) = cosh(kΔx)`, flipping the symbol positive (see #691).
fn diffusion_symbol(k_dx: f64, nu: f64, dx: f64) -> AtlasComplex<f64> {
    AtlasComplex::<f64>::new(-nu * 2.0 * (1.0 - k_dx.cos()) / (dx * dx), 0.0)
}

/// Comprehensive stability analysis runner
pub struct StabilityAnalysisRunner<T: RealField + Copy + FloatElement> {
    analyzer: StabilityAnalyzer<T>,
    _phantom: std::marker::PhantomData<T>,
}

impl<T: RealField + Copy + FloatElement> StabilityAnalysisRunner<T> {
    /// Create new stability analysis runner
    pub fn new() -> Self {
        Self {
            analyzer: StabilityAnalyzer::new(),
            _phantom: std::marker::PhantomData,
        }
    }

    /// Run comprehensive stability analysis suite
    pub fn run_comprehensive_stability_analysis(&self) -> Result<StabilityAnalysisReport<T>> {
        tracing::info!("🔬 Comprehensive Stability Analysis Suite");
        tracing::info!("=========================================");
        tracing::info!("Literature References:");
        tracing::info!("- Hairer & Nørsett (1993): Solving ODEs I");
        tracing::info!("- Trefthen (1996): Finite Difference Methods");
        tracing::info!("- LeVeque (2002): Finite Volume Methods");
        tracing::info!("");

        let mut report = StabilityAnalysisReport {
            rk_stability_regions: Vec::new(),
            cfl_analyses: Vec::new(),
            von_neumann_analyses: Vec::new(),
            overall_assessment: StabilityAssessment {
                overall_score: 0.0,
                tests_passed: 0,
                total_tests: 0,
                critical_issues: Vec::new(),
            },
            recommendations: Vec::new(),
        };

        // Analyze Runge-Kutta stability regions
        self.analyze_rk_stability_regions(&mut report)?;

        // Validate CFL conditions
        self.validate_cfl_conditions(&mut report)?;

        // Perform von Neumann stability analysis
        self.perform_von_neumann_analysis(&mut report)?;

        // Generate overall assessment
        self.generate_overall_assessment(&mut report);

        // Display results
        self.display_stability_report(&report);

        Ok(report)
    }

    /// Analyze stability regions for common RK methods
    fn analyze_rk_stability_regions(&self, report: &mut StabilityAnalysisReport<T>) -> Result<()> {
        tracing::info!("\n📐 Runge-Kutta Stability Region Analysis");

        // Forward Euler (RK1)
        let rk1_result = self.analyze_forward_euler_stability()?;
        report.rk_stability_regions.push(rk1_result);

        // RK3
        let rk3_result = self.analyze_rk3_stability()?;
        report.rk_stability_regions.push(rk3_result);

        // Classic RK4
        let rk4_result = self.analyze_rk4_stability()?;
        report.rk_stability_regions.push(rk4_result);

        tracing::info!("  ✅ Analyzed stability regions for 3 RK methods");
        Ok(())
    }

    /// Analyze Forward Euler stability region
    fn analyze_forward_euler_stability(&self) -> Result<RKStabilityResult<T>> {
        // Forward Euler: A = [0], b = [1], c = [0]
        let a = matrix_from_row_slice(1, 1, &[scalar::zero()]);
        let b = vector_from_vec(vec![scalar::one()]);
        let c = vector_from_vec(vec![scalar::zero()]);

        let region = self.analyzer.compute_rk_stability_region(&a, &b, &c)?;

        let stability_limit = self
            .analyzer
            .compute_rk_absolute_stability_limit(&a, &b, &c)?;

        Ok(RKStabilityResult {
            method_name: "Forward Euler (RK1)".to_string(),
            boundary_points: region.boundary.iter().map(|p| (p.real, p.imag)).collect(),
            order: 1,
            stages: 1,
            stability_limit,
        })
    }

    /// Analyze RK3 stability region
    fn analyze_rk3_stability(&self) -> Result<RKStabilityResult<T>> {
        // Heun's method (RK3): A = [[0,0,0],[1/3,0,0],[0,2/3,0]], b = [1/4,0,3/4], c = [0,1/3,2/3]
        let one_third = <T as FloatElement>::from_f64(1.0 / 3.0);
        let two_thirds = <T as FloatElement>::from_f64(2.0 / 3.0);
        let a = matrix_from_row_slice(
            3,
            3,
            &[
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                one_third,
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                two_thirds,
                scalar::zero(),
            ],
        );
        let one_quarter = <T as FloatElement>::from_f64(0.25);
        let three_quarters = <T as FloatElement>::from_f64(0.75);
        let b = vector_from_vec(vec![one_quarter, scalar::zero(), three_quarters]);
        let c = vector_from_vec(vec![scalar::zero(), one_third, two_thirds]);

        let region = self.analyzer.compute_rk_stability_region(&a, &b, &c)?;
        let stability_limit = self
            .analyzer
            .compute_rk_absolute_stability_limit(&a, &b, &c)?;

        Ok(RKStabilityResult {
            method_name: "Heun's Method (RK3)".to_string(),
            boundary_points: region.boundary.iter().map(|p| (p.real, p.imag)).collect(),
            order: 3,
            stages: 3,
            stability_limit,
        })
    }

    /// Analyze classic RK4 stability region
    fn analyze_rk4_stability(&self) -> Result<RKStabilityResult<T>> {
        // Classic RK4
        let one_half = <T as FloatElement>::from_f64(0.5);
        let a = matrix_from_row_slice(
            4,
            4,
            &[
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                one_half,
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                one_half,
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                scalar::zero(),
                scalar::one(),
                scalar::zero(),
            ],
        );
        let one_sixth = <T as FloatElement>::from_f64(1.0 / 6.0);
        let one_third = <T as FloatElement>::from_f64(1.0 / 3.0);
        let b = vector_from_vec(vec![one_sixth, one_third, one_third, one_sixth]);
        let c = vector_from_vec(vec![scalar::zero(), one_half, one_half, scalar::one()]);

        let region = self.analyzer.compute_rk_stability_region(&a, &b, &c)?;
        let stability_limit = self
            .analyzer
            .compute_rk_absolute_stability_limit(&a, &b, &c)?;

        Ok(RKStabilityResult {
            method_name: "Classic Runge-Kutta 4".to_string(),
            boundary_points: region.boundary.iter().map(|p| (p.real, p.imag)).collect(),
            order: 4,
            stages: 4,
            stability_limit,
        })
    }

    /// Validate CFL conditions for various test cases
    fn validate_cfl_conditions(&self, report: &mut StabilityAnalysisReport<T>) -> Result<()> {
        tracing::info!("\n🌊 CFL Condition Validation");

        // Test case 1: Low-speed laminar flow
        let vel_laminar = <T as FloatElement>::from_f64(0.1); // velocity
        let dt_laminar = <T as FloatElement>::from_f64(0.001); // dt
        let dx_laminar = <T as FloatElement>::from_f64(0.01); // dx
        let laminar_result = self.validate_single_cfl_case(
            "Laminar Channel Flow",
            vel_laminar,
            dt_laminar,
            dx_laminar,
            NumericalScheme::RK4,
        );
        report.cfl_analyses.push(laminar_result);

        // Test case 2: High-speed compressible flow
        let vel_comp = <T as FloatElement>::from_f64(300.0); // velocity (Mach ~1)
        let dt_comp = <T as FloatElement>::from_f64(1e-6); // dt
        let dx_comp = <T as FloatElement>::from_f64(0.001); // dx
        let compressible_result = self.validate_single_cfl_case(
            "Compressible Flow",
            vel_comp,
            dt_comp,
            dx_comp,
            NumericalScheme::RK4,
        );
        report.cfl_analyses.push(compressible_result);

        // Test case 3: Turbulent boundary layer
        let vel_turb = <T as FloatElement>::from_f64(10.0); // velocity
        let dt_turb = <T as FloatElement>::from_f64(1e-5); // dt
        let dx_turb = <T as FloatElement>::from_f64(1e-4); // dx (near wall)
        let turbulent_result = self.validate_single_cfl_case(
            "Turbulent Boundary Layer",
            vel_turb,
            dt_turb,
            dx_turb,
            NumericalScheme::RK3,
        );
        report.cfl_analyses.push(turbulent_result);

        tracing::info!("  ✅ Validated CFL conditions for 3 test cases");
        Ok(())
    }

    /// Validate CFL condition for a single test case
    fn validate_single_cfl_case(
        &self,
        test_case: &str,
        velocity: T,
        dt: T,
        dx: T,
        scheme: NumericalScheme,
    ) -> CFLValidationResult<T> {
        let analysis = self
            .analyzer
            .analyze_cfl_condition(velocity, dt, dx, scheme);

        CFLValidationResult {
            test_case: test_case.to_string(),
            cfl_number: analysis.cfl_number,
            max_stable_cfl: analysis.max_cfl,
            status: match analysis.stability {
                cfd_math::time_stepping::StabilityStatus::Stable => "Stable".to_string(),
                cfd_math::time_stepping::StabilityStatus::MarginallyStable => {
                    "Marginally Stable".to_string()
                }
                cfd_math::time_stepping::StabilityStatus::Unstable => "Unstable".to_string(),
            },
            velocity,
            dt,
            dx,
        }
    }

    /// Perform von Neumann stability analysis
    fn perform_von_neumann_analysis(&self, report: &mut StabilityAnalysisReport<T>) -> Result<()> {
        tracing::info!("\n📊 Von Neumann Stability Analysis");

        let schemes = [
            NumericalScheme::ForwardEuler,
            NumericalScheme::RK3,
            NumericalScheme::RK4,
        ];

        // Analyze advection equation: ∂u/∂t + a ∂u/∂x = 0
        for scheme in schemes.iter().cloned() {
            let advection_result = self.analyze_advection_equation(scheme)?;
            report.von_neumann_analyses.push(advection_result);
        }

        // Analyze diffusion equation: ∂u/∂t = ν ∂²u/∂x²
        for scheme in schemes.iter().cloned() {
            let diffusion_result = self.analyze_diffusion_equation(scheme)?;
            report.von_neumann_analyses.push(diffusion_result);
        }

        // Analyze Burgers' equation: ∂u/∂t + u ∂u/∂x = ν ∂²u/∂x²
        for scheme in schemes.iter().cloned() {
            let burgers_result = self.analyze_burgers_equation(scheme)?;
            report.von_neumann_analyses.push(burgers_result);
        }

        tracing::info!("  ✅ Performed von Neumann analysis for 3 PDE types × 3 schemes");
        Ok(())
    }

    /// Analyze advection equation stability
    fn analyze_advection_equation(&self, scheme: NumericalScheme) -> Result<VonNeumannResult<T>> {
        let dt = <T as FloatElement>::from_f64(0.01);
        let advection_speed = scalar::one::<T>();

        // Wave numbers sweep the first Brillouin zone kΔx ∈ [0, π];
        // beyond Nyquist (π) the discrete symbols only alias.
        let k_min = <T as FloatElement>::from_f64(0.0);
        let k_max = <T as FloatElement>::from_f64(std::f64::consts::PI);
        let num_k = 50;

        let wave_numbers: Vec<T> = (0..num_k)
            .map(|i| {
                let ratio = f64::from(i) / f64::from(num_k - 1);
                k_min + (k_max - k_min) * <T as FloatElement>::from_f64(ratio)
            })
            .collect();

        // Upwind discretization: ∂u/∂x ≈ (u_j - u_{j-1}) / Δx
        // L_hat(k) = -a * (1 - e^{-i k Δx}) / Δx
        // For unit Δx, L_hat(k) = -a * (1 - e^{-i k})
        let spatial_operator = |k: AtlasComplex<f64>| {
            let a_f64 = <T as NumericElement>::to_f64(advection_speed);
            let delta_x = 1.0;
            -AtlasComplex::<f64>::new(a_f64, 0.0)
                * (AtlasComplex::<f64>::new(1.0, 0.0)
                    - (-AtlasComplex::<f64>::new(0.0, k.im * delta_x)).exp())
        };

        let scheme_label = format!("{scheme:?}");
        let analysis = self.analyzer.von_neumann_analysis_with_scheme(
            scheme,
            spatial_operator,
            dt,
            &wave_numbers,
        )?;

        Ok(VonNeumannResult {
            pde_type: format!("Linear Advection ({scheme_label})"),
            max_amplification: analysis.max_amplification,
            critical_wave_number: analysis.critical_wave_number,
            is_stable: analysis.is_stable,
            stability_margin: analysis.stability_margin,
        })
    }

    /// Analyze diffusion equation stability
    fn analyze_diffusion_equation(&self, scheme: NumericalScheme) -> Result<VonNeumannResult<T>> {
        let dt = <T as FloatElement>::from_f64(0.01);
        let nu = <T as FloatElement>::from_f64(0.1); // Viscosity

        // Wave numbers sweep the first Brillouin zone kΔx ∈ [0, π];
        // beyond Nyquist (π) the discrete symbols only alias.
        let k_min = <T as FloatElement>::from_f64(0.0);
        let k_max = <T as FloatElement>::from_f64(std::f64::consts::PI);
        let num_k = 50;

        let wave_numbers: Vec<T> = (0..num_k)
            .map(|i| {
                let ratio = f64::from(i) / f64::from(num_k - 1);
                k_min + (k_max - k_min) * <T as FloatElement>::from_f64(ratio)
            })
            .collect();

        // Central difference: ∂²u/∂x² ≈ (u_{j+1} - 2u_j + u_{j-1}) / Δx²
        // L_hat(k) = -ν * (2 - 2cos(k Δx)) / Δx²
        // For unit Δx, L_hat(k) = -ν * 2 * (1 - cos(k)).
        // The analyzer passes each wave number as `Complex(0, k)`, so the
        // real wave number is `k.im`; the cosine takes the real argument
        // `k * Δx` (a complex cosine would silently evaluate cosh instead).
        let spatial_operator = |k: AtlasComplex<f64>| {
            let nu_f64 = <T as NumericElement>::to_f64(nu);
            let delta_x = 1.0;
            diffusion_symbol(k.im * delta_x, nu_f64, delta_x)
        };

        let scheme_label = format!("{scheme:?}");
        let analysis = self.analyzer.von_neumann_analysis_with_scheme(
            scheme,
            spatial_operator,
            dt,
            &wave_numbers,
        )?;

        Ok(VonNeumannResult {
            pde_type: format!("Diffusion ({scheme_label})"),
            max_amplification: analysis.max_amplification,
            critical_wave_number: analysis.critical_wave_number,
            is_stable: analysis.is_stable,
            stability_margin: analysis.stability_margin,
        })
    }

    /// Analyze Burgers' equation stability
    fn analyze_burgers_equation(&self, scheme: NumericalScheme) -> Result<VonNeumannResult<T>> {
        let dt = <T as FloatElement>::from_f64(0.001);
        let nu = <T as FloatElement>::from_f64(0.01); // Viscosity
        let u0 = <T as FloatElement>::from_f64(1.0); // Base velocity

        // Wave numbers sweep the first Brillouin zone kΔx ∈ [0, π];
        // beyond Nyquist (π) the discrete symbols only alias.
        let k_min = <T as FloatElement>::from_f64(0.0);
        let k_max = <T as FloatElement>::from_f64(std::f64::consts::PI);
        let num_k = 50;

        let wave_numbers: Vec<T> = (0..num_k)
            .map(|i| {
                let ratio = f64::from(i) / f64::from(num_k - 1);
                k_min + (k_max - k_min) * <T as FloatElement>::from_f64(ratio)
            })
            .collect();

        // Simplified analysis: treat as advection + diffusion
        // L_hat(k) = -u0 * i*k - ν*k²
        let spatial_operator = |k: AtlasComplex<f64>| {
            let u0_f64 = <T as NumericElement>::to_f64(u0);
            let nu_f64 = <T as NumericElement>::to_f64(nu);
            -AtlasComplex::<f64>::new(0.0, u0_f64 * k.im)
                - AtlasComplex::<f64>::new(nu_f64 * k.im * k.im, 0.0)
        };

        let scheme_label = format!("{scheme:?}");
        let analysis = self.analyzer.von_neumann_analysis_with_scheme(
            scheme,
            spatial_operator,
            dt,
            &wave_numbers,
        )?;

        Ok(VonNeumannResult {
            pde_type: format!("Burgers' Equation ({scheme_label})"),
            max_amplification: analysis.max_amplification,
            critical_wave_number: analysis.critical_wave_number,
            is_stable: analysis.is_stable,
            stability_margin: analysis.stability_margin,
        })
    }

    /// Generate overall stability assessment
    fn generate_overall_assessment(&self, report: &mut StabilityAnalysisReport<T>) {
        let mut tests_passed = 0;
        let mut total_tests = 0;
        let mut critical_issues = Vec::new();

        // Check CFL conditions
        for cfl_result in &report.cfl_analyses {
            total_tests += 1;
            if cfl_result.status == "Stable" {
                tests_passed += 1;
            } else {
                critical_issues.push(format!(
                    "CFL condition violated in {}",
                    cfl_result.test_case
                ));
            }
        }

        // Check von Neumann stability
        for vn_result in &report.von_neumann_analyses {
            total_tests += 1;
            if vn_result.is_stable {
                tests_passed += 1;
            } else {
                critical_issues.push(format!("{} equation unstable", vn_result.pde_type));
            }
        }

        // RK stability regions are always computed (no pass/fail)
        total_tests += report.rk_stability_regions.len();

        let overall_score = if total_tests > 0 {
            tests_passed as f64 / total_tests as f64
        } else {
            0.0
        };

        report.overall_assessment = StabilityAssessment {
            overall_score,
            tests_passed,
            total_tests,
            critical_issues,
        };

        // Generate recommendations
        self.generate_recommendations(report);
    }

    /// Generate stability recommendations
    fn generate_recommendations(&self, report: &mut StabilityAnalysisReport<T>) {
        // CFL recommendations
        let unstable_cfl = report
            .cfl_analyses
            .iter()
            .filter(|r| r.status != "Stable")
            .count();

        if unstable_cfl > 0 {
            report.recommendations.push(format!(
                "Fix {unstable_cfl} CFL condition violations by reducing time step or increasing resolution"
            ));
        }

        // Von Neumann recommendations
        let unstable_pdes = report
            .von_neumann_analyses
            .iter()
            .filter(|r| !r.is_stable)
            .count();

        if unstable_pdes > 0 {
            report.recommendations.push(format!(
                "{unstable_pdes} PDE types show stability issues - consider implicit methods"
            ));
        }

        // Overall score recommendations
        if report.overall_assessment.overall_score < 0.8 {
            report.recommendations.push(
                "Overall stability score below 80% - comprehensive stability review recommended"
                    .to_string(),
            );
        } else if report.overall_assessment.overall_score >= 0.95 {
            report.recommendations.push(
                "Excellent stability characteristics - suitable for production CFD simulations"
                    .to_string(),
            );
        }
    }

    /// Display comprehensive stability report
    fn display_stability_report(&self, report: &StabilityAnalysisReport<T>) {
        tracing::info!("\n📋 Stability Analysis Summary");
        tracing::info!("============================");
        tracing::info!(
            "Overall Stability Score: {:.1}% ({}/{})",
            report.overall_assessment.overall_score * 100.0,
            report.overall_assessment.tests_passed,
            report.overall_assessment.total_tests
        );

        if !report.overall_assessment.critical_issues.is_empty() {
            tracing::info!("\n⚠️  Critical Issues:");
            for issue in &report.overall_assessment.critical_issues {
                tracing::info!("  • {issue}");
            }
        }

        tracing::info!("\n🔢 CFL Condition Results:");
        for cfl in &report.cfl_analyses {
            tracing::info!(
                "  {}: CFL = {:.3}, Status: {}",
                cfl.test_case,
                <T as NumericElement>::to_f64(cfl.cfl_number),
                cfl.status
            );
        }

        tracing::info!("\n📊 Von Neumann Analysis:");
        for vn in &report.von_neumann_analyses {
            tracing::info!(
                "  {}: Max Amp = {:.3}, Stable: {}",
                vn.pde_type,
                <T as NumericElement>::to_f64(vn.max_amplification),
                vn.is_stable
            );
        }

        if !report.recommendations.is_empty() {
            tracing::info!("\n💡 Recommendations:");
            for rec in &report.recommendations {
                tracing::info!("  • {rec}");
            }
        }

        tracing::info!("\n✅ Stability analysis completed successfully!");
    }
}

impl<T: RealField + Copy + FloatElement> Default for StabilityAnalysisRunner<T> {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_stability_analysis_runner() {
        let runner = StabilityAnalysisRunner::<f64>::new();
        let report = runner.run_comprehensive_stability_analysis();

        let report = report.expect("expected value");

        assert!(!report.rk_stability_regions.is_empty());
        assert!(!report.cfl_analyses.is_empty());
        assert!(!report.von_neumann_analyses.is_empty());
    }

    /// Von Neumann sweep over the first Brillouin zone `kΔx ∈ [0, π]` with
    /// the central-difference diffusion symbol at diffusion number `r`.
    fn fe_diffusion_report_at(r: f64) -> VonNeumannResult<f64> {
        let analyzer = StabilityAnalyzer::<f64>::new();
        let nu = 0.1;
        let dx = 1.0;
        let dt = r * dx * dx / nu;
        let num_k = 50;
        let wave_numbers: Vec<f64> = (0..num_k)
            .map(|i| std::f64::consts::PI * f64::from(i) / f64::from(num_k - 1))
            .collect();
        let spatial_operator =
            |k: AtlasComplex<f64>| diffusion_symbol(k.im * dx, nu, dx);
        let analysis = analyzer
            .von_neumann_analysis_with_scheme(
                NumericalScheme::ForwardEuler,
                spatial_operator,
                dt,
                &wave_numbers,
            )
            .expect("expected value");
        VonNeumannResult {
            pde_type: "Diffusion (ForwardEuler)".to_string(),
            max_amplification: analysis.max_amplification,
            critical_wave_number: analysis.critical_wave_number,
            is_stable: analysis.is_stable,
            stability_margin: analysis.stability_margin,
        }
    }

    #[test]
    fn diffusion_symbol_is_nonpositive_real() {
        // L̂(k) = −2ν(1 − cos kΔx) ≤ 0 for every resolved wave number;
        // the cosh bug would flip the sign positive for kΔx > 0.
        for i in 0..=50 {
            let k_dx = std::f64::consts::PI * f64::from(i) / 50.0;
            let symbol = diffusion_symbol(k_dx, 0.1, 1.0);
            assert!(
                symbol.re <= 0.0,
                "diffusion symbol must be non-positive, got {} at kΔx = {k_dx}",
                symbol.re
            );
            assert_eq!(symbol.im, 0.0);
        }
        assert_eq!(diffusion_symbol(0.0, 0.1, 1.0).re, 0.0);
        assert!(
            (diffusion_symbol(std::f64::consts::PI, 0.1, 1.0).re - (-0.4)).abs() < 1e-12,
            "L̂(π) must equal −4ν/Δx²"
        );
    }

    #[test]
    fn fe_diffusion_stable_below_limit() {
        // Textbook: Forward Euler diffusion is stable for r = νΔt/Δx² ≤ 1/2.
        let result = fe_diffusion_report_at(0.4);
        assert!(
            result.is_stable,
            "FE diffusion must be stable at r = 0.4, max|G| = {}",
            result.max_amplification
        );
        assert!(
            (result.max_amplification - 1.0).abs() <= 1e-9,
            "max|G| must be 1 at r = 0.4, got {}",
            result.max_amplification
        );
    }

    #[test]
    fn fe_diffusion_unstable_above_limit() {
        // At r = 0.6 the Nyquist mode amplifies by |1 − 4r| = 1.4.
        let result = fe_diffusion_report_at(0.6);
        assert!(
            !result.is_stable,
            "FE diffusion must be unstable at r = 0.6, max|G| = {}",
            result.max_amplification
        );
        assert!(
            (result.max_amplification - 1.4).abs() < 1e-9,
            "max|G| must be |1 − 4r| = 1.4 at r = 0.6, got {}",
            result.max_amplification
        );
    }
}
