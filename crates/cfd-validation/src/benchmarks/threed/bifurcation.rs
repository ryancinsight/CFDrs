//! 3D Y-Bifurcation Flow benchmark with blood rheology
//!
//! Runs `BifurcationSolver3D`. Its solution is not validated, for two reasons:
//!
//! * The flow in the daughters is always zero. The solver integrates it over the faces that
//!   its mesh labels `outlet_0` and `outlet_1`, and the mesh has no labels. The solver also
//!   prescribes the inlet velocity along `x`, while the parent lies along `z`. No issue covers
//!   this fault.
//! * The solver reports the configured inlet pressure as that of the solution (#749).
//!
//! # Reference
//!
//! Without sources, `Q_parent = Q_daughter1 + Q_daughter2` at the junction, with
//! `Q_i = ∫ u · n dA`. For the least metabolic cost of a Hagen-Poiseuille flow the diameters
//! satisfy `D_parent³ = D_daughter1³ + D_daughter2³` (Murray, "The Physiological Principle of
//! Minimum Work", PNAS 12(3), 1926, pp. 207-214). The second relation is one of the geometry
//! and says nothing about the solution.

use super::super::{Benchmark, BenchmarkConfig, BenchmarkResult, not_implemented};
use crate::geometry::threed::Bifurcation3D;
use crate::scalar;
use cfd_3d::bifurcation::{BifurcationConfig3D, BifurcationGeometry3D, BifurcationSolver3D};
use cfd_core::CfdScalar;
use cfd_core::physics::fluid::blood::CassonBlood;
use eunomia::FloatElement;

/// Why the solution of this flow cannot be validated yet
const BLOCKER: &str = "the 3D bifurcation solver finds no flow in the daughters, because its mesh does not label their outlets, and it reports the configured inlet pressure as that of the solution (#749)";

/// 3D Bifurcation Flow benchmark
///
/// [`run`](Benchmark::run) solves the flow with `BifurcationSolver3D`, but
/// [`validate`](Benchmark::validate) returns an error: the flow in the daughters is always
/// zero, because the solver looks for outlets that its mesh does not label. The pressure drop
/// contains the configured inlet pressure (#749).
pub struct BifurcationFlow3D<T: CfdScalar + cfd_mesh::domain::core::Scalar> {
    /// The 3D bifurcation geometry (cfd-validation representation)
    pub geometry: Bifurcation3D<T>,
    /// The blood rheology model used for the FEM solve
    pub fluid: CassonBlood<T>,
}

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar> BifurcationFlow3D<T> {
    /// Create a new 3D bifurcation flow benchmark
    pub fn new(geometry: Bifurcation3D<T>, fluid: CassonBlood<T>) -> Self {
        Self { geometry, fluid }
    }
}

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar> Benchmark<T> for BifurcationFlow3D<T> {
    fn name(&self) -> &'static str {
        "3D Y-Bifurcation Flow"
    }

    fn description(&self) -> &'static str {
        "3D Y-Bifurcation flow with non-Newtonian blood rheology (Casson). Not validated: no flow in the daughters."
    }

    /// Solve the flow at a rate of `1e-10 m³/s` on a coarse mesh. `config` has no effect.
    ///
    /// "Mass Conservation Error" is a flow rate in m³/s, as in the solution of the solver, and
    /// "Murray Deviation" is a property of the geometry.
    fn run(&self, _config: &BenchmarkConfig<T>) -> cfd_core::error::Result<BenchmarkResult<T>> {
        let mut result = BenchmarkResult::new(self.name());

        // ── 1. Build BifurcationGeometry3D from the cfd-validation Bifurcation3D ──
        // D_parent = 100 µm, D_daughters = 79.37 µm → Murray-optimal (D₀³ ≈ 2·D₁³)
        let geo = BifurcationGeometry3D::<T>::symmetric(
            self.geometry.d_parent,
            self.geometry.d_daughters[0],
            self.geometry.l_parent,
            self.geometry.l_daughters[0],
            // Transition zone: 10 % of parent length
            self.geometry.l_parent * <T as FloatElement>::from_f64(0.1),
        );

        // ── 2. Configure the solver ──
        // Use small flow rate (1e-10 m³/s) to stay firmly in Stokes regime
        // (Re ≪ 1 for 100 µm tube), keeping the FEM problem well-conditioned.
        let config = BifurcationConfig3D::<T> {
            inlet_flow_rate: <T as FloatElement>::from_f64(1e-10),
            mesh_resolution: 4, // coarse mesh for benchmark speed
            ..BifurcationConfig3D::default()
        };

        // ── 3. Solve with Casson blood ──
        let solver = BifurcationSolver3D::new(geo.clone(), config);
        let solution = solver.solve(self.fluid)?;

        // ── 4. Compute Murray's law deviation from geometry (analytical) ──
        let d_p = self.geometry.d_parent;
        let d_d1 = self.geometry.d_daughters[0];
        let d_d2 = self.geometry.d_daughters[1];
        let lhs = d_p * d_p * d_p;
        let rhs = d_d1 * d_d1 * d_d1 + d_d2 * d_d2 * d_d2;
        let murray_deviation = scalar::abs(lhs - rhs) / lhs;

        // ── 5. Record metrics ──
        result
            .metrics
            .insert("Murray Deviation".to_string(), murray_deviation);
        result.metrics.insert(
            "Mass Conservation Error".to_string(),
            solution.mass_conservation_error,
        );
        result
            .metrics
            .insert("Q Parent".to_string(), solution.q_parent);
        result
            .metrics
            .insert("Q Daughter1".to_string(), solution.q_daughter1);
        result
            .metrics
            .insert("Q Daughter2".to_string(), solution.q_daughter2);
        result.metrics.insert(
            "Wall Shear Parent (Pa)".to_string(),
            solution.wall_shear_stress_parent,
        );
        result
            .metrics
            .insert("dp Parent (Pa)".to_string(), solution.dp_parent);

        tracing::info!("Bifurcation 3D Validation:");
        tracing::info!("  Murray deviation:        {murray_deviation:?}");
        tracing::info!(
            "  Mass conservation error: {:?}",
            solution.mass_conservation_error
        );
        tracing::info!("  Q_parent:                {:?}", solution.q_parent);
        tracing::info!(
            "  Q_d1 + Q_d2:             {:?}",
            solution.q_daughter1 + solution.q_daughter2
        );
        tracing::info!(
            "  Wall shear (parent, Pa): {:?}",
            solution.wall_shear_stress_parent
        );

        Ok(result)
    }

    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        // Reference: purely geometric Murray's law (zero deviation for optimal geometry)
        let mut ref_result = BenchmarkResult::new(self.name());
        ref_result
            .metrics
            .insert("Murray Deviation".to_string(), T::ZERO);
        ref_result
            .metrics
            .insert("Mass Conservation Error".to_string(), T::ZERO);
        Some(ref_result)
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
        let d_parent = 100e-6_f64;
        let geometry = Bifurcation3D::symmetric(
            d_parent,
            d_parent / 2.0_f64.cbrt(),
            500e-6,
            500e-6,
            std::f64::consts::PI / 6.0,
        );
        let benchmark = BifurcationFlow3D::new(geometry, CassonBlood::<f64>::normal_blood());
        let result = benchmark
            .run(&BenchmarkConfig::default())
            .expect("3D bifurcation solve failed");
        let error = benchmark.validate(&result).expect_err("no verdict");
        assert!(matches!(&error, Error::NotImplemented(reason) if reason.contains("#749")));
    }
}
