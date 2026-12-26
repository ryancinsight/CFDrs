//! 3D Venturi tube flow benchmark with blood rheology
//!
//! Compares the laminar flow through a venturi with continuity and with the pressure drop of
//! a one-dimensional model.

use super::super::{Benchmark, BenchmarkConfig, BenchmarkResult};
use crate::geometry::threed::Venturi3D;
use cfd_3d::venturi::{VenturiConfig3D, VenturiSolver3D};
use cfd_core::CfdScalar;
use cfd_core::physics::fluid::blood::CarreauYasudaBlood;
use cfd_core::physics::fluid::blood::constants::BLOOD_DENSITY;
use cfd_mesh::VenturiMeshBuilder;
use eunomia::FloatElement;
use eunomia::NumericElement;

/// 3D Venturi Flow benchmark
pub struct VenturiFlow3D<T: CfdScalar + cfd_mesh::domain::core::Scalar> {
    /// The 3D venturi geometry
    pub geometry: Venturi3D<T>,
}

/// Flow rate in m³/s.
const FLOW_RATE: f64 = 1.0e-7;

/// Number of cells along the tube and across it. This keeps the PSPG compressibility ratio
/// `D_p/B_u` far below 1 for tubes of some millimetres.
const RESOLUTION: (usize, usize) = (40, 6);

/// Distance of the section where the solver samples the inlet pressure from the inlet, in
/// axial cells.
const INLET_SECTION: f64 = 5.0;

/// Largest relative difference between the flows through the inlet and the outlet in a valid
/// result. On this coarse mesh it is 7% to 9%.
const MASS_TOLERANCE: f64 = 0.10;

/// Largest relative deviation from the pressure drop of the one-dimensional model in a valid
/// result. On this coarse mesh the pressure drop is 15% to 28% too small.
const PRESSURE_TOLERANCE: f64 = 0.30;

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar> VenturiFlow3D<T> {
    /// Create a new 3D venturi flow benchmark
    pub fn new(geometry: Venturi3D<T>) -> Self {
        Self { geometry }
    }

    /// Ratio of the areas of the inlet and the throat
    fn area_ratio(&self) -> f64 {
        let ratio = <T as NumericElement>::to_f64(self.geometry.d_inlet / self.geometry.d_throat);
        ratio * ratio
    }

    /// Pressure drop from the inlet section of the solver to the middle of the throat, for a
    /// parabolic velocity profile in every section.
    ///
    /// The friction is that of Hagen and Poiseuille, `128 μ Q/(π D⁴)` per length, with the
    /// viscosity at the wall shear rate `32 Q/(π D³)`. The flux of kinetic energy of the
    /// profile is twice that of the mean velocity, so the acceleration takes
    /// `ρ (u_throat² − u_inlet²)`.
    fn reference_pressure_drop(&self) -> f64 {
        const INTERVALS: usize = 1000;
        let f64_of = <T as NumericElement>::to_f64;
        let geometry = &self.geometry;
        let [d_inlet, d_throat] = [geometry.d_inlet, geometry.d_throat].map(f64_of);
        let [l_inlet, l_convergent, l_throat] =
            [geometry.l_inlet, geometry.l_convergent, geometry.l_throat].map(f64_of);
        let length = l_inlet
            + l_convergent
            + l_throat
            + f64_of(geometry.l_divergent)
            + f64_of(geometry.l_outlet);
        let start = INLET_SECTION * length / RESOLUTION.0 as f64;
        let end = l_inlet + l_convergent + 0.5 * l_throat;

        let blood = CarreauYasudaBlood::<f64>::normal_blood();
        let flow = FLOW_RATE / std::f64::consts::PI;
        let step = (end - start) / INTERVALS as f64;
        let friction: f64 = (0..INTERVALS)
            .map(|interval| {
                let z = start + (interval as f64 + 0.5) * step;
                let contraction = ((z - l_inlet) / l_convergent).clamp(0.0, 1.0);
                let diameter = d_inlet + contraction * (d_throat - d_inlet);
                let viscosity = blood.apparent_viscosity(32.0 * flow / diameter.powi(3));
                128.0 * viscosity * flow / diameter.powi(4) * step
            })
            .sum();
        let [u_inlet, u_throat] = [d_inlet, d_throat].map(|d| 4.0 * flow / (d * d));
        let density = BLOOD_DENSITY.into_base();
        friction + density * (u_throat * u_throat - u_inlet * u_inlet)
    }
}

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar> Benchmark<T> for VenturiFlow3D<T> {
    fn name(&self) -> &'static str {
        "3D Venturi Tube Flow"
    }

    fn description(&self) -> &'static str {
        "Laminar 3D Venturi tube flow with blood rheology. Validates continuity, the velocity in the throat and the pressure drop."
    }

    /// Solve the flow of blood at a rate of `1e-7 m³/s`.
    ///
    /// The mesh and the flow rate are fixed, `config` has no effect: finer or coarser meshes
    /// of a tube of some millimetres are dominated by the pressure stabilisation.
    fn run(&self, _config: &BenchmarkConfig<T>) -> cfd_core::error::Result<BenchmarkResult<T>> {
        let mut result = BenchmarkResult::new(self.name());

        // 1. Setup Mesh Builder from Geometry
        let builder = VenturiMeshBuilder::new(
            <T as NumericElement>::to_f64(self.geometry.d_inlet),
            <T as NumericElement>::to_f64(self.geometry.d_throat),
            <T as NumericElement>::to_f64(self.geometry.l_inlet),
            <T as NumericElement>::to_f64(self.geometry.l_convergent),
            <T as NumericElement>::to_f64(self.geometry.l_throat),
            <T as NumericElement>::to_f64(self.geometry.l_divergent),
            <T as NumericElement>::to_f64(self.geometry.l_outlet),
        )
        .with_resolution(RESOLUTION.0, RESOLUTION.1)
        .with_circular(true);

        // 2. Setup Solver
        let solver_config = VenturiConfig3D {
            inlet_flow_rate: <T as FloatElement>::from_f64(FLOW_RATE),
            resolution: RESOLUTION,
            circular: true,
            ..VenturiConfig3D::default()
        };

        let solver = VenturiSolver3D::new(builder, solver_config);

        // 3. Run
        let blood = CarreauYasudaBlood::<T>::normal_blood();
        let solution = solver.solve(blood)?;

        result
            .metrics
            .insert("Pressure Drop".to_string(), solution.dp_throat);
        result
            .metrics
            .insert("Recovery Coefficient".to_string(), solution.cp_recovery);
        result
            .metrics
            .insert("Throat Cp".to_string(), solution.cp_throat);
        result
            .metrics
            .insert("u_throat".to_string(), solution.u_throat);
        result
            .metrics
            .insert("u_inlet".to_string(), solution.u_inlet);
        result
            .metrics
            .insert("Mass Error".to_string(), solution.mass_error);

        tracing::info!("Venturi 3D Validation:");
        tracing::info!("  u_inlet (FEM): {:?}", solution.u_inlet);
        tracing::info!("  u_throat (FEM): {:?}", solution.u_throat);
        tracing::info!("  Cp_throat (FEM): {:?}", solution.cp_throat);
        tracing::info!("  Mass error: {:?}", solution.mass_error);

        Ok(result)
    }

    /// Ratio of the areas of the inlet and the throat, and the pressure drop to the throat of
    /// the one-dimensional model.
    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        let mut reference = BenchmarkResult::new(self.name());
        for (name, value) in [
            ("area_ratio", self.area_ratio()),
            ("Pressure Drop", self.reference_pressure_drop()),
        ] {
            reference
                .metrics
                .insert(name.to_string(), <T as FloatElement>::from_f64(value));
        }
        Some(reference)
    }

    /// Whether the flow conserves mass, the velocity in the throat follows from continuity,
    /// and the pressure drop is that of the one-dimensional model.
    ///
    /// The largest velocity in a section is at least the mean one, and at most twice the mean
    /// one for the parabola, because blood thins with the shear and has a blunter profile. The
    /// mean velocities have the ratio of the areas.
    fn validate(&self, result: &BenchmarkResult<T>) -> cfd_core::error::Result<bool> {
        let metric = |name: &str| {
            result
                .metrics
                .get(name)
                .map_or(f64::NAN, |&value| <T as NumericElement>::to_f64(value))
        };
        let conserves_mass = metric("Mass Error").abs() <= MASS_TOLERANCE;
        let peak = metric("u_throat") / (metric("u_inlet") * self.area_ratio());
        let reference = self.reference_pressure_drop();
        let deviation = (metric("Pressure Drop") / reference - 1.0).abs();
        Ok(conserves_mass && (1.0..=2.0).contains(&peak) && deviation <= PRESSURE_TOLERANCE)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The solution agrees with continuity and with the one-dimensional model. A result that
    /// violates one of them is not valid.
    #[test]
    fn test_venturi_flow_3d() {
        // The P1/P1 solver needs a tube of some millimetres: 200 µm and 100 µm give a PSPG
        // compressibility ratio far above 1. Here Re ≈ 8 and D_p/B_u ≈ 0.1.
        let geo = Venturi3D::<f64>::new(5e-3, 2e-3, 10e-3, 10e-3, 5e-3, 10e-3, 10e-3);
        let benchmark = VenturiFlow3D::new(geo);
        let result = benchmark
            .run(&BenchmarkConfig::default())
            .expect("the flow must be solved");
        let valid = |result: &BenchmarkResult<f64>| benchmark.validate(result).expect("a verdict");
        assert!(valid(&result), "{:?}", result.metrics);
        for (metric, factor) in [
            ("Pressure Drop", 0.5),
            ("Pressure Drop", 2.0),
            ("u_throat", 0.5),
            ("u_throat", 2.0),
            ("Mass Error", 2.0),
            ("Mass Error", f64::NAN),
        ] {
            let mut wrong = result.clone();
            *wrong.metrics.get_mut(metric).expect("a metric") *= factor;
            assert!(!valid(&wrong), "{metric} times {factor}");
        }
        assert!(!valid(&BenchmarkResult::new("nothing")));
    }

    /// In a straight tube the reference is the pressure drop of Hagen and Poiseuille over
    /// 25 mm less five of the 40 cells.
    #[test]
    fn reference_of_a_straight_tube_is_that_of_hagen_and_poiseuille() {
        let geo = Venturi3D::<f64>::new(4e-3, 4e-3, 10e-3, 10e-3, 10e-3, 10e-3, 10e-3);
        let diameter = 4e-3_f64;
        let flow = 1e-7 / std::f64::consts::PI;
        let viscosity = CarreauYasudaBlood::<f64>::normal_blood()
            .apparent_viscosity(32.0 * flow / diameter.powi(3));
        let expected = 128.0 * viscosity * flow / diameter.powi(4) * (25e-3 - 50e-3 / 8.0);
        let reference = VenturiFlow3D::new(geo).reference_pressure_drop();
        assert!((reference / expected - 1.0).abs() < 1e-12);
    }
}
