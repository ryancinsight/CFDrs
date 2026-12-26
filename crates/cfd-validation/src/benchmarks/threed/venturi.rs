//! 3D Venturi tube flow benchmark with blood rheology
//!
//! Compares the laminar flow through a venturi with the configured flow rate, with continuity
//! and with the pressure drop of a one-dimensional model. The verdict is `false` at present,
//! because the solver delivers less than the configured flow rate.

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
///
/// The solution is not valid at present, so the benchmark is not in
/// [`BenchmarkRunner::default_suite`](crate::benchmarks::BenchmarkRunner::default_suite).
/// `VenturiSolver3D` prescribes a uniform velocity at the inlet and none at its rim. The flow
/// rate is short of the configured one by the share of the outer ring of cells: 26% with 6
/// cells across the tube, and 15% with 10. No issue covers this fault. #739 is about the
/// classification of the same nodes.
pub struct VenturiFlow3D<T: CfdScalar + cfd_mesh::domain::core::Scalar> {
    /// The 3D venturi geometry
    pub geometry: Venturi3D<T>,
}

/// Flow rate in m³/s.
const FLOW_RATE: f64 = 1.0e-7;

/// Number of cells along the tube and across it.
const RESOLUTION: (usize, usize) = (40, 6);

/// Distance of the section where the solver samples the inlet pressure from the inlet, in
/// axial cells.
const INLET_SECTION: f64 = 5.0;

/// Largest relative deviation from the configured flow rate, and largest relative difference
/// between the flows through the inlet and the outlet. Both references are exact, so this is
/// the error of the numerical solution alone.
const FLOW_TOLERANCE: f64 = 0.01;

/// Pressure drop of the one-dimensional model.
struct PressureDrop {
    value: f64,
    /// How far the exact pressure drop can be from that of the model.
    uncertainty: f64,
}

/// Pressure gradient of a developed flow of `blood` in a tube.
///
/// With the shear stress `τ = μ(γ) γ`, which is proportional to the radius, the flow rate is
/// `Q = π R³/3 (γ_w - ∫ (τ/τ_w)³ dγ)` from 0 to the shear rate `γ_w` at the wall. It
/// increases with `γ_w`, so a bisection finds the shear rate of the flow.
fn developed_pressure_gradient(blood: &CarreauYasudaBlood<f64>, flow: f64, diameter: f64) -> f64 {
    const INTERVALS: usize = 200;
    const BISECTIONS: usize = 50;
    let radius = 0.5 * diameter;
    let stress = |rate: f64| blood.apparent_viscosity(rate) * rate;
    let flow_at = |wall_rate: f64| {
        let step = wall_rate / INTERVALS as f64;
        let wall_stress = stress(wall_rate);
        let integral: f64 = (0..INTERVALS)
            .map(|interval| {
                let ratio = stress((interval as f64 + 0.5) * step) / wall_stress;
                ratio.powi(3) * step
            })
            .sum();
        std::f64::consts::PI * radius.powi(3) / 3.0 * (wall_rate - integral)
    };
    // The Newtonian shear rate at the wall is the lower bound for a fluid that thins.
    let mut lower = 4.0 * flow / (std::f64::consts::PI * radius.powi(3));
    let mut upper = 2.0 * lower;
    while flow_at(upper) < flow {
        upper *= 2.0;
    }
    for _ in 0..BISECTIONS {
        let middle = 0.5 * (lower + upper);
        if flow_at(middle) < flow {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    2.0 * stress(0.5 * (lower + upper)) / radius
}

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

    /// Pressure drop from the inlet section of the solver to the middle of the throat.
    ///
    /// The model adds the friction of a developed flow in every section and the change of the
    /// kinetic energy, `ρ (u_throat² - u_inlet²)` with the mean velocities, for parabolic
    /// profiles. It is uncertain in two ways:
    ///
    /// * The profile is between a uniform one and a parabola. The kinetic energy of the
    ///   uniform profile is half of that of the parabola.
    /// * The friction neglects the slope of the wall, in the second order.
    fn reference_pressure_drop(&self) -> PressureDrop {
        const INTERVALS: usize = 50;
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
        let blood = CarreauYasudaBlood::<f64>::normal_blood();
        let gradient = |diameter| developed_pressure_gradient(&blood, FLOW_RATE, diameter);

        // Straight sections, and the midpoint rule for the convergent one
        let inlet_section = INLET_SECTION * length / RESOLUTION.0 as f64;
        let step = l_convergent / INTERVALS as f64;
        let convergent: f64 = (0..INTERVALS)
            .map(|interval| {
                let contraction = (interval as f64 + 0.5) / INTERVALS as f64;
                gradient(d_inlet + contraction * (d_throat - d_inlet)) * step
            })
            .sum();
        let friction = gradient(d_inlet) * (l_inlet - inlet_section)
            + convergent
            + gradient(d_throat) * 0.5 * l_throat;

        let [u_inlet, u_throat] =
            [d_inlet, d_throat].map(|d| 4.0 * FLOW_RATE / (std::f64::consts::PI * d * d));
        let kinetic = BLOOD_DENSITY.into_base() * (u_throat * u_throat - u_inlet * u_inlet);
        let slope = (d_inlet - d_throat) / (2.0 * l_convergent);
        PressureDrop {
            value: friction + kinetic,
            uncertainty: 0.5 * kinetic.abs() + slope * slope * friction,
        }
    }
}

impl<T: CfdScalar + cfd_mesh::domain::core::Scalar> Benchmark<T> for VenturiFlow3D<T> {
    fn name(&self) -> &'static str {
        "3D Venturi Tube Flow"
    }

    fn description(&self) -> &'static str {
        "Laminar 3D Venturi tube flow with blood rheology. Compares the flow rate, the velocity in the throat and the pressure drop."
    }

    /// Solve the flow of blood at a rate of `1e-7 m³/s`.
    ///
    /// The mesh and the flow rate are fixed, `config` has no effect.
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
        result
            .metrics
            .insert("Flow Rate".to_string(), solution.q_in_face);

        tracing::info!("Venturi 3D Validation:");
        tracing::info!("  u_inlet (FEM): {:?}", solution.u_inlet);
        tracing::info!("  u_throat (FEM): {:?}", solution.u_throat);
        tracing::info!("  Cp_throat (FEM): {:?}", solution.cp_throat);
        tracing::info!("  Mass error: {:?}", solution.mass_error);

        Ok(result)
    }

    /// Ratio of the areas of the inlet and the throat, the flow rate, and the pressure drop to
    /// the throat of the one-dimensional model with its uncertainty.
    fn reference_solution(&self) -> Option<BenchmarkResult<T>> {
        let pressure_drop = self.reference_pressure_drop();
        let mut reference = BenchmarkResult::new(self.name());
        for (name, value) in [
            ("area_ratio", self.area_ratio()),
            ("Flow Rate", FLOW_RATE),
            ("Pressure Drop", pressure_drop.value),
            ("Pressure Drop Uncertainty", pressure_drop.uncertainty),
        ] {
            reference
                .metrics
                .insert(name.to_string(), <T as FloatElement>::from_f64(value));
        }
        Some(reference)
    }

    /// Whether the flow rate is the configured one and conserved, both within 1%, the velocity
    /// in the throat follows from continuity, and the pressure drop is that of the
    /// one-dimensional model within its uncertainty.
    ///
    /// The largest velocity in the throat is at least the mean one, and at most twice the mean
    /// one as in the parabola, because blood thins with the shear and has a blunter profile.
    fn validate(&self, result: &BenchmarkResult<T>) -> cfd_core::error::Result<bool> {
        let metric = |name: &str| {
            result
                .metrics
                .get(name)
                .map_or(f64::NAN, |&value| <T as NumericElement>::to_f64(value))
        };
        let delivers_flow = (metric("Flow Rate") / FLOW_RATE - 1.0).abs() <= FLOW_TOLERANCE;
        let conserves_mass = metric("Mass Error").abs() <= FLOW_TOLERANCE;
        let peak = metric("u_throat") / (metric("u_inlet") * self.area_ratio());
        let reference = self.reference_pressure_drop();
        let deviation = (metric("Pressure Drop") - reference.value).abs();
        Ok(delivers_flow
            && conserves_mass
            && (1.0..=2.0).contains(&peak)
            && deviation <= reference.uncertainty)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn benchmark() -> VenturiFlow3D<f64> {
        // Re ≈ 8 at the inlet diameter of 5 mm
        VenturiFlow3D::new(Venturi3D::new(5e-3, 2e-3, 10e-3, 10e-3, 5e-3, 10e-3, 10e-3))
    }

    /// The solver delivers less than the configured flow rate, and the verdict says so.
    #[test]
    fn solution_with_too_little_flow_is_not_valid() {
        let benchmark = benchmark();
        let result = benchmark
            .run(&BenchmarkConfig::default())
            .expect("the flow must be solved");
        let throat_ratio = result.metrics["u_throat"] / result.metrics["u_inlet"];
        assert!(throat_ratio > benchmark.area_ratio());
        assert!(result.metrics["Pressure Drop"] > 0.0);

        assert!(result.metrics["Flow Rate"] < 0.99 * FLOW_RATE);
        assert!(!benchmark.validate(&result).expect("a verdict"));
    }

    /// A result that agrees with the references is valid, and none that violates one of them.
    #[test]
    fn validation_compares_every_quantity() {
        let benchmark = benchmark();
        let valid = |result: &BenchmarkResult<f64>| benchmark.validate(result).expect("a verdict");
        let mut exact = benchmark.reference_solution().expect("a reference");
        let u_inlet = 4.0 * FLOW_RATE / (std::f64::consts::PI * 5e-3 * 5e-3);
        for (name, value) in [
            ("Mass Error", 0.0),
            ("u_inlet", u_inlet),
            ("u_throat", 1.9 * u_inlet * benchmark.area_ratio()),
        ] {
            exact.metrics.insert(name.to_string(), value);
        }
        assert!(valid(&exact));
        let mut perturbed = exact.clone();
        for (name, wrong) in [
            ("Flow Rate", 0.98 * FLOW_RATE),
            ("Mass Error", 0.02),
            ("Mass Error", f64::NAN),
            ("u_throat", 0.9 * u_inlet * benchmark.area_ratio()),
            ("u_throat", 2.1 * u_inlet * benchmark.area_ratio()),
            ("Pressure Drop", 0.85 * exact.metrics["Pressure Drop"]),
            ("Pressure Drop", 1.15 * exact.metrics["Pressure Drop"]),
        ] {
            perturbed.metrics.insert(name.to_string(), wrong);
            assert!(!valid(&perturbed), "{name} = {wrong}");
            perturbed = exact.clone();
        }
        assert!(!valid(&BenchmarkResult::new("nothing")));
    }

    /// Without shear thinning the gradient is that of Hagen and Poiseuille.
    #[test]
    fn developed_flow_of_a_newtonian_fluid_is_that_of_hagen_and_poiseuille() {
        let mut blood = CarreauYasudaBlood::<f64>::normal_blood();
        blood.zero_shear_viscosity = blood.infinite_shear_viscosity;
        let viscosity = blood.apparent_viscosity(1.0);
        let gradient = developed_pressure_gradient(&blood, 1e-7, 4e-3);
        let expected = 128.0 * viscosity * 1e-7 / (std::f64::consts::PI * 4e-3_f64.powi(4));
        assert!(
            (gradient / expected - 1.0).abs() < 1e-4,
            "{gradient} {expected}"
        );
    }
}
