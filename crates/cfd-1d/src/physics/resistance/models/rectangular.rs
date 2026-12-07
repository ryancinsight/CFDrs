//! Rectangular channel resistance model with exact solution.
//!
//! ## Exact Poiseuille Number for Rectangular Ducts (Shah & London 1978)
//!
//! **Theorem**: For fully developed laminar flow in a rectangular duct the
//! Darcy Poiseuille number `Po = f_D·Re` depends only on the aspect ratio
//! `ε = min(w, h) / max(w, h) ≤ 1`:
//!
//! ```text
//! Po(ε) = 96 / [ (1 + ε)² · (1 − (192 ε / π⁵) Σ_{n odd} tanh(nπ / 2ε) / n⁵) ]
//! ```
//!
//! with `Re` based on the hydraulic diameter. It runs from 56.908 for a
//! square duct to 96 for parallel plates; see
//! [`rectangular_duct_poiseuille_number`].
//!
//! ### Hydraulic Resistance
//!
//! ```text
//! R = Po μ L / (2 A D_h²)
//! ```
//!
//! where:
//! - μ is dynamic viscosity [Pa·s]
//! - L is channel length \[m]
//! - A is cross-sectional area \[m²]
//! - D_h is hydraulic diameter \[m]
//!
//! ### Validity Conditions
//!
//! 1. **Laminar Flow**: Re < 2300 (based on hydraulic diameter)
//! 2. **Fully Developed Flow**: L/Dh > 10 (entrance effects negligible)
//! 3. **Aspect Ratio**: 0.1 ≤ α ≤ 10 (recommended range)
//! 4. **Newtonian Fluid**: Constant viscosity
//! 5. **No Surface Roughness**: Smooth walls
//!
//! ### References
//!
//! - Bahrami, M., Yovanovich, M. M., & Culham, J. R. (2006). *Pressure Drop of
//!   Fully-Developed, Laminar Flow in Microchannels of Arbitrary Cross-Section*.
//!   Journal of Fluids Engineering, 128(5), 1036-1044.

use super::traits::{FlowConditions, ResistanceModel};
use aequitas::systems::si::quantities::{
    HydraulicResistance, QuadraticHydraulicResistance, VolumetricFlowRate,
};
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use cfd_core::physics::fluid::FluidTrait;
use eunomia::FloatElement;
use serde::{Deserialize, Serialize};

// Named constants for hydraulic calculations
const HYDRAULIC_DIAMETER_FACTOR: f64 = 4.0;
const PERIMETER_FACTOR: f64 = 2.0;

/// Rectangular channel resistance model with exact solution
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct RectangularChannelModel<T> {
    /// Channel width \[m]
    pub width: T,
    /// Channel height \[m]
    pub height: T,
    /// Channel length \[m]
    pub length: T,
}

impl<T: CfdScalar> RectangularChannelModel<T> {
    /// Create a new rectangular channel model
    pub fn new(width: T, height: T, length: T) -> Self {
        Self {
            width,
            height,
            length,
        }
    }
}

impl<T: CfdScalar> ResistanceModel<T> for RectangularChannelModel<T> {
    fn calculate_resistance<F: FluidTrait<T>>(
        &self,
        fluid: &F,
        conditions: &FlowConditions<T>,
    ) -> Result<HydraulicResistance<T>> {
        let (r, k) = self.calculate_coefficients(fluid, conditions)?;
        let q = conditions
            .flow_rate
            .map(aequitas::Quantity::into_base)
            .unwrap_or(T::ZERO);
        let q_abs = if q >= T::ZERO { q } else { -q };
        Ok(r + k * VolumetricFlowRate::from_base(q_abs))
    }

    fn calculate_coefficients<F: FluidTrait<T>>(
        &self,
        fluid: &F,
        conditions: &FlowConditions<T>,
    ) -> Result<(HydraulicResistance<T>, QuadraticHydraulicResistance<T>)> {
        let area = self.width * self.height;
        let dh = self.hydraulic_diameter();

        let velocity = if let Some(v) = conditions.velocity.map(aequitas::Quantity::into_base) {
            v
        } else if let Some(q) = conditions.flow_rate.map(aequitas::Quantity::into_base) {
            q / area
        } else {
            T::ZERO
        };
        let v_abs = if velocity >= T::ZERO {
            velocity
        } else {
            -velocity
        };

        // Always query the shear-dependent viscosity. Newtonian fluids gracefully
        // ignore the shear_rate argument via the default trait implementation.
        let shear_rate =
            if let Some(shear_rate) = conditions.shear_rate.map(aequitas::Quantity::into_base) {
                if shear_rate < T::ZERO {
                    return Err(Error::PhysicsViolation(
                        "Rectangular channel wall shear rate must be nonnegative".to_string(),
                    ));
                }
                shear_rate
            } else {
                <T as FloatElement>::from_f64(8.0) * v_abs / dh
            };
        let viscosity = fluid
            .viscosity_at_shear(
                shear_rate,
                conditions.temperature.into_base(),
                conditions.pressure.into_base(),
            )?
            .into_base();

        // Aspect ratio epsilon = short / long side, always <= 1
        let width_min = if self.width <= self.height {
            self.width
        } else {
            self.height
        };
        let width_max = if self.width >= self.height {
            self.width
        } else {
            self.height
        };
        let epsilon = width_min / width_max;

        // Exact series Poiseuille number, Po = f_darcy * Re
        let poiseuille_number = self.calculate_poiseuille_number(epsilon);

        // For laminar flow, the hydraulic resistance is constant:
        // R = (Po * mu * L) / (2 * A * Dh^2)
        let r =
            (poiseuille_number * viscosity * self.length) / ((T::ONE + T::ONE) * area * dh * dh);

        Ok((
            HydraulicResistance::from_base(r),
            QuadraticHydraulicResistance::from_base(T::ZERO),
        ))
    }

    fn model_name(&self) -> &'static str {
        "Rectangular Channel (Exact)"
    }

    fn validate_invariants<F: FluidTrait<T>>(
        &self,
        fluid: &F,
        conditions: &FlowConditions<T>,
    ) -> Result<()> {
        // Call Mach number validation
        self.validate_mach_number(fluid, conditions)?;

        if self.width <= T::ZERO || self.height <= T::ZERO {
            return Err(cfd_core::error::Error::PhysicsViolation(format!(
                "Invalid geometry: width and height must be > 0. Got ({}, {}) for model '{}'",
                self.width,
                self.height,
                self.model_name()
            )));
        }
        if self.length < T::ZERO {
            return Err(cfd_core::error::Error::PhysicsViolation(format!(
                "Invalid geometry: length = {} < 0 for model '{}'",
                self.length,
                self.model_name()
            )));
        }

        // Entrance length validation: L/Dh > 10
        let dh = self.hydraulic_diameter();

        let ratio = self.length / dh;
        let limit = <T as FloatElement>::from_f64(10.0);

        if ratio < limit {
            return Err(cfd_core::error::Error::PhysicsViolation(format!(
                "Entrance length violation: L/Dh = {:.2} < 10. Flow may not be fully developed for model '{}'",
                ratio,
                self.model_name()
            )));
        }

        Ok(())
    }

    fn reynolds_range(&self) -> (T, T) {
        (T::ZERO, <T as FloatElement>::from_f64(2300.0))
    }
}

impl<T: CfdScalar> RectangularChannelModel<T> {
    /// Hydraulic diameter: Dh = 4A/P = 2wh/(w+h)
    fn hydraulic_diameter(&self) -> T {
        let area = self.width * self.height;
        let perimeter =
            <T as FloatElement>::from_f64(PERIMETER_FACTOR) * (self.width + self.height);
        <T as FloatElement>::from_f64(HYDRAULIC_DIAMETER_FACTOR) * area / perimeter
    }

    /// Poiseuille number for this duct's aspect ratio `ε = min/max ≤ 1`.
    ///
    /// See [`rectangular_duct_poiseuille_number`].
    fn calculate_poiseuille_number(&self, epsilon: T) -> T {
        rectangular_duct_poiseuille_number(epsilon)
    }
}

/// `Σ_{n odd} 1/n⁵ = (31/32) ζ(5)`.
const SUM_ODD_INVERSE_FIFTH_POWERS: f64 = 1.004_523_762_795_139_6;

/// Darcy Poiseuille number `Po = f_D·Re` of fully developed laminar flow in a
/// rectangular duct with aspect ratio `ε = short side / long side ∈ (0, 1]`.
///
/// Evaluates the exact series solution (Shah & London 1978):
///
/// ```text
/// Po(ε) = 96 / [ (1 + ε)² · φ(ε) ],
/// φ(ε)  = 1 − (192 ε / π⁵) Σ_{n odd} tanh(nπ / 2ε) / n⁵
/// ```
///
/// The sum is written as `(31/32) ζ(5) − Σ (1 − tanh(nπ/2ε)) / n⁵`. Because
/// `1 − tanh x = 2 / (e^{2x} + 1)` and `nπ/2ε ≥ 11` for `n ≥ 7`, the first
/// four odd terms of the correction give the series to machine precision.
/// Square duct: 56.908; parallel plates (`ε → 0`): 96.
///
/// Truncating to the `n = 1` term alone, as the earlier per-site copies did,
/// reads 56.53 for a square duct, 0.67% low.
pub fn rectangular_duct_poiseuille_number<T: CfdScalar>(epsilon: T) -> T {
    let from = <T as FloatElement>::from_f64;
    if epsilon <= T::ZERO {
        return from(96.0);
    }
    let pi = from(std::f64::consts::PI);
    let mut tail = T::ZERO;
    for n in [1.0, 3.0, 5.0, 7.0] {
        let x = from(n) * pi / (from(2.0) * epsilon);
        let one_minus_tanh = from(2.0) / (<T as FloatElement>::exp(x + x) + T::ONE);
        tail += one_minus_tanh / from(n * n * n * n * n);
    }
    let sum = from(SUM_ODD_INVERSE_FIFTH_POWERS) - tail;
    let phi = T::ONE - from(192.0) * epsilon / <T as FloatElement>::powi(pi, 5) * sum;
    let one_plus = T::ONE + epsilon;
    from(96.0) / (one_plus * one_plus * phi)
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::quantities::{
        DynamicViscosity, MassDensity, SpecificHeatCapacity, ThermalConductivity, Velocity,
    };
    use aequitas::systems::si::quantities::{ReciprocalTime, VolumetricFlowRate};
    use cfd_core::physics::fluid::{CassonBlood, ConstantPropertyFluid};
    use eunomia::assert_relative_eq;

    fn water() -> ConstantPropertyFluid<f64> {
        ConstantPropertyFluid::new(
            "water".to_string(),
            MassDensity::from_base(1000.0),
            DynamicViscosity::from_base(0.001),
            SpecificHeatCapacity::from_base(4186.0),
            ThermalConductivity::from_base(0.598),
            Velocity::from_base(1480.0),
        )
    }

    #[test]
    fn square_duct_poiseuille_number() {
        // Square duct (epsilon=1.0) should return Po ≈ 56.92
        let model = RectangularChannelModel::new(0.001_f64, 0.001_f64, 0.01_f64);
        let po = model.calculate_poiseuille_number(1.0);
        assert_relative_eq!(po, 56.908_31, max_relative = 1e-6);
    }

    /// Shah & London (1978) Table 48 lists Fanning `f·Re` = 14.2271,
    /// 15.5481 and 18.2328 at ε = 1, 1/2 and 1/4; the Darcy Poiseuille
    /// number is four times that.
    #[test]
    fn poiseuille_number_matches_shah_london_table() {
        for (epsilon, fanning) in [(1.0, 14.2271), (0.5, 15.5481), (0.25, 18.2328)] {
            let po = rectangular_duct_poiseuille_number(epsilon);
            assert_relative_eq!(po, 4.0 * fanning, max_relative = 1e-5);
        }
        assert_relative_eq!(
            rectangular_duct_poiseuille_number(1e-9_f64),
            96.0,
            max_relative = 1e-6
        );
    }

    #[test]
    fn aspect_ratio_symmetry() {
        // width/height = height/width should give same resistance
        let model_wh = RectangularChannelModel::new(0.001_f64, 0.0005_f64, 0.01_f64);
        let model_hw = RectangularChannelModel::new(0.0005_f64, 0.001_f64, 0.01_f64);
        let conditions = FlowConditions::new(Velocity::from_base(0.0));
        let (r_wh, _) = model_wh
            .calculate_coefficients(&water(), &conditions)
            .expect("expected value");
        let r_wh = r_wh.into_base();
        let (r_hw, _) = model_hw
            .calculate_coefficients(&water(), &conditions)
            .expect("expected value");
        let r_hw = r_hw.into_base();
        assert_relative_eq!(r_wh, r_hw, max_relative = 1e-10);
    }

    #[test]
    fn hydraulic_diameter_rectangle() {
        // Dh = 4*A/P = 4*w*h / (2*(w+h)) = 2*w*h/(w+h)
        // w=0.001, h=0.0005 → Dh = 2*0.001*0.0005/(0.001+0.0005) = 1e-6/1.5e-3 ≈ 6.667e-4
        let model = RectangularChannelModel::new(0.001_f64, 0.0005_f64, 0.01_f64);
        let dh = model.hydraulic_diameter();
        let expected = 2.0 * 0.001 * 0.0005 / (0.001 + 0.0005);
        assert_relative_eq!(dh, expected, max_relative = 1e-10);
        assert_relative_eq!(dh, 6.667e-4, max_relative = 1e-3);
    }

    #[test]
    fn negative_dimensions_rejected() {
        let conditions = FlowConditions::new(Velocity::from_base(0.0));

        let neg_w = RectangularChannelModel::new(-0.001_f64, 0.001_f64, 0.01_f64);
        assert!(neg_w.validate_invariants(&water(), &conditions).is_err());

        let zero_h = RectangularChannelModel::new(0.001_f64, 0.0_f64, 0.01_f64);
        assert!(zero_h.validate_invariants(&water(), &conditions).is_err());

        let neg_l = RectangularChannelModel::new(0.001_f64, 0.001_f64, -0.01_f64);
        assert!(neg_l.validate_invariants(&water(), &conditions).is_err());
    }

    #[test]
    fn non_newtonian_resistance_uses_explicit_shear_rate() {
        let model = RectangularChannelModel::new(0.001_f64, 0.0005_f64, 0.02_f64);
        let blood = CassonBlood::<f64>::normal_blood();

        let mut low_shear = FlowConditions::from_flow_rate(VolumetricFlowRate::from_base(2.0e-8));
        low_shear.shear_rate = Some(ReciprocalTime::from_base(10.0));
        let mut high_shear = FlowConditions::from_flow_rate(VolumetricFlowRate::from_base(2.0e-8));
        high_shear.shear_rate = Some(ReciprocalTime::from_base(1000.0));

        let (low_r, low_k) = model
            .calculate_coefficients(&blood, &low_shear)
            .expect("positive explicit shear rate must compute rectangular resistance");
        let (low_r, low_k) = (low_r.into_base(), low_k.into_base());
        let (high_r, high_k) = model
            .calculate_coefficients(&blood, &high_shear)
            .expect("positive explicit shear rate must compute rectangular resistance");
        let (high_r, high_k) = (high_r.into_base(), high_k.into_base());

        assert_eq!(low_k, 0.0);
        assert_eq!(high_k, 0.0);
        assert!(
            low_r > high_r,
            "Casson shear-thinning requires higher apparent resistance at 10 1/s than at 1000 1/s: {low_r} <= {high_r}"
        );
    }

    #[test]
    fn negative_explicit_shear_rate_rejected() {
        let model = RectangularChannelModel::new(0.001_f64, 0.0005_f64, 0.02_f64);
        let blood = CassonBlood::<f64>::normal_blood();
        let mut conditions = FlowConditions::from_flow_rate(VolumetricFlowRate::from_base(2.0e-8));
        conditions.shear_rate = Some(ReciprocalTime::from_base(-1.0));

        let err = model
            .calculate_coefficients(&blood, &conditions)
            .expect_err("negative explicit wall shear rate violates rectangular-channel rheology");
        assert!(
            err.to_string().contains("shear rate"),
            "error must identify the rejected physical invariant: {err}"
        );
    }

    #[test]
    fn non_newtonian_reverse_flow_uses_velocity_magnitude() {
        let model = RectangularChannelModel::new(0.001_f64, 0.0005_f64, 0.02_f64);
        let blood = CassonBlood::<f64>::normal_blood();
        let forward = FlowConditions::new(Velocity::from_base(0.04));
        let reverse = FlowConditions::new(Velocity::from_base(-0.04));

        let (forward_r, forward_k) = model
            .calculate_coefficients(&blood, &forward)
            .expect("forward non-Newtonian rectangular resistance must compute");
        let (forward_r, forward_k) = (forward_r.into_base(), forward_k.into_base());
        let (reverse_r, reverse_k) = model
            .calculate_coefficients(&blood, &reverse)
            .expect("reverse non-Newtonian rectangular resistance must compute");
        let (reverse_r, reverse_k) = (reverse_r.into_base(), reverse_k.into_base());

        assert_relative_eq!(forward_r, reverse_r, max_relative = 1e-12);
        assert_eq!(forward_k, 0.0);
        assert_eq!(reverse_k, 0.0);
    }
}

#[cfg(test)]
mod proptests {
    use super::*;
    use proptest::prelude::*;

    proptest! {
        #[test]
        fn test_shah_london_bahrami_convergence(eps in 1e-6..1.0_f64) {
            let model = RectangularChannelModel::new(1.0, 1.0, 1.0);
            let po = model.calculate_poiseuille_number(eps);

            // Theorem bounds: Square duct (56.908) <= Po <= Parallel Plates (96)
            prop_assert!(
                (56.908..=96.0001).contains(&po),
                "Poiseuille number {po} out of bounds [56.908, 96.0]"
            );

            // Asymptotic convergence for low aspect ratio
            if eps < 1e-4 {
                prop_assert!(po > 95.0, "Did not converge near 96: {po}");
            }
        }

        #[test]
        fn test_shah_london_monotonic_convergence(eps1 in 0.01..0.4_f64, eps2 in 0.5..1.0_f64) {
            let model = RectangularChannelModel::new(1.0, 1.0, 1.0);
            let po1 = model.calculate_poiseuille_number(eps1);
            let po2 = model.calculate_poiseuille_number(eps2);

            // Monotonic property holds reliably when points are sufficiently separated and away from the dip near 0.9
            prop_assert!(po1 > po2, "Failed monotonicity: {po1} <= {po2} for {eps1} vs {eps2}");
        }
    }
}
