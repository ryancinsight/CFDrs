//! Channel flow resistance computation.
//!
//! # Theorem: 1D Navier-Stokes Conservation Equations
//!
//! **Theorem**: For an incompressible Newtonian fluid in a rigid 1D channel,
//! the Navier-Stokes equations integrate over the cross-section `A` to yield the
//! 1D conservation laws:
//!
//! **Mass Conservation (Continuity)**:
//! ```text
//! ∂Q/∂x = 0
//! ```
//! This implies volumetric flow rate `Q` is constant along any unbranched channel segment.
//!
//! **Momentum Conservation**:
//! ```text
//! ρ ∂ū/∂t = −∂P/∂x − τ_w P_w / A
//! ```
//! where `τ_w` is the wall shear stress and `P_w` is the wetted perimeter.
//!
//! **Steady-State Pressure Drop (Darcy-Weisbach)**:
//! ```text
//! ΔP = f · (L / D_h) · (ρ ū² / 2),   R = ΔP / Q
//! ```
//!
//! # Theorem: Maxwell Slip Correction
//!
//! For `0.001 ≤ Kn ≤ 0.1` with `Kn = λ/D_h`, the first-order wall condition
//! `u = λ ∂u/∂n` (tangential momentum accommodation coefficient `σ_v = 1`) gives
//! ```text
//! R_slip = R_laminar / (1 + C_s · Kn)
//! ```
//! with `C_s = 8` for a circular tube and 12 for parallel plates; the
//! `shape_factors` module derives `C_s` for the other cross-sections. The factor
//! `1 + 4·Kn` of Beskok & Karniadakis (1999) is the same tube result with their
//! `Kn = λ/R`.
//!
//! # Theorem: Mean Free Path
//!
//! The Chapman-Enskog viscosity of a hard-sphere gas defines
//! `λ = (μ/p)·√(πRT/2)`. With `p = ρRT`, `c² = γRT` and `c_p = γR/(γ − 1)`:
//! ```text
//! λ = μ·√(πγ/2)/(ρc),   γ = 1 + c²/(c_p·T)
//! ```
//!
//! # References
//! - White, F. M. (2011). *Fluid Mechanics*, 7th ed., §6.4.
//! - Shah, R. K. & London, A. L. (1978). *Laminar Flow Forced Convection in Ducts*.
//! - Haaland, S. E. (1983). J. Fluids Eng. 105(1), 89–90.
//! - Beskok, A. & Karniadakis, G. E. (1999). Microscale Thermophys. Eng. 3(1), 43–77.
//! - Schlichting, H. (1979). *Boundary-Layer Theory*, 7th ed.

use super::shape_factors::slip_coefficient;
use crate::domain::channel::flow::{Channel, FlowRegime, FlowState, NumericalParameters};
use crate::domain::channel::geometry::ChannelGeometry;
use crate::physics::resistance::models::{DarcyWeisbachModel, FlowConditions, ResistanceModel};
use aequitas::systems::si::quantities::{
    Dimensionless, Length, ThermodynamicTemperature, Velocity,
};
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use cfd_core::physics::constants::physics::dimensionless::reynolds::{
    PIPE_LAMINAR_MAX, PIPE_TURBULENT_MIN,
};
use cfd_core::physics::constants::physics::thermo::T_STANDARD;
use cfd_core::physics::fluid::{ConstantFluid, ConstantPropertyFluid};
use eunomia::{FloatElement, NumericElement};

impl<T: CfdScalar + Copy> Channel<T> {
    /// Create a new channel with geometry.
    pub fn new(geometry: ChannelGeometry<T>) -> Self {
        Self {
            geometry,
            flow_state: FlowState {
                reynolds_number: None,
                knudsen_number: None,
                flow_regime: FlowRegime::Laminar,
                entrance_effects: false,
                secondary_flows: false,
            },
            numerical_params: NumericalParameters {
                discretization_points: 100,
                tolerance: <T as FloatElement>::from_f64(1e-6),
                entrance_effects: false,
                surface_tension_effects: false,
            },
        }
    }

    /// Calculate hydraulic resistance using physics models.
    ///
    /// Dispatches to the appropriate resistance model based on the current
    /// flow regime (Stokes, laminar, transitional, turbulent, or slip).
    ///
    /// The fluid properties are taken to hold at the standard temperature
    /// (288.15 K), the default of the resistance models' `FlowConditions`. Only
    /// the mean free path of a gas depends on it; use
    /// [`Self::calculate_resistance_at`] for a gas at another temperature.
    ///
    /// # Errors
    /// Returns an error if flow state calculation or resistance computation fails.
    pub fn calculate_resistance(&mut self, fluid: &ConstantPropertyFluid<T>) -> Result<T> {
        let standard =
            ThermodynamicTemperature::from_base(<T as FloatElement>::from_f64(T_STANDARD));
        self.calculate_resistance_at(fluid, standard)
    }

    /// Calculate hydraulic resistance for fluid properties that hold at
    /// `temperature`.
    ///
    /// The temperature fixes the heat-capacity ratio of a gas and with it the
    /// mean free path that enters the Knudsen number.
    ///
    /// # Errors
    /// Returns an error if the temperature is not positive or the resistance
    /// computation fails.
    pub fn calculate_resistance_at(
        &mut self,
        fluid: &ConstantPropertyFluid<T>,
        temperature: ThermodynamicTemperature<T>,
    ) -> Result<T> {
        // False for NaN as well.
        let is_positive = temperature.into_base() > T::ZERO;
        if !is_positive {
            return Err(Error::InvalidInput(
                "Temperature must be positive".to_string(),
            ));
        }
        self.update_flow_state(fluid, temperature)?;

        match self.flow_state.flow_regime {
            FlowRegime::Stokes => self.stokes_resistance(fluid),
            FlowRegime::Laminar => self.laminar_resistance(fluid),
            FlowRegime::Transitional => self.transitional_resistance(fluid),
            FlowRegime::Turbulent => self.turbulent_resistance(fluid),
            FlowRegime::SlipFlow => self.slip_flow_resistance(fluid),
        }
    }

    /// Update flow state based on current conditions.
    ///
    /// Computes the Knudsen number `Kn = λ / D_h` from [`mean_free_path`].
    fn update_flow_state(
        &mut self,
        fluid: &ConstantPropertyFluid<T>,
        temperature: ThermodynamicTemperature<T>,
    ) -> Result<()> {
        let dh = self.geometry.hydraulic_diameter().into_base();

        let kn_opt = if dh > T::ZERO {
            let lam = mean_free_path(fluid, temperature).into_base();
            if lam > T::ZERO { Some(lam / dh) } else { None }
        } else {
            None
        };
        self.flow_state.knudsen_number = kn_opt;

        if let Some(re) = self.flow_state.reynolds_number {
            self.flow_state.flow_regime = if let Some(kn) = kn_opt {
                FlowRegime::classify_with_knudsen(re, kn)
            } else {
                FlowRegime::from_reynolds_number(re)
            };

            let entrance_length = match self.flow_state.flow_regime {
                FlowRegime::Laminar | FlowRegime::Stokes => {
                    // Schlichting (1979): L_e / Dh = 0.06 Re
                    dh * <T as FloatElement>::from_f64(0.06) * re
                }
                FlowRegime::Transitional | FlowRegime::Turbulent => {
                    // L_e / Dh = 4.4 Re^(1/6)
                    let one_sixth = <T as FloatElement>::from_f64(1.0 / 6.0);
                    dh * <T as FloatElement>::from_f64(4.4)
                        * <T as FloatElement>::powf(re, one_sixth)
                }
                FlowRegime::SlipFlow => dh * <T as FloatElement>::from_f64(0.06) * re,
            };
            self.flow_state.entrance_effects = self.geometry.length.into_base() < entrance_length;
        }

        Ok(())
    }

    /// Stokes flow resistance (Re < 1).
    ///
    /// ## Theorem
    /// For Re < 1, `R = Po · μ · L / (2 · A · D_h²)`.
    fn stokes_resistance(&self, fluid: &ConstantPropertyFluid<T>) -> Result<T> {
        self.laminar_resistance(fluid)
    }

    /// Laminar flow resistance (1 ≤ Re < 2300).
    ///
    /// ## Theorem: Hagen-Poiseuille Resistance
    /// `R = Po · μ · L / (2 · A · D_h²)`
    /// where `Po = f·Re` is the Poiseuille number (shape-dependent).
    pub fn laminar_resistance(&self, fluid: &ConstantPropertyFluid<T>) -> Result<T> {
        Ok(self
            .geometry
            .laminar_section()
            .resistance(fluid.dynamic_viscosity().into_base()))
    }

    /// Transitional flow resistance (2300 ≤ Re ≤ 4000).
    ///
    /// ## Theorem: Transitional Blending (White 2011, §6.6)
    /// `R_trans = R_L · (1 − w) + R_T · w`,  `w = (Re − 2300) / (4000 − 2300)`
    fn transitional_resistance(&self, fluid: &ConstantPropertyFluid<T>) -> Result<T> {
        let re = self.flow_state.reynolds_number.ok_or_else(|| {
            cfd_core::error::Error::InvalidConfiguration(
                "Reynolds number required for transitional resistance".to_string(),
            )
        })?;

        let re_l = <T as FloatElement>::from_f64(PIPE_LAMINAR_MAX);
        let re_u = <T as FloatElement>::from_f64(PIPE_TURBULENT_MIN);

        let r_l = self.laminar_resistance(fluid)?;
        let r_u = self.turbulent_resistance(fluid)?;

        let weight = (re - re_l) / (re_u - re_l);
        Ok(r_l * (T::ONE - weight) + r_u * weight)
    }

    /// Turbulent flow resistance (Re > 4000).
    ///
    /// Delegates to the exact Darcy-Weisbach resistance model, which solves the
    /// Colebrook-White equation with Newton-Raphson instead of using an explicit
    /// friction-factor approximation.
    fn turbulent_resistance(&self, fluid: &ConstantPropertyFluid<T>) -> Result<T> {
        let re = self.flow_state.reynolds_number.ok_or_else(|| {
            cfd_core::error::Error::InvalidConfiguration(
                "Reynolds number required for turbulent resistance".to_string(),
            )
        })?;

        let area = self.geometry.area().into_base();
        let dh = self.geometry.hydraulic_diameter().into_base();
        let density = fluid.density().into_base();
        let viscosity = fluid.dynamic_viscosity().into_base();
        let velocity = (re * viscosity) / (density * dh);
        let model = DarcyWeisbachModel::new(
            dh,
            area,
            self.geometry.length.into_base(),
            self.geometry.surface.roughness.into_base(),
        );
        let mut conditions = FlowConditions::new(Velocity::from_base(velocity));
        conditions.reynolds_number = Some(Dimensionless::from_base(re));
        model
            .calculate_resistance(fluid, &conditions)
            .map(aequitas::Quantity::into_base)
    }

    /// Slip flow resistance (first-order Maxwell slip).
    ///
    /// ## Theorem
    /// `R_slip = R_laminar / (1 + C_s · Kn)`, `Kn = λ/D_h`, `σ_v = 1`.
    fn slip_flow_resistance(&self, fluid: &ConstantPropertyFluid<T>) -> Result<T> {
        let r_laminar = self.laminar_resistance(fluid)?;
        let kn = self.flow_state.knudsen_number.unwrap_or(T::ZERO);
        let slip = slip_coefficient(&self.geometry.cross_section);
        Ok(r_laminar / (T::ONE + slip * kn))
    }
}

/// Mean free path `λ = μ·√(πγ/2)/(ρc)` of a gas whose properties hold at
/// `temperature`.
///
/// The ideal-gas identity `γ = 1 + c²/(c_p·T)` recovers the heat-capacity ratio
/// from the fluid. It is capped at the monatomic value 5/3, the largest that a
/// gas can have. A liquid is not an ideal gas and has no mean free path; the
/// expression then only yields a length of about a nanometre, which keeps
/// `Kn < 0.001` down to `D_h` of about a micrometre.
fn mean_free_path<T: CfdScalar>(
    fluid: &ConstantPropertyFluid<T>,
    temperature: ThermodynamicTemperature<T>,
) -> Length<T> {
    let from = <T as FloatElement>::from_f64;
    let sound_speed = fluid.speed_of_sound().into_base();
    let enthalpy = fluid.specific_heat().into_base() * temperature.into_base();
    let gamma = (T::ONE + sound_speed * sound_speed / enthalpy).min(from(5.0 / 3.0));
    let root = <T as NumericElement>::sqrt(from(std::f64::consts::FRAC_PI_2) * gamma);
    Length::from_base(
        fluid.dynamic_viscosity().into_base() * root / (fluid.density().into_base() * sound_speed),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::domain::channel::geometry::ChannelGeometry;
    use crate::physics::resistance::models::ResistanceModel;
    use eunomia::assert_relative_eq;

    fn water() -> ConstantPropertyFluid<f64> {
        ConstantPropertyFluid::new(
            "water".to_string(),
            aequitas::systems::si::quantities::MassDensity::from_base(1000.0),
            aequitas::systems::si::quantities::DynamicViscosity::from_base(0.001),
            aequitas::systems::si::quantities::SpecificHeatCapacity::from_base(4186.0),
            aequitas::systems::si::quantities::ThermalConductivity::from_base(0.598),
            aequitas::systems::si::quantities::Velocity::from_base(1480.0),
        )
    }

    fn circular_channel(diameter: f64, length: f64) -> Channel<f64> {
        let geom = ChannelGeometry::circular(length, diameter, 1e-6);
        Channel::new(geom)
    }

    /// Laminar resistance for circular channel: R = Po·μ·L / (2·A·Dh²).
    /// Po = 64 (circular), D = 1 mm, L = 10 mm, μ = 0.001.
    /// R = 64 × 0.001 × 0.01 / (2 × π/4 × 10⁻⁶ × 10⁻⁶)
    ///   = 6.4e-4 / (π/2 × 10⁻¹²) = 128/(π) × 10⁸ ≈ 4.074 × 10⁸ Pa·s/m³.
    /// This equals the Hagen-Poiseuille formula: R = 128μL / (πD⁴).
    #[test]
    fn laminar_resistance_matches_hagen_poiseuille() {
        let d: f64 = 1e-3;
        let l: f64 = 0.01;
        let mu: f64 = 0.001;
        let chan = circular_channel(d, l);
        let r = chan.laminar_resistance(&water()).expect("expected value");
        let r_hp = 128.0 * mu * l / (std::f64::consts::PI * d.powi(4));
        assert_relative_eq!(r, r_hp, max_relative = 1e-10);
    }

    /// Turbulent resistance should agree with the exact Darcy-Weisbach model.
    #[test]
    fn turbulent_resistance_matches_exact_darcy_weisbach_model() {
        use crate::physics::resistance::models::DarcyWeisbachModel;

        let mut chan = circular_channel(1e-3, 0.01);
        chan.flow_state.reynolds_number = Some(10_000.0);
        let fluid = water();

        let d = chan.geometry.hydraulic_diameter().into_base();
        let area = chan.geometry.area().into_base();
        let viscosity = fluid.dynamic_viscosity().into_base();
        let density = fluid.density().into_base();
        let velocity = (10_000.0 * viscosity) / (density * d);
        let mut conditions = FlowConditions::new(Velocity::from_base(velocity));
        conditions.reynolds_number = Some(Dimensionless::from_base(10_000.0));

        let expected = DarcyWeisbachModel::new(d, area, chan.geometry.length.into_base(), 1e-6)
            .calculate_resistance(&fluid, &conditions)
            .expect("expected value")
            .into_base();
        let actual = chan.turbulent_resistance(&fluid).expect("expected value");

        assert_relative_eq!(actual, expected, max_relative = 1e-12, epsilon = 1e-12);
    }

    /// Stokes resistance (Re < 1) routes to same formula as laminar.
    #[test]
    fn stokes_delegates_to_laminar() {
        let chan = circular_channel(1e-3, 0.01);
        let r_stokes = chan.stokes_resistance(&water()).expect("expected value");
        let r_laminar = chan.laminar_resistance(&water()).expect("expected value");
        assert_relative_eq!(r_stokes, r_laminar, max_relative = 1e-15);
    }

    /// Maxwell slip in a tube: `u_wall = λ ∂u/∂n` adds `4λ/R = 8λ/D` to `Q/Q₀`.
    /// For Kn=0.01: R_slip = R_lam / 1.08.
    #[test]
    fn slip_flow_reduces_resistance() {
        let mut chan = circular_channel(1e-3, 0.01);
        chan.flow_state.knudsen_number = Some(0.01);
        let r_slip = chan.slip_flow_resistance(&water()).expect("expected value");
        let r_laminar = chan.laminar_resistance(&water()).expect("expected value");
        let expected = r_laminar / 1.08;
        assert_relative_eq!(r_slip, expected, max_relative = 1e-12);
    }

    /// Resistance scales linearly with viscosity.
    #[test]
    fn resistance_scales_with_viscosity() {
        let chan = circular_channel(1e-3, 0.01);
        let water1 = ConstantPropertyFluid::new(
            "w1".to_string(),
            aequitas::systems::si::quantities::MassDensity::from_base(1000.0),
            aequitas::systems::si::quantities::DynamicViscosity::from_base(0.001),
            aequitas::systems::si::quantities::SpecificHeatCapacity::from_base(4186.0),
            aequitas::systems::si::quantities::ThermalConductivity::from_base(0.598),
            aequitas::systems::si::quantities::Velocity::from_base(1480.0),
        );
        let water2 = ConstantPropertyFluid::new(
            "w2".to_string(),
            aequitas::systems::si::quantities::MassDensity::from_base(1000.0),
            aequitas::systems::si::quantities::DynamicViscosity::from_base(0.003),
            aequitas::systems::si::quantities::SpecificHeatCapacity::from_base(4186.0),
            aequitas::systems::si::quantities::ThermalConductivity::from_base(0.598),
            aequitas::systems::si::quantities::Velocity::from_base(1480.0),
        );
        let r1 = chan.laminar_resistance(&water1).expect("expected value");
        let r2 = chan.laminar_resistance(&water2).expect("expected value");
        assert_relative_eq!(r2 / r1, 3.0, max_relative = 1e-12);
    }
}
