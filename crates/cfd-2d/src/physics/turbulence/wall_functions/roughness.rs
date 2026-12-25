//! Wall roughness classification and roughness function computation.
//!
//! ## Roughness Effects on the Log-Law
//!
//! Roughness shifts the smooth log-law down:
//! ```text
//! u⁺ = (1/κ) ln(y⁺) + B − ΔB(k_s⁺)
//! ```
//!
//! where:
//! - k_s = equivalent sand-grain roughness height \[m]
//! - k_s⁺ = k_s u_τ / ν (roughness Reynolds number)
//! - ΔB = roughness function (downward shift of the log-law)
//!
//! `k_s` belongs to the wall. `k_s⁺`, the regime and `ΔB` belong to the flow over
//! it, so they are evaluated from `u_τ` and are not stored.
//!
//! ## Theorem — Fully Rough Limit
//!
//! Nikuradse's sand-roughened pipes follow `u⁺ = (1/κ) ln(y/k_s) + 8.5`. The shift
//! that turns the smooth law into this one is
//!
//! ```text
//! ΔB = (1/κ) ln(k_s⁺) + B − 8.5
//! ```
//!
//! **Proof**: `ln(y⁺) − ln(k_s⁺) = ln(y/k_s)`, so the viscosity cancels. The
//! logarithm of `k_s⁺` appears once, in `ΔB`.
//!
//! ## Transitional Regime
//!
//! Cebeci & Bradshaw interpolate between the smooth wall (`k_s⁺ ≤ 2.25`) and the
//! fully rough one (`k_s⁺ ≥ 90`):
//!
//! ```text
//! ΔB = [(1/κ) ln(k_s⁺) + B − 8.5] · sin[0.4258 (ln(k_s⁺) − 0.811)]
//! ```
//!
//! The two numbers follow from the limits: the sine is zero at `k_s⁺ = 2.25`,
//! `0.811 = ln 2.25`, and one at `k_s⁺ = 90`, `0.4258 = (π/2)/ln(90/2.25)`. This
//! module uses the exact expressions, so `ΔB` is continuous. The fit reaches −0.04
//! below `k_s⁺ = 3.4`; that is a property of the published formula.
//!
//! ## References
//!
//! - Nikuradse, J. (1933). *Strömungsgesetze in rauhen Rohren*. VDI
//!   Forschungsheft 361 (NACA TM 1292).
//! - Cebeci, T. & Bradshaw, P. (1977). *Momentum Transfer in Boundary Layers*.
//! - Blocken, B., Carmeliet, J. & Stathopoulos, T. (2007). CFD evaluation of wind
//!   speed conditions in passages between parallel buildings. *J. Wind Eng. Ind.
//!   Aerodyn.*, 95, 941-962, eqs. 7-9 for the limits of the three regimes.

use crate::physics::turbulence::constants::{KAPPA, LOG_LAW_INTERCEPT};
use aequitas::systems::si::quantities::{KinematicViscosity, Length, Velocity};
use eunomia::{FloatElement, RealField};

/// Largest `k_s⁺` of a hydraulically smooth wall.
pub const K_S_PLUS_SMOOTH: f64 = 2.25;
/// Smallest `k_s⁺` of a fully rough wall.
pub const K_S_PLUS_FULLY_ROUGH: f64 = 90.0;
/// Nikuradse's intercept of the fully rough log-law, `u⁺` at `y = k_s`.
pub const FULLY_ROUGH_INTERCEPT: f64 = 8.5;

/// Wall roughness parameters.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WallRoughness<T: RealField> {
    /// Equivalent sand-grain roughness height (k_s).
    pub equivalent_sand_grain: Length<T>,
}

impl<T: RealField> WallRoughness<T> {
    /// Create smooth wall (k_s = 0).
    pub fn smooth() -> Self {
        Self::rough(Length::from_base(T::ZERO))
    }

    /// Create rough wall with equivalent sand-grain roughness.
    pub fn rough(equivalent_sand_grain: Length<T>) -> Self {
        Self {
            equivalent_sand_grain,
        }
    }

    /// Roughness Reynolds number `k_s⁺ = k_s u_τ / ν`.
    pub fn sand_grain_plus(
        &self,
        friction_velocity: Velocity<T>,
        molecular_viscosity: KinematicViscosity<T>,
    ) -> T {
        self.equivalent_sand_grain.into_base() * friction_velocity.into_base()
            / molecular_viscosity.into_base()
    }
}

/// Roughness function `ΔB(k_s⁺)`, the downward shift of the smooth log-law.
///
/// See the [module documentation](self) for the three regimes.
pub fn roughness_function<T: RealField>(k_s_plus: T) -> T {
    let fully_rough = |log_k_s_plus: T| {
        log_k_s_plus / T::from_f64(KAPPA) + T::from_f64(LOG_LAW_INTERCEPT - FULLY_ROUGH_INTERCEPT)
    };
    match RoughnessType::classify(k_s_plus) {
        RoughnessType::Smooth => T::ZERO,
        RoughnessType::TransitionallyRough => {
            let log_k_s_plus = <T as FloatElement>::ln(k_s_plus);
            let log_smooth = <T as FloatElement>::ln(T::from_f64(K_S_PLUS_SMOOTH));
            let log_rough = <T as FloatElement>::ln(T::from_f64(K_S_PLUS_FULLY_ROUGH));
            let progress = (log_k_s_plus - log_smooth) / (log_rough - log_smooth);
            fully_rough(log_k_s_plus) * <T as FloatElement>::sin(T::FRAC_PI_2 * progress)
        }
        RoughnessType::FullyRough | RoughnessType::VeryRough => {
            fully_rough(<T as FloatElement>::ln(k_s_plus))
        }
    }
}

/// Roughness type classification based on k_s⁺.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum RoughnessType {
    /// Hydraulically smooth (k_s⁺ ≤ 2.25).
    Smooth,
    /// Transitionally rough (2.25 < k_s⁺ < 90).
    TransitionallyRough,
    /// Fully rough (90 ≤ k_s⁺ ≤ 1000).
    FullyRough,
    /// Fully rough with k_s⁺ > 1000. The law is that of [`Self::FullyRough`].
    VeryRough,
}

impl RoughnessType {
    /// Classify roughness based on k_s⁺ value.
    pub fn classify<T: RealField>(k_s_plus: T) -> Self {
        if k_s_plus <= T::from_f64(K_S_PLUS_SMOOTH) {
            RoughnessType::Smooth
        } else if k_s_plus < T::from_f64(K_S_PLUS_FULLY_ROUGH) {
            RoughnessType::TransitionallyRough
        } else if k_s_plus <= T::from_f64(1000.0) {
            RoughnessType::FullyRough
        } else {
            RoughnessType::VeryRough
        }
    }
}
