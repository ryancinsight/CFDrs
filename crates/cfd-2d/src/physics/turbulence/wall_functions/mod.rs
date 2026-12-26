//! Wall function implementations for turbulence models.
//!
//! ## Mathematical Foundation
//!
//! Wall functions provide boundary conditions for turbulence models in high-Reynolds
//! number flows where resolving the viscous sublayer is computationally expensive.
//!
//! ### Log-Law Theory (von Kármán 1930, Prandtl 1925)
//!
//! In equilibrium turbulent boundary layers:
//! ```text
//! u⁺ = (1/κ) ln(y⁺) + B   for y⁺ > 30
//! ```
//!
//! where:
//! - u⁺ = u / u_τ (velocity in wall units)
//! - y⁺ = y u_τ / ν (wall distance in wall units)
//! - κ ≈ 0.41 (von Kármán constant)
//! - B ≈ 5.5 (log-law intercept)
//!
//! A rough wall lowers the intercept by `ΔB(k_s⁺)`; see [`roughness`].
//!
//! ### Friction Velocity
//!
//! The solver knows the velocity `U` at the distance `y` from the wall, and not
//! `u_τ`. With `u⁺ = f(y⁺, k_s⁺)` the friction velocity is the root of
//!
//! ```text
//! U = u_τ f(y u_τ/ν, k_s u_τ/ν)
//! ```
//!
//! [`WallTreatment::friction_velocity`] solves this equation. `y⁺`, the wall shear
//! stress and `k_s⁺` all follow from its root.
//!
//! ## Literature References
//!
//! - Schlichting (1979): *Boundary Layer Theory*
//! - Spalding, D.B. (1961). *J. Appl. Mech.* 28(3):455–458.
//! - Cebeci & Bradshaw (1977): *Momentum Transfer in Boundary Layers*
//! - Kader, B.A. (1981). *Int. J. Heat Mass Transfer* 24(9):1541–1544.
//! - Werner, H. & Wengle, H. (1991). *8th Symp. on Turbulent Shear Flows*, Munich.

/// Wall roughness classification and roughness function computation.
pub mod roughness;

/// Spalding (1961) implicit universal law of the wall.
pub mod spalding;

use super::constants::{
    BLENDING_FACTOR, C_MU, E_WALL_FUNCTION, EPSILON_MIN, KAPPA, LOG_LAW_INTERCEPT, SST_BETA_1,
    Y_PLUS_LOG_LAW, Y_PLUS_VISCOUS_SUBLAYER,
};
use super::k_omega_sst::wall_specific_dissipation;
use aequitas::systems::si::quantities::{KinematicViscosity, Velocity};
use eunomia::{FloatElement, NumericElement, RealField};

pub use roughness::{RoughnessType, WallRoughness, roughness_function};
pub use spalding::spalding_u_plus;

/// Wall function types with enhanced physics.
#[derive(Debug, Clone, Copy)]
pub enum WallFunction {
    /// Standard wall function (log-law) — Launder & Spalding (1974).
    Standard,
    /// Smooth wall, one formula for all y⁺ — Kader (1981) blending.
    Blended,
    /// Low-Reynolds number (resolve to wall).
    LowReynolds,
    /// Rough wall function with equivalent sand-grain roughness.
    RoughWall,
    /// Smooth wall, two-layer 1/7 power law — Werner & Wengle (1991).
    WernerWengle,
    /// Sublayer, smooth or rough log-law, chosen from y⁺ and k_s⁺.
    Automatic,
}

/// Enhanced wall treatment for turbulence models with roughness support.
#[derive(Debug, Clone)]
pub struct WallTreatment<T: RealField> {
    wall_function: WallFunction,
    kappa: T,
    e_wall: T,
    roughness: WallRoughness<T>,
    /// Validation mode for log-law compliance.
    validation_mode: bool,
}

impl<T: RealField> WallTreatment<T> {
    /// Create a new wall treatment with smooth wall.
    pub fn new(wall_function: WallFunction) -> Self {
        Self {
            wall_function,
            kappa: T::from_f64(KAPPA),
            e_wall: T::from_f64(E_WALL_FUNCTION),
            roughness: WallRoughness::smooth(),
            validation_mode: false,
        }
    }

    /// Create wall treatment with specified roughness.
    pub fn with_roughness(wall_function: WallFunction, roughness: WallRoughness<T>) -> Self {
        Self {
            wall_function,
            kappa: T::from_f64(KAPPA),
            e_wall: T::from_f64(E_WALL_FUNCTION),
            roughness,
            validation_mode: false,
        }
    }

    /// Enable log-law validation mode.
    pub fn with_validation(mut self) -> Self {
        self.validation_mode = true;
        self
    }

    /// Get current roughness parameters.
    pub fn roughness(&self) -> &WallRoughness<T> {
        &self.roughness
    }

    /// Update roughness parameters.
    pub fn set_roughness(&mut self, roughness: WallRoughness<T>) {
        self.roughness = roughness;
    }

    /// Calculate u⁺ from y⁺ and the roughness Reynolds number k_s⁺.
    ///
    /// `k_s_plus` is `k_s u_τ/ν`; see [`WallRoughness::sand_grain_plus`]. It is zero
    /// on a smooth wall. Only [`WallFunction::RoughWall`] and
    /// [`WallFunction::Automatic`] use it, the other laws are for smooth walls.
    pub fn u_plus(&self, y_plus: T, k_s_plus: T) -> T {
        let result = match self.wall_function {
            WallFunction::Standard => self.standard_wall_function(y_plus),
            WallFunction::Blended => self.blended_wall_function(y_plus),
            WallFunction::LowReynolds => y_plus,
            WallFunction::RoughWall | WallFunction::Automatic => {
                self.rough_wall_function(y_plus, k_s_plus)
            }
            WallFunction::WernerWengle => Self::werner_wengle_wall_function(y_plus),
        };

        if self.validation_mode {
            self.validate_log_law(y_plus, k_s_plus, result);
        }

        result
    }

    /// Standard log-law wall function.
    fn standard_wall_function(&self, y_plus: T) -> T {
        let y_visc = T::from_f64(Y_PLUS_VISCOUS_SUBLAYER);
        let y_log = T::from_f64(Y_PLUS_LOG_LAW);

        if y_plus <= y_visc {
            y_plus
        } else if y_plus >= y_log {
            self.log_law(y_plus)
        } else {
            let u_visc = y_visc;
            let u_log = self.log_law(y_log);
            let blend = (y_plus - y_visc) / (y_log - y_visc);
            u_visc * (T::ONE - blend) + u_log * blend
        }
    }

    /// Smooth log-law `ln(y⁺)/κ + B`.
    fn log_law(&self, y_plus: T) -> T {
        <T as FloatElement>::ln(y_plus) / self.kappa + T::from_f64(LOG_LAW_INTERCEPT)
    }

    /// Blended wall function for all y⁺ values.
    ///
    /// `u⁺ = y⁺ e^Γ + ln(E y⁺)/κ · e^{1/Γ}` with `Γ = −0.01 y⁺⁴/(1 + 5y⁺)`
    /// (Kader 1981).
    fn blended_wall_function(&self, y_plus: T) -> T {
        let y_squared = y_plus * y_plus;
        let gamma = -T::from_f64(BLENDING_FACTOR) * y_squared * y_squared
            / (T::ONE + T::from_f64(5.0) * y_plus);
        // Γ → 0 leaves the sublayer alone; 1/Γ is then not finite.
        if gamma >= T::ZERO {
            return y_plus;
        }
        let u_log = <T as FloatElement>::ln(self.e_wall * y_plus) / self.kappa;
        y_plus * <T as FloatElement>::exp(gamma) + u_log * <T as FloatElement>::exp(T::ONE / gamma)
    }

    /// Wall function with equivalent sand-grain roughness.
    ///
    /// The smooth law below `u⁺ = ln(y⁺)/κ + B − ΔB(k_s⁺)` and this law above it.
    /// The two meet, so `u⁺` is continuous in both arguments, and `k_s⁺ ≤ 2.25`
    /// gives the smooth law.
    ///
    /// The log-law starts at the top of the roughness. A node closer to the wall
    /// than `k_s` gets the value at `y = k_s`, which is 8.5 on a fully rough wall.
    fn rough_wall_function(&self, y_plus: T, k_s_plus: T) -> T {
        let smooth = self.standard_wall_function(y_plus);
        if let RoughnessType::Smooth = RoughnessType::classify(k_s_plus) {
            return smooth;
        }
        let rough = self.log_law(y_plus.max_scalar(k_s_plus)) - roughness_function(k_s_plus);
        smooth.min_scalar(rough)
    }

    /// Werner-Wengle wall function.
    ///
    /// `u⁺ = y⁺` up to `y⁺ = 11.81` and `u⁺ = 8.3 y⁺^{1/7}` above. The limit is the
    /// intersection of the two, `8.3^{7/6}`.
    fn werner_wengle_wall_function(y_plus: T) -> T {
        let power_law =
            T::from_f64(8.3) * <T as FloatElement>::powf(y_plus, T::from_f64(1.0 / 7.0));
        y_plus.min_scalar(power_law)
    }

    /// Validate log-law compliance and issue warnings if needed.
    fn validate_log_law(&self, y_plus: T, k_s_plus: T, u_plus: T) {
        let y_log = T::from_f64(Y_PLUS_LOG_LAW);

        if y_plus >= y_log {
            let log_law_value = self.log_law(y_plus) - roughness_function(k_s_plus);
            let relative_error = <T as NumericElement>::abs(u_plus - log_law_value) / log_law_value;

            if relative_error > T::from_f64(0.1) {
                tracing::debug!(
                    "Warning: Wall function deviates from log-law at y+ = {:.1}, error = {:.1}%",
                    <T as NumericElement>::to_f64(y_plus),
                    <T as NumericElement>::to_f64(relative_error) * 100.0
                );
            }
        }
    }

    /// Friction velocity `u_τ` from the velocity at one point of the wall layer.
    ///
    /// Solves `|U| = u_τ f(y u_τ/ν, k_s u_τ/ν)` for the selected wall function `f`.
    ///
    /// # Arguments
    /// * `velocity_parallel` - Velocity component along the wall, relative to it
    /// * `wall_distance` - Distance of the point from the wall
    /// * `density`, `viscosity` - Density and dynamic viscosity
    ///
    /// # Theorem -- Unique Root
    ///
    /// The right-hand side `g(u_τ) = u_τ f` increases from zero without bound, so
    /// the root exists and is unique. **Proof.** For `y⁺ ≥ 1` every law has
    /// `u⁺ ≥ 0.9`, so `g` is unbounded. `g` can only decrease where `f` falls faster
    /// than `1/u_τ`. `f` falls only between smooth and fully rough, by less than
    /// one unit of `u⁺` per e-fold of `u_τ`, where `u⁺` exceeds that by far.
    ///
    /// The laminar value `√(ν|U|/y)` is the root for `u⁺ = y⁺` and starts the
    /// search. Doubling or halving it encloses the root, and the Illinois form of
    /// the secant method keeps it enclosed. A solve takes 7 evaluations of the wall
    /// function on average.
    pub fn friction_velocity(
        &self,
        velocity_parallel: T,
        wall_distance: T,
        density: T,
        viscosity: T,
    ) -> T {
        let nu = viscosity / density;
        let speed = <T as NumericElement>::abs(velocity_parallel);
        let laminar = <T as NumericElement>::sqrt(nu * speed / wall_distance);
        if laminar <= T::ZERO || !<T as NumericElement>::is_finite(laminar) {
            return laminar;
        }

        let excess = |u_tau: T| {
            let y_plus = wall_distance * u_tau / nu;
            let k_s_plus = self.roughness.sand_grain_plus(
                Velocity::from_base(u_tau),
                KinematicViscosity::from_base(nu),
            );
            u_tau * self.u_plus(y_plus, k_s_plus) - speed
        };

        let two = T::from_f64(2.0);
        let half = T::from_f64(0.5);
        let (mut low, mut excess_low) = (laminar, excess(laminar));
        let (mut high, mut excess_high) = (low, excess_low);
        while excess_high < T::ZERO {
            (low, excess_low) = (high, excess_high);
            high = two * low;
            excess_high = excess(high);
        }
        while excess_low > T::ZERO {
            (high, excess_high) = (low, excess_low);
            low = half * high;
            excess_low = excess(low);
        }

        const MAX_ITERATIONS: usize = 100;
        let tolerance = T::from_f64(4.0) * T::EPSILON;
        let mut root = high;
        // Which end the last step moved: a repeat halves the excess at the other end,
        // so that neither end can stall.
        let mut moved_low = None;
        for _ in 0..MAX_ITERATIONS {
            if excess_high == excess_low {
                break;
            }
            let next = high - excess_high * (high - low) / (excess_high - excess_low);
            let converged = <T as NumericElement>::abs(next - root) <= tolerance * next;
            root = next;
            let excess_root = excess(root);
            if converged || excess_root == T::ZERO {
                break;
            }
            let below = excess_root < T::ZERO;
            if below {
                (low, excess_low) = (root, excess_root);
                if moved_low == Some(true) {
                    excess_high *= half;
                }
            } else {
                (high, excess_high) = (root, excess_root);
                if moved_low == Some(false) {
                    excess_low *= half;
                }
            }
            moved_low = Some(below);
        }
        root
    }

    /// Magnitude of the wall shear stress, `τ_w = ρ u_τ²`.
    pub fn wall_shear_stress(
        &self,
        velocity_parallel: T,
        wall_distance: T,
        density: T,
        viscosity: T,
    ) -> T {
        let u_tau = self.friction_velocity(velocity_parallel, wall_distance, density, viscosity);
        density * u_tau * u_tau
    }

    /// Calculate the dimensionless wall distance `y⁺ = y u_τ/ν`.
    ///
    /// `u_τ` is that of [`Self::friction_velocity`].
    pub fn calculate_y_plus(
        &self,
        wall_distance: T,
        velocity_parallel: T,
        density: T,
        viscosity: T,
    ) -> T {
        let u_tau = self.friction_velocity(velocity_parallel, wall_distance, density, viscosity);
        let y_plus = density * u_tau * wall_distance / viscosity;
        y_plus.max_scalar(T::from_f64(EPSILON_MIN))
    }

    /// Calculate turbulent kinetic energy at wall-adjacent cell.
    pub fn wall_k(&self, u_tau: T, _c_mu: T) -> T {
        let c_mu_val = T::from_f64(C_MU);
        u_tau * u_tau / <T as NumericElement>::sqrt(c_mu_val)
    }

    /// Calculate epsilon at wall-adjacent cell.
    pub fn wall_epsilon(&self, u_tau: T, wall_distance: T) -> T {
        let kappa = self.kappa;
        u_tau.powi(3) / (kappa * wall_distance)
    }

    /// Calculate omega for the wall treatment.
    ///
    /// - [`WallFunction::LowReynolds`] resolves the sublayer. The result is Menter's
    ///   value for the wall node, `60ν/(β₁y²)`, with `y` the distance of the first
    ///   node; see [`wall_specific_dissipation`].
    /// - The other treatments place the first node at `y`. The result is ω at that
    ///   node: the larger of the sublayer solution `6ν/(β₁y²)` and the log-layer
    ///   solution `u_τ/(√C_μ κ y)`. The two are equal at `y⁺ = 9.8`.
    ///
    /// # Arguments
    /// * `u_tau` - Friction velocity, see [`Self::friction_velocity`]
    /// * `wall_distance` - Distance of the first node
    /// * `viscosity`, `density` - Dynamic viscosity and density
    pub fn wall_omega(&self, u_tau: T, wall_distance: T, viscosity: T, density: T) -> T {
        let nu = viscosity / density;
        if let WallFunction::LowReynolds = self.wall_function {
            return wall_specific_dissipation(KinematicViscosity::from_base(nu), wall_distance);
        }
        let sublayer = T::from_f64(6.0 / SST_BETA_1) * nu / (wall_distance * wall_distance);
        let sqrt_c_mu = <T as NumericElement>::sqrt(T::from_f64(C_MU));
        let log_layer = u_tau / (sqrt_c_mu * self.kappa * wall_distance);
        sublayer.max_scalar(log_layer)
    }

    /// Get wall function type.
    pub fn wall_function_type(&self) -> WallFunction {
        self.wall_function
    }
}

#[cfg(test)]
mod tests;
