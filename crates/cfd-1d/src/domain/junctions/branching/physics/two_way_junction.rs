//! Two-way branch junction model with full conservation equations.
//!
//! Implements the junction flow model governing pressure and flow distribution
//! at a bifurcation point.

use crate::domain::channel::{Channel, LaminarSection};
use cfd_core::CfdScalar;
use cfd_core::error::Error;
use cfd_core::physics::fluid::traits::Fluid as FluidTrait;
use eunomia::{FloatElement, NumericElement};

use super::pressure_balance::{ScalarSolveTolerances, bisect_root};
use super::two_way_solution::TwoWayBranchSolution;

/// Two-way branch junction connecting parent channel to two daughter channels
///
/// # Physics
///
/// A two-way branch junction conserves mass and imposes pressure continuity:
///
/// **Mass conservation:**
/// ```text
/// Q_0 = Q_1 + Q_2
/// ```
///
/// **Pressure relationship:**
/// ```text
/// ΔP_i = P_0 - P_i = Po_i μ_i Q_i L_i / (2 A_i D_h,i²)
/// ```
///
/// where `Po` is the Poiseuille number of the cross-section. A circular branch
/// has `Po = 64`, which gives the Hagen-Poiseuille law `128 μ Q L / (π D⁴)`.
///
/// For non-Newtonian fluids, viscosity depends on the wall shear rate in each
/// branch, averaged over the wetted perimeter:
/// ```text
/// γ̇_i = Po_i Q_i / (8 A_i D_h,i)          [circular: 32 Q_i / (π D_i³)]
/// ```
///
/// # References
///
/// - Huo & Kassab (2012): Validated branching diameter and area ratios
/// - Fung (1993): Branch-junction pressure losses in biological networks
/// - Murray's Law: D_0^3 = D_1^3 + D_2^3
#[derive(Debug, Clone)]
pub struct TwoWayBranchJunction<T: CfdScalar + Copy> {
    /// Parent channel (incoming flow)
    pub parent: Channel<T>,
    /// First daughter channel (outgoing)
    pub daughter1: Channel<T>,
    /// Second daughter channel (outgoing)
    pub daughter2: Channel<T>,
    /// Flow-split seed or prescribed ratio: Q_1 / (Q_1 + Q_2)
    ///
    /// `solve()` uses this value as the initial bracket refinement seed for the
    /// pressure-balanced bifurcation solve. Use `solve_with_prescribed_split()`
    /// to force this exact ratio.
    pub flow_split_ratio: T,
}

impl<T: CfdScalar + Copy> TwoWayBranchJunction<T> {
    /// Create a new two-way branch junction
    pub fn new(
        parent: Channel<T>,
        daughter1: Channel<T>,
        daughter2: Channel<T>,
        flow_split_ratio: T,
    ) -> Self {
        Self {
            parent,
            daughter1,
            daughter2,
            flow_split_ratio,
        }
    }

    /// Validate the two-way branch satisfies Murray's law (D_0^3 = D_1^3 + D_2^3)
    ///
    /// Returns deviation from Murray's law as a fraction:
    /// ```text
    /// deviation = |D_0^3 - (D_1^3 + D_2^3)| / D_0^3
    /// ```
    pub fn murray_law_deviation(&self) -> T {
        let three = <T as FloatElement>::from_f64(3.0);
        let d0 = self.parent.geometry.hydraulic_diameter().into_base();
        let d1 = self.daughter1.geometry.hydraulic_diameter().into_base();
        let d2 = self.daughter2.geometry.hydraulic_diameter().into_base();
        let d0_cubed = <T as FloatElement>::powf(d0, three);
        let d1_cubed = <T as FloatElement>::powf(d1, three);
        let d2_cubed = <T as FloatElement>::powf(d2, three);
        <T as NumericElement>::abs(d0_cubed - (d1_cubed + d2_cubed))
            / d0_cubed.max(<T as FloatElement>::from_f64(1e-10))
    }

    /// Calculate apparent viscosity in a channel for given flow rate.
    ///
    /// For non-Newtonian fluids, viscosity depends on wall shear rate via
    /// the constitutive model (Casson, Carreau-Yasuda, etc.).
    pub(super) fn apparent_viscosity<F: FluidTrait<T>>(
        fluid: &F,
        q: T,
        section: &LaminarSection<T>,
        temperature: T,
        pressure: T,
    ) -> T {
        fluid
            .viscosity_at_shear(section.wall_shear_rate(q), temperature, pressure)
            .map_or_else(
                |_| {
                    fluid.properties_at(temperature, pressure).map_or_else(
                        |_| <T as FloatElement>::from_f64(0.0035),
                        |state| state.dynamic_viscosity.into_base(),
                    )
                },
                |value| value.into_base(),
            )
    }

    /// Calculate pressure drop across a channel in fully developed laminar flow.
    ///
    /// ```text
    /// ΔP = Po μ Q L / (2 A D_h²)
    /// ```
    ///
    /// `Po` is the Poiseuille number of the channel's cross-section; a circular
    /// channel gives the Hagen-Poiseuille law `128 μ Q L / (π D⁴)`.
    pub fn pressure_drop<F: cfd_core::physics::fluid::FluidTrait<T>>(
        fluid: &F,
        q: T,
        channel: &Channel<T>,
        temperature: T,
        pressure: T,
    ) -> T {
        let section = channel.geometry.laminar_section();
        Self::section_pressure_drop(fluid, q, &section, temperature, pressure)
    }

    /// [`Self::pressure_drop`] for an already evaluated cross-section.
    pub(super) fn section_pressure_drop<F: FluidTrait<T>>(
        fluid: &F,
        q: T,
        section: &LaminarSection<T>,
        temperature: T,
        pressure: T,
    ) -> T {
        section.resistance(Self::apparent_viscosity(
            fluid,
            q,
            section,
            temperature,
            pressure,
        )) * q
    }

    fn validate_split_ratio(&self) -> Result<(), Error> {
        if self.flow_split_ratio < T::ZERO || self.flow_split_ratio > T::ONE {
            return Err(Error::InvalidConfiguration(format!(
                "flow split ratio must be within [0, 1], got {}",
                <T as NumericElement>::to_f64(self.flow_split_ratio)
            )));
        }
        Ok(())
    }

    fn daughter_pressure_residual<F: FluidTrait<T>>(
        daughters: &[LaminarSection<T>; 2],
        fluid: &F,
        q_1: T,
        q_parent: T,
        temperature: T,
        pressure: T,
    ) -> T {
        let q_2 = q_parent - q_1;
        let dp_1 = Self::section_pressure_drop(fluid, q_1, &daughters[0], temperature, pressure);
        let dp_2 = Self::section_pressure_drop(fluid, q_2, &daughters[1], temperature, pressure);
        dp_1 - dp_2
    }

    fn solve_pressure_balanced_flow<F: FluidTrait<T>>(
        &self,
        fluid: &F,
        q_parent: T,
        temperature: T,
        pressure: T,
    ) -> Result<T, Error> {
        self.validate_split_ratio()?;

        let tiny_flow = <T as FloatElement>::from_f64(1e-18);
        let q_parent_magnitude = <T as NumericElement>::abs(q_parent);
        if q_parent_magnitude <= tiny_flow {
            return Ok(T::ZERO);
        }

        let orientation = if q_parent >= T::ZERO { T::ONE } else { -T::ONE };
        let tolerances = ScalarSolveTolerances::for_flow_interval(q_parent_magnitude);
        let daughters =
            [&self.daughter1, &self.daughter2].map(|channel| channel.geometry.laminar_section());

        let lower_residual = Self::daughter_pressure_residual(
            &daughters,
            fluid,
            T::ZERO,
            q_parent_magnitude,
            temperature,
            pressure,
        );
        let upper_residual = Self::daughter_pressure_residual(
            &daughters,
            fluid,
            q_parent_magnitude,
            q_parent_magnitude,
            temperature,
            pressure,
        );

        if lower_residual > T::ZERO || upper_residual < T::ZERO {
            return Err(Error::Convergence(
                cfd_core::error::ConvergenceErrorKind::StagnatedResidual {
                    residual: <T as NumericElement>::to_f64(
                        <T as NumericElement>::abs(lower_residual)
                            + <T as NumericElement>::abs(upper_residual),
                    ),
                },
            ));
        }

        let q_1_magnitude = bisect_root(
            T::ZERO,
            q_parent_magnitude,
            Some(self.flow_split_ratio * q_parent_magnitude),
            tolerances,
            |q_1| {
                Self::daughter_pressure_residual(
                    &daughters,
                    fluid,
                    q_1,
                    q_parent_magnitude,
                    temperature,
                    pressure,
                )
            },
        );

        Ok(orientation * q_1_magnitude)
    }

    fn solve_from_split<F: FluidTrait<T>>(
        &self,
        fluid: F,
        q_parent: T,
        p_parent: T,
        q_1: T,
        temperature: T,
        pressure: T,
    ) -> Result<TwoWayBranchSolution<T>, Error> {
        let q_2 = q_parent - q_1;

        let q_sum = q_1 + q_2;
        let mass_error = <T as NumericElement>::abs(q_sum - q_parent)
            / <T as NumericElement>::abs(q_parent).max(<T as FloatElement>::from_f64(1e-15));
        if mass_error > <T as FloatElement>::from_f64(1e-10) {
            use cfd_core::error::ConvergenceErrorKind;
            return Err(Error::Convergence(ConvergenceErrorKind::Diverged {
                norm: <T as NumericElement>::to_f64(mass_error),
            }));
        }

        let section_1 = self.daughter1.geometry.laminar_section();
        let section_2 = self.daughter2.geometry.laminar_section();
        let dp_parent = Self::pressure_drop(&fluid, q_parent, &self.parent, temperature, pressure);
        let dp_1 = Self::section_pressure_drop(&fluid, q_1, &section_1, temperature, pressure);
        let dp_2 = Self::section_pressure_drop(&fluid, q_2, &section_2, temperature, pressure);

        let p_junction = p_parent - dp_parent;
        let p_1 = p_junction - dp_1;
        let p_2 = p_junction - dp_2;

        let junction_pressure_error = <T as NumericElement>::abs(p_1 - p_2)
            / (<T as NumericElement>::abs(p_junction) + <T as FloatElement>::from_f64(1.0));

        let gamma_1 = section_1.wall_shear_rate(q_1);
        let gamma_2 = section_2.wall_shear_rate(q_2);
        let mu_1 = Self::apparent_viscosity(&fluid, q_1, &section_1, temperature, pressure);
        let mu_2 = Self::apparent_viscosity(&fluid, q_2, &section_2, temperature, pressure);

        Ok(TwoWayBranchSolution {
            q_parent,
            q_1,
            q_2,
            p_parent,
            p_junction,
            p_1,
            p_2,
            dp_parent,
            dp_1,
            dp_2,
            gamma_1,
            gamma_2,
            mu_1,
            mu_2,
            junction_pressure_error,
            mass_conservation_error: mass_error,
        })
    }

    /// Solve a two-way branch by enforcing daughter pressure compatibility.
    ///
    /// The solver finds the unique split `Q_1` in `[0, Q_parent]` such that the
    /// daughter pressure drops match: `ΔP_1(Q_1) = ΔP_2(Q_parent - Q_1)`.
    pub fn solve<F: FluidTrait<T>>(
        &self,
        fluid: F,
        q_parent: T,
        p_parent: T,
        temperature: T,
        pressure: T,
    ) -> Result<TwoWayBranchSolution<T>, Error> {
        let q_1 = self.solve_pressure_balanced_flow(&fluid, q_parent, temperature, pressure)?;
        self.solve_from_split(fluid, q_parent, p_parent, q_1, temperature, pressure)
    }

    /// Solve a two-way branch using the stored split ratio exactly.
    ///
    /// This is intended for callers that already own an external phase-separation
    /// or control-law split and want the resulting pressure diagnostics without
    /// re-solving the bifurcation compatibility condition.
    pub fn solve_with_prescribed_split<F: FluidTrait<T> + Copy>(
        &self,
        fluid: F,
        q_parent: T,
        p_parent: T,
        temperature: T,
        pressure: T,
    ) -> Result<TwoWayBranchSolution<T>, Error> {
        self.validate_split_ratio()?;
        let q_1 = self.flow_split_ratio * q_parent;
        self.solve_from_split(fluid, q_parent, p_parent, q_1, temperature, pressure)
    }
}
