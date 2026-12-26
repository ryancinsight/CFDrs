use super::{
    super::constants::{
        EPSILON_MIN, SA_CB1, SA_CB2, SA_CT1, SA_CT2, SA_CT3, SA_CT4, SA_CV1, SA_CV2, SA_CV3,
        SA_CW1, SA_CW2, SA_CW3, SA_KAPPA_SQ, SA_SIGMA,
    },
    wall_distance,
};
use crate::physics::turbulence::boundary_conditions::{
    TurbulenceBoundaryCondition, TurbulenceBoundaryManager,
};
use crate::physics::turbulence::scalar_transport::{ScalarTransport, larger, smaller};
use crate::physics::turbulence::wall_functions::{WallFunction, WallTreatment};
use cfd_core::error::{Error, Result};
use eunomia::{FloatElement, NumericElement, RealField};
use tracing::instrument;

/// Upper limit of `r` in the wall destruction function (Spalart & Allmaras 1994).
const R_LIMIT: f64 = 10.0;

/// `x^(-1/6)` for `1 ≤ x ≤ 2`.
///
/// Newton's iteration `y ← y (7 − x y⁶)/6` from the quadratic through the values at 1,
/// 3/2 and 2. The relative error starts below 2e-3 and `e` becomes `3.5 e²`, so three
/// iterations reach round-off.
#[inline]
fn inverse_sixth_root<T: RealField>(x: T) -> T {
    let t = x - T::ONE;
    let mut y = T::ONE + t * (T::from_f64(-0.152_26) + T::from_f64(0.043_16) * t);
    for _ in 0..3 {
        let cube = y * y * y;
        y = y * (T::from_f64(7.0) - x * cube * cube) * T::from_f64(1.0 / 6.0);
    }
    y
}

/// Spalart-Allmaras turbulence model
///
/// Solves the transport equation of the modified viscosity ν̃
///
/// ```text
/// ∂ν̃/∂t + U·∇ν̃ = c_b1 (1 − f_t2) S̃ ν̃ − (c_w1 f_w − c_b1 f_t2/κ²) (ν̃/d)²
///                + (1/σ) [∇·((ν + ν̃) ∇ν̃) + c_b2 |∇ν̃|²]
/// ```
///
/// where:
/// - S̃ = modified vorticity magnitude
/// - d = distance to nearest wall
/// - f_w = wall destruction function
/// - f_t2 = laminar suppression function
///
/// This is the model of Spalart & Allmaras (1994) without the trip term f_t1, and with
/// the limiter of S̃ from Allmaras, Johnson & Spalart (2012).
#[derive(Debug)]
pub struct SpalartAllmaras<T: RealField> {
    /// Grid dimensions
    pub(super) nx: usize,
    pub(super) ny: usize,
    /// Model coefficients
    pub(super) cb1: T,
    pub(super) cb2: T,
    pub(super) cw1: T,
    pub(super) cw2: T,
    pub(super) cw3: T,
    pub(super) cv1: T,
    pub(super) cv2: T,
    pub(super) ct1: T,
    pub(super) ct2: T,
    pub(super) ct3: T,
    pub(super) ct4: T,
    pub(super) sigma: T,
    pub(super) kappa_sq: T,
    pub(super) cv3: T,
    /// `(1 + c_w3⁻⁶)^{1/6}`
    fw_scale: T,
    pub(super) transport: ScalarTransport<T, 1>,
    /// Boundary condition of each side, see [`Self::set_boundaries`].
    boundaries: Vec<(String, TurbulenceBoundaryCondition<T>)>,
}

impl<T: RealField> SpalartAllmaras<T> {
    /// Create new Spalart-Allmaras model
    pub fn new(nx: usize, ny: usize) -> Self {
        Self::try_new(nx, ny).unwrap_or_else(|error| {
            panic!("SpalartAllmaras::new called with invalid inputs: {error}");
        })
    }

    /// Create a new Spalart-Allmaras model with grid-dimension validation.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `nx == 0` or `ny == 0` —
    /// the wall-distance field and boundary-condition application index by
    /// `(ny - 1) * nx + i`, so zero dimensions silently underflow on the
    /// corner cell and break every downstream solve.
    pub fn try_new(nx: usize, ny: usize) -> Result<Self> {
        if nx == 0 {
            return Err(Error::InvalidConfiguration(
                "SpalartAllmaras::try_new: nx (number of x cells) must be at least 1".to_string(),
            ));
        }
        if ny == 0 {
            return Err(Error::InvalidConfiguration(
                "SpalartAllmaras::try_new: ny (number of y cells) must be at least 1".to_string(),
            ));
        }
        Ok(Self {
            nx,
            ny,
            cb1: T::from_f64(SA_CB1),
            cb2: T::from_f64(SA_CB2),
            cw1: T::from_f64(SA_CW1),
            cw2: T::from_f64(SA_CW2),
            cw3: T::from_f64(SA_CW3),
            cv1: T::from_f64(SA_CV1),
            cv2: T::from_f64(SA_CV2),
            ct1: T::from_f64(SA_CT1),
            ct2: T::from_f64(SA_CT2),
            ct3: T::from_f64(SA_CT3),
            ct4: T::from_f64(SA_CT4),
            sigma: T::from_f64(SA_SIGMA),
            kappa_sq: T::from_f64(SA_KAPPA_SQ),
            cv3: T::from_f64(SA_CV3),
            fw_scale: T::from_f64((1.0 + SA_CW3.powi(-6)).powf(1.0 / 6.0)),
            transport: ScalarTransport::new(nx),
            boundaries: ["west", "east", "south", "north"]
                .map(|side| {
                    let wall_treatment = WallTreatment::new(WallFunction::LowReynolds);
                    (
                        side.to_string(),
                        TurbulenceBoundaryCondition::Wall { wall_treatment },
                    )
                })
                .into(),
        })
    }

    /// Set the boundary condition of each side of the grid.
    ///
    /// The sides are called `"west"`, `"east"`, `"south"` and `"north"`. A side that
    /// is not listed keeps the values the caller stores in ν̃. A new model has a wall,
    /// where ν̃ = 0, on all four sides.
    pub fn set_boundaries(&mut self, boundaries: Vec<(String, TurbulenceBoundaryCondition<T>)>) {
        self.boundaries = boundaries;
    }

    /// Calculate eddy viscosity from modified viscosity
    ///
    /// νt = ν̃ * fv1
    /// where fv1 = χ³/(χ³ + Cv1³) and χ = ν̃/ν
    #[inline]
    pub fn eddy_viscosity(&self, nu_tilde: T, molecular_viscosity: T) -> T {
        nu_tilde * self.fv1(Self::viscosity_ratio(nu_tilde, molecular_viscosity))
    }

    /// χ = ν̃/ν
    #[inline]
    fn viscosity_ratio(nu_tilde: T, molecular_viscosity: T) -> T {
        nu_tilde / molecular_viscosity.max_scalar(T::from_f64(EPSILON_MIN))
    }

    #[inline]
    fn fv1(&self, chi: T) -> T {
        let chi_cubed = chi * chi * chi;
        chi_cubed / (chi_cubed + self.cv1 * self.cv1 * self.cv1)
    }

    /// Calculate vorticity magnitude
    ///
    /// Ω = √(2 * Ωij * Ωij) = |∂u/∂y − ∂v/∂x|
    /// where Ωij = 0.5 * (∂ui/∂xj - ∂uj/∂xi) is the rotation tensor
    #[inline]
    pub(super) fn vorticity_magnitude(velocity_gradient: &[[T; 2]; 2]) -> T {
        <T as NumericElement>::abs(velocity_gradient[0][1] - velocity_gradient[1][0])
    }

    /// Calculate modified vorticity S̃
    ///
    /// ```text
    /// S̄ = ν̃ fv2/(κ²d²),   fv2 = 1 − χ/(1 + χ fv1)
    /// S̃ = Ω + S̄                                                   for S̄ ≥ −cv2 Ω
    /// S̃ = Ω + Ω (cv2² Ω + cv3 S̄) / ((cv3 − 2 cv2) Ω − S̄)          otherwise
    /// ```
    ///
    /// fv2 is negative for 1 ≲ χ ≲ 18. The second branch (Allmaras, Johnson & Spalart
    /// 2012, eqs. 11-12) continues the first with a continuous slope and keeps
    /// S̃ ≥ (1 − cv3) Ω ≥ 0. A negative S̃ would turn the production into a sink and
    /// the destruction into a source.
    #[inline]
    pub(super) fn modified_vorticity(
        &self,
        vorticity: T,
        nu_tilde: T,
        molecular_viscosity: T,
        wall_distance: T,
    ) -> T {
        // χ/(1 + χ fv1) with the denominator of fv1 = χ³/(χ³ + cv1³) cleared
        let chi = Self::viscosity_ratio(nu_tilde, molecular_viscosity);
        let chi_cubed = chi * chi * chi;
        let shifted = chi_cubed + self.cv1 * self.cv1 * self.cv1;
        let fv2 = T::ONE - chi * shifted / (shifted + chi * chi_cubed);
        let distance = wall_distance.max_scalar(T::from_f64(EPSILON_MIN));
        let s_bar = nu_tilde * fv2 / (self.kappa_sq * distance * distance);

        // Both branches are evaluated, which lets a loop over nodes use vector
        // instructions. The quotient is not used where its denominator can vanish.
        let numerator = self.cv2 * self.cv2 * vorticity + self.cv3 * s_bar;
        let denominator = (self.cv3 - self.cv2 - self.cv2) * vorticity - s_bar;
        let limited = vorticity * numerator / denominator;
        vorticity
            + if s_bar >= -self.cv2 * vorticity {
                s_bar
            } else {
                limited
            }
    }

    /// Calculate production term
    ///
    /// P = Cb1 * S̃ * ν̃
    #[inline]
    pub fn production(&self, nu_tilde: T, s_tilde: T) -> T {
        self.cb1 * s_tilde * nu_tilde
    }

    /// Calculate wall destruction function fw
    ///
    /// fw = g * [(1 + Cw3⁶)/(g⁶ + Cw3⁶)]^(1/6)
    /// where g = r + Cw2 * (r⁶ - r) and r = min(ν̃/(S̃ * κ²d²), 10)
    #[inline]
    pub(super) fn wall_destruction_function(&self, nu_tilde: T, s_tilde: T, wall_distance: T) -> T {
        let denominator = s_tilde * self.kappa_sq * wall_distance * wall_distance;
        // S̃ = 0 without vorticity, where r is at its limit.
        let limit = T::from_f64(R_LIMIT);
        let ratio = nu_tilde / denominator;
        let r = if nu_tilde < limit * denominator {
            ratio
        } else {
            limit
        };

        let sixth_power = |x: T| {
            let cube = x * x * x;
            cube * cube
        };
        let g = r + self.cw2 * (sixth_power(r) - r);

        // With q = min(g/Cw3, Cw3/g) this is
        // fw = min(g, Cw3) (1 + Cw3⁻⁶)^(1/6) (1 + q⁶)^(-1/6),
        // where the last root has an argument between 1 and 2.
        let (small, large) = (smaller(g, self.cw3), larger(self.cw3, g));
        let argument = T::ONE + sixth_power(small / large);
        small * self.fw_scale * inverse_sixth_root(argument)
    }

    /// Calculate destruction term
    ///
    /// D = Cw1 * fw * (ν̃/d)²
    #[inline]
    pub fn destruction(&self, nu_tilde: T, wall_distance: T, fw: T) -> T {
        let ratio = nu_tilde / wall_distance.max_scalar(T::from_f64(EPSILON_MIN));
        self.cw1 * fw * ratio * ratio
    }

    /// Calculate trip term for transition
    ///
    /// Typically zero for fully turbulent flows, non-zero near laminar-turbulent transition
    /// Ft = Ct1 * gt * exp(-Ct2 * ωt²/Δν² - Ct3 * √(ωt * Δν) * d²)
    #[instrument(skip(self))]
    pub fn trip_term(&self, _nu_tilde: T, _wall_distance: T) -> T {
        // For fully turbulent flows, trip term is zero
        // Can be activated for transition modeling if needed
        T::ZERO
    }

    /// Laminar suppression function $f_{t2} = C_{t3} \exp(-C_{t4} \chi^2)$
    ///
    /// It makes $\tilde{\nu} = 0$ a stable solution: production is negative for
    /// $\chi < \sqrt{\ln(C_{t3})/C_{t4}} \approx 0.6$.
    #[inline]
    pub fn ft2(&self, nu_tilde: T, molecular_viscosity: T) -> T {
        let chi = Self::viscosity_ratio(nu_tilde, molecular_viscosity);
        self.ct3 * <T as FloatElement>::exp(-self.ct4 * chi * chi)
    }

    /// Trip-term coefficient $C_{t1}$
    #[must_use]
    pub fn ct1(&self) -> T {
        self.ct1
    }

    /// Trip-term coefficient $C_{t2}$
    #[must_use]
    pub fn ct2(&self) -> T {
        self.ct2
    }

    /// Calculate the rectangular wall-distance field used by the turbulence
    /// boundary manager and the SA wall-damping terms.
    #[instrument(skip(self, dx, dy))]
    pub fn wall_distance_field(&self, dx: T, dy: T) -> Vec<T> {
        wall_distance::wall_distance_field_2d(self.nx, self.ny, dx, dy)
    }

    /// Apply the conditions of [`Self::set_boundaries`] on the grid of `manager`.
    pub(super) fn apply_boundary_conditions(
        &self,
        manager: &TurbulenceBoundaryManager<T>,
        nu_tilde: &mut [T],
    ) {
        manager.apply_spalart_allmaras_boundaries(nu_tilde, &self.boundaries);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// **Positive**: `new` and `try_new` accept valid grid dimensions.
    #[test]
    fn spalart_allmaras_new_accepts_valid_grid() {
        let _model = SpalartAllmaras::<f64>::new(10, 20);
        let model =
            SpalartAllmaras::<f64>::try_new(10, 20).expect("valid grid dimensions must succeed");
        assert_eq!(model.nx, 10);
        assert_eq!(model.ny, 20);
    }

    /// **Adversarial**: zero `nx` is rejected.
    #[test]
    fn spalart_allmaras_try_new_rejects_zero_nx() {
        match SpalartAllmaras::<f64>::try_new(0, 10) {
            Err(e) => assert!(e.to_string().contains("nx"), "error must mention nx: {e}"),
            Ok(_) => panic!("zero nx must be rejected"),
        }
    }

    /// **Adversarial**: zero `ny` is rejected.
    #[test]
    fn spalart_allmaras_try_new_rejects_zero_ny() {
        match SpalartAllmaras::<f64>::try_new(10, 0) {
            Err(e) => assert!(e.to_string().contains("ny"), "error must mention ny: {e}"),
            Ok(_) => panic!("zero ny must be rejected"),
        }
    }

    /// **Boundary**: `new` panics on zero grid dimensions (thin wrapper contract).
    #[test]
    #[should_panic(expected = "nx")]
    fn spalart_allmaras_new_panics_on_zero_nx() {
        let _ = SpalartAllmaras::<f64>::new(0, 10);
    }
}
