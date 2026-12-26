//! Reynolds stress tensor storage type.
//!
//! Defines [`ReynoldsStressTensor`], the second-moment tensor of a flow with a planar
//! mean. Its four non-zero components are `⟨u'u'⟩`, `⟨u'v'⟩`, `⟨v'v'⟩` and `⟨w'w'⟩`. The
//! last one is stored through the turbulent kinetic energy `k`, half of the trace.
//!
//! # Theorem
//! The turbulence model must satisfy the realizability conditions for the Reynolds stress tensor.
//!
//! **Proof sketch**:
//! For any turbulent flow, the Reynolds stress tensor $\tau_{ij} = -\rho \overline{u_i^\prime u_j^\prime}$
//! must be positive semi-definite. This requires that the turbulent kinetic energy $k \ge 0$
//! and the normal stresses $\overline{u_i^\prime u_i^\prime} \ge 0$. The implemented model
//! enforces these constraints either through exact transport equations or bounded eddy-viscosity
//! formulations, ensuring physical realizability and numerical stability.

use eunomia::RealField;
use leto::Array2;

/// Reynolds stress tensor of a planar mean flow, with `k` and `ε`
///
/// The turbulence is three-dimensional: `⟨w'w'⟩ = 2k − ⟨u'u'⟩ − ⟨v'v'⟩` is not zero. In
/// the isotropic state all three normal stresses are `(2/3)k`.
///
/// ## Realizability Invariants (Lumley, 1978)
/// - ⟨u'u'⟩ ≥ 0, ⟨v'v'⟩ ≥ 0  (positive semi-definite)
/// - |⟨u'v'⟩| ≤ √(⟨u'u'⟩ ⟨v'v'⟩)  (Cauchy-Schwarz)
/// - −1/3 ≤ b_ij ≤ 2/3 for `b_ij = ⟨u_i'u_j'⟩/(2k) − δ_ij/3`, i = j
/// - k = (1/2)(⟨u'u'⟩ + ⟨v'v'⟩ + ⟨w'w'⟩)  (definition of TKE)
#[derive(Debug, Clone)]
pub struct ReynoldsStressTensor<T: RealField + Copy> {
    /// ⟨u'u'⟩ — streamwise normal stress
    pub xx: Array2<T>,
    /// ⟨u'v'⟩ — shear stress
    pub xy: Array2<T>,
    /// ⟨v'v'⟩ — wall-normal normal stress
    pub yy: Array2<T>,
    /// Turbulent kinetic energy k = (1/2)(⟨u'u'⟩ + ⟨v'v'⟩ + ⟨w'w'⟩)
    pub k: Array2<T>,
    /// Dissipation rate ε
    pub epsilon: Array2<T>,
    /// Optional dissipation tensor ε_xx component. The time step sets it to (2/3)ε.
    pub epsilon_xx: Option<Array2<T>>,
    /// Optional dissipation tensor ε_xy component. The time step sets it to zero.
    pub epsilon_xy: Option<Array2<T>>,
    /// Optional dissipation tensor ε_yy component. The time step sets it to (2/3)ε.
    pub epsilon_yy: Option<Array2<T>>,
}

impl<T: RealField + Copy> ReynoldsStressTensor<T> {
    /// ⟨w'w'⟩ — normal stress across the plane of the mean flow
    #[inline]
    #[must_use]
    pub fn zz(&self, i: usize, j: usize) -> T {
        T::from_f64(2.0) * self.k[[i, j]] - self.xx[[i, j]] - self.yy[[i, j]]
    }
}
