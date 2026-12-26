//! [`ReynoldsStressModel`] — main model struct, constructor, wall-distance utilities,
//! and tensor initialisation.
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

use super::super::constants::C_MU;
use super::PressureStrainModel;
use super::pressure_strain::SsgConstants;
use super::tensor::ReynoldsStressTensor;
use crate::physics::turbulence::scalar_transport::ScalarTransport;
use eunomia::RealField;
use leto::Array2;

/// Reynolds Stress Transport Model — model parameters and grid metadata.
#[derive(Debug, Clone)]
pub struct ReynoldsStressModel<T: RealField + Copy> {
    pub(super) nx: usize,
    pub(super) ny: usize,
    pub(super) wall_distance: Option<Vec<T>>,
    pub(super) c_mu: T,
    /// Redistribution coefficient $C_1$ of
    /// [`PressureStrainModel::LinearReturnToIsotropy`].
    pub c1: T,
    /// Constants `C₁` and `C₂` of [`PressureStrainModel::Quadratic`] for `a_ij`.
    pub(super) quadratic: [T; 2],
    /// Constants of [`PressureStrainModel::SSG`].
    pub(super) ssg: SsgConstants<T>,
    /// Active pressure-strain closure model.
    pub pressure_strain_model: PressureStrainModel,
    pub(super) _wall_reflection: bool,
    pub(super) _curvature_correction: bool,
    /// Buffers of the time step for `⟨u'u'⟩`, `⟨u'v'⟩`, `⟨v'v'⟩`, `⟨w'w'⟩` and `ε`.
    pub(super) transport: ScalarTransport<T, 5>,
}

fn constant<T: RealField + Copy>(v: f64) -> T {
    T::from_f64(v)
}

impl<T: RealField + Copy> ReynoldsStressModel<T> {
    /// Construct a new RSTM with literature-calibrated default constants.
    ///
    /// The pressure-strain model is [`PressureStrainModel::SSG`], the only one of the
    /// three with the effect of the mean strain and rotation.
    ///
    /// # Panics
    /// Panics if `nx == 0` or `ny == 0`.
    pub fn new(nx: usize, ny: usize) -> Self {
        assert!(
            nx > 0 && ny > 0,
            "Grid dimensions must be positive: nx={nx}, ny={ny}"
        );
        Self {
            nx,
            ny,
            wall_distance: None,
            c_mu: constant(C_MU),
            c1: constant(1.8),
            quadratic: [constant(1.7), constant(1.05)],
            ssg: SsgConstants::default(),
            pressure_strain_model: PressureStrainModel::SSG,
            _wall_reflection: true,
            _curvature_correction: true,
            transport: ScalarTransport::with_tensor_diffusivity(ny),
        }
    }

    /// Inject a pre-computed wall-distance vector (nx × ny, row-major).
    pub fn set_wall_distance(&mut self, wall_distance: Vec<T>) {
        assert_eq!(
            wall_distance.len(),
            self.nx * self.ny,
            "Wall distance vector must have {} elements",
            self.nx * self.ny
        );
        self.wall_distance = Some(wall_distance);
    }

    /// Compute wall-distance field via iterative distance transform.
    pub fn compute_wall_distance_field(&self, wall_mask: &[bool], dx: T, dy: T) -> Vec<T> {
        let n = self.nx * self.ny;
        let max_val = T::MAX_VALUE;
        let mut distance = vec![max_val; n];
        for i in 0..n {
            if wall_mask[i] {
                distance[i] = T::ZERO;
            }
        }

        let mut changed = true;
        while changed {
            changed = false;
            for y in 0..self.ny {
                for x in 0..self.nx {
                    let idx = y * self.nx + x;
                    if wall_mask[idx] {
                        continue;
                    }
                    let mut min_d = distance[idx];
                    let candidates = [
                        x.checked_sub(1).map(|xn| (y * self.nx + xn, dx)),
                        (x + 1 < self.nx).then_some((y * self.nx + x + 1, dx)),
                        y.checked_sub(1).map(|yn| (yn * self.nx + x, dy)),
                        (y + 1 < self.ny).then_some(((y + 1) * self.nx + x, dy)),
                    ];
                    for c in candidates.into_iter().flatten() {
                        let candidate = distance[c.0] + c.1;
                        if candidate < min_d {
                            min_d = candidate;
                            changed = true;
                        }
                    }
                    distance[idx] = min_d;
                }
            }
        }
        distance
    }

    /// Initialise a [`ReynoldsStressTensor`] with isotropic turbulence, in which the
    /// three normal stresses are `(2/3)k`.
    ///
    /// The components of the dissipation tensor are not stored. They follow from `ε`;
    /// see [`Self::enable_dissipation_tensor`].
    pub fn initialize_reynolds_stresses(
        &self,
        initial_k: T,
        initial_epsilon: T,
    ) -> ReynoldsStressTensor<T> {
        assert!(initial_k > T::ZERO, "Initial TKE must be positive");
        assert!(
            initial_epsilon > T::ZERO,
            "Initial dissipation must be positive"
        );

        let iso = initial_k * constant::<T>(2.0 / 3.0);
        let mut xx = Array2::from_elem([self.nx, self.ny], T::ZERO);
        let xy = Array2::from_elem([self.nx, self.ny], T::ZERO);
        let mut yy = Array2::from_elem([self.nx, self.ny], T::ZERO);
        let mut k = Array2::from_elem([self.nx, self.ny], T::ZERO);
        let mut eps = Array2::from_elem([self.nx, self.ny], T::ZERO);

        for i in 0..self.nx {
            for j in 0..self.ny {
                xx[[i, j]] = iso;
                yy[[i, j]] = iso;
                k[[i, j]] = initial_k;
                eps[[i, j]] = initial_epsilon;
            }
        }

        ReynoldsStressTensor {
            xx,
            xy,
            yy,
            k,
            epsilon: eps,
            epsilon_xx: None,
            epsilon_xy: None,
            epsilon_yy: None,
        }
    }

    /// Store the components of the dissipation tensor, `(2/3) ε δ_ij`.
    ///
    /// The time step then updates them with the transported `ε`.
    pub fn enable_dissipation_tensor(
        &self,
        tensor: &mut ReynoldsStressTensor<T>,
        initial_epsilon: T,
    ) {
        let iso = initial_epsilon * constant::<T>(2.0 / 3.0);
        let mut eps_xx = Array2::from_elem([self.nx, self.ny], T::ZERO);
        let eps_xy = Array2::from_elem([self.nx, self.ny], T::ZERO);
        let mut eps_yy = Array2::from_elem([self.nx, self.ny], T::ZERO);
        for i in 0..self.nx {
            for j in 0..self.ny {
                eps_xx[[i, j]] = iso;
                eps_yy[[i, j]] = iso;
            }
        }
        tensor.epsilon_xx = Some(eps_xx);
        tensor.epsilon_xy = Some(eps_xy);
        tensor.epsilon_yy = Some(eps_yy);
    }
}
