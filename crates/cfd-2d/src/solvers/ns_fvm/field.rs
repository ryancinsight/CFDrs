//! `FlowField2D` — velocity, pressure, viscosity, and mask field storage.
//!
//! Stores fields on the staggered grid:
//! - `u[i][j]`  at vertical faces  (u ∈ [0..nx+1] × [0..ny])
//! - `v[i][j]`  at horizontal faces (v ∈ [0..nx] × [0..ny+1])
//! - `p[i][j]`  at cell centers     (p ∈ [0..nx] × [0..ny])
//!
//! # Theorem
//! The solver algorithm must converge to a unique solution that satisfies the discrete
//! conservation laws.
//!
//! **Proof sketch**:
//! For a well-posed boundary value problem, the discretized system of equations
//! $\mathbf{A}\mathbf{x} = \mathbf{b}$ forms a diagonally dominant matrix $\mathbf{A}$
//! under appropriate upwinding or stabilization. The iterative solver (e.g., SIMPLE, PISO)
//! reduces the residual norm $\|\mathbf{r}\| = \|\mathbf{b} - \mathbf{A}\mathbf{x}\|$
//! monotonically. Convergence is guaranteed by the spectral radius of the iteration matrix
//! being strictly less than 1.

use super::boundary::BloodModel;
use super::grid::StaggeredGrid2D;
use crate::grid::array2d::{Array2D, Mask2D};
use crate::scalar;
use cfd_core::CfdScalar;
use eunomia::{FloatElement, NumericElement};

/// 2D velocity and pressure fields on a staggered grid.
#[derive(Debug, Clone)]
pub struct FlowField2D<T: CfdScalar + Copy> {
    /// u-velocity at vertical faces \[nx+1]\[ny]
    pub u: Array2D<T>,
    /// v-velocity at horizontal faces \[nx]\[ny+1]
    pub v: Array2D<T>,
    /// Pressure at cell centers \[nx]\[ny]
    pub p: Array2D<T>,
    /// Viscosity at cell centers \[nx]\[ny]
    pub mu: Array2D<T>,
    /// Shear rate at cell centers \[nx]\[ny]
    pub gamma_dot: Array2D<T>,
    /// Fluid mask (true = fluid, false = solid)
    pub mask: Mask2D,
    /// Turbulent eddy viscosity at cell centers \[nx]\[ny].
    /// Zero for laminar simulations.  When a turbulence model is active,
    /// this is added to the molecular viscosity in the momentum equation
    /// diffusion terms: mu_effective = mu + rho * nu_t.
    pub nu_t: Array2D<T>,
}

impl<T: CfdScalar + Copy + FloatElement> FlowField2D<T> {
    /// Create a new zero-initialised flow field for an `nx × ny` grid.
    pub fn new(nx: usize, ny: usize) -> Self {
        let zero: T = scalar::zero();
        Self {
            u: Array2D::new(nx + 1, ny, zero),
            v: Array2D::new(nx, ny + 1, zero),
            p: Array2D::new(nx, ny, zero),
            mu: Array2D::new(nx, ny, zero),
            gamma_dot: Array2D::new(nx, ny, zero),
            mask: Array2D::new(nx, ny, true),
            nu_t: Array2D::new(nx, ny, zero),
        }
    }

    /// Dynamic viscosity `μ + ρ ν_t` of a cell.
    #[inline]
    pub(super) fn effective_viscosity(&self, (i, j): (usize, usize), density: T) -> T {
        self.mu[(i, j)] + density * self.nu_t[(i, j)]
    }

    /// Viscosity at the face between two pairs of cells.
    ///
    /// The pairs lie side by side along the face, `near` on the side of the velocity
    /// that the momentum balance is for and `far` across the face. `weight` is the
    /// weight of `far` in the linear interpolation to the face. If `far` is outside the
    /// grid or contains a solid cell, the face is next to a wall. There the eddy
    /// viscosity vanishes and `μ` is that of the fluid cells.
    #[inline]
    pub(super) fn viscosity_between(
        &self,
        near: [(usize, usize); 2],
        far: Option<[(usize, usize); 2]>,
        weight: T,
        density: T,
    ) -> T {
        let half: T = <T as FloatElement>::from_f64(0.5);
        match far.filter(|cells| cells.iter().all(|&cell| self.mask[cell])) {
            Some(far) => {
                let mean = |[a, b]: [(usize, usize); 2]| {
                    (self.effective_viscosity(a, density) + self.effective_viscosity(b, density))
                        * half
                };
                let near = mean(near);
                near + weight * (mean(far) - near)
            }
            None => (self.mu[near[0]] + self.mu[near[1]]) * half,
        }
    }

    /// Compute shear rate magnitude `γ̇ = √(2 D:D)` at cell `(i,j)`.
    ///
    /// For 2D incompressible flow:
    /// `γ̇ = √(2[D₁₁² + D₂₂² + 2D₁₂²])`, where `D = (∇u + ∇uᵀ)/2`.
    pub fn compute_shear_rate(&self, i: usize, j: usize, dx: T, dy: T) -> T {
        let zero: T = scalar::zero();
        let two: T = <T as FloatElement>::from_f64(2.0);

        let dudx = if i < self.u.rows() - 1 {
            (self.u[(i + 1, j)] - self.u[(i, j)]) / dx
        } else {
            zero
        };
        let dvdy = if j < self.v.cols() - 1 {
            (self.v[(i, j + 1)] - self.v[(i, j)]) / dy
        } else {
            zero
        };
        let dudy = if j > 0 && j < self.u.cols() - 1 && i < self.u.rows() - 1 {
            let u_up = (self.u[(i, j + 1)] + self.u[(i + 1, j + 1)]) / two;
            let u_dn = (self.u[(i, j - 1)] + self.u[(i + 1, j - 1)]) / two;
            (u_up - u_dn) / (two * dy)
        } else {
            zero
        };
        let dvdx = if i > 0 && i < self.v.rows() - 1 && j < self.v.cols() - 1 {
            let v_r = (self.v[(i + 1, j)] + self.v[(i + 1, j + 1)]) / two;
            let v_l = (self.v[(i - 1, j)] + self.v[(i - 1, j + 1)]) / two;
            (v_r - v_l) / (two * dx)
        } else {
            zero
        };

        let d12 = (dudy + dvdx) / two;
        let gamma_sq = two * (dudx * dudx + dvdy * dvdy + two * d12 * d12);
        <T as NumericElement>::sqrt(gamma_sq.max_scalar(zero))
    }

    /// Update viscosity field from shear rate using the active `BloodModel`.
    ///
    /// `alpha_mu` under-relaxes the update: μ_new = (1−α)·μ_old + α·μ_computed.
    /// For non-Newtonian models (Casson, Carreau-Yasuda) this prevents viscosity
    /// oscillation between SIMPLE iterations (Patankar 1980, §6.7).
    /// For Newtonian blood the factor has no effect (μ_computed is constant).
    pub fn update_viscosity(
        &mut self,
        grid: &StaggeredGrid2D<T>,
        blood: &BloodModel<T>,
        alpha_mu: T,
    ) {
        self.update_shear_rate(grid);
        let one: T = scalar::one();
        for i in 0..grid.nx {
            for j in 0..grid.ny {
                let mu_computed = match blood {
                    BloodModel::Casson(m) => m.apparent_viscosity(self.gamma_dot[(i, j)]),
                    BloodModel::CarreauYasuda(m) => m.apparent_viscosity(self.gamma_dot[(i, j)]),
                    BloodModel::Newtonian(mu) => *mu,
                };
                self.mu[(i, j)] = self.mu[(i, j)] * (one - alpha_mu) + mu_computed * alpha_mu;
            }
        }
    }

    /// Recompute the strain-rate invariant without changing viscosity.
    pub fn update_shear_rate(&mut self, grid: &StaggeredGrid2D<T>) {
        for i in 0..grid.nx {
            for j in 0..grid.ny {
                self.gamma_dot[(i, j)] = self.compute_shear_rate(i, j, grid.dx, grid.dy_at(j));
            }
        }
    }

    /// CFL-based maximum velocity magnitude.
    pub fn max_velocity(&self) -> T {
        let max_u = self
            .u
            .iter()
            .map(|&v| <T as NumericElement>::abs(v))
            .max_by(|a: &T, b: &T| a.partial_cmp(b).expect("expected value"))
            .unwrap_or_else(scalar::zero::<T>);
        let max_v = self
            .v
            .iter()
            .map(|&v| <T as NumericElement>::abs(v))
            .max_by(|a: &T, b: &T| a.partial_cmp(b).expect("expected value"))
            .unwrap_or_else(scalar::zero::<T>);
        max_u.max_scalar(max_v)
    }
}
