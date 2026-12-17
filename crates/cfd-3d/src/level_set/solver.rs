//! # Level Set Method for 3D Interface Tracking
//!
//! This module implements the Level Set method for accurate tracking of evolving
//! interfaces in multiphase flows using signed distance functions.
//!
//! ## Mathematical Foundation
//!
//! ### Signed Distance Function Theorem
//!
//! **Statement**: A signed distance function φ(x,t) represents the interface Γ(t)
//! as its zero level set, with φ > 0 outside the interface and φ < 0 inside.
//!
//! **Mathematical Properties**:
//!
//! ```math
//! φ(x,t) = ±d(x, Γ(t))    where d is Euclidean distance
//! |∇φ| = 1                 (unit gradient magnitude — Eikonal equation)
//! φ(Γ(t), t) = 0           (zero level set condition)
//! ```
//!
//! **Reference**: Osher, S., Fedkiw, R. (2003). *Level Set Methods and Dynamic
//! Implicit Surfaces*. Cambridge University Press.
//!
//! ### Level Set Evolution Theorem
//!
//! **Statement**: The evolution of interfaces in a velocity field u(x,t) satisfies
//! the Hamilton-Jacobi advection equation:
//!
//! ```math
//! ∂φ/∂t + u·∇φ = 0
//! ```
//!
//! **Reference**: Sethian, J.A. (1999). *Level Set Methods and Fast Marching Methods*.
//! Cambridge University Press.
//!
//! ### WENO5-Z Stability Theorem (Borges et al. 2008)
//!
//! **Statement**: The 5th-order WENO-Z scheme applied to
//!
//! ```math
//! φ_t + H(∇φ) = 0
//! ```
//!
//! is (i) non-oscillatory near discontinuities, (ii) 5th-order accurate in smooth
//! regions, and (iii) stable under the combined CFL condition:
//!
//! ```math
//! CFL = max_i (|u_x|/Δx + |u_y|/Δy + |u_z|/Δz) Δt ≤ 0.5
//! ```
//!
//! when paired with at least a third-order Total Variation Diminishing (TVD)
//! Runge-Kutta time integrator.
//!
//! **Reference**: Borges, R., Carmona, M., Costa, B. & Don, W. (2008).
//! "An improved weighted essentially non-oscillatory scheme for hyperbolic
//! conservation laws." J. Comput. Phys. 227:3191-3211.
//!
//! ### Reinitialization Theorem (Sussman et al. 1994)
//!
//! **Statement**: The signed distance property |∇φ| = 1 is restored by iterating
//! the reinitialization equation until convergence:
//!
//! ```math
//! ∂φ/∂τ + S(φ₀)(|∇φ| − 1) = 0
//! ```
//!
//! The discrete iteration uses the frozen sign away from anchors and fixes the interpolated grid-edge zero crossings
//! using a common positive scaling on each connected crossing component.
//! Non-anchor cells evolve with the Godunov Hamiltonian. Convergence is
//! assessed by changes in the field rather than a continuous gradient identity.
//!
//! **Reference**: Sussman, M., Smereka, P. & Osher, S. (1994). "A level set approach
//! for computing solutions to incompressible two-phase flow."
//! J. Comput. Phys. 114:146-159.
//!
//! ### Algorithm
//!
//! 1. **Initialization**: Construct signed distance function from geometry.
//! 2. **Evolution**: Solve ∂φ/∂t + u·∇φ = 0 using WENO5-Z with SSPRK3
//!    time integration.
//! 3. **Reinitialization**: Restore |∇φ| = 1 every `config.reinitialization_interval` steps
//!    using convergence-based iteration.
//! 4. **Narrow Band**: Update index set of cells within `band_width` grid spacings
//!    of the interface.

use super::{
    advection,
    boundary::sample,
    config::LevelSetConfig,
    reinitialization::{FREE, anchor, convergence_band},
};
use crate::scalar;
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use eunomia::{FloatElement, NumericElement};
use leto::geometry::Vector3;

/// Level Set solver for interface tracking
pub struct LevelSetSolver<T: CfdScalar> {
    config: LevelSetConfig,
    /// Grid dimensions
    nx: usize,
    ny: usize,
    nz: usize,
    /// Grid spacing
    dx: T,
    dy: T,
    dz: T,
    /// Level set function (signed distance)
    phi: Vec<T>,
    /// Previous timestep / working buffer for double-buffering
    phi_previous: Vec<T>,
    /// Reinitialization reference buffer (stores φ₀ for S(φ₀) sign function)
    phi_reinit: Vec<T>,
    /// Velocity field
    velocity: Vec<Vector3<T>>,
    /// Narrow band indices (if using narrow band)
    narrow_band: Vec<usize>,
    /// Time step counter
    time_step: usize,
    /// Sweeps executed by the most recent reinitialization.
    last_reinitialization_iterations: usize,
}

impl<T: CfdScalar + FloatElement> LevelSetSolver<T> {
    /// Create a new Level Set solver
    ///
    /// Prefer [`LevelSetSolver::try_new`] for fallible construction; this
    /// constructor is retained for callers that already validated their
    /// inputs and need the infallible signature.
    pub fn new(
        config: LevelSetConfig,
        nx: usize,
        ny: usize,
        nz: usize,
        dx: T,
        dy: T,
        dz: T,
    ) -> Self {
        match Self::try_new(config, nx, ny, nz, dx, dy, dz) {
            Ok(solver) => solver,
            Err(error) => panic!("LevelSetSolver::new called with invalid inputs: {error}"),
        }
    }

    /// Fallible constructor that validates the physical inputs.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidConfiguration`] when:
    ///
    /// - any of `nx`/`ny`/`nz` is zero (the WENO5-Z stencil and narrow-band
    ///   indexing assume at least one cell in each direction),
    /// - `dx`/`dy`/`dz` is non-finite or non-positive (the WENO5-Z
    ///   reconstruction divides by Δx³, the Sussman reinitialization uses
    ///   `Δx²` in the smoothed sign function, and the CFL bound at line 48
    ///   uses `Δx`/`Δy`/`Δz`),
    /// - `config.cfl_number` is non-finite or non-positive (the reinitialization
    ///   pseudo-time step is `Δτ = cfl * min(Δx,Δy,Δz)`),
    /// - `config.tolerance` is non-finite or non-positive,
    /// - `config.band_width` is non-finite or non-positive when
    ///   `config.use_narrow_band` is enabled.
    pub fn try_new(
        config: LevelSetConfig,
        nx: usize,
        ny: usize,
        nz: usize,
        dx: T,
        dy: T,
        dz: T,
    ) -> Result<Self> {
        if nx == 0 || ny == 0 || nz == 0 {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::try_new: grid dimensions must all be positive, got ({nx}, {ny}, {nz})"
            )));
        }
        if !<T as NumericElement>::is_finite(dx) || dx <= scalar::zero::<T>() {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::try_new: dx must be finite and positive, got {dx:?}"
            )));
        }
        if !<T as NumericElement>::is_finite(dy) || dy <= scalar::zero::<T>() {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::try_new: dy must be finite and positive, got {dy:?}"
            )));
        }
        if !<T as NumericElement>::is_finite(dz) || dz <= scalar::zero::<T>() {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::try_new: dz must be finite and positive, got {dz:?}"
            )));
        }
        if !config.cfl_number.is_finite() || config.cfl_number <= 0.0 {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::try_new: config.cfl_number must be finite and positive, got {}",
                config.cfl_number
            )));
        }
        if !config.tolerance.is_finite() || config.tolerance <= 0.0 {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::try_new: config.tolerance must be finite and positive, got {}",
                config.tolerance
            )));
        }
        if config.use_narrow_band && (!config.band_width.is_finite() || config.band_width <= 0.0) {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::try_new: config.band_width must be finite and positive when use_narrow_band is enabled, got {}",
                config.band_width
            )));
        }

        let grid_size = nx * ny * nz;
        Ok(Self {
            config,
            nx,
            ny,
            nz,
            dx,
            dy,
            dz,
            phi: vec![scalar::zero::<T>(); grid_size],
            phi_previous: vec![scalar::zero::<T>(); grid_size],
            phi_reinit: vec![scalar::zero::<T>(); grid_size],
            velocity: vec![Vector3::zeros(); grid_size],
            narrow_band: Vec::new(),
            time_step: 0,
            last_reinitialization_iterations: 0,
        })
    }

    /// Get grid index from (i, j, k) coordinates
    #[inline]
    pub fn index(&self, i: usize, j: usize, k: usize) -> usize {
        k * self.ny * self.nx + j * self.nx + i
    }

    /// Grid x-dimension
    pub fn nx(&self) -> usize {
        self.nx
    }
    /// Grid y-dimension
    pub fn ny(&self) -> usize {
        self.ny
    }
    /// Grid z-dimension
    pub fn nz(&self) -> usize {
        self.nz
    }

    /// Get the level set function
    pub fn phi(&self) -> &[T] {
        &self.phi
    }

    /// Get mutable reference to level set function
    pub fn phi_mut(&mut self) -> &mut [T] {
        &mut self.phi
    }

    /// Set velocity field
    pub fn set_velocity(&mut self, velocity: Vec<Vector3<T>>) {
        self.velocity = velocity;
    }

    /// Number of sweeps executed by the most recent reinitialization pass.
    pub fn last_reinitialization_iterations(&self) -> usize {
        self.last_reinitialization_iterations
    }

    /// Get narrow band indices
    pub fn narrow_band(&self) -> &[usize] {
        &self.narrow_band
    }

    /// Update narrow band indices based on current level set
    pub fn update_narrow_band(&mut self) {
        self.narrow_band.clear();
        let band_width = <T as FloatElement>::from_f64(self.config.band_width);
        let cell_limit = band_width * scalar::min::<T>(scalar::min::<T>(self.dx, self.dy), self.dz);

        for idx in 0..self.phi.len() {
            if scalar::abs(self.phi[idx]) <= cell_limit {
                self.narrow_band.push(idx);
            }
        }
    }

    /// Advance level set by one time step using WENO5-Z + SSPRK3 advection.
    ///
    /// All stored cells are physical cells. Missing axial stencil values are
    /// linearly extrapolated from the current stage (constant for singleton axes).
    /// This does not prescribe incoming phase values or a wall contact angle.
    ///
    /// # Errors
    ///
    /// Returns [`Error::InvalidConfiguration`] when `dt` is non-finite or
    /// non-positive (the SSPRK3 time integrator would stagnate for `dt = 0`
    /// and invert sign for negative `dt`, masking the level-set evolution).
    pub fn advance(&mut self, dt: T) -> Result<()> {
        if !<T as NumericElement>::is_finite(dt) || dt <= scalar::zero::<T>() {
            return Err(Error::InvalidConfiguration(format!(
                "LevelSetSolver::advance: time step dt must be finite and positive, got {dt:?}"
            )));
        }
        if self.velocity.len() != self.phi.len() {
            return Err(Error::DimensionMismatch {
                expected: self.phi.len(),
                actual: self.velocity.len(),
            });
        }

        std::mem::swap(&mut self.phi, &mut self.phi_previous);
        advection::advance(
            self.nx,
            self.ny,
            self.nz,
            self.dx,
            self.dy,
            self.dz,
            &self.config,
            dt,
            &self.velocity,
            &self.phi_previous,
            &mut self.phi,
            &mut self.phi_reinit,
        )
        .inspect_err(|_| {
            // Input validation happens before the stage writes either buffer.
            std::mem::swap(&mut self.phi, &mut self.phi_previous);
        })?;

        self.time_step += 1;
        if self.config.reinitialization_interval != 0
            && self
                .time_step
                .is_multiple_of(self.config.reinitialization_interval)
        {
            self.reinitialize()?;
        }

        if self.config.use_narrow_band {
            self.update_narrow_band();
        }

        Ok(())
    }

    // ────────────────────────────────────────────────────────────────────────────
    // Reinitialization
    // ────────────────────────────────────────────────────────────────────────────

    /// Reinitialize the level set to a signed distance function.
    ///
    /// Solves the reinitialization PDE (Sussman, Smereka & Osher 1994):
    ///
    /// ```math
    /// ∂φ/∂τ + S(φ₀)(|∇φ| − 1) = 0
    /// ```
    ///
    /// using the Godunov upwind Hamiltonian with first-order one-sided differences.
    /// With fixed anchors, non-anchor cells use the frozen sign of the input
    /// rather than a smoothed sign (which slows the propagation near zero).
    ///
    /// The discrete interface is constrained at sign-changing grid edges:
    /// each connected component of edge endpoints is scaled by a common
    /// positive factor before the iteration. Exact zero nodes are fixed.
    /// The continuous Eikonal residual is not a valid finite-grid stop test;
    /// use mean normalized iterate change within two axial neighbor layers of
    /// the fixed interface. Far-field distance accuracy is not a stop guarantee.
    fn reinitialize(&mut self) -> Result<()> {
        self.last_reinitialization_iterations = 0;
        if self.config.max_iterations == 0 {
            return Ok(());
        }

        let dx_min = scalar::min::<T>(scalar::min::<T>(self.dx, self.dy), self.dz);
        let cfl = <T as FloatElement>::from_f64(self.config.cfl_number.min(0.5));
        let dtau = dx_min * cfl / <T as FloatElement>::from_f64(3.0);
        let tol = <T as FloatElement>::from_f64(self.config.tolerance);
        let zero = scalar::zero::<T>();
        let one = scalar::one::<T>();

        let anchors = anchor(
            &mut self.phi,
            [self.nx, self.ny, self.nz],
            [self.dx, self.dy, self.dz],
        );
        if anchors.iter().all(|&a| a == FREE) {
            return Ok(());
        }
        let band = convergence_band(&anchors, [self.nx, self.ny, self.nz]);
        let free_in_band = band.iter().filter(|&&d| d == 1 || d == 2).count();
        let band_count = <T as FloatElement>::from_f64(free_in_band.max(1) as f64);
        self.phi_reinit.copy_from_slice(&self.phi);

        for _ in 0..self.config.max_iterations {
            std::mem::swap(&mut self.phi, &mut self.phi_previous);
            let mut sum_change = zero;
            for k in 0..self.nz {
                for j in 0..self.ny {
                    for i in 0..self.nx {
                        let idx = self.index(i, j, k);
                        let old = self.phi_previous[idx];
                        if anchors[idx] != FREE {
                            self.phi[idx] = self.phi_reinit[idx];
                            continue;
                        }
                        let reference = self.phi_reinit[idx];
                        let sign = if reference > zero { one } else { -one };
                        let grad = self.godunov_gradient_magnitude(i, j, k, sign);
                        let candidate = old - dtau * sign * (grad - one);
                        // Do not create an additional sign-changing edge.
                        let next = if scalar::is_finite(candidate)
                            && ((reference > zero && candidate > zero)
                                || (reference < zero && candidate < zero))
                        {
                            candidate
                        } else {
                            old
                        };
                        self.phi[idx] = next;
                        if band[idx] <= 2 {
                            sum_change += scalar::abs(next - old) / dx_min;
                        }
                    }
                }
            }

            self.last_reinitialization_iterations += 1;
            if sum_change / band_count <= tol {
                break;
            }
        }

        Ok(())
    }

    /// First-order Godunov upwind gradient magnitude for the reinitialization PDE.
    ///
    /// Uses one-sided first-order differences (Sussman et al. 1994):
    ///
    /// ```text
    /// D⁻x φ = (φ_i − φ_{i−1}) / Δx   (backward difference)
    /// D⁺x φ = (φ_{i+1} − φ_i) / Δx   (forward difference)
    /// ```
    ///
    /// Godunov Hamiltonian selects:
    /// - If S > 0: |∇φ|² = Σ_d [ max(max(D⁻,0)², max(−D⁺,0)²) ]
    /// - If S < 0: |∇φ|² = Σ_d [ max(max(D⁺,0)², max(−D⁻,0)²) ]
    fn godunov_gradient_magnitude(&self, i: usize, j: usize, k: usize, sign_phi: T) -> T {
        let zero = scalar::zero::<T>();
        let idx = self.index(i, j, k);

        // All physical cells use the same stage-local axial closure.
        let diff = |coord, extent, stride, h| {
            let a = sample(&self.phi_previous, idx, coord, extent, stride, -1);
            let b = sample(&self.phi_previous, idx, coord, extent, stride, 1);
            (
                (self.phi_previous[idx] - a) / h,
                (b - self.phi_previous[idx]) / h,
            )
        };
        let (dm_x, dp_x) = diff(i, self.nx, 1, self.dx);
        let (dm_y, dp_y) = diff(j, self.ny, self.nx, self.dy);
        let (dm_z, dp_z) = diff(k, self.nz, self.nx * self.ny, self.dz);

        let mut grad_sq = scalar::zero::<T>();

        if sign_phi > zero {
            // Propagate outward: use max(D⁻,0)² and max(-D⁺,0)²
            let ax = scalar::max::<T>(dm_x, zero);
            let bx = scalar::min::<T>(dp_x, zero);
            grad_sq += scalar::max::<T>(ax * ax, bx * bx);

            let ay = scalar::max::<T>(dm_y, zero);
            let by = scalar::min::<T>(dp_y, zero);
            grad_sq += scalar::max::<T>(ay * ay, by * by);

            let az = scalar::max::<T>(dm_z, zero);
            let bz = scalar::min::<T>(dp_z, zero);
            grad_sq += scalar::max::<T>(az * az, bz * bz);
        } else {
            // Propagate inward: use max(D⁺,0)² and max(-D⁻,0)²
            let ax = scalar::min::<T>(dm_x, zero);
            let bx = scalar::max::<T>(dp_x, zero);
            grad_sq += scalar::max::<T>(ax * ax, bx * bx);

            let ay = scalar::min::<T>(dm_y, zero);
            let by = scalar::max::<T>(dp_y, zero);
            grad_sq += scalar::max::<T>(ay * ay, by * by);

            let az = scalar::min::<T>(dm_z, zero);
            let bz = scalar::max::<T>(dp_z, zero);
            grad_sq += scalar::max::<T>(az * az, bz * bz);
        }

        scalar::sqrt::<T>(grad_sq)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn default_config() -> LevelSetConfig {
        LevelSetConfig::default()
    }

    #[test]
    fn try_new_rejects_zero_grid_extent() {
        let result = LevelSetSolver::try_new(default_config(), 0, 4, 4, 0.25, 0.25, 0.25);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("grid dimensions")),
            "expected InvalidConfiguration error for zero nx"
        );
    }

    #[test]
    fn try_new_rejects_zero_dx() {
        let result = LevelSetSolver::try_new(default_config(), 4, 4, 4, 0.0, 0.25, 0.25);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("dx")),
            "expected InvalidConfiguration error for zero dx"
        );
    }

    #[test]
    fn try_new_rejects_negative_dy() {
        let result = LevelSetSolver::try_new(default_config(), 4, 4, 4, 0.25, -0.25, 0.25);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("dy")),
            "expected InvalidConfiguration error for negative dy"
        );
    }

    #[test]
    fn try_new_rejects_non_finite_dz() {
        let result = LevelSetSolver::try_new(default_config(), 4, 4, 4, 0.25, 0.25, f64::NAN);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("dz")),
            "expected InvalidConfiguration error for NaN dz"
        );
    }

    #[test]
    fn try_new_rejects_non_positive_cfl() {
        let mut config = default_config();
        config.cfl_number = 0.0;
        let result = LevelSetSolver::try_new(config, 4, 4, 4, 0.25, 0.25, 0.25);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("cfl_number")),
            "expected InvalidConfiguration error for zero cfl_number"
        );
    }

    #[test]
    fn try_new_rejects_non_positive_tolerance() {
        let mut config = default_config();
        config.tolerance = -1.0;
        let result = LevelSetSolver::try_new(config, 4, 4, 4, 0.25, 0.25, 0.25);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("tolerance")),
            "expected InvalidConfiguration error for negative tolerance"
        );
    }

    #[test]
    fn try_new_accepts_physically_valid_inputs() {
        let result = LevelSetSolver::try_new(default_config(), 4, 4, 4, 0.25, 0.25, 0.25);
        result.as_ref().expect("valid grid and config must succeed");
    }

    #[test]
    fn advance_rejects_zero_dt() {
        let mut solver = LevelSetSolver::new(default_config(), 4, 4, 4, 0.25, 0.25, 0.25);
        let result = solver.advance(0.0);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("dt")),
            "expected InvalidConfiguration error for zero dt"
        );
    }

    #[test]
    fn advance_rejects_negative_dt() {
        let mut solver = LevelSetSolver::new(default_config(), 4, 4, 4, 0.25, 0.25, 0.25);
        let result = solver.advance(-0.001);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("dt")),
            "expected InvalidConfiguration error for negative dt"
        );
    }

    #[test]
    fn advance_rejects_non_finite_dt() {
        let mut solver = LevelSetSolver::new(default_config(), 4, 4, 4, 0.25, 0.25, 0.25);
        let result = solver.advance(f64::NAN);
        assert!(
            matches!(result, Err(Error::InvalidConfiguration(ref msg)) if msg.contains("dt")),
            "expected InvalidConfiguration error for NaN dt"
        );
    }
}
