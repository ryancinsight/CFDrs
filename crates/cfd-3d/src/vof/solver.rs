//! # Volume of Fluid (VOF) Method for 3D Multiphase Flows
//!
//! This module implements the Volume of Fluid method for accurate tracking
//! of interfaces in multiphase flows with guaranteed volume conservation.
//!
//! ## Mathematical Foundation
//!
//! ### VOF Equation
//! The volume fraction α satisfies:
//!
//! ```math
//! ∂α/∂t + ∇·(α u) = 0
//! ```
//!
//! where α = 1 in fluid 1, α = 0 in fluid 2, and 0 < α < 1 at interfaces.
//!
//! ### Interface Reconstruction
//! **PLIC (Piecewise Linear Interface Construction)**:
//! - Reconstructs linear interface within each cell
//! - Ensures exact volume conservation
//! - Maintains interface sharpness
//!
//! ### Geometric Advection
//! **Theorem (Volume Conservation)**: Geometric advection preserves
//! the total volume of each phase to machine precision:
//!
//! ```math
//! ∫_{Ω} α dΩ = constant  (for each phase)
//! ```
//!
//! ## Algorithm Overview
//!
//! 1. **Interface Reconstruction**: PLIC method to reconstruct interface geometry
//! 2. **Geometric Advection**: Flux calculation through cell faces
//! 3. **Volume Update**: Conservative volume fraction update
//! 4. **Surface Tension**: Continuum Surface Force (CSF) model
//! 5. **Compression**: Interface compression to prevent smearing
//!
//! ## Interface Reconstruction
//!
//! ### PLIC Algorithm (Youngs, 1982)
//! 1. **Normal Calculation**: dominant-axis height function when the interface
//!    is graph-like, with Youngs mixed-difference fallback for steep or
//!    ambiguous cells
//! 2. **Plane Equation**: Find linear interface that matches volume fraction
//! 3. **Root Finding**: Solve nonlinear equation for interface position
//!
//! ### Geometric Flux Calculation
//! For each cell face, compute the volume flux using polygon clipping:
//! - **Face Geometry**: Compute intersection of interface plane with cell face
//! - **Flux Volume**: Calculate volume of intersected polygon
//! - **Conservation**: Exact volume conservation per time step
//!
//! ## Surface Tension Implementation
//!
//! ### Continuum Surface Force (CSF) Model (Brackbill et al., 1992)
//! ```math
//! F_σ = σ κ δ_s n̂
//! ```
//!
//! where `n̂ = -∇α / |∇α|` and κ is the interface curvature computed from the
//! divergence of the normal:
//! ```math
//! κ = -∇·n̂
//! ```
//!
//! ## Accuracy and Conservation
//!
//! **Theorem (VOF Conservation)**: The geometric VOF method is exactly
//! conservative for incompressible flows and preserves phase volumes
//! to machine precision, independent of time step size.
//!
//! **Interface Sharpness**: PLIC reconstruction maintains sub-cell
//! interface resolution without artificial smearing.
//!
//! ## Implementation Features
//!
//! - **PLIC Reconstruction**: Exact volume matching with Newton iteration
//! - **Geometric Advection**: Polygon clipping for exact conservation
//! - **Cache Blocking**: Optimized memory access patterns for 3D grids
//! - **SIMD Operations**: Vectorized normal and curvature calculations
//!
//! ## References
//!
//! - Hirt, C.W. & Nichols, B.D. (1981). "Volume of fluid (VOF) method for the dynamics of free boundaries"
//! - Youngs, D.L. (1982). "Time-dependent multi-material flow with large fluid distortion"
//! - Brackbill, J.U. et al. (1992). "A continuum method for modeling surface tension"
//! - Scardovelli, R. & Zaleski, S. (1999). *Direct Numerical Simulation of Free-Surface and Interfacial Flow*

use crate::scalar;
use aequitas::systems::si::quantities::{Length, ReciprocalLength};
use cfd_core::CfdScalar;
use cfd_core::error::Result;
use eunomia::FloatElement;
use leto::geometry::Vector3;

use super::advection::AdvectionMethod;
use super::config::VofConfig;
use super::initialization::Initialization;
use super::reconstruction::InterfaceReconstruction;

/// VOF solver for multiphase flow
pub struct VofSolver<T: CfdScalar> {
    pub(crate) config: VofConfig,
    /// Grid dimensions
    pub(crate) nx: usize,
    pub(crate) ny: usize,
    pub(crate) nz: usize,
    /// Grid spacing
    pub(crate) dx: T,
    pub(crate) dy: T,
    pub(crate) dz: T,
    /// Volume fraction field (0 = phase 1, 1 = phase 2)
    pub(crate) alpha: Vec<T>,
    /// Previous timestep volume fraction
    pub(crate) alpha_previous: Vec<T>,
    /// Velocity field
    pub(crate) velocity: Vec<Vector3<T>>,
    /// Interface normal vectors
    pub(crate) normals: Vec<Vector3<T>>,
    /// Interface curvature
    pub(crate) curvature: Vec<T>,
}

impl<T: CfdScalar> VofSolver<T> {
    /// Create VOF solver — convenience alias matching `LevelSetSolver::new` ergonomics.
    pub fn new(nx: usize, ny: usize, nz: usize, config: VofConfig) -> Result<Self> {
        if nx == 0 || ny == 0 || nz == 0 {
            return Err(cfd_core::error::Error::InvalidInput(
                "VOF grid dimensions must be positive".to_string(),
            ));
        }
        let dx = scalar::one::<T>() / scalar::from_usize(nx);
        let dy = scalar::one::<T>() / scalar::from_usize(ny);
        let dz = scalar::one::<T>() / scalar::from_usize(nz);
        Ok(Self::create(config, nx, ny, nz, dx, dy, dz))
    }

    /// Create VOF solver instance
    pub fn create(config: VofConfig, nx: usize, ny: usize, nz: usize, dx: T, dy: T, dz: T) -> Self {
        let grid_size = nx * ny * nz;
        Self {
            config,
            nx,
            ny,
            nz,
            dx,
            dy,
            dz,
            alpha: vec![scalar::zero(); grid_size],
            alpha_previous: vec![scalar::zero(); grid_size],
            velocity: vec![Vector3::zeros(); grid_size],
            normals: vec![Vector3::zeros(); grid_size],
            curvature: vec![scalar::zero(); grid_size],
        }
    }

    /// Convert 3D indices to linear index
    #[inline]
    pub(crate) fn index(&self, i: usize, j: usize, k: usize) -> usize {
        k * self.ny * self.nx + j * self.nx + i
    }

    /// Uniform Cartesian spacing in canonical length units.
    pub fn grid_spacing(&self) -> [Length<T>; 3] {
        [self.dx, self.dy, self.dz].map(Length::from_base)
    }

    /// Signed curvature at a cell, in reciprocal length units.
    ///
    /// The raw SI field accessor remains available without allocating a copy.
    pub fn curvature_at(&self, i: usize, j: usize, k: usize) -> Option<ReciprocalLength<T>> {
        if i >= self.nx || j >= self.ny || k >= self.nz {
            return None;
        }
        Some(ReciprocalLength::from_base(
            self.curvature[self.index(i, j, k)],
        ))
    }

    /// Get volume fraction field (read-only)
    pub fn alpha(&self) -> &[T] {
        &self.alpha
    }

    /// Get mutable volume fraction field
    pub fn alpha_mut(&mut self) -> &mut [T] {
        &mut self.alpha
    }

    /// Get normals field (read-only)
    pub fn normals(&self) -> &[Vector3<T>] {
        &self.normals
    }

    /// Get curvature field (read-only)
    pub fn curvature(&self) -> &[T] {
        &self.curvature
    }

    /// Convert 3D indices to linear index (public alias)
    pub fn linear_index(&self, i: usize, j: usize, k: usize) -> usize {
        self.index(i, j, k)
    }

    /// Set velocity at a single grid cell index
    pub fn set_velocity_at(&mut self, idx: usize, vel: Vector3<T>) {
        if idx < self.velocity.len() {
            self.velocity[idx] = vel;
        }
    }

    /// One-step wrapper mirroring the CavitationVofSolver interface:
    /// ignores the unused pressure/density slices and delegates to `advance`.
    pub fn step(&mut self, dt: T, _pressure: &[T], _density: &[T], _extra: &[T]) -> Result<()> {
        self.advance(dt)
    }

    /// Set velocity field
    pub fn set_velocity_field(&mut self, velocity: Vec<Vector3<T>>) -> Result<()> {
        if velocity.len() != self.velocity.len() {
            return Err(cfd_core::error::Error::DimensionMismatch {
                expected: self.velocity.len(),
                actual: velocity.len(),
            });
        }
        self.velocity = velocity;
        Ok(())
    }

    /// Get volume fraction field
    pub fn get_volume_fraction(&self) -> &[T] {
        &self.alpha
    }

    /// Set volume fraction field
    pub fn set_volume_fraction(&mut self, alpha: Vec<T>) -> Result<()> {
        if alpha.len() != self.alpha.len() {
            return Err(cfd_core::error::Error::DimensionMismatch {
                expected: self.alpha.len(),
                actual: alpha.len(),
            });
        }
        self.alpha = alpha;
        Ok(())
    }

    /// Get interface normals
    pub fn get_normals(&self) -> &[Vector3<T>] {
        &self.normals
    }

    /// Get interface curvature
    pub fn get_curvature(&self) -> &[T] {
        &self.curvature
    }

    /// Copy boundary values from alpha to alpha_previous
    /// This is used to initialize the boundary conditions in the temporary buffer
    /// without copying the entire field, which provides a performance optimization.
    pub fn copy_boundaries(&mut self) {
        // Copy Z boundaries (k=0 and k=nz-1)
        // These are contiguous blocks of memory (assuming Z is slowest index)
        let plane_size = self.nx * self.ny;
        let total_size = self.alpha.len();

        // k=0 plane
        if total_size >= plane_size {
            self.alpha_previous[0..plane_size].copy_from_slice(&self.alpha[0..plane_size]);
        }

        // k=nz-1 plane
        if total_size >= plane_size {
            let start = total_size - plane_size;
            self.alpha_previous[start..total_size].copy_from_slice(&self.alpha[start..total_size]);
        }

        // Copy Y boundaries (j=0 and j=ny-1) for interior k
        if self.nz > 2 {
            for k in 1..self.nz - 1 {
                // j=0 row
                let idx_j0 = self.index(0, 0, k);
                let end_j0 = idx_j0 + self.nx;
                self.alpha_previous[idx_j0..end_j0].copy_from_slice(&self.alpha[idx_j0..end_j0]);

                // j=ny-1 row
                let idx_jend = self.index(0, self.ny - 1, k);
                let end_jend = idx_jend + self.nx;
                self.alpha_previous[idx_jend..end_jend]
                    .copy_from_slice(&self.alpha[idx_jend..end_jend]);
            }
        }

        // Copy X boundaries (i=0 and i=nx-1) for interior k, interior j
        if self.nz > 2 && self.ny > 2 {
            for k in 1..self.nz - 1 {
                for j in 1..self.ny - 1 {
                    let idx_i0 = self.index(0, j, k);
                    self.alpha_previous[idx_i0] = self.alpha[idx_i0];

                    let idx_iend = self.index(self.nx - 1, j, k);
                    self.alpha_previous[idx_iend] = self.alpha[idx_iend];
                }
            }
        }
    }

    /// Main time step
    pub fn advance(&mut self, dt: T) -> Result<()> {
        // Reconstruct interface
        self.reconstruct_interface();

        // Advect volume fraction
        let advection = AdvectionMethod::create(&self.config);
        advection.advect(self, dt)?;

        // Apply compression if enabled
        if self.config.enable_compression {
            advection.apply_compression(self, dt)?;
        }

        // Enforce physical bounds: α ∈ [0, 1]
        for a in &mut self.alpha {
            *a = scalar::max(scalar::zero(), scalar::min(scalar::one(), *a));
        }

        Ok(())
    }

    /// Reconstruct interface normals and curvature
    pub fn reconstruct_interface(&mut self) {
        let reconstruction = InterfaceReconstruction::create(&self.config);
        reconstruction.reconstruct(self);
    }

    /// Initialize the volume fraction field
    pub fn initialize(&mut self, init: Initialization<T>) {
        init.apply(self);
        self.reconstruct_interface();
    }

    /// Calculate time step from the directional VOF CFL condition.
    ///
    /// # Theorem
    /// For geometric VOF advection on an orthogonal grid, the stable explicit
    /// step that targets configured Courant number `C` is
    ///
    /// ```text
    /// dt = C / max_cells(|u_x|/dx + |u_y|/dy + |u_z|/dz).
    /// ```
    ///
    /// **Proof sketch**: `AdvectionMethod::advect` rejects states where the
    /// summed swept-volume fraction
    /// `|u_x|dt/dx + |u_y|dt/dy + |u_z|dt/dz` exceeds unity in any donor cell.
    /// Solving this inequality for `dt` with target `C <= 1` gives the
    /// reciprocal summed-rate expression. A speed norm divided by the minimum
    /// spacing is not equivalent for diagonal flow on anisotropic meshes and
    /// does not target the accepted VOF CFL invariant.
    pub fn calculate_timestep(&self) -> T {
        let mut max_advective_rate = scalar::zero();
        for vel in &self.velocity {
            let rate = scalar::abs(vel.x) / self.dx
                + scalar::abs(vel.y) / self.dy
                + scalar::abs(vel.z) / self.dz;
            if rate > max_advective_rate {
                max_advective_rate = rate;
            }
        }

        if max_advective_rate > scalar::zero() {
            <T as FloatElement>::from_f64(self.config.cfl_number) / max_advective_rate
        } else {
            <T as FloatElement>::from_f64(1e-3)
        }
    }

    /// Check mass conservation
    pub fn total_volume(&self) -> T {
        let mut total = scalar::zero();
        let cell_volume = self.dx * self.dy * self.dz;
        for &alpha in &self.alpha {
            total += alpha * cell_volume;
        }
        total
    }
}
