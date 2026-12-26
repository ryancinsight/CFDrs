use crate::grid::array2d::Array2D;
use crate::scalar;
use crate::solvers::ns_fvm::boundary::BloodModel;
use crate::solvers::ns_fvm::config::SIMPLEConfig;
use crate::solvers::ns_fvm::field::FlowField2D;
use crate::solvers::ns_fvm::grid::StaggeredGrid2D;
use crate::solvers::ns_fvm::solver::turbulence::TurbulenceCoupling;
use cfd_core::CfdScalar;
use eunomia::FloatElement;

#[derive(Clone, Copy)]
pub(super) enum InletProfile {
    Uniform,
    Parabolic,
}

/// Pressure-correction treatment of the normal velocity on a face shared by
/// a fluid cell and a masked (solid) cell.
#[derive(Clone, Copy, Default)]
pub(super) enum MaskedFaceTreatment {
    /// The face velocity receives the pressure correction like a fluid face.
    #[default]
    PressureCorrected,
    /// The face is a no-penetration wall: its normal velocity is never
    /// corrected, so the pressure field cannot drive flow through the solid.
    NoPenetration,
}

impl MaskedFaceTreatment {
    /// Whether the interior face between two cells with the given fluid flags
    /// is excluded from the velocity correction.
    ///
    /// A face between two solid cells is never corrected. Under
    /// [`Self::NoPenetration`] a fluid-solid face is a wall and is excluded as
    /// well, so only faces shared by two fluid cells are corrected.
    pub(super) const fn skips_correction(self, fluid_a: bool, fluid_b: bool) -> bool {
        match self {
            Self::PressureCorrected => !fluid_a && !fluid_b,
            Self::NoPenetration => !fluid_a || !fluid_b,
        }
    }
}

/// 2D Navier-Stokes FVM solver with SIMPLE pressure-velocity coupling.
///
/// Used as the numerical engine by geometry-specific pass-through solvers
/// (bifurcation, Venturi, serpentine, etc.).
pub struct NavierStokesSolver2D<T: CfdScalar + Copy + FloatElement> {
    /// Computational grid
    pub grid: StaggeredGrid2D<T>,
    /// Flow field (u, v, p, μ, γ̇)
    pub field: FlowField2D<T>,
    /// Blood rheology model
    pub blood: BloodModel<T>,
    /// Fluid density [kg/m³]
    pub density: T,
    /// SIMPLE configuration
    pub config: SIMPLEConfig<T>,
    /// Central coefficient storage for u-momentum
    pub(super) a_p_u: Array2D<T>,
    /// Central coefficient storage for v-momentum
    pub(super) a_p_v: Array2D<T>,
    /// Snapshot of the staggered u field reused across momentum sweeps.
    pub(super) u_old_workspace: Array2D<T>,
    /// Snapshot of the staggered v field reused across momentum sweeps.
    pub(super) v_old_workspace: Array2D<T>,
    /// Pressure Poisson coefficient workspace for east-west face diffusion.
    pub(super) pressure_poisson_d_u: Array2D<T>,
    /// Pressure Poisson coefficient workspace for north-south face diffusion.
    pub(super) pressure_poisson_d_v: Array2D<T>,
    /// Pressure correction workspace reused across SIMPLE iterations.
    pub(super) pressure_poisson_p_prime: Array2D<T>,
    /// Pressure correction right-hand-side workspace reused across SIMPLE iterations.
    pub(super) pressure_poisson_rhs: Array2D<T>,
    /// East pressure-correction coefficient workspace reused across SOR sweeps.
    pub(super) pressure_poisson_a_e: Array2D<T>,
    /// West pressure-correction coefficient workspace reused across SOR sweeps.
    pub(super) pressure_poisson_a_w: Array2D<T>,
    /// North pressure-correction coefficient workspace reused across SOR sweeps.
    pub(super) pressure_poisson_a_n: Array2D<T>,
    /// South pressure-correction coefficient workspace reused across SOR sweeps.
    pub(super) pressure_poisson_a_s: Array2D<T>,
    /// Diagonal pressure-correction coefficient workspace reused across SOR sweeps.
    pub(super) pressure_poisson_a_p: Array2D<T>,
    /// Inlet profile selected by the geometry-specific solve wrapper.
    pub(super) inlet_profile: InletProfile,
    /// Pressure-correction treatment of faces touching masked cells.
    pub(super) masked_face_treatment: MaskedFaceTreatment,
    /// Normalized parabolic inlet values reused across SIMPLE iterations.
    pub(super) parabolic_inlet: Vec<T>,
    /// Optional k-omega SST turbulence model.  When Some, the solver
    /// computes turbulent viscosity nu_t each iteration and adds it to
    /// the molecular viscosity in the momentum equation diffusion terms.
    pub(super) turbulence: Option<TurbulenceCoupling<T>>,
}

impl<T: CfdScalar + Copy + FloatElement> NavierStokesSolver2D<T> {
    /// Create a new solver.
    ///
    /// # Panics
    ///
    /// Panics if grid geometry is invalid.
    pub fn new(
        grid: StaggeredGrid2D<T>,
        blood: BloodModel<T>,
        density: T,
        config: SIMPLEConfig<T>,
    ) -> Self {
        grid.validate_geometry().expect("invalid SIMPLE grid");
        let field = FlowField2D::<T>::new(grid.nx, grid.ny);
        let one: T = scalar::one();
        let zero: T = scalar::zero();
        let a_p_u = Array2D::new(grid.nx + 1, grid.ny, one);
        let a_p_v = Array2D::new(grid.nx, grid.ny + 1, one);
        let u_old_workspace = Array2D::new(grid.nx + 1, grid.ny, zero);
        let v_old_workspace = Array2D::new(grid.nx, grid.ny + 1, zero);
        let pressure_poisson_d_u = Array2D::new(grid.nx + 1, grid.ny, zero);
        let pressure_poisson_d_v = Array2D::new(grid.nx, grid.ny + 1, zero);
        let pressure_poisson_p_prime = Array2D::new(grid.nx, grid.ny, zero);
        let pressure_poisson_rhs = Array2D::new(grid.nx, grid.ny, zero);
        let pressure_poisson_a_e = Array2D::new(grid.nx, grid.ny, zero);
        let pressure_poisson_a_w = Array2D::new(grid.nx, grid.ny, zero);
        let pressure_poisson_a_n = Array2D::new(grid.nx, grid.ny, zero);
        let pressure_poisson_a_s = Array2D::new(grid.nx, grid.ny, zero);
        let pressure_poisson_a_p = Array2D::new(grid.nx, grid.ny, zero);
        Self {
            grid,
            field,
            blood,
            density,
            config,
            a_p_u,
            a_p_v,
            u_old_workspace,
            v_old_workspace,
            pressure_poisson_d_u,
            pressure_poisson_d_v,
            pressure_poisson_p_prime,
            pressure_poisson_rhs,
            pressure_poisson_a_e,
            pressure_poisson_a_w,
            pressure_poisson_a_n,
            pressure_poisson_a_s,
            pressure_poisson_a_p,
            inlet_profile: InletProfile::Uniform,
            masked_face_treatment: MaskedFaceTreatment::default(),
            parabolic_inlet: Vec::new(),
            turbulence: None,
        }
    }

    /// Treat every fluid-solid face as a no-penetration wall in the pressure
    /// correction.
    pub(crate) fn enforce_no_penetration_at_masked_faces(&mut self) {
        self.masked_face_treatment = MaskedFaceTreatment::NoPenetration;
    }

    /// Enable k-omega SST turbulence modeling for high-Re flows.
    ///
    /// Each iteration of the solver then advances `k` and `ω` by one sweep and adds the
    /// eddy viscosity `ν_t` to the molecular viscosity in the momentum equation. The
    /// solve is converged when the turbulence fields are as well. This is needed for
    /// venturi throat flows at Re > 2000 where the laminar assumption breaks down.
    ///
    /// The model integrates to the wall and has no wall functions, so several cells should
    /// lie below `y⁺ = 5`. In a channel at a bulk Reynolds number of 1.2e4, the friction
    /// coefficient is 7% below Dean's correlation with 48 rows and the first cell centre at
    /// `y⁺ = 0.7`, 4% with 96 rows and 0.4, and 2% with 128 rows and 0.06. The inlet has a
    /// turbulence intensity of 1% and a length scale of 7% of the channel height.
    ///
    /// # Panics
    ///
    /// Panics if the grid geometry is invalid.
    pub fn enable_turbulence(&mut self) {
        let coupling = TurbulenceCoupling::try_new(&self.grid);
        self.turbulence = Some(coupling.expect("invalid SIMPLE grid"));
    }

    /// Initialise viscosity field from the blood model's apparent viscosity at
    /// the reference shear rate.  Using μ_∞ (high-shear limit) here would
    /// under-estimate viscosity by ~30 %, making the initial velocity field too
    /// fast and slowing SIMPLE convergence for non-Newtonian blood.
    pub fn initialize_viscosity(&mut self) {
        let mu_init = match &self.blood {
            BloodModel::Casson(m) => m.apparent_viscosity(m.reference_shear_rate.into_base()),
            BloodModel::CarreauYasuda(m) => {
                m.apparent_viscosity(m.reference_shear_rate.into_base())
            }
            BloodModel::Newtonian(mu) => *mu,
        };
        for i in 0..self.grid.nx {
            for j in 0..self.grid.ny {
                self.field.mu[(i, j)] = mu_init;
            }
        }
    }
}
