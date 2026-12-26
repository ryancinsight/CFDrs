//! Core k-ε turbulence model structure and solver.
//!
//! This module contains the `KEpsilonModel` struct — the primary data holder
//! and time-stepper for both the standard and realizable k-ε variants.

use super::kato_launder;
use super::realizable;
use crate::physics::turbulence::boundary_conditions::{
    TurbulenceBoundaryCondition, TurbulenceBoundaryManager,
};
use crate::physics::turbulence::constants::{
    C_MU, C1_EPSILON, C2_EPSILON, EPSILON_MIN, K_MIN, REALIZABLE_A0, SIGMA_EPSILON, SIGMA_K,
};
use crate::physics::turbulence::scalar_transport::{
    Axis, Closure, Coefficients, Grid, NodalVelocity, Rows, ScalarTransport, SubSteps, UniformAxis,
    admissible_diffusivity, check_edge, everywhere, larger, largest_velocity, within,
};
use crate::physics::turbulence::traits::TurbulenceModel;
use crate::physics::turbulence::wall_functions::{WallFunction, WallTreatment};
use aequitas::systems::si::quantities::KinematicViscosity;
use cfd_core::{
    error::{Error, Result},
    physics::constants::mathematical::numeric::TWO,
};
#[cfg(test)]
use eunomia::NumericElement;
use eunomia::RealField;
use leto::geometry::Vector2;

/// k-ε turbulence model.
///
/// Supports both the standard k-ε formulation (Launder & Spalding 1974) and the
/// Realizable k-ε variant (Shih, Zhu & Lumley 1995).
///
/// When `use_realizable` is `true`, the fixed constant C_mu = 0.09 is replaced by
/// a strain-rate-dependent formulation that prevents unphysical over-prediction of
/// turbulent viscosity in stagnation regions:
///
/// ```text
/// C_mu = 1 / (A_0 + A_s · S̃ · k / ε)
/// ```
///
/// # Reference
///
/// Shih, T.-H., Zhu, J., & Lumley, J. L. (1995). A New Reynolds Stress Algebraic
/// Equation Model. *Computers & Fluids*, 24(3), 227–238.
pub struct KEpsilonModel<T: RealField> {
    /// Grid X dimension.
    pub(crate) nx: usize,
    /// Grid Y dimension.
    pub(crate) ny: usize,
    /// Model coefficient C_μ.
    pub(crate) c_mu: T,
    /// Model coefficient C_ε1.
    pub(crate) c1_epsilon: T,
    /// Model coefficient C_ε2.
    pub(crate) c2_epsilon: T,
    /// Turbulent Prandtl number for k.
    pub(crate) sigma_k: T,
    /// Turbulent Prandtl number for ε.
    pub(crate) sigma_epsilon: T,
    /// When `true`, use the Realizable k-ε formulation (Shih et al. 1995)
    /// with a strain-rate-dependent C_mu instead of the fixed constant.
    pub(crate) use_realizable: bool,
    /// When `true`, use the Kato-Launder (1993) vorticity-strain production
    /// term P_k = ν_t · S · Ω instead of the standard P_k = ν_t · S².
    pub(crate) use_kato_launder: bool,
    transport: ScalarTransport<T, 2>,
    /// `C_μ` at the nodes of a row.
    c_mu_row: Vec<T>,
    /// Boundary condition of each side, see [`Self::set_boundaries`].
    boundaries: Vec<(String, TurbulenceBoundaryCondition<T>)>,
}

impl<T: RealField> KEpsilonModel<T> {
    /// Create a new standard k-ε model (C_mu = 0.09 fixed).
    ///
    /// # Panics
    /// Panics if `nx == 0` or `ny == 0` (see [`Self::try_new`]).
    pub fn new(nx: usize, ny: usize) -> Self {
        Self::try_new(nx, ny).unwrap_or_else(|error| {
            panic!("KEpsilonModel::new called with invalid grid: {error}");
        })
    }

    /// Create a new standard k-ε model with grid-dimension validation.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `nx == 0` or `ny == 0`.
    pub fn try_new(nx: usize, ny: usize) -> Result<Self> {
        if nx == 0 {
            return Err(Error::InvalidConfiguration(
                "KEpsilonModel::try_new: nx (number of x cells) must be at least 1".to_string(),
            ));
        }
        if ny == 0 {
            return Err(Error::InvalidConfiguration(
                "KEpsilonModel::try_new: ny (number of y cells) must be at least 1".to_string(),
            ));
        }
        Ok(Self {
            nx,
            ny,
            c_mu: T::from_f64(C_MU),
            c1_epsilon: T::from_f64(C1_EPSILON),
            c2_epsilon: T::from_f64(C2_EPSILON),
            sigma_k: T::from_f64(SIGMA_K),
            sigma_epsilon: T::from_f64(SIGMA_EPSILON),
            use_realizable: false,
            use_kato_launder: false,
            transport: ScalarTransport::new(nx),
            c_mu_row: vec![T::ZERO; nx],
            boundaries: ["west", "east", "south", "north"]
                .map(|side| {
                    let wall_treatment = WallTreatment::new(WallFunction::Standard);
                    (
                        side.to_string(),
                        TurbulenceBoundaryCondition::Wall { wall_treatment },
                    )
                })
                .into(),
        })
    }

    /// Create a new Realizable k-ε model (Shih et al. 1995).
    ///
    /// The realizable variant computes C_mu from the local strain rate,
    /// bounding it above by `1/A_0 ≈ 0.247` and reducing it in regions of
    /// strong strain to prevent unphysical turbulent viscosity.
    ///
    /// # Panics
    /// Panics if `nx == 0` or `ny == 0` (see [`Self::try_new_realizable`]).
    pub fn new_realizable(nx: usize, ny: usize) -> Self {
        Self::try_new_realizable(nx, ny).unwrap_or_else(|error| {
            panic!("KEpsilonModel::new_realizable called with invalid grid: {error}");
        })
    }

    /// Create a new Realizable k-ε model with grid-dimension validation.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `nx == 0` or `ny == 0`.
    pub fn try_new_realizable(nx: usize, ny: usize) -> Result<Self> {
        let mut model = Self::try_new(nx, ny)?;
        model.use_realizable = true;
        Ok(model)
    }

    /// Enable or disable the Realizable k-ε formulation.
    pub fn set_realizable(&mut self, enabled: bool) {
        self.use_realizable = enabled;
    }

    /// Returns whether the Realizable formulation is active.
    pub fn is_realizable(&self) -> bool {
        self.use_realizable
    }

    /// Enable or disable the Kato-Launder (1993) vorticity-strain production.
    pub fn set_kato_launder(&mut self, enabled: bool) {
        self.use_kato_launder = enabled;
    }

    /// Returns whether the Kato-Launder formulation is active.
    pub fn is_kato_launder(&self) -> bool {
        self.use_kato_launder
    }

    /// Calculate strain rate tensor magnitude |S| = √(2 S_ij S_ij).
    ///
    /// ## Theorem — Strain Rate Magnitude
    ///
    /// For the symmetric part S_ij = ½(∂u_i/∂x_j + ∂u_j/∂x_i), the
    /// Frobenius norm |S| = √(2 S_ij S_ij) is always non-negative and
    /// vanishes if and only if the flow is in rigid-body rotation.
    #[cfg(test)]
    pub(crate) fn strain_rate(&self, velocity_gradient: &[[T; 2]; 2]) -> T {
        <T as NumericElement>::sqrt(strain_rate_squared(velocity_gradient))
    }

    /// Set the boundary condition of each side of the grid.
    ///
    /// The sides are called `"west"`, `"east"`, `"south"` and `"north"`. A side that
    /// is not listed keeps the values the caller stores in `k` and `ε`. A new model
    /// has a wall with the standard wall function on all four sides.
    pub fn set_boundaries(&mut self, boundaries: Vec<(String, TurbulenceBoundaryCondition<T>)>) {
        self.boundaries = boundaries;
    }

    /// Apply the conditions of [`Self::set_boundaries`] on the grid of `manager`.
    #[cfg(test)]
    pub(crate) fn apply_boundary_conditions(
        &self,
        manager: &TurbulenceBoundaryManager<T>,
        k: &mut [T],
        epsilon: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
    ) {
        manager.apply_k_epsilon_boundaries(
            k,
            epsilon,
            velocity,
            molecular_viscosity,
            &self.boundaries,
        );
    }

    /// Divide `dt` into stable steps, with the closure of one variant of the model.
    ///
    /// `production` gives `P_k` from the velocity gradient and `ν_t`.
    fn integrate<const REALIZABLE: bool>(
        &mut self,
        [k, epsilon]: [&mut [T]; 2],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        manager: &TurbulenceBoundaryManager<T>,
        grid: &Grid<UniformAxis<T>, UniformAxis<T>>,
        production: impl Fn(&[[T; 2]; 2], T) -> T,
    ) -> Result<()> {
        let flow = NodalVelocity::new(velocity, self.nx);
        let nu = molecular_viscosity.into_base();
        let largest_c_mu = if REALIZABLE {
            T::from_f64(1.0 / REALIZABLE_A0)
        } else {
            self.c_mu
        };
        self.c_mu_row.fill(largest_c_mu);
        let mut closure = KEpsilonClosure::<_, _, _, _, REALIZABLE> {
            velocity,
            grid,
            nu,
            inverse_sigma: [self.sigma_k, self.sigma_epsilon].map(|sigma| T::ONE / sigma),
            c1: self.c1_epsilon,
            c2: self.c2_epsilon,
            c_mu: &mut self.c_mu_row,
            production,
        };
        let fastest = largest_velocity(velocity);
        let mut steps = SubSteps::try_new(dt, fastest)?;
        // σ_k ≤ σ_ε, so the k equation limits the step.
        let scale = largest_c_mu * closure.inverse_sigma[0];
        loop {
            let fields = [&*k, &*epsilon];
            let step = steps.next(
                fields,
                |dt| {
                    let limit = (admissible_diffusivity(grid, fastest, dt) - nu) / scale;
                    everywhere(fields, |[k, epsilon]| within(k * k, limit * epsilon))
                },
                || {
                    self.transport
                        .largest_rate(fields, grid, &flow, &mut closure)
                },
            )?;
            self.transport.advance(
                &mut [&mut *k, &mut *epsilon],
                grid,
                &flow,
                &step,
                [K_MIN, EPSILON_MIN].map(T::from_f64),
                &mut closure,
            )?;
            manager.apply_k_epsilon_boundaries(
                k,
                epsilon,
                velocity,
                molecular_viscosity,
                &self.boundaries,
            );
            check_edge([&*k, &*epsilon], self.nx)?;
            if steps.is_done() {
                return Ok(());
            }
        }
    }
}

/// Coefficients of the `k` and `ε` equations.
struct KEpsilonClosure<'a, T, X, Y, P, const REALIZABLE: bool> {
    velocity: &'a [Vector2<T>],
    grid: &'a Grid<X, Y>,
    nu: T,
    /// `1/σ_k` and `1/σ_ε`.
    inverse_sigma: [T; 2],
    c1: T,
    c2: T,
    /// `C_μ` at the nodes of the row. The standard model does not change it.
    c_mu: &'a mut [T],
    production: P,
}

impl<T, X, Y, P, const REALIZABLE: bool> KEpsilonClosure<'_, T, X, Y, P, REALIZABLE>
where
    T: RealField,
    X: Axis<T>,
    Y: Axis<T>,
{
    /// Set the realizable `C_μ` of row `j`. The edges of the grid take the velocity
    /// gradient of the nearest interior node.
    #[inline]
    fn set_c_mu(&mut self, j: usize, [k, epsilon]: [&[T]; 2]) {
        if REALIZABLE {
            let (nx, ny) = (self.grid.x.nodes(), self.grid.y.nodes());
            let interior = j.clamp(1, ny - 2);
            let velocity = Rows::new(self.velocity, nx, interior);
            let c_mu = &mut self.c_mu[..nx];
            for i in 1..nx - 1 {
                let gradient = velocity.velocity_gradient(self.grid, (i, interior));
                c_mu[i] = realizable::local_c_mu(&gradient, k[i], epsilon[i]);
            }
            c_mu[0] = c_mu[1];
            c_mu[nx - 1] = c_mu[nx - 2];
        }
    }
}

impl<T, X, Y, P, const REALIZABLE: bool> Closure<T, 2>
    for KEpsilonClosure<'_, T, X, Y, P, REALIZABLE>
where
    T: RealField,
    X: Axis<T>,
    Y: Axis<T>,
    P: Fn(&[[T; 2]; 2], T) -> T,
{
    fn evaluate(&mut self, j: usize, [k, epsilon]: [&[T]; 2], rows: &mut [Coefficients<T>; 2]) {
        let (nx, ny) = (self.grid.x.nodes(), self.grid.y.nodes());
        let floor = T::from_f64(EPSILON_MIN);
        let (k, epsilon) = (&k[j * nx..][..nx], &epsilon[j * nx..][..nx]);
        self.set_c_mu(j, [k, epsilon]);
        let c_mu = &self.c_mu[..nx];

        // The buffers of the sources hold ν_t and ε/k until the second loop.
        let [k_row, epsilon_row] = rows;
        let k_diffusivity = &mut k_row.diffusivity[..nx];
        let epsilon_diffusivity = &mut epsilon_row.diffusivity[..nx];
        let (k_source, k_sink) = (&mut k_row.source[..nx], &mut k_row.sink[..nx]);
        for i in 0..nx {
            // One division for ν_t = C_μ k²/ε and ε/k
            let (safe_k, safe_epsilon) = (larger(floor, k[i]), larger(floor, epsilon[i]));
            let inverse = T::ONE / (safe_k * safe_epsilon);
            let nu_t = c_mu[i] * k[i] * k[i] * (safe_k * inverse);
            k_diffusivity[i] = self.nu + nu_t * self.inverse_sigma[0];
            epsilon_diffusivity[i] = self.nu + nu_t * self.inverse_sigma[1];
            k_source[i] = nu_t;
            k_sink[i] = epsilon[i] * (safe_epsilon * inverse);
        }
        if j == 0 || j + 1 == ny {
            return;
        }

        let velocity = Rows::new(self.velocity, nx, j);
        let epsilon_source = &mut epsilon_row.source[..nx];
        let epsilon_sink = &mut epsilon_row.sink[..nx];
        for i in 1..nx - 1 {
            // The sinks are ε = (ε/k) k in the k equation, and in the ε equation
            // C_ε2 ε²/k, linearised about the present ε.
            let frequency = k_sink[i];
            let gradient = velocity.velocity_gradient(self.grid, (i, j));
            let production = (self.production)(&gradient, k_source[i]);
            let decay = self.c2 * frequency;
            k_source[i] = production;
            epsilon_source[i] = self.c1 * frequency * production + decay * epsilon[i];
            epsilon_sink[i] = decay + decay;
        }
    }

    fn limiting_diffusivity(
        &mut self,
        j: usize,
        [k, epsilon]: [&[T]; 2],
        row: &mut Coefficients<T>,
    ) {
        let nx = self.grid.x.nodes();
        let floor = T::from_f64(EPSILON_MIN);
        let (k, epsilon) = (&k[j * nx..][..nx], &epsilon[j * nx..][..nx]);
        self.set_c_mu(j, [k, epsilon]);
        let (c_mu, diffusivity) = (&self.c_mu[..nx], &mut row.diffusivity[..nx]);
        for i in 0..nx {
            let nu_t = c_mu[i] * k[i] * k[i] / larger(floor, epsilon[i]);
            diffusivity[i] = self.nu + nu_t * self.inverse_sigma[0];
        }
    }
}

/// `|S|² = 2 S_ij S_ij`.
#[inline]
fn strain_rate_squared<T: RealField>(gradient: &[[T; 2]; 2]) -> T {
    let two = T::from_f64(TWO);
    let shear = gradient[0][1] + gradient[1][0];
    two * (gradient[0][0] * gradient[0][0] + gradient[1][1] * gradient[1][1]) + shear * shear
}

impl<T: RealField> TurbulenceModel<T> for KEpsilonModel<T> {
    fn turbulent_viscosity(
        &self,
        k: T,
        epsilon: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> KinematicViscosity<T> {
        let eps_min = T::from_f64(EPSILON_MIN);
        KinematicViscosity::from_base(self.c_mu * k * k / epsilon.max_scalar(eps_min))
    }

    fn production_term(
        &self,
        velocity_gradient: &[[T; 2]; 2],
        turbulent_viscosity: KinematicViscosity<T>,
        _turbulence_variable: T,
        _wall_distance: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> T {
        // P_k = ν_t · |S|² with |S|² = 2·S_ij·S_ij
        // Reference: Launder & Spalding (1974), Eq. (2.5)
        turbulent_viscosity.into_base() * strain_rate_squared(velocity_gradient)
    }

    fn dissipation_term(&self, _k: T, epsilon: T) -> T {
        epsilon
    }

    /// Advance `k` and `ε` by `dt`.
    ///
    /// ```text
    /// ∂k/∂t + U·∇k = P_k − ε + ∇·[(ν + ν_t/σ_k) ∇k]
    /// ∂ε/∂t + U·∇ε = (C_ε1 P_k − C_ε2 ε) ε/k + ∇·[(ν + ν_t/σ_ε) ∇ε]
    /// ```
    ///
    /// An interval longer than the stability limit is divided into equal sub-steps.
    ///
    /// # Errors
    /// As for [`TurbulenceModel::update`].
    fn update(
        &mut self,
        k: &mut [T],
        epsilon: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        // A spacing that is not positive and finite leaves the fields as they are.
        let manager = TurbulenceBoundaryManager::try_new(self.nx, self.ny, dx, dy)?;
        let grid = Grid {
            x: UniformAxis::try_new(self.nx, dx)?,
            y: UniformAxis::try_new(self.ny, dy)?,
        };
        let boussinesq = |gradient: &[[T; 2]; 2], nu_t: T| nu_t * strain_rate_squared(gradient);
        let kato_launder = kato_launder::kato_launder_production::<T>;
        let fields = [k, epsilon];
        let nu = molecular_viscosity;
        match (self.use_realizable, self.use_kato_launder) {
            (false, false) => {
                self.integrate::<false>(fields, velocity, nu, dt, &manager, &grid, boussinesq)
            }
            (false, true) => {
                self.integrate::<false>(fields, velocity, nu, dt, &manager, &grid, kato_launder)
            }
            (true, false) => {
                self.integrate::<true>(fields, velocity, nu, dt, &manager, &grid, boussinesq)
            }
            (true, true) => {
                self.integrate::<true>(fields, velocity, nu, dt, &manager, &grid, kato_launder)
            }
        }
    }

    fn name(&self) -> &'static str {
        "k-epsilon"
    }

    fn is_valid_for_reynolds(&self, reynolds: T) -> bool {
        reynolds > T::from_f64(1e4)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::turbulence::scalar_transport::tests::{
        assert_diffusivity_is_bounded, random_field,
    };

    fn bounded_diffusivity<const REALIZABLE: bool>() {
        let (nx, ny) = (17, 13);
        let velocity: Vec<_> = random_field(1, nx * ny, [-2.0, 1.0])
            .into_iter()
            .zip(random_field(2, nx * ny, [-2.0, 1.0]))
            .map(|(u, v)| Vector2::new(u, -v))
            .collect();
        let grid = Grid {
            x: UniformAxis::try_new(nx, 0.1).expect("valid axis"),
            y: UniformAxis::try_new(ny, 0.02).expect("valid axis"),
        };
        for seed in 10..30 {
            // ν from far above to far below ν_t
            let k = random_field(seed, nx * ny, [-6.0, 1.0]);
            let epsilon = random_field(seed + 100, nx * ny, [-6.0, 3.0]);
            let mut closure = KEpsilonClosure::<_, _, _, _, REALIZABLE> {
                velocity: &velocity,
                grid: &grid,
                nu: 1e-4,
                inverse_sigma: [1.0 / SIGMA_K, 1.0 / SIGMA_EPSILON],
                c1: C1_EPSILON,
                c2: C2_EPSILON,
                c_mu: &mut vec![C_MU; nx],
                production: |gradient: &[[f64; 2]; 2], nu_t: f64| {
                    nu_t * strain_rate_squared(gradient)
                },
            };
            assert_diffusivity_is_bounded(&mut closure, [&k, &epsilon], [nx, ny]);
        }
    }

    #[test]
    fn step_limit_uses_a_bound_of_the_diffusivity() {
        bounded_diffusivity::<false>();
        bounded_diffusivity::<true>();
    }

    /// **Positive**: `try_new` accepts valid grid dimensions.
    #[test]
    fn k_epsilon_try_new_accepts_valid_grid() {
        let model = KEpsilonModel::<f64>::try_new(8, 12).expect("valid grid must succeed");
        assert_eq!(model.nx, 8);
        assert_eq!(model.ny, 12);
        assert!(!model.use_realizable);
    }

    /// **Positive**: `try_new_realizable` accepts valid grid dimensions
    /// and enables the realizable flag.
    #[test]
    fn k_epsilon_try_new_realizable_accepts_valid_grid() {
        let model =
            KEpsilonModel::<f64>::try_new_realizable(8, 12).expect("valid grid must succeed");
        assert!(model.use_realizable);
    }

    /// **Adversarial**: zero `nx` is rejected.
    #[test]
    fn k_epsilon_try_new_rejects_zero_nx() {
        match KEpsilonModel::<f64>::try_new(0, 10) {
            Err(e) => assert!(e.to_string().contains("nx"), "error must mention nx: {e}"),
            Ok(_) => panic!("zero nx must be rejected"),
        }
    }

    /// **Adversarial**: zero `ny` is rejected.
    #[test]
    fn k_epsilon_try_new_rejects_zero_ny() {
        match KEpsilonModel::<f64>::try_new(10, 0) {
            Err(e) => assert!(e.to_string().contains("ny"), "error must mention ny: {e}"),
            Ok(_) => panic!("zero ny must be rejected"),
        }
    }

    /// **Boundary**: `new` panics on zero dims (thin wrapper contract).
    #[test]
    #[should_panic(expected = "nx")]
    fn k_epsilon_new_panics_on_zero_nx() {
        let _ = KEpsilonModel::<f64>::new(0, 10);
    }

    /// **Boundary**: `new_realizable` panics on zero dims (thin wrapper contract).
    #[test]
    #[should_panic(expected = "ny")]
    fn k_epsilon_new_realizable_panics_on_zero_ny() {
        let _ = KEpsilonModel::<f64>::new_realizable(10, 0);
    }
}
