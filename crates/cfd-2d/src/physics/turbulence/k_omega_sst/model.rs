//! k-ω SST model struct and `TurbulenceModel` trait implementation.
//!
//! # Turbulent Viscosity (Bradshaw Assumption)
//!
//! The SST eddy viscosity is computed with a limiter to ensure the
//! Bradshaw assumption holds in the logarithmic layer:
//!
//! ```text
//! ν_t = a₁ k / max(a₁ ω, S F₂)
//! ```
//!
//! This bounds `τ / ρk ≤ a₁` in the logarithmic and wake regions,
//! preventing overshoot of the Reynolds shear stress.
//!
//! # References
//! - Menter, F.R. (1994). AIAA Journal, 32(8), 1598-1605.
//! - Menter, F.R., Kuntz, M. & Langtry, R. (2003). Turbulence,
//!   Heat and Mass Transfer 4:625-632.

use super::blending::{blend_coefficient, blending_arguments, switch};
use super::limiter::limit_production;
use super::wall::wall_specific_dissipation;
use crate::physics::turbulence::constants::{
    K_MIN, OMEGA_MIN, SST_ALPHA_1, SST_BETA_1, SST_BETA_2, SST_BETA_STAR, SST_GAMMA_1, SST_GAMMA_2,
    SST_SIGMA_K1, SST_SIGMA_K2, SST_SIGMA_OMEGA1, SST_SIGMA_OMEGA2,
};
use crate::physics::turbulence::scalar_transport::{
    Axis, Closure, Coefficients, FaceVelocity, Grid, LocalStep, NodalVelocity, Rows,
    ScalarTransport, SubSteps, UniformAxis, admissible_diffusivity, check_edge, everywhere, larger,
    largest_velocity, within,
};
use crate::physics::turbulence::traits::TurbulenceModel;
use aequitas::systems::si::quantities::KinematicViscosity;
use cfd_core::error::{Error, Result};
use eunomia::{NumericElement, RealField};
use leto::geometry::Vector2;

/// k-ω SST (Shear Stress Transport) turbulence model.
///
/// Combines the robust near-wall k-ω model with the freestream-independent
/// k-ε model through blending functions F1 and F2 (Menter 1994). The constants
/// and limiters are those of the 2003 version (Menter, Kuntz & Langtry 2003).
///
/// # Geometry
///
/// The grid is a plane channel: the rows `j = 0` and `j = ny − 1` lie on walls,
/// and the wall distance is the distance to the nearer of them. The columns
/// `i = 0` and `i = nx − 1` are left to the caller.
pub struct KOmegaSSTModel<T: RealField> {
    /// Grid x-dimension.
    nx: usize,
    /// Grid y-dimension.
    ny: usize,
    /// Blending function F2 values (flat, `nx * ny`).
    f2: Vec<T>,
    transport: ScalarTransport<T, 2>,
}

/// `|S|² = 2 S_ij S_ij`.
#[inline]
fn strain_rate_squared<T: RealField>(gradient: &[[T; 2]; 2]) -> T {
    let two = T::from_f64(2.0);
    let shear = gradient[0][1] + gradient[1][0];
    two * (gradient[0][0] * gradient[0][0] + gradient[1][1] * gradient[1][1]) + shear * shear
}

/// `k/ν_t = max(ω, S F₂/a₁)`, the inverse time scale of the limited viscosity.
#[inline]
fn inverse_time_scale<T: RealField>(omega: T, strain_rate_magnitude: T, f2: T) -> T {
    let limited = strain_rate_magnitude * f2 * T::from_f64(1.0 / SST_ALPHA_1);
    larger(T::from_f64(OMEGA_MIN), larger(limited, omega))
}

impl<T: RealField> KOmegaSSTModel<T> {
    /// Create a new k-ω SST model for a grid of dimension `nx × ny`.
    ///
    /// # Panics
    /// Panics if `nx == 0` or `ny == 0` (see [`Self::try_new`]).
    #[must_use]
    pub fn new(nx: usize, ny: usize) -> Self {
        Self::try_new(nx, ny).unwrap_or_else(|error| {
            panic!("KOmegaSSTModel::new called with invalid grid: {error}");
        })
    }

    /// Create a new k-ω SST model with grid-dimension validation.
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if `nx == 0` or `ny == 0`.
    pub fn try_new(nx: usize, ny: usize) -> Result<Self> {
        if nx == 0 {
            return Err(Error::InvalidConfiguration(
                "KOmegaSSTModel::try_new: nx (number of x cells) must be at least 1".to_string(),
            ));
        }
        if ny == 0 {
            return Err(Error::InvalidConfiguration(
                "KOmegaSSTModel::try_new: ny (number of y cells) must be at least 1".to_string(),
            ));
        }
        let size = nx * ny;
        Ok(Self {
            nx,
            ny,
            f2: vec![T::ZERO; size],
            transport: ScalarTransport::new(nx),
        })
    }

    /// Limited eddy viscosity `ν_t = a₁k / max(a₁ω, S F₂)` at node `(i, j)`.
    ///
    /// This is the viscosity for the momentum equation. `F₂` is that of the last
    /// [`TurbulenceModel::update`]; before the first one it is zero and the limiter
    /// is inactive. The strain rate uses central differences, one-sided on the edge
    /// of the grid.
    ///
    /// # Arguments
    /// * `k`, `omega`, `velocity` - Fields, `j * nx + i`
    /// * `i`, `j` - Node
    /// * `dx`, `dy` - Grid spacing
    pub fn eddy_viscosity_at(
        &self,
        k: &[T],
        omega: &[T],
        velocity: &[Vector2<T>],
        i: usize,
        j: usize,
        dx: T,
        dy: T,
    ) -> KinematicViscosity<T> {
        let node = |i: usize, j: usize| j * self.nx + i;
        let (west, east) = (i.saturating_sub(1), (i + 1).min(self.nx - 1));
        let (south, north) = (j.saturating_sub(1), (j + 1).min(self.ny - 1));
        let slope = |from: usize, to: usize, component: usize, steps: usize, spacing: T| {
            if steps == 0 {
                T::ZERO
            } else {
                (velocity[to][component] - velocity[from][component])
                    / (T::from_f64(steps as f64) * spacing)
            }
        };
        let gradient = [0, 1].map(|component| {
            [
                slope(node(west, j), node(east, j), component, east - west, dx),
                slope(node(i, south), node(i, north), component, north - south, dy),
            ]
        });
        let strain_rate = <T as NumericElement>::sqrt(strain_rate_squared(&gradient));
        let idx = node(i, j);
        KinematicViscosity::from_base(
            k[idx] / inverse_time_scale(omega[idx], strain_rate, self.f2[idx]),
        )
    }

    /// One sweep towards the steady solution, with the largest stable step at each node.
    ///
    /// The rows `j = 0` and `j = ny − 1` of the grid are walls. The columns `i = 0` and
    /// `i = nx − 1` keep their values, and so does an interior node inside a wall. Returns
    /// the larger of the relative changes `Σ|φ' − φ| / Σ|φ'|` of the two fields.
    ///
    /// # Arguments
    /// * `k`, `omega`, `velocity` - Fields at the nodes, `j * nx + i`
    /// * `flow` - Velocity at the faces
    /// * `nu` - Molecular viscosity at a node index
    /// * `inverse_wall_distance` - Inverse distance of a node index from the nearest wall,
    ///   infinite in a wall
    ///
    /// # Errors
    /// Returns an error if the fields or the velocity are not finite.
    pub(crate) fn relax<X: Axis<T>, Y: Axis<T>>(
        &mut self,
        k: &mut [T],
        omega: &mut [T],
        velocity: &[Vector2<T>],
        flow: &impl FaceVelocity<T>,
        grid: &Grid<X, Y>,
        nu: impl Fn(usize) -> T,
        inverse_wall_distance: impl Fn(usize) -> T,
    ) -> Result<T> {
        let nx = self.nx;
        let mut closure = SstClosure {
            f2: &mut self.f2,
            velocity,
            grid,
            nu: &nu,
            inverse_wall_distance: |i, j| inverse_wall_distance(j * nx + i),
        };
        let change = self.transport.advance(
            &mut [&mut *k, &mut *omega],
            grid,
            flow,
            &LocalStep,
            [K_MIN, OMEGA_MIN].map(T::from_f64),
            &mut closure,
        )?;
        self.apply_boundary_conditions(k, omega, grid, &nu)?;
        Ok(change)
    }

    /// Limited eddy viscosity `ν_t` at the interior nodes of a row, for `i = 1, 2, …`.
    ///
    /// `F₂` is that of the last step.
    pub(crate) fn eddy_viscosity_row<X: Axis<T>, Y: Axis<T>>(
        &self,
        k: &[T],
        omega: &[T],
        velocity: &[Vector2<T>],
        grid: &Grid<X, Y>,
        j: usize,
    ) -> impl Iterator<Item = T> {
        let first = j * self.nx;
        let velocity = Rows::new(velocity, self.nx, j);
        (1..self.nx - 1).map(move |i| {
            let node = first + i;
            let strain_sq = strain_rate_squared(&velocity.velocity_gradient(grid, (i, j)));
            let strain_rate = <T as NumericElement>::sqrt(strain_sq);
            k[node] / inverse_time_scale(omega[node], strain_rate, self.f2[node])
        })
    }

    /// Apply positivity to the edge columns, and `k = 0` and Menter's ω to the two walls.
    /// The kernel keeps the interior positive.
    ///
    /// # Errors
    /// Returns an error if a value is not finite.
    fn apply_boundary_conditions<X: Axis<T>, Y: Axis<T>>(
        &self,
        k: &mut [T],
        omega: &mut [T],
        grid: &Grid<X, Y>,
        nu: &impl Fn(usize) -> T,
    ) -> Result<()> {
        let k_min = T::from_f64(K_MIN);
        let omega_min = T::from_f64(OMEGA_MIN);

        for j in 0..self.ny {
            for node in [j * self.nx, (j + 1) * self.nx - 1] {
                k[node] = k[node].max_scalar(k_min);
                omega[node] = omega[node].max_scalar(omega_min);
            }
        }
        for (row, first_face) in [(0, 0), (self.ny - 1, self.ny.saturating_sub(2))] {
            let distance = T::ONE / grid.y.face(first_face).inverse_distance;
            for node in row * self.nx..(row + 1) * self.nx {
                k[node] = T::ZERO;
                omega[node] =
                    wall_specific_dissipation(KinematicViscosity::from_base(nu(node)), distance);
            }
        }
        check_edge([k, omega], self.nx)
    }
}

/// Coefficients of the `k` and `ω` equations.
struct SstClosure<'a, T, X, Y, Nu, D> {
    /// `F₂` of every node, for the eddy viscosity of the momentum equation.
    f2: &'a mut [T],
    velocity: &'a [Vector2<T>],
    grid: &'a Grid<X, Y>,
    /// Molecular viscosity at a node index.
    nu: Nu,
    /// Inverse distance of node `(i, j)` from the nearest wall. Not finite in a wall.
    inverse_wall_distance: D,
}

/// `ν + σ_k ν_t` and `ν + σ_ω ν_t`.
#[inline]
fn diffusivities<T: RealField>(nu_t: T, nu: T, f1: T) -> [T; 2] {
    [
        nu + nu_t * blend_coefficient(SST_SIGMA_K1, SST_SIGMA_K2, f1),
        nu + nu_t * blend_coefficient(SST_SIGMA_OMEGA1, SST_SIGMA_OMEGA2, f1),
    ]
}

impl<T, X, Y, Nu, D> SstClosure<'_, T, X, Y, Nu, D>
where
    T: RealField,
    X: Axis<T>,
    Y: Axis<T>,
    Nu: Fn(usize) -> T,
    D: Fn(usize, usize) -> T,
{
    /// Diffusivities at a node on the edge of the grid.
    ///
    /// `F₂` does not depend on the cross-diffusion, whose stencil does not fit there.
    /// `F₁` and the strain rate are those of the nearest interior node, which is an
    /// `O(Δx)` change of the diffusivity at one face.
    #[inline]
    fn edge(
        &mut self,
        (i, j): (usize, usize),
        [k, omega]: [&[T]; 2],
        strain_rate: T,
        f1: T,
    ) -> [T; 2] {
        let node = j * self.grid.x.nodes() + i;
        let nu = (self.nu)(node);
        let inverse_omega = T::ONE / larger(T::from_f64(OMEGA_MIN), omega[node]);
        let inverse_distance = (self.inverse_wall_distance)(i, j);
        let [_, x2] = blending_arguments(k[node], inverse_omega, inverse_distance, nu, T::ZERO);
        let f2 = switch(x2);
        self.f2[node] = f2;
        let nu_t = k[node] / inverse_time_scale(omega[node], strain_rate, f2);
        diffusivities(nu_t, nu, f1)
    }
}

impl<T, X, Y, Nu, D> Closure<T, 2> for SstClosure<'_, T, X, Y, Nu, D>
where
    T: RealField,
    X: Axis<T>,
    Y: Axis<T>,
    Nu: Fn(usize) -> T,
    D: Fn(usize, usize) -> T,
{
    /// `ν + k/ω`. The limiter of `ν_t` and `σ_k ≤ 1` lower it, at the cost of the strain
    /// rate and the blending functions.
    fn limiting_diffusivity(&mut self, j: usize, [k, omega]: [&[T]; 2], row: &mut Coefficients<T>) {
        let nx = self.grid.x.nodes();
        let omega_min = T::from_f64(OMEGA_MIN);
        let (k, omega) = (&k[j * nx..][..nx], &omega[j * nx..][..nx]);
        let diffusivity = &mut row.diffusivity[..nx];
        for i in 0..nx {
            diffusivity[i] = (self.nu)(j * nx + i) + k[i] / larger(omega_min, omega[i]);
        }
    }

    fn evaluate(&mut self, j: usize, fields: [&[T]; 2], rows: &mut [Coefficients<T>; 2]) {
        let (nx, ny) = (self.grid.x.nodes(), self.grid.y.nodes());
        let [k_row, omega_row] = rows;
        if j == 0 || j + 1 == ny {
            // Next to a wall F₁ = 1, and ν_t ≈ 0.
            for i in 0..nx {
                [k_row.diffusivity[i], omega_row.diffusivity[i]] =
                    self.edge((i, j), fields, T::ZERO, T::ONE);
            }
            return;
        }

        let first = j * nx;
        let omega_min = T::from_f64(OMEGA_MIN);
        let velocity = Rows::new(self.velocity, nx, j);
        let [k, omega] = fields.map(|field| Rows::new(field, nx, j));
        let k_diffusivity = &mut k_row.diffusivity[..nx];
        let (k_source, k_sink) = (&mut k_row.source[..nx], &mut k_row.sink[..nx]);
        let omega_diffusivity = &mut omega_row.diffusivity[..nx];
        let (omega_source, omega_sink) = (&mut omega_row.source[..nx], &mut omega_row.sink[..nx]);

        // Three loops, because the first and the last one compile to vector instructions.
        // The buffers of the row carry the intermediate values between them.
        //
        // 1. Strain rate, cross-diffusion and the arguments of the blending functions
        let two_sigma_omega2 = T::from_f64(2.0 * SST_SIGMA_OMEGA2);
        for i in 1..nx - 1 {
            let strain_sq = strain_rate_squared(&velocity.velocity_gradient(self.grid, (i, j)));
            let k_gradient = k.gradient(self.grid, (i, j), |&k| k);
            let omega_gradient = omega.gradient(self.grid, (i, j), |&omega| omega);
            let inverse_omega = T::ONE / larger(omega_min, omega.here[i]);
            // Cross-diffusion keeps its sign; only F₁ applies a floor to it.
            let cross_diffusion = two_sigma_omega2
                * (k_gradient[0] * omega_gradient[0] + k_gradient[1] * omega_gradient[1])
                * inverse_omega;
            let [x1, x2] = blending_arguments(
                k.here[i],
                inverse_omega,
                (self.inverse_wall_distance)(i, j),
                (self.nu)(first + i),
                cross_diffusion,
            );
            k_source[i] = strain_sq;
            omega_source[i] = cross_diffusion;
            k_sink[i] = x1;
            omega_sink[i] = x2;
        }

        // 2. Blending functions F₁ and F₂
        let f2 = &mut self.f2[first..][..nx];
        for i in 1..nx - 1 {
            k_sink[i] = switch(k_sink[i]);
            f2[i] = switch(omega_sink[i]);
        }

        for (side, next) in [(0, 1), (nx - 1, nx - 2)] {
            let strain_rate = <T as NumericElement>::sqrt(k_source[next]);
            [k_diffusivity[side], omega_diffusivity[side]] =
                self.edge((side, j), fields, strain_rate, k_sink[next]);
        }

        // 3. Coefficients
        let f2 = &self.f2[first..][..nx];
        let beta_star = T::from_f64(SST_BETA_STAR);
        for i in 1..nx - 1 {
            let (strain_sq, cross_diffusion, f1) = (k_source[i], omega_source[i], k_sink[i]);
            let (k, omega) = (k.here[i], larger(omega_min, omega.here[i]));
            let nu = (self.nu)(first + i);
            let strain_rate = <T as NumericElement>::sqrt(strain_sq);
            let k_over_nu_t = inverse_time_scale(omega, strain_rate, f2[i]);
            let nu_t = k / k_over_nu_t;
            [k_diffusivity[i], omega_diffusivity[i]] = diffusivities(nu_t, nu, f1);

            // Limited production per unit eddy viscosity, P̃/ν_t. It is finite where k
            // and ν_t vanish.
            let production_rate = limit_production(strain_sq, k_over_nu_t, omega, beta_star);
            k_source[i] = nu_t * production_rate;
            k_sink[i] = beta_star * omega;

            // The sink βω² is linearised about the present ω, βω² ≈ 2βω·ω' − βω², and a
            // negative cross-diffusion is a sink proportional to ω'.
            let beta_omega = blend_coefficient(SST_BETA_1, SST_BETA_2, f1) * omega;
            let gamma = blend_coefficient(SST_GAMMA_1, SST_GAMMA_2, f1);
            let cross_diffusion = (T::ONE - f1) * cross_diffusion;
            omega_source[i] =
                gamma * production_rate + beta_omega * omega + larger(cross_diffusion, T::ZERO);
            omega_sink[i] = beta_omega + beta_omega + larger(-cross_diffusion, T::ZERO) / omega;
        }

        // The model holds the values inside a wall.
        for i in 1..nx - 1 {
            if !<T as NumericElement>::is_finite((self.inverse_wall_distance)(i, j)) {
                let nu = (self.nu)(first + i);
                k_row.hold(i, k.here[i], nu);
                omega_row.hold(i, larger(omega_min, omega.here[i]), nu);
            }
        }
    }
}

impl<T: RealField> TurbulenceModel<T> for KOmegaSSTModel<T> {
    /// `ν_t = k/ω`, the SST viscosity where its limiter is inactive.
    fn turbulent_viscosity(
        &self,
        k: T,
        omega: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> KinematicViscosity<T> {
        KinematicViscosity::from_base(k / omega.max_scalar(T::from_f64(OMEGA_MIN)))
    }

    fn turbulent_viscosity_with_limiter(
        &self,
        k: T,
        omega: T,
        _molecular_viscosity: KinematicViscosity<T>,
        strain_rate_magnitude: T,
        f2: T,
    ) -> KinematicViscosity<T> {
        KinematicViscosity::from_base(k / inverse_time_scale(omega, strain_rate_magnitude, f2))
    }

    fn production_term(
        &self,
        velocity_gradient: &[[T; 2]; 2],
        turbulent_viscosity: KinematicViscosity<T>,
        _turbulence_variable: T,
        _wall_distance: T,
        _molecular_viscosity: KinematicViscosity<T>,
    ) -> T {
        turbulent_viscosity.into_base() * strain_rate_squared(velocity_gradient)
    }

    fn dissipation_term(&self, k: T, omega: T) -> T {
        let beta_star = T::from_f64(SST_BETA_STAR);
        beta_star * k * omega
    }

    /// Advance `k` and `ω` by `dt`.
    ///
    /// ```text
    /// ∂k/∂t + U·∇k = P̃ − β* k ω + ∇·[(ν + σ_k ν_t) ∇k]
    /// ∂ω/∂t + U·∇ω = γ P̃/ν_t − β ω² + ∇·[(ν + σ_ω ν_t) ∇ω] + (1 − F₁) 2σ_ω₂ ∇k·∇ω/ω
    /// ```
    ///
    /// with `ν_t = a₁k / max(a₁ω, S F₂)` and `P̃ = min(ν_t S², 10 β* k ω)`. An interval
    /// longer than the stability limit is divided into equal sub-steps.
    ///
    /// # Errors
    /// As for [`TurbulenceModel::update`].
    fn update(
        &mut self,
        k: &mut [T],
        omega: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        let (nx, ny) = (self.nx, self.ny);
        let grid = Grid {
            x: UniformAxis::try_new(nx, dx)?,
            y: UniformAxis::try_new(ny, dy)?,
        };
        let flow = NodalVelocity::new(velocity, nx);
        let viscosity = molecular_viscosity.into_base();
        let nu = |_| viscosity;
        // Channel geometry: walls at y = 0 and y = H.
        let inverse_wall_distance =
            |_, j: usize| T::ONE / (T::from_f64(j.min(ny - 1 - j) as f64) * dy);

        let abs = <T as NumericElement>::abs;
        let fastest = largest_velocity(velocity);
        let mut steps = SubSteps::try_new(dt, fastest)?;
        loop {
            let mut closure = SstClosure {
                f2: &mut self.f2,
                velocity,
                grid: &grid,
                nu,
                inverse_wall_distance,
            };
            if nx < 3 || ny < 3 {
                // Without interior nodes there is nothing to transport.
                for node in 0..nx * ny {
                    closure.edge((node % nx, node / nx), [&*k, &*omega], T::ZERO, T::ONE);
                }
            }
            // σ_ω ≤ σ_k ≤ 1 and ν_t ≤ k/ω, so the k equation limits the step.
            let fields = [&*k, &*omega];
            let step = steps.next(
                fields,
                |dt| {
                    let limit = admissible_diffusivity(&grid, fastest, dt) - viscosity;
                    everywhere(fields, |[k, omega]| within(abs(k), limit * omega))
                },
                || {
                    self.transport
                        .largest_rate(fields, &grid, &flow, &mut closure)
                },
            )?;
            self.transport.advance(
                &mut [&mut *k, &mut *omega],
                &grid,
                &flow,
                &step,
                [K_MIN, OMEGA_MIN].map(T::from_f64),
                &mut closure,
            )?;
            self.apply_boundary_conditions(k, omega, &grid, &nu)?;
            if steps.is_done() {
                return Ok(());
            }
        }
    }

    fn name(&self) -> &'static str {
        "k-omega-SST"
    }

    fn is_valid_for_reynolds(&self, reynolds: T) -> bool {
        reynolds > T::ZERO
    }
}

#[cfg(test)]
mod tests {
    use super::super::blending::compute_blending_functions;
    use super::*;
    use crate::physics::turbulence::scalar_transport::tests::{
        assert_diffusivity_is_bounded, random_field,
    };

    /// `ν` lies between far below and far above `k/ω`, so a bound without it fails.
    #[test]
    fn step_limit_uses_a_bound_of_the_diffusivity() {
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
            let k = random_field(seed, nx * ny, [-6.0, 1.0]);
            let omega = random_field(seed + 100, nx * ny, [-1.0, 5.0]);
            let mut closure = SstClosure {
                f2: &mut vec![0.0; nx * ny],
                velocity: &velocity,
                grid: &grid,
                nu: |_| 1e-4,
                inverse_wall_distance: |_, j: usize| 1.0 / (0.02 * j.min(ny - 1 - j) as f64),
            };
            assert_diffusivity_is_bounded(&mut closure, [&k, &omega], [nx, ny]);
        }
    }

    /// `update` evaluates `F₂` node by node, with a separate pass for the edge of the
    /// grid. Every node must hold the value of the whole-field evaluation.
    #[test]
    fn update_stores_f2_of_every_node() {
        let (dx, dy, nu) = (0.02, 0.01, KinematicViscosity::from_base(1e-4));
        for (nx, ny) in [(8, 9), (2, 6), (1, 5), (6, 2), (5, 1)] {
            let field = |mean: f64, amplitude: f64, step: f64| -> Vec<f64> {
                (0..nx * ny)
                    .map(|idx| mean + amplitude * (step * idx as f64).sin())
                    .collect()
            };
            let (mut k, mut omega) = (field(0.02, 0.015, 0.7), field(400.0, 250.0, 1.3));
            let wall_distance: Vec<f64> = (0..nx * ny)
                .map(|idx| (idx / nx).min(ny - 1 - idx / nx) as f64 * dy)
                .collect();
            let (mut f1, mut f2) = (vec![f64::NAN; nx * ny], vec![f64::NAN; nx * ny]);
            compute_blending_functions(
                &mut f1,
                &mut f2,
                &k,
                &omega,
                &wall_distance,
                nu,
                nx,
                ny,
                dx,
                dy,
            );

            let mut model = KOmegaSSTModel::<f64>::new(nx, ny);
            let velocity = vec![Vector2::zeros(); nx * ny];
            model
                .update(&mut k, &mut omega, &velocity, nu, 1e-4, dx, dy)
                .expect("invariant: valid SST grid");
            assert_eq!(model.f2, f2, "{nx} x {ny}");
        }
    }

    /// **Positive**: `try_new` accepts valid grid dimensions.
    #[test]
    fn k_omega_sst_try_new_accepts_valid_grid() {
        let model = KOmegaSSTModel::<f64>::try_new(8, 12).expect("valid grid must succeed");
        assert_eq!(model.nx, 8);
        assert_eq!(model.ny, 12);
        assert_eq!(model.f2.len(), 96);
    }

    /// **Adversarial**: zero `nx` is rejected.
    #[test]
    fn k_omega_sst_try_new_rejects_zero_nx() {
        match KOmegaSSTModel::<f64>::try_new(0, 10) {
            Err(e) => assert!(e.to_string().contains("nx"), "error must mention nx: {e}"),
            Ok(_) => panic!("zero nx must be rejected"),
        }
    }

    /// **Adversarial**: zero `ny` is rejected.
    #[test]
    fn k_omega_sst_try_new_rejects_zero_ny() {
        match KOmegaSSTModel::<f64>::try_new(10, 0) {
            Err(e) => assert!(e.to_string().contains("ny"), "error must mention ny: {e}"),
            Ok(_) => panic!("zero ny must be rejected"),
        }
    }

    /// **Boundary**: `new` panics on zero dims (thin wrapper contract).
    #[test]
    #[should_panic(expected = "nx")]
    fn k_omega_sst_new_panics_on_zero_nx() {
        let _ = KOmegaSSTModel::<f64>::new(0, 10);
    }
}
