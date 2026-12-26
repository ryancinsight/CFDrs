//! Update and trait-impl methods for `SpalartAllmaras`.

use super::SpalartAllmaras;
use crate::physics::turbulence::boundary_conditions::TurbulenceBoundaryManager;
use crate::physics::turbulence::constants::EPSILON_MIN;
use crate::physics::turbulence::scalar_transport::{
    Axis, Closure, Coefficients, Grid, NodalVelocity, Rows, ScalarTransport, SubSteps, UniformAxis,
    admissible_diffusivity, check_edge, everywhere, larger, largest_velocity, within,
};
use aequitas::systems::si::quantities::KinematicViscosity;
use cfd_core::error::{Error, Result};
use eunomia::{NumericElement, RealField};
use leto::geometry::Vector2;
use tracing::instrument;

impl<T: RealField> SpalartAllmaras<T> {
    /// Update modified turbulent viscosity field with explicit wall distances
    ///
    /// This method allows providing custom wall distances (e.g., for DES where d is replaced by min(d, Cdes*Delta))
    ///
    /// # Errors
    /// Rejects a spacing or a step that is not finite and positive, and a velocity or a
    /// field that is not finite. The field is unchanged then. An error is also returned if
    /// a boundary condition gives a value that is not finite, or if a value overflows
    /// during a step. The field is not usable then.
    #[instrument(skip(
        self,
        nu_tilde,
        velocity,
        molecular_viscosity,
        wall_distances,
        dx,
        dy,
        dt
    ))]
    pub fn update_with_distance(
        &mut self,
        nu_tilde: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: T,
        wall_distances: &[T],
        dx: T,
        dy: T,
        dt: T,
    ) -> Result<()> {
        let manager = TurbulenceBoundaryManager::try_new(self.nx, self.ny, dx, dy)?;
        if wall_distances.len() != nu_tilde.len() {
            return Err(Error::InvalidInput(format!(
                "SpalartAllmaras::update_with_distance: {} wall distances for {} nodes",
                wall_distances.len(),
                nu_tilde.len()
            )));
        }
        let nx = self.nx;
        self.integrate(
            nu_tilde,
            velocity,
            molecular_viscosity,
            |i, j| wall_distances[j * nx + i],
            &manager,
            [dx, dy],
            dt,
        )
    }

    /// Update modified turbulent viscosity field
    ///
    /// Solves the equation of [`SpalartAllmaras`] with the distance to the nearest side
    /// of the grid. An interval longer than the stability limit is divided into equal
    /// sub-steps.
    ///
    /// # Errors
    /// Rejects a spacing or a step that is not finite and positive, and a velocity or a
    /// field that is not finite. The field is unchanged then. An error is also returned if
    /// a boundary condition gives a value that is not finite, or if a value overflows
    /// during a step. The field is not usable then.
    #[instrument(skip(self, nu_tilde, velocity, molecular_viscosity, dx, dy, dt))]
    pub fn update(
        &mut self,
        nu_tilde: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: T,
        dx: T,
        dy: T,
        dt: T,
    ) -> Result<()> {
        let manager = TurbulenceBoundaryManager::try_new(self.nx, self.ny, dx, dy)?;
        self.integrate(
            nu_tilde,
            velocity,
            molecular_viscosity,
            |i, j| manager.wall_distance(i, j),
            &manager,
            [dx, dy],
            dt,
        )
    }

    fn integrate(
        &mut self,
        nu_tilde: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: T,
        wall_distance: impl Fn(usize, usize) -> T,
        manager: &TurbulenceBoundaryManager<T>,
        [dx, dy]: [T; 2],
        dt: T,
    ) -> Result<()> {
        let grid = Grid {
            x: UniformAxis::try_new(self.nx, dx)?,
            y: UniformAxis::try_new(self.ny, dy)?,
        };
        let flow = NodalVelocity::new(velocity, self.nx);
        // The |∇ν̃|² term adds at most c_b2 Γ_f to the diffusive coefficient of a face,
        // see `SaClosure`.
        let gradient_margin = T::ONE + self.cb2;

        // The closure functions borrow the model, so the row buffers leave it.
        let mut transport = std::mem::replace(&mut self.transport, ScalarTransport::new(0));
        let model = &*self;
        let mut closure = SaClosure {
            model,
            velocity,
            grid: &grid,
            nu: molecular_viscosity,
            wall_distance,
        };
        let mut integrate = || {
            let fastest = largest_velocity(velocity);
            let mut steps = SubSteps::try_new(dt, fastest)?;
            loop {
                let step = steps.next(
                    [&*nu_tilde],
                    |dt| {
                        let diffusivity =
                            admissible_diffusivity(&grid, fastest, dt * gradient_margin);
                        let limit = diffusivity * model.sigma - molecular_viscosity;
                        everywhere([&*nu_tilde], |[nu_tilde]| {
                            within(<T as NumericElement>::abs(nu_tilde), limit)
                        })
                    },
                    || {
                        gradient_margin
                            * transport.largest_rate([&*nu_tilde], &grid, &flow, &mut closure)
                    },
                )?;
                transport.advance(
                    &mut [&mut *nu_tilde],
                    &grid,
                    &flow,
                    &step,
                    [T::ZERO],
                    &mut closure,
                )?;
                model.apply_boundary_conditions(manager, nu_tilde);
                check_edge([&*nu_tilde], model.nx)?;
                if steps.is_done() {
                    return Ok(());
                }
            }
        };
        let result = integrate();
        self.transport = transport;
        result
    }
}

/// Coefficients of the ν̃ equation.
///
/// `c_b2 |∇ν̃|²` uses the mean square of the two one-sided differences of each axis. A
/// face then contributes `[Γ_f + c_b2 (ν̃_N − ν̃_P)/(2σ)] (ν̃_N − ν̃_P)/(d Δ)` to the
/// diffusion and the gradient term together. The bracket is positive for `c_b2 < 1` and
/// at most `(1 + c_b2) Γ_f`, so the sum obeys the maximum principle (Spalart & Allmaras
/// 1994, appendix, ask for such a positive operator).
struct SaClosure<'a, T: RealField, X, Y, D> {
    model: &'a SpalartAllmaras<T>,
    velocity: &'a [Vector2<T>],
    grid: &'a Grid<X, Y>,
    nu: T,
    wall_distance: D,
}

impl<T, X, Y, D> Closure<T, 1> for SaClosure<'_, T, X, Y, D>
where
    T: RealField,
    X: Axis<T>,
    Y: Axis<T>,
    D: Fn(usize, usize) -> T,
{
    fn limiting_diffusivity(&mut self, j: usize, [nu_tilde]: [&[T]; 1], row: &mut Coefficients<T>) {
        let nx = self.grid.x.nodes();
        let inverse_sigma = T::ONE / self.model.sigma;
        for (diffusivity, &value) in row.diffusivity.iter_mut().zip(&nu_tilde[j * nx..][..nx]) {
            *diffusivity = (self.nu + value) * inverse_sigma;
        }
    }

    fn evaluate(&mut self, j: usize, fields: [&[T]; 1], [row]: &mut [Coefficients<T>; 1]) {
        self.limiting_diffusivity(j, fields, row);
        let Self {
            model, grid, nu, ..
        } = *self;
        let (nx, ny) = (grid.x.nodes(), grid.y.nodes());
        if j == 0 || j + 1 == ny {
            return;
        }
        let [nu_tilde] = fields;
        let inverse_sigma = T::ONE / model.sigma;

        let gradient_coefficient = model.cb2 * inverse_sigma;
        let inverse_kappa_sq = T::ONE / model.kappa_sq;
        let velocity = Rows::new(self.velocity, nx, j);
        let field = Rows::new(nu_tilde, nx, j);
        let (source, sink) = (&mut row.source[..nx], &mut row.sink[..nx]);
        let (south, north) = (grid.y.face(j - 1), grid.y.face(j));
        let inverse_height = grid.y.inverse_width(j);
        // The exponential and the distance have a loop of their own, so that the other one
        // compiles to vector instructions. The buffers of the row carry them over. Beyond
        // this χ, f_t2 is below the round-off of the terms it enters.
        let laminar = T::from_f64(9.0) * nu;
        for i in 1..nx - 1 {
            let value = field.here[i];
            source[i] = larger(T::from_f64(EPSILON_MIN), (self.wall_distance)(i, j));
            sink[i] = if value < laminar {
                model.ft2(value, nu)
            } else {
                T::ZERO
            };
        }
        for i in 1..nx - 1 {
            let (value, distance, ft2) = (field.here[i], source[i], sink[i]);

            let vorticity =
                SpalartAllmaras::vorticity_magnitude(&velocity.velocity_gradient(grid, (i, j)));
            let s_tilde = model.modified_vorticity(vorticity, value, nu, distance);
            let fw = model.wall_destruction_function(value, s_tilde, distance);

            let square = |neighbour: T, weight: T, inverse_distance: T| {
                let jump = neighbour - value;
                weight * jump * jump * inverse_distance
            };
            let (west, east) = (grid.x.face(i - 1), grid.x.face(i));
            let squares = (square(
                field.here[i - 1],
                T::ONE - west.weight,
                west.inverse_distance,
            ) + square(field.here[i + 1], east.weight, east.inverse_distance))
                * grid.x.inverse_width(i)
                + (square(
                    field.south[i],
                    T::ONE - south.weight,
                    south.inverse_distance,
                ) + square(field.north[i], north.weight, north.inverse_distance))
                    * inverse_height;

            // Both terms change sign for small χ, where f_t2 > 1. The destruction is
            // linearised about the present ν̃, D ≈ 2Dν̃'/ν̃ − D.
            let growth = model.cb1 * (T::ONE - ft2) * s_tilde;
            let decay = (model.cw1 * fw - model.cb1 * inverse_kappa_sq * ft2) * value
                / (distance * distance);
            source[i] = (larger(growth, T::ZERO) + <T as NumericElement>::abs(decay)) * value
                + gradient_coefficient * squares;
            sink[i] = larger(-growth, T::ZERO) + larger(decay + decay, T::ZERO);
        }
    }
}

// Implement TurbulenceModel trait for Spalart-Allmaras
impl<T: RealField> crate::physics::turbulence::TurbulenceModel<T> for SpalartAllmaras<T> {
    /// `ν_t = ν̃ f_v1(ν̃/ν)`. `k` is not used; `epsilon_or_omega` is ν̃.
    fn turbulent_viscosity(
        &self,
        _k: T,
        epsilon_or_omega: T,
        molecular_viscosity: KinematicViscosity<T>,
    ) -> KinematicViscosity<T> {
        KinematicViscosity::from_base(
            self.eddy_viscosity(epsilon_or_omega, molecular_viscosity.into_base()),
        )
    }

    fn production_term(
        &self,
        velocity_gradient: &[[T; 2]; 2],
        _turbulent_viscosity: KinematicViscosity<T>,
        turbulence_variable: T,
        wall_distance: T,
        molecular_viscosity: KinematicViscosity<T>,
    ) -> T {
        // For SA model, production is calculated as P = Cb1 * S̃ * ν̃
        // turbulence_variable corresponds to ν̃ (nu_tilde)
        let nu_tilde = turbulence_variable;
        let vorticity = Self::vorticity_magnitude(velocity_gradient);

        let s_tilde = self.modified_vorticity(
            vorticity,
            nu_tilde,
            molecular_viscosity.into_base(),
            wall_distance,
        );

        self.cb1 * s_tilde * nu_tilde
    }

    /// Destruction `C_w1 f_w (ν̃/d)²` at `f_w = 1`, its value in the log layer.
    ///
    /// `f_w` depends on the vorticity, which this method does not receive. Use
    /// [`SpalartAllmaras::destruction`] with the actual `f_w` elsewhere.
    fn dissipation_term(&self, nu_tilde: T, wall_distance: T) -> T {
        use crate::physics::turbulence::constants::EPSILON_MIN;
        let wall_distance = wall_distance.max_scalar(T::from_f64(EPSILON_MIN));
        let ratio = nu_tilde / wall_distance;
        self.cw1 * ratio * ratio
    }

    fn update(
        &mut self,
        k: &mut [T],
        epsilon_or_omega: &mut [T],
        velocity: &[Vector2<T>],
        molecular_viscosity: KinematicViscosity<T>,
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        // For SA model, k is not used, epsilon_or_omega represents ν̃ (modified viscosity)
        // Update the SA transport equation
        SpalartAllmaras::update(
            self,
            epsilon_or_omega,
            velocity,
            molecular_viscosity.into_base(),
            dx,
            dy,
            dt,
        )?;

        // k is not updated in SA model (single equation model)
        // Set k to zero or some reference value if needed
        for k_val in k.iter_mut() {
            *k_val = T::ZERO;
        }

        Ok(())
    }

    fn name(&self) -> &'static str {
        "Spalart-Allmaras"
    }

    fn is_valid_for_reynolds(&self, reynolds: T) -> bool {
        // SA model is valid for moderate to high Reynolds numbers
        reynolds > T::from_f64(1e4)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::turbulence::scalar_transport::tests::{
        assert_diffusivity_is_bounded, random_field,
    };

    #[test]
    fn step_limit_uses_a_bound_of_the_diffusivity() {
        let (nx, ny) = (17, 13);
        let model = SpalartAllmaras::<f64>::new(nx, ny);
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
            let nu_tilde = random_field(seed, nx * ny, [-7.0, 0.0]);
            let mut closure = SaClosure {
                model: &model,
                velocity: &velocity,
                grid: &grid,
                nu: 1e-4,
                wall_distance: |_, j: usize| 0.02 * j.min(ny - 1 - j) as f64,
            };
            assert_diffusivity_is_bounded(&mut closure, [&nu_tilde], [nx, ny]);
        }
    }
}
