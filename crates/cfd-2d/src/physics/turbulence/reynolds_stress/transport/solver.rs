//! Time step of the Reynolds stress transport equations.
//!
//! ```text
//! ∂R_ij/∂t + U·∇R_ij = P_ij + Φ_ij − (2/3) ε δ_ij + ∂_l[C_s (k/ε) R_lm ∂_m R_ij]
//! ∂ε/∂t + U·∇ε = (C_ε1 P_k − C_ε2 ε) ε/k + ∂_l[C_ε (k/ε) R_lm ∂_m ε]
//! ```
//!
//! `R_ij = ⟨u_i'u_j'⟩` with the components `xx`, `xy`, `yy` and `zz`, `k = R_ii/2` and
//! `P_k = P_ii/2`. This is the model for high Reynolds numbers, without viscous
//! diffusion.
//!
//! All five equations use the finite-volume kernel of the RANS models. The relaxation
//! `r R_ij` with the rate `r` of the slow pressure strain is implicit and equal for all
//! components, so the redistribution cancels in `k` at every time step, not only for
//! `Δt → 0`. The exception is a normal stress near zero whose net source is a sink: all
//! of it is implicit there.

use super::super::PressureStrainModel;
use super::super::diffusion::turbulent_diffusivity;
use super::super::model::ReynoldsStressModel;
use super::super::pressure_strain::{
    pressure_strain_linear, pressure_strain_quadratic, pressure_strain_ssg,
};
use super::super::production::production_tensor;
use super::super::tensor::ReynoldsStressTensor;
use crate::physics::turbulence::constants::{C1_EPSILON, C2_EPSILON, EPSILON_MIN, K_MIN};
use crate::physics::turbulence::scalar_transport::{
    Axis, Closure, Coefficients, FaceVelocity, Grid, Rows, ScalarTransport, SubSteps, UniformAxis,
    admissible_diffusivity, everywhere, larger, largest, smaller, within,
};
use cfd_core::error::{Error, Result};
use eunomia::{NumericElement, RealField};
use leto::Array2;

/// Coefficient `C_s` of the transport of the stresses (Daly & Harlow, 1970).
const STRESS_TRANSPORT: f64 = 0.22;
/// Coefficient `C_ε` of the transport of ε (Hanjalić & Launder, 1972).
const DISSIPATION_TRANSPORT: f64 = 0.15;
/// `C_ε2` of the SSG model (Speziale, Sarkar & Gatski, 1991). `C_ε1` is 1.44 as in the
/// other models.
const SSG_C2_EPSILON: f64 = 1.83;

/// Pressure strain at a point.
struct Redistribution<T> {
    /// `Φ_xx`, `Φ_xy` and `Φ_yy`.
    tensor: [T; 3],
    /// Rate `r` of the linear return to isotropy, `Φ_ij = −r (R_ij − (2/3)k δ_ij) + …`.
    rate: T,
}

/// The elements of an array of the grid in row-major order.
fn elements<'a, T>(array: &'a Array2<T>, shape: [usize; 2], name: &str) -> Result<&'a [T]> {
    (array.shape() == shape)
        .then(|| array.as_slice())
        .flatten()
        .ok_or_else(|| invalid_array(name, shape))
}

/// [`elements`] for writing.
fn elements_mut<'a, T>(
    array: &'a mut Array2<T>,
    shape: [usize; 2],
    name: &str,
) -> Result<&'a mut [T]> {
    (array.shape() == shape)
        .then(|| array.as_slice_mut())
        .flatten()
        .ok_or_else(|| invalid_array(name, shape))
}

fn invalid_array(name: &str, shape: [usize; 2]) -> Error {
    Error::InvalidInput(format!(
        "Reynolds stress model: {name} must be a contiguous row-major array of the shape {shape:?}"
    ))
}

/// Velocity components at the nodes, averaged to the faces.
///
/// The arrays have the index `[i, j]`, so a row of the kernel runs along `y`: its first
/// axis is `y` and its second axis is `x`.
struct ComponentVelocity<'a, T> {
    u: &'a [T],
    v: &'a [T],
    ny: usize,
}

impl<T: RealField> FaceVelocity<T> for ComponentVelocity<'_, T> {
    #[inline]
    fn along_x(&self, i: usize, faces: &mut [T]) {
        let half = T::from_f64(0.5);
        let row = &self.v[i * self.ny..][..=faces.len()];
        for ((face, &south), &north) in faces.iter_mut().zip(row).zip(&row[1..]) {
            *face = half * (south + north);
        }
    }

    #[inline]
    fn along_y(&self, i: usize, faces: &mut [T]) {
        let half = T::from_f64(0.5);
        let row = |i: usize| &self.u[i * self.ny + 1..][..faces.len()];
        let (west, east) = (row(i), row(i + 1));
        for ((face, &west), &east) in faces.iter_mut().zip(west).zip(east) {
            *face = half * (west + east);
        }
    }
}

impl<T: RealField + Copy> ReynoldsStressModel<T> {
    /// Advance the Reynolds stresses, `k` and `ε` by `dt`.
    ///
    /// The arrays have the index `[i, j]` along `x` and `y`. The rows `j = 0` and
    /// `j = ny − 1` are walls, where all quantities are zero. The columns `i = 0` and
    /// `i = nx − 1` keep the values of the caller.
    ///
    /// An interval longer than the stability limit is divided into sub-steps. `k` is half
    /// of the trace before and after the step; a `k` below `(⟨u'u'⟩ + ⟨v'v'⟩)/2` is
    /// raised to it.
    ///
    /// # Theorem (Realizability of Reynolds Stress Tensor)
    ///
    /// The Reynolds stress tensor $R_{ij} = \langle u_i' u_j' \rangle$ must satisfy:
    ///
    /// 1. **Non-negativity of diagonal**: $R_{ii} \ge 0$ (variance is non-negative)
    /// 2. **Schwarz inequality**: $|R_{ij}|^2 \le R_{ii} R_{jj}$ (Cauchy–Schwarz)
    /// 3. **Non-negative TKE**: $k = \tfrac{1}{2}\mathrm{tr}(R) \ge 0$
    ///
    /// **Proof sketch**: Since $R_{ii} = \langle u_i'^2 \rangle \ge 0$ by definition
    /// of variance, and $|\langle u_i' u_j' \rangle|^2 \le \langle u_i'^2 \rangle
    /// \langle u_j'^2 \rangle$ by the Cauchy–Schwarz inequality for $L^2$ inner products,
    /// the three constraints follow from the positive semi-definiteness of the
    /// covariance matrix. A model with a finite set of constants can violate them. The
    /// step keeps the normal stresses non-negative, with a sink proportional to the
    /// stress where the sources would make it negative, and projects the shear stress
    /// onto the interval $[-\sqrt{R_{ii}R_{jj}},\, \sqrt{R_{ii}R_{jj}}]$.
    ///
    /// **Reference**: Schumann, U. (1977). "Realizability of Reynolds-stress
    /// turbulence models." *Physics of Fluids*, 20(5), 721–725.
    ///
    /// # Errors
    /// Rejects arrays that do not fit the grid, a spacing that is not positive and
    /// finite, a time step that is negative or not finite, and a velocity or stresses that
    /// are not finite. The fields are unchanged then. A time step of more than a million
    /// sub-steps is rejected after the stresses were made realizable. An error is also
    /// returned if a value overflows during a step. The fields are not usable then.
    pub fn update_reynolds_stresses(
        &mut self,
        rs: &mut ReynoldsStressTensor<T>,
        velocity: &[Array2<T>; 2],
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        let shape = [self.nx, self.ny];
        let [u, v] = velocity;
        let velocity = [elements(u, shape, "u")?, elements(v, shape, "v")?];
        for component in [&rs.epsilon_xx, &rs.epsilon_xy, &rs.epsilon_yy]
            .into_iter()
            .flatten()
        {
            elements(component, shape, "dissipation tensor")?;
        }
        let mut fields = [
            elements_mut(&mut rs.xx, shape, "xx")?,
            elements_mut(&mut rs.xy, shape, "xy")?,
            elements_mut(&mut rs.yy, shape, "yy")?,
            elements_mut(&mut rs.k, shape, "k")?,
            elements_mut(&mut rs.epsilon, shape, "epsilon")?,
        ];
        let grid = Grid {
            x: UniformAxis::try_new(self.ny, dy)?,
            y: UniformAxis::try_new(self.nx, dx)?,
        };

        // The first axis of the kernel is y.
        let fastest = [velocity[1], velocity[0]].map(|component| {
            let [fastest] = largest(component, |&value| [<T as NumericElement>::abs(value)]);
            fastest
        });
        let mut steps = SubSteps::try_new(dt, fastest)?;
        // The test of the first step comes before any change, because the limits below would
        // hide a value that is not finite.
        let limit = admissible_trace(&grid, fastest, dt);
        let given = fields.each_ref().map(|field| &**field);
        let whole_step = everywhere(given, |[xx, xy, yy, k, epsilon]| {
            admits([xx, yy, spanwise_stress(k, xx, yy)], limit * epsilon)
                & <T as NumericElement>::is_finite(k + xy)
        });
        if !whole_step {
            steps.check(given)?;
        }

        // The array of k holds ⟨w'w'⟩ during the step.
        let nodes = self.nx * self.ny;
        let [xx, xy, yy, k, _] = &mut fields;
        let (xx, yy) = (&xx[..nodes], &yy[..nodes]);
        let (xy, k) = (&mut xy[..nodes], &mut k[..nodes]);
        for node in 0..nodes {
            k[node] = spanwise_stress(k[node], xx[node], yy[node]);
            xy[node] = realizable_shear_stress(xy[node], xx[node], yy[node]);
        }
        // The closure borrows the model, so the row buffers leave it.
        let mut transport = std::mem::replace(
            &mut self.transport,
            ScalarTransport::with_tensor_diffusivity(0),
        );
        let result = self.integrate(
            &mut transport,
            &mut fields,
            velocity,
            &grid,
            fastest,
            steps,
            whole_step,
        );
        self.transport = transport;
        let [xx, _, yy, zz, epsilon] = fields;
        for ((zz, &xx), &yy) in zz.iter_mut().zip(xx.iter()).zip(yy.iter()) {
            *zz = Self::c(0.5) * (xx + yy + *zz);
        }

        let isotropic = Self::c(2.0 / 3.0);
        for (component, factor) in [
            (&mut rs.epsilon_xx, isotropic),
            (&mut rs.epsilon_xy, T::ZERO),
            (&mut rs.epsilon_yy, isotropic),
        ] {
            if let Some(component) = component {
                let component = elements_mut(component, shape, "dissipation tensor")?;
                for (component, &epsilon) in component.iter_mut().zip(epsilon.iter()) {
                    *component = factor * epsilon;
                }
            }
        }
        result
    }

    /// The same as [`Self::update_reynolds_stresses`].
    ///
    /// # Errors
    /// As for [`Self::update_reynolds_stresses`].
    pub fn update_reynolds_stresses_optimized(
        &mut self,
        rs: &mut ReynoldsStressTensor<T>,
        velocity: &[Array2<T>; 2],
        dt: T,
        dx: T,
        dy: T,
    ) -> Result<()> {
        self.update_reynolds_stresses(rs, velocity, dt, dx, dy)
    }

    /// Stable steps for `xx`, `xy`, `yy`, `zz` and `ε`. `whole_step` tells whether [`admits`]
    /// holds for the interval.
    fn integrate(
        &self,
        transport: &mut ScalarTransport<T, 5>,
        fields: &mut [&mut [T]; 5],
        velocity: [&[T]; 2],
        grid: &Grid<UniformAxis<T>, UniformAxis<T>>,
        fastest: [T; 2],
        mut steps: SubSteps<T>,
        whole_step: bool,
    ) -> Result<()> {
        let flow = ComponentVelocity {
            u: velocity[0],
            v: velocity[1],
            ny: self.ny,
        };
        let mut closure = StressClosure {
            model: self,
            velocity,
            grid,
        };
        let floor = [
            T::ZERO,
            <T as NumericElement>::MIN_VALUE,
            T::ZERO,
            T::ZERO,
            Self::c(EPSILON_MIN),
        ];

        let mut whole_step = Some(whole_step);
        loop {
            let present = fields.each_ref().map(|field| &**field);
            let step = steps.next(
                present,
                |dt| {
                    whole_step.take().unwrap_or_else(|| {
                        let limit = admissible_trace(grid, fastest, dt);
                        let [xx, _, yy, zz, epsilon] = present;
                        everywhere([xx, yy, zz, epsilon], |[xx, yy, zz, epsilon]| {
                            admits([xx, yy, zz], limit * epsilon)
                        })
                    })
                },
                || transport.largest_rate(present, grid, &flow, &mut closure),
            )?;
            transport.advance(fields, grid, &flow, &step, floor, &mut closure)?;

            for field in fields.iter_mut() {
                for i in 0..self.nx {
                    field[i * self.ny] = T::ZERO;
                    field[(i + 1) * self.ny - 1] = T::ZERO;
                }
            }
            let [xx, xy, yy, ..] = &mut *fields;
            for ((xy, &xx), &yy) in xy.iter_mut().zip(xx.iter()).zip(yy.iter()) {
                *xy = realizable_shear_stress(*xy, xx, yy);
            }
            if steps.is_done() {
                return Ok(());
            }
        }
    }

    /// Constant `C_ε2` that belongs to the pressure-strain model.
    fn c2_epsilon(&self) -> T {
        Self::c(match self.pressure_strain_model {
            PressureStrainModel::SSG => SSG_C2_EPSILON,
            PressureStrainModel::LinearReturnToIsotropy | PressureStrainModel::Quadratic => {
                C2_EPSILON
            }
        })
    }

    /// Pressure strain for the stress `[xx, xy, yy]`. Zero where `k` or `ε` is.
    #[inline]
    fn redistribution(
        &self,
        stress: [T; 3],
        k: T,
        epsilon: T,
        velocity_gradient: &[[T; 2]; 2],
    ) -> Redistribution<T> {
        if epsilon <= T::ZERO || k <= T::ZERO {
            return Redistribution {
                tensor: [T::ZERO; 3],
                rate: T::ZERO,
            };
        }
        let two_thirds = Self::c(2.0 / 3.0);
        let inverse_k = T::ONE / k;
        let [xx, xy, yy] = stress.map(|stress| stress * inverse_k);
        let anisotropy = [xx - two_thirds, xy, yy - two_thirds];
        let frequency = epsilon * inverse_k;
        match self.pressure_strain_model {
            PressureStrainModel::LinearReturnToIsotropy => Redistribution {
                tensor: pressure_strain_linear(self.c1, anisotropy, epsilon),
                rate: self.c1 * frequency,
            },
            PressureStrainModel::Quadratic => {
                let [c1, c2] = self.quadratic;
                Redistribution {
                    tensor: pressure_strain_quadratic(c1, c2, anisotropy, epsilon),
                    rate: c1 * frequency,
                }
            }
            PressureStrainModel::SSG => {
                let half = Self::c(0.5);
                let anisotropy = anisotropy.map(|a| half * a);
                Redistribution {
                    tensor: pressure_strain_ssg(
                        &self.ssg,
                        anisotropy,
                        k,
                        epsilon,
                        velocity_gradient,
                    ),
                    // C₁ is for b_ij, half of a_ij.
                    rate: half * self.ssg.c1 * frequency,
                }
            }
        }
    }

    /// Pressure-strain term `Φ_ij` at grid point `(x, y)`, as in the time step.
    pub fn pressure_strain_term(
        &self,
        rs: &ReynoldsStressTensor<T>,
        strain_rate: &[[T; 2]; 2],
        rotation_rate: &[[T; 2]; 2],
        i: usize,
        j: usize,
        x: usize,
        y: usize,
    ) -> T {
        let velocity_gradient =
            [0, 1].map(|i| [0, 1].map(|j| strain_rate[i][j] + rotation_rate[i][j]));
        let [xx, xy, yy] = self
            .redistribution(
                [rs.xx[[x, y]], rs.xy[[x, y]], rs.yy[[x, y]]],
                rs.k[[x, y]],
                rs.epsilon[[x, y]],
                &velocity_gradient,
            )
            .tensor;
        match (i, j) {
            (0, 0) => xx,
            (0, 1) | (1, 0) => xy,
            (1, 1) => yy,
            _ => T::ZERO,
        }
    }
}

/// `⟨w'w'⟩` from `k` and the other two normal stresses, and zero for a `k` below their half.
#[inline]
fn spanwise_stress<T: RealField>(k: T, xx: T, yy: T) -> T {
    larger(T::ZERO, k + k - xx - yy)
}

/// `⟨u'v'⟩` limited by the Schwarz inequality `|⟨u'v'⟩|² ≤ ⟨u'u'⟩⟨v'v'⟩`.
#[inline]
fn realizable_shear_stress<T: RealField>(xy: T, xx: T, yy: T) -> T {
    let bound = <T as NumericElement>::sqrt(xx * yy);
    smaller(bound, larger(-bound, xy))
}

/// Largest `(R_xx + R_yy + R_zz) max(R_xx, R_yy)/ε` for which a step of length `dt` is
/// stable, see [`admissible_diffusivity`].
///
/// The off-diagonal diffusivity is at most the geometric mean of the diagonal ones, and its
/// part of the transport rate at most twice theirs. `3 C_s (k/ε) R` is therefore the bound of
/// the diffusivity, with `k` half of the trace.
fn admissible_trace<T: RealField>(
    grid: &Grid<UniformAxis<T>, UniformAxis<T>>,
    fastest: [T; 2],
    dt: T,
) -> T {
    admissible_diffusivity(grid, fastest, dt) / T::from_f64(1.5 * STRESS_TRANSPORT)
}

/// Whether the normal stresses at a node admit the step, with `limit` from
/// [`admissible_trace`] times `ε`.
#[inline]
fn admits<T: RealField>([xx, yy, zz]: [T; 3], limit: T) -> bool {
    within((xx + yy + zz) * larger(xx, yy), limit)
}

/// Coefficients of the equations of `xx`, `xy`, `yy`, `zz` and `ε`.
struct StressClosure<'a, T: RealField + Copy, X, Y> {
    model: &'a ReynoldsStressModel<T>,
    velocity: [&'a [T]; 2],
    grid: &'a Grid<X, Y>,
}

impl<T: RealField + Copy, X: Axis<T>, Y: Axis<T>> Closure<T, 5> for StressClosure<'_, T, X, Y> {
    const TENSOR: bool = true;

    /// Diffusivity of the stresses. That of `ε` is lower because `C_ε < C_s`.
    fn limiting_diffusivity(&mut self, i: usize, fields: [&[T]; 5], row: &mut Coefficients<T>) {
        let ny = self.grid.x.nodes();
        let (half, coefficient) = (T::from_f64(0.5), T::from_f64(STRESS_TRANSPORT));
        let [xx, xy, yy, zz, epsilon] = fields.map(|field| &field[i * ny..][..ny]);
        // The rows of the kernel run along y.
        let along = &mut row.diffusivity[..ny];
        let across = &mut row.diffusivity_across[..ny];
        let cross = &mut row.diffusivity_cross[..ny];
        for j in 0..ny {
            [across[j], cross[j], along[j]] = turbulent_diffusivity(
                coefficient,
                half * (xx[j] + yy[j] + zz[j]),
                epsilon[j],
                [xx[j], xy[j], yy[j]],
            );
        }
    }

    fn evaluate(&mut self, i: usize, fields: [&[T]; 5], rows: &mut [Coefficients<T>; 5]) {
        let (ny, nx) = (self.grid.x.nodes(), self.grid.y.nodes());
        let half = T::from_f64(0.5);
        let [xx, xy, yy, zz, epsilon] = fields.map(|field| &field[i * ny..][..ny]);
        let energy = |j: usize| half * (xx[j] + yy[j] + zz[j]);

        // The four stresses have the same diffusivity, and ε has a fixed share of it.
        let (first, others) = rows.split_first_mut().expect("invariant: five scalars");
        self.limiting_diffusivity(i, fields, first);
        for (n, row) in others.iter_mut().enumerate() {
            let share = T::from_f64(if n == 3 {
                DISSIPATION_TRANSPORT / STRESS_TRANSPORT
            } else {
                1.0
            });
            for (component, of_stress) in [
                (&mut row.diffusivity, &first.diffusivity),
                (&mut row.diffusivity_across, &first.diffusivity_across),
                (&mut row.diffusivity_cross, &first.diffusivity_cross),
            ] {
                for (component, &of_stress) in component.iter_mut().zip(of_stress) {
                    *component = share * of_stress;
                }
            }
        }
        if i == 0 || i + 1 == nx {
            return;
        }

        let two_thirds = T::from_f64(2.0 / 3.0);
        let k_min = T::from_f64(K_MIN);
        let c1 = T::from_f64(C1_EPSILON);
        let c2 = self.model.c2_epsilon();
        let [u, v] = self.velocity.map(|component| Rows::new(component, ny, i));
        for j in 1..ny - 1 {
            // The first axis of the kernel is y.
            let [u_y, u_x] = u.gradient(self.grid, (j, i), |&u| u);
            let [v_y, v_x] = v.gradient(self.grid, (j, i), |&v| v);
            let gradient = [[u_x, u_y], [v_x, v_y]];
            let (k, epsilon) = (energy(j), epsilon[j]);
            let stress = [xx[j], xy[j], yy[j]];

            let production = production_tensor(stress, &gradient);
            let Redistribution { tensor: phi, rate } =
                self.model.redistribution(stress, k, epsilon, &gradient);
            let isotropic = two_thirds * epsilon;
            let sources = [
                production[0] + phi[0] - isotropic,
                production[1] + phi[1],
                production[2] + phi[2] - isotropic,
                -(phi[0] + phi[2]) - isotropic,
            ];
            let stress = [xx[j], xy[j], yy[j], zz[j]];
            for (n, (source, stress)) in sources.into_iter().zip(stress).enumerate() {
                // S = (S + r R) − r R, with the last term implicit. If a normal stress
                // has S + r R < 0, all of S is a sink proportional to it.
                let shifted = source + rate * stress;
                [rows[n].source[j], rows[n].sink[j]] = if n == 1 || shifted >= T::ZERO {
                    [shifted, rate]
                } else {
                    [T::ZERO, -source / stress.max_scalar(k_min)]
                };
            }

            // C_ε2 ε²/k is linearised about the present ε. P_k can be negative.
            let production = half * (production[0] + production[2]);
            let inverse_k = T::ONE / k.max_scalar(k_min);
            let decay = c2 * epsilon * inverse_k;
            rows[4].source[j] = epsilon * (c1 * production.max_scalar(T::ZERO) * inverse_k + decay);
            rows[4].sink[j] = decay + decay + c1 * (-production).max_scalar(T::ZERO) * inverse_k;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::physics::turbulence::scalar_transport::tests::{
        assert_diffusivity_is_bounded, random_field,
    };

    /// All three components of the diffusivity tensor, for the four stresses and `ε`.
    #[test]
    fn step_limit_uses_a_bound_of_the_diffusivity() {
        let (nx, ny) = (13, 17);
        let model = ReynoldsStressModel::<f64>::new(nx, ny);
        let (u, v) = (
            random_field(1, nx * ny, [-2.0, 1.0]),
            random_field(2, nx * ny, [-2.0, 1.0]),
        );
        let grid = Grid {
            x: UniformAxis::try_new(ny, 0.02).expect("valid axis"),
            y: UniformAxis::try_new(nx, 0.1).expect("valid axis"),
        };
        for seed in 10..30 {
            let [xx, yy, zz] =
                [0, 1, 2].map(|n| random_field(seed + 100 * n, nx * ny, [-6.0, 1.0]));
            let xy: Vec<_> = xx
                .iter()
                .zip(&yy)
                .map(|(xx, yy)| -0.7 * (xx * yy).sqrt())
                .collect();
            let epsilon = random_field(seed + 300, nx * ny, [-6.0, 3.0]);
            let mut closure = StressClosure {
                model: &model,
                velocity: [&u, &v],
                grid: &grid,
            };
            assert_diffusivity_is_bounded(&mut closure, [&xx, &xy, &yy, &zz, &epsilon], [ny, nx]);
        }
    }
}
