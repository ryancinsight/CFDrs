//! Transport of positive scalars by a mean flow with a variable diffusivity.
//!
//! The kernel advances
//!
//! ```text
//! ∂φ/∂t + U·∇φ = ∇·(Γ ∇φ) + s − p φ,    Γ ≥ 0, s ≥ 0, p ≥ 0
//! ```
//!
//! for one or more scalars at once. It is shared by the turbulence models, which
//! contribute `Γ`, `s` and `p` row by row. The step works in place and keeps only a few
//! rows of intermediate values.
//!
//! # Discretisation
//!
//! Finite volumes on a rectilinear grid. The flux through the face between the nodes
//! `P` and `N` at the distance `d` is
//!
//! ```text
//! J_f = u_f φ_f − Γ_f (φ_N − φ_P)/d
//! ```
//!
//! `Γ_f` is the linear interpolation of `Γ`. With the upwind node `U`, the node `UU`
//! upstream of it and the downwind node `D`, the advected value is
//!
//! ```text
//! φ_f = φ_U + c,    c = minmod(c̄, φ_D − φ_U, φ_U − φ_UU)
//! ```
//!
//! where `c̄` is the mean of the two linear estimates of `φ_f − φ_U` from the slopes on
//! either side of `U`. This is the monotonized central scheme (van Leer 1977), written
//! for unequal spacing. Both parts are second-order accurate.
//!
//! A node gains `−Σ_f J_f A_f/V + φ_P Σ_f u_f A_f/V`. The last term turns the
//! divergence form into `U·∇φ` and is zero for a discretely solenoidal flow.
//! Neighbouring control volumes see the same `J_f`, so diffusion conserves `∫φ`, and so
//! does advection by a solenoidal flow.
//!
//! Time integration is explicit Euler for the transport and `s`, and implicit for the
//! sink: `φ ← (φ + Δt (transport + s)) / (1 + Δt p)`.
//!
//! The diffusivity of a closure can be a symmetric tensor. Its diagonal takes the place
//! of `Γ` on the faces normal to each axis, and the off-diagonal part adds the flux
//! `−Γ_xy ∂φ/∂t`. The derivative `∂φ/∂t` along the face is the central one, limited to
//! zero or to twice the smallest of the four one-sided differences at the two nodes
//! (Sharma & Hammett 2007). It is second-order accurate where `φ` is smooth and
//! monotone.
//!
//! # Theorem (positivity and maximum principle)
//!
//! Let `Λ = Σ_f (|u_f| + Γ_f/d + 2|Γ_xy,f|/d_t) A_f/V` be the transport rate of a node,
//! where `d_t` is the distance of the nodes along the face. For
//! `Δt Λ ≤ 1` the new value is non-negative if the old field is, and without `s` and
//! `p` it lies between the smallest and the largest old value.
//!
//! **Proof.** The increment `c` lies between zero and `φ_D − φ_U`, and between zero and
//! `φ_U − φ_UU`. On an inflow face `P` is `D`, so `φ_f − φ_P = α (φ_U − φ_P)` with
//! `0 ≤ α ≤ 1`. On an outflow face `P` is `U`, so `−(φ_f − φ_P) = α (φ_UU − φ_P)` with
//! `0 ≤ α ≤ 1`. The limited derivative along a face has the sign of both one-sided
//! differences at `P` and at most twice their size. Its flux into `P`, of either sign, is
//! therefore `α |Γ_xy,f| (φ_n − φ_P)/d_t` with `0 ≤ α ≤ 2` and `n` the neighbour on the
//! higher or on the lower side. The transport is therefore `Σ_n a_n (φ_n − φ_P)` with `a_n ≥ 0` and
//! `Σ a_n ≤ Λ`, and `φ_P + Δt Σ_n a_n (φ_n − φ_P)` is a convex combination of old
//! values. Adding `Δt s ≥ 0` and dividing by `1 + Δt p ≥ 1` keeps the sign. ∎
//!
//! # References
//!
//! - van Leer, B. (1977). *J. Comput. Phys.* 23(3), 276–299.
//! - Patankar, S. V. (1980). *Numerical Heat Transfer and Fluid Flow*, §5.2 and §7.2.
//! - Sharma, P. & Hammett, G. W. (2007). Preserving monotonicity in anisotropic
//!   diffusion. *J. Comput. Phys.* 227(1), 123–142.

mod grid;
#[cfg(test)]
pub(crate) mod tests;

pub(crate) use grid::{Axis, CellAxis, Grid, UniformAxis};

use cfd_core::error::{Error, Result};
use eunomia::{NumericElement, RealField};
use leto::geometry::Vector2;
use std::ops::Range;

/// Largest number of sub-steps in one call of a model's `update`.
///
/// A step beyond it is refused, because it would look like a hang.
const MAX_SUB_STEPS: f64 = 1e6;

/// Rate at which a held node returns to its value, in `1/s`. It exceeds every transport
/// rate, so the node keeps the value (Patankar 1980, §7.2-3).
const HOLD_RATE: f64 = 1e25;

/// Coefficients of one scalar at the nodes of a row.
#[derive(Debug, Clone)]
pub(crate) struct Coefficients<T> {
    /// Diffusivity `Γ`, with the two edge nodes. For a tensor, the component `Γ_xx`
    /// along the row.
    pub(crate) diffusivity: Vec<T>,
    /// `Γ_yy` across the rows. Empty for a scalar diffusivity.
    pub(crate) diffusivity_across: Vec<T>,
    /// `Γ_xy`. Empty for a scalar diffusivity.
    pub(crate) diffusivity_cross: Vec<T>,
    /// Source `s` at the interior nodes. The edge entries are not used.
    pub(crate) source: Vec<T>,
    /// Coefficient `p` of the sink `p φ` at the interior nodes.
    pub(crate) sink: Vec<T>,
}

impl<T: RealField> Coefficients<T> {
    fn new(nx: usize, tensor: bool) -> Self {
        let tensor_nodes = if tensor { nx } else { 0 };
        Self {
            diffusivity: vec![T::ZERO; nx],
            diffusivity_across: vec![T::ZERO; tensor_nodes],
            diffusivity_cross: vec![T::ZERO; tensor_nodes],
            source: vec![T::ZERO; nx],
            sink: vec![T::ZERO; nx],
        }
    }

    /// Hold node `i`, which lies outside the flow, at `value`. It does not count in the
    /// change of the field.
    #[inline]
    pub(crate) fn hold(&mut self, i: usize, value: T, diffusivity: T) {
        let rate = T::from_f64(HOLD_RATE);
        self.diffusivity[i] = diffusivity;
        self.source[i] = rate * value;
        self.sink[i] = rate;
    }
}

/// Closure of a model with `N` transported scalars.
pub(crate) trait Closure<T, const N: usize> {
    /// Whether the diffusivity is a tensor.
    const TENSOR: bool = false;

    /// Evaluate the coefficients at the nodes of row `j` from the fields before the
    /// step. The rows `j − 1`, `j` and `j + 1` hold these values. The first and the last
    /// row need the diffusivity only.
    fn evaluate(&mut self, j: usize, fields: [&[T]; N], row: &mut [Coefficients<T>; N]);

    /// Set the diffusivity of the scalar that limits the step at the nodes of row `j`, or
    /// an upper bound of it that costs less.
    ///
    /// The search for a stable step needs nothing else. Values that are not finite must
    /// stay so.
    fn limiting_diffusivity(&mut self, j: usize, fields: [&[T]; N], row: &mut Coefficients<T>);
}

/// Velocity normal to the faces of the grid.
pub(crate) trait FaceVelocity<T> {
    /// `u` between the nodes `(i, j)` and `(i + 1, j)` for `i = 0, 1, …`.
    fn along_x(&self, j: usize, faces: &mut [T]);
    /// `v` between the nodes `(i, j)` and `(i, j + 1)` for `i = 1, 2, …`.
    fn along_y(&self, j: usize, faces: &mut [T]);
}

/// Velocity at the nodes of a uniform grid, averaged to the faces.
pub(crate) struct NodalVelocity<'a, T> {
    velocity: &'a [Vector2<T>],
    nx: usize,
    half: T,
}

impl<'a, T: RealField> NodalVelocity<'a, T> {
    pub(crate) fn new(velocity: &'a [Vector2<T>], nx: usize) -> Self {
        Self {
            velocity,
            nx,
            half: T::from_f64(0.5),
        }
    }
}

impl<T: RealField> FaceVelocity<T> for NodalVelocity<'_, T> {
    #[inline]
    fn along_x(&self, j: usize, faces: &mut [T]) {
        let row = &self.velocity[j * self.nx..][..=faces.len()];
        for ((face, west), east) in faces.iter_mut().zip(row).zip(&row[1..]) {
            *face = self.half * (west[0] + east[0]);
        }
    }

    #[inline]
    fn along_y(&self, j: usize, faces: &mut [T]) {
        let row = |j: usize| &self.velocity[j * self.nx + 1..][..faces.len()];
        let (south, north) = (row(j), row(j + 1));
        for ((face, south), north) in faces.iter_mut().zip(south).zip(north) {
            *face = self.half * (south[1] + north[1]);
        }
    }
}

/// Step length of a node from its transport rate `Λ`.
pub(crate) trait StepLength<T> {
    /// Whether the step differs between the nodes. The solution is then a steady one, and
    /// the change of the field tells how close it is.
    const LOCAL: bool;

    /// Step of a node with the given rate, which is meaningless for a global step.
    fn at(&self, rate: T) -> T;
}

/// The same step everywhere, for a solution that is accurate in time.
pub(crate) struct GlobalStep<T>(pub(crate) T);

impl<T: Copy> StepLength<T> for GlobalStep<T> {
    const LOCAL: bool = false;

    #[inline]
    fn at(&self, _rate: T) -> T {
        self.0
    }
}

/// The step `θ/Λ` of each node, for a steady solution.
///
/// This is the Jacobi iteration of the steady equations with the relaxation factor
/// `θ`. The steady solution does not depend on it.
pub(crate) struct LocalStep;

impl LocalStep {
    /// `θ = 4/5` gives the best smoothing of the five-point Laplacian (Trottenberg,
    /// Oosterlee & Schüller, *Multigrid*, 2001, §2.1).
    const RELAXATION: f64 = 0.8;
}

impl<T: RealField> StepLength<T> for LocalStep {
    const LOCAL: bool = true;

    #[inline]
    fn at(&self, rate: T) -> T {
        T::from_f64(Self::RELAXATION) / rate
    }
}

/// Row `j` of a nodal field with its two neighbours.
pub(crate) struct Rows<'a, V> {
    pub(crate) south: &'a [V],
    pub(crate) here: &'a [V],
    pub(crate) north: &'a [V],
}

impl<'a, V> Rows<'a, V> {
    pub(crate) fn new(field: &'a [V], nx: usize, j: usize) -> Self {
        let row = |j: usize| &field[j * nx..][..nx];
        Self {
            south: row(j - 1),
            here: row(j),
            north: row(j + 1),
        }
    }

    /// Gradient of `component` of the field at interior node `(i, j)`.
    #[inline]
    pub(crate) fn gradient<T: RealField, X: Axis<T>, Y: Axis<T>>(
        &self,
        grid: &Grid<X, Y>,
        (i, j): (usize, usize),
        component: impl Fn(&V) -> T,
    ) -> [T; 2] {
        let here = component(&self.here[i]);
        let (west, east) = (component(&self.here[i - 1]), component(&self.here[i + 1]));
        let (south, north) = (component(&self.south[i]), component(&self.north[i]));
        [
            grid.x.derivative(i, [west, here, east]),
            grid.y.derivative(j, [south, here, north]),
        ]
    }
}

impl<T: RealField> Rows<'_, Vector2<T>> {
    /// Velocity gradient `[[∂u/∂x, ∂u/∂y], [∂v/∂x, ∂v/∂y]]`.
    #[inline]
    pub(crate) fn velocity_gradient<X: Axis<T>, Y: Axis<T>>(
        &self,
        grid: &Grid<X, Y>,
        node: (usize, usize),
    ) -> [[T; 2]; 2] {
        [
            self.gradient(grid, node, |velocity| velocity[0]),
            self.gradient(grid, node, |velocity| velocity[1]),
        ]
    }
}

/// Sub-steps that cover a time interval within the stability limit.
pub(crate) struct SubSteps<T> {
    remaining: T,
    /// Whether the fields before the first step are known to be finite.
    checked: bool,
}

impl<T: RealField> SubSteps<T> {
    /// # Arguments
    /// * `interval` - Time to cover
    /// * `fastest` - Largest velocity components, see [`largest_velocity`]
    ///
    /// # Errors
    /// Rejects an interval that is negative or not finite, and a velocity that is not
    /// finite. Not every node of the velocity takes part in a step: the corners of the
    /// grid do not, and those next to a wall only in the gradient.
    pub(crate) fn try_new(interval: T, fastest: [T; 2]) -> Result<Self> {
        if !(<T as NumericElement>::is_finite(interval) && interval >= T::ZERO) {
            return Err(Error::InvalidConfiguration(format!(
                "scalar transport: time step must be finite and non-negative, got {interval:?}"
            )));
        }
        if !fastest.into_iter().all(<T as NumericElement>::is_finite) {
            return Err(not_finite_input());
        }
        Ok(Self {
            remaining: interval,
            checked: false,
        })
    }

    /// Check the fields before the first step. Without this call the first
    /// [`Self::next`] checks them where its cheap test does not.
    ///
    /// # Errors
    /// Returns an error if a value is not finite.
    pub(crate) fn check<const N: usize>(&mut self, fields: [&[T]; N]) -> Result<()> {
        let finite = <T as NumericElement>::is_finite;
        for field in fields {
            if !everywhere([field], |[value]| finite(value)) {
                return Err(not_finite_input());
            }
        }
        self.checked = true;
        Ok(())
    }

    /// Whether the interval is covered.
    pub(crate) fn is_done(&self) -> bool {
        self.remaining <= T::ZERO
    }

    /// Next step: the remaining time, divided into equal parts that satisfy `Δt Λ ≤ 1`
    /// at every node.
    ///
    /// # Arguments
    /// * `fields` - Fields before the step
    /// * `admits` - Cheap test whether one step of the given length is stable. It may
    ///   reject a stable step, and it must reject fields that are not finite.
    /// * `largest` - Largest `Λ`, evaluated only if the test rejects the remaining time
    ///
    /// # Errors
    /// Returns an error if the fields or a rate are not finite, or if the interval takes
    /// more than a million steps.
    pub(crate) fn next<const N: usize>(
        &mut self,
        fields: [&[T]; N],
        admits: impl FnOnce(T) -> bool,
        largest: impl FnOnce() -> T,
    ) -> Result<GlobalStep<T>> {
        let steps = if admits(self.remaining) {
            1.0
        } else {
            // An infinite ε or ω gives a finite rate, so the rate alone does not tell.
            // Later steps start from values that `advance` has checked.
            if !self.checked {
                self.check(fields)?;
            }
            <T as NumericElement>::to_f64(self.remaining * largest()).ceil()
        };
        self.checked = true;
        if !steps.is_finite() {
            return Err(not_finite_input());
        }
        if steps > MAX_SUB_STEPS {
            return Err(Error::InvalidInput(format!(
                "scalar transport: the time step is {steps:e} times the stability limit of the grid"
            )));
        }
        let step = self.remaining / T::from_f64(steps.max(1.0));
        self.remaining = if steps > 1.0 {
            self.remaining - step
        } else {
            T::ZERO
        };
        Ok(GlobalStep(step))
    }
}

fn not_finite_input() -> Error {
    Error::InvalidInput(
        "scalar transport: velocity, viscosity or turbulence field is not finite".to_string(),
    )
}

/// Check the values that the boundary conditions store on the edge of the grid with rows of
/// `nx` nodes.
///
/// # Errors
/// Returns an error if one is not finite.
pub(crate) fn check_edge<T: RealField, const N: usize>(fields: [&[T]; N], nx: usize) -> Result<()> {
    let finite = |&value: &T| <T as NumericElement>::is_finite(value);
    let holds = fields.iter().all(|field| {
        let mut rows = field.chunks_exact(nx);
        rows.next().is_none_or(|row| row.iter().all(finite))
            && rows.next_back().is_none_or(|row| row.iter().all(finite))
            && rows.all(|row| finite(&row[0]) && finite(&row[nx - 1]))
    });
    if holds {
        Ok(())
    } else {
        Err(Error::Solver(
            "scalar transport: a boundary condition gives a value that is not finite".to_string(),
        ))
    }
}

/// Largest component of `measure` over the items, and at least zero. Not finite if a
/// value is not.
#[inline]
pub(crate) fn largest<V, T: RealField, const M: usize>(
    items: &[V],
    measure: impl Fn(&V) -> [T; M],
) -> [T; M] {
    const LANES: usize = 4;
    // The maximum passes over NaN and the sum does not. The lanes keep the reduction
    // from waiting for the previous value.
    let (mut maximum, mut sum) = ([[T::ZERO; M]; LANES], [[T::ZERO; M]; LANES]);
    let mut include = |lane: usize, item: &V| {
        let value = measure(item);
        for c in 0..M {
            maximum[lane][c] = larger(value[c], maximum[lane][c]);
            sum[lane][c] += value[c];
        }
    };
    let blocks = items.chunks_exact(LANES);
    for item in blocks.remainder() {
        include(0, item);
    }
    for block in blocks {
        for (lane, item) in block.iter().enumerate() {
            include(lane, item);
        }
    }
    std::array::from_fn(|c| {
        let [mut largest, mut total] = [T::ZERO; 2];
        for lane in 0..LANES {
            largest = larger(maximum[lane][c], largest);
            total += sum[lane][c];
        }
        if <T as NumericElement>::is_finite(total) {
            largest
        } else {
            total
        }
    })
}

/// Largest magnitude of each velocity component. Not finite if a value is not.
pub(crate) fn largest_velocity<T: RealField>(velocity: &[Vector2<T>]) -> [T; 2] {
    let abs = <T as NumericElement>::abs;
    largest(velocity, |velocity| [abs(velocity[0]), abs(velocity[1])])
}

/// Diffusivity below which a step of length `dt` is stable on a uniform grid, from the
/// largest nodal velocity components.
///
/// `Λ ≤ 2 (u/Δx + v/Δy) + 2 Γ (1/Δx² + 1/Δy²)`. The result is negative if the velocity
/// alone exceeds the limit, and NaN if it is not finite.
pub(crate) fn admissible_diffusivity<T: RealField>(
    grid: &Grid<UniformAxis<T>, UniformAxis<T>>,
    [u, v]: [T; 2],
    dt: T,
) -> T {
    let (x, y) = (grid.x.inverse_width(1), grid.y.inverse_width(1));
    let advection = u * x + v * y;
    (T::from_f64(0.5) / dt - advection) / (x * x + y * y)
}

/// Whether `amount ≤ limit` with a finite limit. The amount is then finite as well, unless
/// it is `−∞`.
#[inline]
pub(crate) fn within<T: RealField>(amount: T, limit: T) -> bool {
    amount <= limit && limit < T::INFINITY
}

/// Whether `condition` holds at every node. It stops at the first block of nodes that
/// contains an exception.
#[inline]
pub(crate) fn everywhere<T: Copy, const M: usize>(
    fields: [&[T]; M],
    condition: impl Fn([T; M]) -> bool,
) -> bool {
    const BLOCK: usize = 256;
    let count = fields[0].len();
    (0..count).step_by(BLOCK).all(|first| {
        let length = BLOCK.min(count - first);
        let block = fields.map(|field| &field[first..][..length]);
        // Without an exit inside the block the compiler can compare several nodes at once.
        (0..length).fold(true, |holds, node| {
            holds & condition(block.map(|field| field[node]))
        })
    })
}

/// Raise the values to `floor`. Returns whether all of them were finite.
///
/// The sum of finite values is finite below the range of the type divided by their number.
#[inline]
fn floor_and_check<T: RealField>(values: &mut [T], floor: T) -> bool {
    const LANES: usize = 4;
    let mut sum = [T::ZERO; LANES];
    let mut blocks = values.chunks_exact_mut(LANES);
    for block in &mut blocks {
        for (sum, value) in sum.iter_mut().zip(block) {
            *sum += *value;
            *value = larger(floor, *value);
        }
    }
    for value in blocks.into_remainder() {
        sum[0] += *value;
        *value = larger(floor, *value);
    }
    <T as NumericElement>::is_finite(sum[0] + sum[1] + sum[2] + sum[3])
}

/// The larger of two numbers, compiled to one instruction. Returns `b` if `a` is NaN.
#[inline]
pub(crate) fn larger<T: PartialOrd>(a: T, b: T) -> T {
    if a > b { a } else { b }
}

/// The smaller of two numbers, compiled to one instruction. Returns `b` if `a` is NaN.
#[inline]
pub(crate) fn smaller<T: PartialOrd>(a: T, b: T) -> T {
    if a < b { a } else { b }
}

/// Derivatives at a node along an axis.
struct Slopes<T> {
    central: T,
    /// The smaller and the larger one-sided difference.
    range: [T; 2],
}

impl<T: RealField> Slopes<T> {
    #[inline]
    fn new(axis: &impl Axis<T>, i: usize, values: [T; 3]) -> Self {
        let backward = (values[1] - values[0]) * axis.face(i - 1).inverse_distance;
        let forward = (values[2] - values[1]) * axis.face(i).inverse_distance;
        Self {
            central: axis.derivative(i, values),
            range: [smaller(backward, forward), larger(backward, forward)],
        }
    }

    /// Interpolation of the central derivatives of two nodes, limited to zero or to
    /// twice the smallest one-sided difference.
    #[inline]
    fn limited_mean(&self, other: &Self, weight: T) -> T {
        let two = T::from_f64(2.0);
        let mean = self.central + weight * (other.central - self.central);
        let most = larger(two * smaller(self.range[0], other.range[0]), T::ZERO);
        let least = smaller(two * larger(self.range[1], other.range[1]), T::ZERO);
        smaller(larger(mean, least), most)
    }
}

/// Conductance `Γ_f/d` and flux of one scalar at a row of faces.
#[derive(Debug, Clone)]
struct FaceRow<T> {
    conductance: Vec<T>,
    /// `Γ_xy`. Empty for a scalar diffusivity.
    cross: Vec<T>,
    flux: Vec<T>,
}

impl<T: RealField> FaceRow<T> {
    fn new(faces: usize, tensor: bool) -> Self {
        Self {
            conductance: vec![T::ZERO; faces],
            cross: vec![T::ZERO; if tensor { faces } else { 0 }],
            flux: vec![T::ZERO; faces],
        }
    }

    /// Set the conductances from `Γ` at the nodes on either side.
    #[inline]
    fn set_conductance(
        &mut self,
        [below, above]: [&[T]; 2],
        geometry: impl Fn(usize) -> grid::Face<T>,
    ) {
        let count = self.conductance.len();
        let (below, above) = (&below[..count], &above[..count]);
        for (i, conductance) in self.conductance.iter_mut().enumerate() {
            let face = geometry(i);
            *conductance = (below[i] + face.weight * (above[i] - below[i])) * face.inverse_distance;
        }
    }

    /// Set `Γ_xy` from the values at the nodes on either side.
    #[inline]
    fn set_cross(&mut self, [below, above]: [&[T]; 2], weight: impl Fn(usize) -> T) {
        let count = self.cross.len();
        let (below, above) = (&below[..count], &above[..count]);
        for (i, cross) in self.cross.iter_mut().enumerate() {
            *cross = below[i] + weight(i) * (above[i] - below[i]);
        }
    }

    /// Set the fluxes from the values at the nodes `i − 1` to `i + 2` around each face.
    ///
    /// The faces lie between the second and the third slice. `LOWER` and `UPPER` tell
    /// whether the nodes of the first and of the last slice exist.
    #[inline]
    fn set_flux<const LOWER: bool, const UPPER: bool>(
        &mut self,
        faces: Range<usize>,
        velocity: &[T],
        [below, here, above, beyond]: [&[T]; 4],
        geometry: impl Fn(usize) -> grid::Face<T>,
    ) {
        let count = faces.len();
        let velocity = &velocity[faces.clone()][..count];
        let conductance = &self.conductance[faces.clone()][..count];
        let flux = &mut self.flux[faces.clone()][..count];
        let (below, here) = (&below[..count], &here[..count]);
        let (above, beyond) = (&above[..count], &beyond[..count]);
        let half = T::from_f64(0.5);
        for i in 0..count {
            let grid::Face { central, .. } = geometry(faces.start + i);
            let forward = velocity[i] >= T::ZERO;
            // Difference across the face, and across the two nodes upstream of it, both
            // towards larger i. Without the second upstream node the slope continues.
            let jump = above[i] - here[i];
            let lower = if LOWER { here[i] - below[i] } else { jump };
            let upper = if UPPER { beyond[i] - above[i] } else { jump };
            let upstream = if forward { lower } else { upper };
            let [toward, reach] = if forward { central[0] } else { central[1] };
            // Minmod of c̄ and the two differences: c̄ clamped between zero and the
            // difference closer to zero, and zero if their signs differ.
            let least = smaller(larger(jump, upstream), T::ZERO);
            let most = larger(smaller(jump, upstream), T::ZERO);
            let increment = smaller(larger(toward * jump + reach * upstream, least), most);
            // The upwind value is φ_i + c or φ_{i+1} − c. This is u φ_f in either case.
            let mean = half * (here[i] + above[i]);
            let upwinding = <T as NumericElement>::abs(velocity[i]) * (half * jump - increment);
            flux[i] = velocity[i] * mean - (upwinding + conductance[i] * jump);
        }
    }
}

/// Row buffers of one scalar.
#[derive(Debug, Clone)]
struct ScalarRows<T> {
    south: FaceRow<T>,
    north: FaceRow<T>,
    /// Old values of the row south of the present one.
    below: Vec<T>,
    /// Old values of the present row.
    here: Vec<T>,
}

/// Row buffers of the kernel for `N` scalars.
#[derive(Debug, Clone)]
pub(crate) struct ScalarTransport<T, const N: usize> {
    scalars: [ScalarRows<T>; N],
    /// Faces between the nodes of the present row, for one scalar after the other.
    row: FaceRow<T>,
    /// Coefficients at the present row and at the one north of it.
    present: [Coefficients<T>; N],
    next: [Coefficients<T>; N],
    /// Velocities at the faces of the present row.
    row_velocity: Vec<T>,
    south_velocity: Vec<T>,
    north_velocity: Vec<T>,
    /// `∇·U` in the control volumes of the present row.
    divergence: Vec<T>,
    /// Transport rates of the interior nodes of the present row.
    rates: Vec<T>,
}

impl<T: RealField, const N: usize> ScalarTransport<T, N> {
    /// Buffers for rows of `nx` nodes. No memory is allocated for `nx = 0`.
    pub(crate) fn new(nx: usize) -> Self {
        Self::with_diffusivity(nx, false)
    }

    /// Buffers for closures with a tensor diffusivity.
    pub(crate) fn with_tensor_diffusivity(nx: usize) -> Self {
        Self::with_diffusivity(nx, true)
    }

    fn with_diffusivity(nx: usize, tensor: bool) -> Self {
        let interior = nx.saturating_sub(2);
        let coefficients = || std::array::from_fn(|_| Coefficients::new(nx, tensor));
        Self {
            scalars: std::array::from_fn(|_| ScalarRows {
                south: FaceRow::new(interior, tensor),
                north: FaceRow::new(interior, tensor),
                below: vec![T::ZERO; nx],
                here: vec![T::ZERO; nx],
            }),
            row: FaceRow::new(nx.saturating_sub(1), tensor),
            present: coefficients(),
            next: coefficients(),
            row_velocity: vec![T::ZERO; nx.saturating_sub(1)],
            south_velocity: vec![T::ZERO; interior],
            north_velocity: vec![T::ZERO; interior],
            divergence: vec![T::ZERO; interior],
            rates: vec![T::ZERO; interior],
        }
    }

    /// Largest transport rate `Λ` at the interior nodes for the diffusivity of
    /// [`Closure::limiting_diffusivity`]. Not finite if the velocity or the diffusivity is
    /// not.
    pub(crate) fn largest_rate<X, Y, C>(
        &mut self,
        fields: [&[T]; N],
        grid: &Grid<X, Y>,
        flow: &impl FaceVelocity<T>,
        closure: &mut C,
    ) -> T
    where
        X: Axis<T>,
        Y: Axis<T>,
        C: Closure<T, N>,
    {
        let (nx, ny) = (grid.x.nodes(), grid.y.nodes());
        let mut rate = T::ZERO;
        if nx < 3 || ny < 3 {
            return rate;
        }
        // The buffers of the first scalar serve whichever limits the step.
        closure.limiting_diffusivity(0, fields, &mut self.next[0]);
        for j in 0..ny - 1 {
            std::mem::swap(&mut self.present, &mut self.next);
            closure.limiting_diffusivity(j + 1, fields, &mut self.next[0]);
            self.set_velocity(flow, j);
            self.set_conductance::<_, _, C>(0, grid, j);
            if j > 0 {
                self.set_rates::<_, _, C>(0, grid, j);
                let [row] = largest(&self.rates, |&rate| [rate]);
                if !<T as NumericElement>::is_finite(row) {
                    return row;
                }
                rate = larger(row, rate);
            }
            self.shift(0);
            std::mem::swap(&mut self.south_velocity, &mut self.north_velocity);
        }
        rate
    }

    /// Advance the fields by one step. Only interior nodes change.
    ///
    /// Returns the largest `Σ|φ' − φ| / Σ|φ'|` among the fields for a local step, and zero
    /// otherwise. The sums cover the interior nodes that are not held.
    ///
    /// # Arguments
    /// * `fields` - `φ`, with the boundary values on the edge of the grid
    /// * `flow` - Velocity at the faces
    /// * `step` - Step length, at most `1/Λ` at every node
    /// * `floor` - Smallest admitted value of each field
    /// * `closure` - Diffusivities and sources
    ///
    /// # Errors
    /// Returns an error if a new value is not finite. The fields are not usable then.
    pub(crate) fn advance<X, Y, S, C>(
        &mut self,
        fields: &mut [&mut [T]; N],
        grid: &Grid<X, Y>,
        flow: &impl FaceVelocity<T>,
        step: &S,
        floor: [T; N],
        closure: &mut C,
    ) -> Result<T>
    where
        X: Axis<T>,
        Y: Axis<T>,
        S: StepLength<T>,
        C: Closure<T, N>,
    {
        let (nx, ny) = (grid.x.nodes(), grid.y.nodes());
        let (mut change, mut total) = ([T::ZERO; N], [T::ZERO; N]);
        if nx < 3 || ny < 3 {
            return Ok(T::ZERO);
        }
        for (rows, field) in self.scalars.iter_mut().zip(fields.iter()) {
            rows.here.copy_from_slice(&field[..nx]);
        }
        closure.evaluate(0, fields.each_ref().map(|field| &**field), &mut self.next);
        for j in 0..ny - 1 {
            // The rows from j on still hold the old values, which is all that the closure
            // at row j + 1 and the fluxes through the faces north of row j need.
            std::mem::swap(&mut self.present, &mut self.next);
            closure.evaluate(
                j + 1,
                fields.each_ref().map(|field| &**field),
                &mut self.next,
            );
            self.set_velocity(flow, j);
            if j > 0 {
                self.set_divergence(grid, j);
            }
            for n in 0..N {
                self.set_conductance::<_, _, C>(n, grid, j);
                self.set_flux(n, fields[n], grid, j);
                if C::TENSOR {
                    self.add_cross_flux(n, fields[n], grid, j);
                }
                if j > 0 {
                    let row = &mut fields[n][j * nx + 1..][..nx - 2];
                    if !self.update_row::<_, _, _, C>(n, row, grid, j, step, floor[n]) {
                        return Err(Error::Solver(
                            "scalar transport: a new value of a turbulence field is not finite"
                                .to_string(),
                        ));
                    }
                    if S::LOCAL {
                        let old = &self.scalars[n].here[1..];
                        let sink = &self.present[n].sink[1..];
                        for ((&new, &old), &sink) in row.iter().zip(old).zip(sink) {
                            if sink < T::from_f64(HOLD_RATE) {
                                change[n] += <T as NumericElement>::abs(new - old);
                                total[n] += <T as NumericElement>::abs(new);
                            }
                        }
                    }
                }
                self.shift(n);
                let rows = &mut self.scalars[n];
                std::mem::swap(&mut rows.below, &mut rows.here);
                rows.here.copy_from_slice(&fields[n][(j + 1) * nx..][..nx]);
            }
            std::mem::swap(&mut self.south_velocity, &mut self.north_velocity);
        }
        Ok(if S::LOCAL {
            let changes: [T; N] = std::array::from_fn(|n| change[n] / total[n]);
            let [largest] = largest(&changes, |&change| [change]);
            largest
        } else {
            T::ZERO
        })
    }

    /// Velocities at the faces of row `j` and north of it.
    #[inline]
    fn set_velocity(&mut self, flow: &impl FaceVelocity<T>, j: usize) {
        flow.along_y(j, &mut self.north_velocity);
        if j > 0 {
            flow.along_x(j, &mut self.row_velocity);
        }
    }

    /// `∇·U` in the control volumes of row `j`, which is the same for every scalar.
    #[inline]
    fn set_divergence<X: Axis<T>, Y: Axis<T>>(&mut self, grid: &Grid<X, Y>, j: usize) {
        let count = self.divergence.len();
        let (west, east) = (&self.row_velocity[..count], &self.row_velocity[1..=count]);
        let (south, north) = (&self.south_velocity[..count], &self.north_velocity[..count]);
        let inverse_height = grid.y.inverse_width(j);
        for (i, divergence) in self.divergence.iter_mut().enumerate() {
            *divergence = (east[i] - west[i]) * grid.x.inverse_width(i + 1)
                + (north[i] - south[i]) * inverse_height;
        }
    }

    /// Conductances at the faces of row `j` and north of it.
    #[inline]
    fn set_conductance<X, Y, C>(&mut self, n: usize, grid: &Grid<X, Y>, j: usize)
    where
        X: Axis<T>,
        Y: Axis<T>,
        C: Closure<T, N>,
    {
        let rows = &mut self.scalars[n];
        let (present, next) = (&self.present[n], &self.next[n]);
        let [here, above] = if C::TENSOR {
            [&present.diffusivity_across, &next.diffusivity_across]
        } else {
            [&present.diffusivity, &next.diffusivity]
        };
        let face = grid.y.face(j);
        rows.north
            .set_conductance([&here[1..], &above[1..]], |_| face);
        if j > 0 {
            let along = &present.diffusivity;
            self.row
                .set_conductance([along, &along[1..]], |i| grid.x.face(i));
        }
        if C::TENSOR {
            let (here, above) = (&present.diffusivity_cross, &next.diffusivity_cross);
            rows.north
                .set_cross([&here[1..], &above[1..]], |_| face.weight);
            if j > 0 {
                self.row
                    .set_cross([here, &here[1..]], |i| grid.x.face(i).weight);
            }
        }
    }

    /// Add `−Γ_xy ∂φ/∂t` to the fluxes of [`Self::set_flux`].
    #[inline]
    fn add_cross_flux<X: Axis<T>, Y: Axis<T>>(
        &mut self,
        n: usize,
        field: &[T],
        grid: &Grid<X, Y>,
        j: usize,
    ) {
        let nx = grid.x.nodes();
        let rows = &mut self.scalars[n];
        let (below, here) = (&rows.below[..nx], &rows.here[..nx]);
        let above = &field[(j + 1) * nx..][..nx];

        let weight = grid.y.face(j).weight;
        let FaceRow { cross, flux, .. } = &mut rows.north;
        for (i, (flux, &gamma)) in (1..nx - 1).zip(flux.iter_mut().zip(cross.iter())) {
            let node = |row: &[T]| Slopes::new(&grid.x, i, [row[i - 1], row[i], row[i + 1]]);
            *flux -= gamma * node(here).limited_mean(&node(above), weight);
        }
        if j > 0 {
            let node = |i: usize| Slopes::new(&grid.y, j, [below[i], here[i], above[i]]);
            let FaceRow { cross, flux, .. } = &mut self.row;
            for (i, (flux, &gamma)) in flux.iter_mut().zip(cross.iter()).enumerate() {
                let weight = grid.x.face(i).weight;
                *flux -= gamma * node(i).limited_mean(&node(i + 1), weight);
            }
        }
    }

    /// Fluxes through the faces of row `j` and north of it.
    #[inline]
    fn set_flux<X: Axis<T>, Y: Axis<T>>(
        &mut self,
        n: usize,
        field: &[T],
        grid: &Grid<X, Y>,
        j: usize,
    ) {
        let (nx, ny) = (grid.x.nodes(), grid.y.nodes());
        let count = nx - 2;
        let rows = &mut self.scalars[n];
        let interior = |j: usize| &field[j * nx + 1..][..count];
        let (below, here) = (&rows.below[1..=count], &rows.here[1..=count]);
        let above = interior(j + 1);
        let face = grid.y.face(j);
        let (north, velocity) = (&mut rows.north, &self.north_velocity);
        match (j > 0, j + 2 < ny) {
            (true, true) => {
                let values = [below, here, above, interior(j + 2)];
                north.set_flux::<true, true>(0..count, velocity, values, |_| face);
            }
            (false, true) => {
                let values = [here, here, above, interior(j + 2)];
                north.set_flux::<false, true>(0..count, velocity, values, |_| face);
            }
            (true, false) => {
                let values = [below, here, above, above];
                north.set_flux::<true, false>(0..count, velocity, values, |_| face);
            }
            (false, false) => {
                let values = [here, here, above, above];
                north.set_flux::<false, false>(0..count, velocity, values, |_| face);
            }
        }
        if j > 0 {
            let old = &rows.here[..nx];
            let from = |i: usize| &old[i..];
            let geometry = |i| grid.x.face(i);
            let (row, velocity) = (&mut self.row, &self.row_velocity);
            let first = [from(0), from(0), from(1), from(2)];
            row.set_flux::<false, true>(0..1, velocity, first, geometry);
            let middle = [from(0), from(1), from(2), from(3)];
            row.set_flux::<true, true>(1..count, velocity, middle, geometry);
            let last = [
                from(count - 1),
                from(count),
                from(count + 1),
                from(count + 1),
            ];
            row.set_flux::<true, false>(count..count + 1, velocity, last, geometry);
        }
    }

    /// New values of the interior nodes of row `j`. Returns whether all are finite.
    #[inline]
    fn update_row<X, Y, S, C>(
        &mut self,
        n: usize,
        new: &mut [T],
        grid: &Grid<X, Y>,
        j: usize,
        step: &S,
        floor: T,
    ) -> bool
    where
        X: Axis<T>,
        Y: Axis<T>,
        S: StepLength<T>,
        C: Closure<T, N>,
    {
        if S::LOCAL {
            self.set_rates::<_, _, C>(n, grid, j);
        }
        let count = new.len();
        let rows = &self.scalars[n];
        let old = &rows.here[1..][..count];
        let source = &self.present[n].source[1..][..count];
        let sink = &self.present[n].sink[1..][..count];
        let flux = &self.row.flux[..=count];
        let divergence = &self.divergence[..count];
        let (south_flux, north_flux) = (&rows.south.flux[..count], &rows.north.flux[..count]);
        let rates = &self.rates[..count];
        let inverse_height = grid.y.inverse_width(j);
        for i in 0..count {
            let phi = old[i];
            let gain = (flux[i] - flux[i + 1]) * grid.x.inverse_width(i + 1)
                + (south_flux[i] - north_flux[i]) * inverse_height
                + phi * divergence[i];
            let dt = step.at(rates[i]);
            let value = (phi + dt * (gain + source[i])) / (T::ONE + dt * sink[i]);
            new[i] = value;
        }
        floor_and_check(new, floor)
    }

    /// Make the faces north of the present row the south ones of the next.
    #[inline]
    fn shift(&mut self, n: usize) {
        let rows = &mut self.scalars[n];
        std::mem::swap(&mut rows.south, &mut rows.north);
    }

    /// Transport rates `Λ` of the interior nodes of row `j`, whose faces are in the buffers.
    #[inline]
    fn set_rates<X, Y, C>(&mut self, n: usize, grid: &Grid<X, Y>, j: usize)
    where
        X: Axis<T>,
        Y: Axis<T>,
        C: Closure<T, N>,
    {
        let rows = &self.scalars[n];
        let along = &self.row.conductance;
        // Slices of a common length, for vector instructions
        let count = self.rates.len();
        let (u_west, u_east) = (&self.row_velocity[..count], &self.row_velocity[1..=count]);
        let (west, east) = (&along[..count], &along[1..=count]);
        let (v_south, v_north) = (&self.south_velocity[..count], &self.north_velocity[..count]);
        let (south, north) = (
            &rows.south.conductance[..count],
            &rows.north.conductance[..count],
        );
        let inverse_height = grid.y.inverse_width(j);
        let abs = <T as NumericElement>::abs;
        for (i, rate) in self.rates.iter_mut().enumerate() {
            *rate = (abs(u_west[i]) + abs(u_east[i]) + west[i] + east[i])
                * grid.x.inverse_width(i + 1)
                + (abs(v_south[i]) + abs(v_north[i]) + south[i] + north[i]) * inverse_height;
        }
        if C::TENSOR {
            let (row, south, north) = (&self.row.cross, &rows.south.cross, &rows.north.cross);
            let (west, east) = (&row[..count], &row[1..=count]);
            let (south, north) = (&south[..count], &north[..count]);
            let steepest = |one: grid::Face<T>, other: grid::Face<T>| {
                larger(one.inverse_distance, other.inverse_distance)
            };
            let two = T::from_f64(2.0);
            let across = two * steepest(grid.y.face(j - 1), grid.y.face(j));
            for (i, rate) in self.rates.iter_mut().enumerate() {
                let along = two * steepest(grid.x.face(i), grid.x.face(i + 1));
                *rate += (abs(west[i]) + abs(east[i])) * across * grid.x.inverse_width(i + 1)
                    + (abs(south[i]) + abs(north[i])) * along * inverse_height;
            }
        }
    }
}
