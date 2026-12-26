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
mod tests;

pub(crate) use grid::{Axis, CellAxis, Grid, UniformAxis};

use cfd_core::error::{Error, Result};
use eunomia::{NumericElement, RealField};
use leto::geometry::Vector2;
use std::ops::Range;

/// Largest number of sub-steps in one call of a model's `update`.
///
/// A step beyond it is refused, because it would look like a hang.
const MAX_SUB_STEPS: f64 = 1e6;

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
}

/// Closure of a model with `N` transported scalars.
pub(crate) trait Closure<T, const N: usize> {
    /// Whether the diffusivity is a tensor.
    const TENSOR: bool = false;

    /// Evaluate the coefficients at the nodes of row `j` from the fields before the
    /// step. The rows `j − 1`, `j` and `j + 1` hold these values. The first and the last
    /// row need the diffusivity only.
    fn evaluate(&mut self, j: usize, fields: [&[T]; N], row: &mut [Coefficients<T>; N]);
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
    /// Whether the change of the field is of interest.
    const MONITORED: bool;

    fn at(&self, rate: impl FnOnce() -> T) -> T;
}

/// The same step everywhere, for a solution that is accurate in time.
pub(crate) struct GlobalStep<T>(pub(crate) T);

impl<T: Copy> StepLength<T> for GlobalStep<T> {
    const MONITORED: bool = false;

    #[inline]
    fn at(&self, _rate: impl FnOnce() -> T) -> T {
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
    const MONITORED: bool = true;

    #[inline]
    fn at(&self, rate: impl FnOnce() -> T) -> T {
        T::from_f64(Self::RELAXATION) / rate()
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
}

impl<T: RealField> SubSteps<T> {
    /// # Errors
    /// Rejects an interval that is negative or not finite.
    pub(crate) fn try_new(interval: T) -> Result<Self> {
        if !(<T as NumericElement>::is_finite(interval) && interval >= T::ZERO) {
            return Err(Error::InvalidConfiguration(format!(
                "scalar transport: time step must be finite and non-negative, got {interval:?}"
            )));
        }
        Ok(Self {
            remaining: interval,
        })
    }

    /// Whether the interval is covered.
    pub(crate) fn is_done(&self) -> bool {
        self.remaining <= T::ZERO
    }

    /// Next step: the remaining time, divided into equal parts that satisfy `Δt Λ ≤ 1`
    /// at every node.
    ///
    /// # Arguments
    /// * `bound` - Upper bound of `Λ`
    /// * `largest` - Largest `Λ`, evaluated only if the bound does not admit one step
    ///
    /// # Errors
    /// Returns an error if a rate is not finite, which means that the fields are not, or
    /// if the interval takes more than a million steps.
    pub(crate) fn next(&mut self, bound: T, largest: impl FnOnce() -> T) -> Result<GlobalStep<T>> {
        let count = |rate: T| <T as NumericElement>::to_f64(self.remaining * rate).ceil();
        let mut steps = count(bound);
        if steps > 1.0 {
            steps = count(largest());
        }
        if !steps.is_finite() {
            return Err(Error::InvalidInput(
                "scalar transport: velocity, viscosity or turbulence field is not finite"
                    .to_string(),
            ));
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

/// Largest `value(i)` for `i < count` in each component, and at least zero. Not finite
/// if a value is not.
#[inline]
pub(crate) fn largest<T: RealField, const M: usize>(
    count: usize,
    value: impl Fn(usize) -> [T; M],
) -> [T; M] {
    const LANES: usize = 4;
    // The maximum passes over NaN and the sum does not. The lanes keep the reduction
    // from waiting for the previous value.
    let (mut maximum, mut sum) = ([[T::ZERO; M]; LANES], [[T::ZERO; M]; LANES]);
    let blocks = count / LANES;
    let mut include = |lane: usize, value: [T; M]| {
        for c in 0..M {
            maximum[lane][c] = larger(value[c], maximum[lane][c]);
            sum[lane][c] += value[c];
        }
    };
    for block in 0..blocks {
        for lane in 0..LANES {
            include(lane, value(block * LANES + lane));
        }
    }
    for i in blocks * LANES..count {
        include(0, value(i));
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

/// Upper bound of the transport rate `Λ` on a uniform grid from upper bounds of the
/// nodal velocity components and of the diffusivity along each axis.
pub(crate) fn rate_bound<T: RealField>(
    grid: &Grid<UniformAxis<T>, UniformAxis<T>>,
    [u, v]: [T; 2],
    [along, across]: [T; 2],
) -> T {
    let (x, y) = (grid.x.inverse_width(1), grid.y.inverse_width(1));
    let rate = (u + along * x) * x + (v + across * y) * y;
    rate + rate
}

/// Largest magnitude of each velocity component.
pub(crate) fn largest_velocity<T: RealField>(velocity: &[Vector2<T>]) -> [T; 2] {
    let abs = <T as NumericElement>::abs;
    largest(velocity.len(), |node| {
        [abs(velocity[node][0]), abs(velocity[node][1])]
    })
}

/// The larger of two numbers, compiled to one instruction. Returns `b` if `a` is NaN.
#[inline]
fn larger<T: PartialOrd>(a: T, b: T) -> T {
    if a > b { a } else { b }
}

/// The smaller of two numbers, compiled to one instruction. Returns `b` if `a` is NaN.
#[inline]
fn smaller<T: PartialOrd>(a: T, b: T) -> T {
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
    /// Faces between the nodes of the present row.
    row: FaceRow<T>,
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
    /// Coefficients at the present row and at the one north of it.
    present: [Coefficients<T>; N],
    next: [Coefficients<T>; N],
    /// Velocities at the faces of the present row.
    row_velocity: Vec<T>,
    south_velocity: Vec<T>,
    north_velocity: Vec<T>,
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
                row: FaceRow::new(nx.saturating_sub(1), tensor),
                south: FaceRow::new(interior, tensor),
                north: FaceRow::new(interior, tensor),
                below: vec![T::ZERO; nx],
                here: vec![T::ZERO; nx],
            }),
            present: coefficients(),
            next: coefficients(),
            row_velocity: vec![T::ZERO; nx.saturating_sub(1)],
            south_velocity: vec![T::ZERO; interior],
            north_velocity: vec![T::ZERO; interior],
        }
    }

    /// Largest transport rate `Λ` of scalar `LIMITING` at the interior nodes. Not finite
    /// if the velocity or the diffusivity is not.
    pub(crate) fn largest_rate<const LIMITING: usize, X, Y, C>(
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
        closure.evaluate(0, fields, &mut self.next);
        for j in 0..ny - 1 {
            std::mem::swap(&mut self.present, &mut self.next);
            closure.evaluate(j + 1, fields, &mut self.next);
            self.set_velocity(flow, j);
            self.set_conductance::<_, _, C>(LIMITING, grid, j);
            if j > 0 {
                let [row] = largest(nx - 2, |i| [self.rate::<_, _, C>(LIMITING, grid, i + 1, j)]);
                if !<T as NumericElement>::is_finite(row) {
                    return row;
                }
                rate = larger(row, rate);
            }
            self.shift(LIMITING);
            std::mem::swap(&mut self.south_velocity, &mut self.north_velocity);
        }
        rate
    }

    /// Advance the fields by one step. Only interior nodes change.
    ///
    /// Returns the largest `Σ|φ' − φ| / Σ|φ'|` over the interior nodes among the fields
    /// if the step is monitored, and zero otherwise. The change is not finite if a new
    /// value is not.
    ///
    /// # Arguments
    /// * `fields` - `φ`, with the boundary values on the edge of the grid
    /// * `flow` - Velocity at the faces
    /// * `step` - Step length, at most `1/Λ` at every node
    /// * `floor` - Smallest admitted value of each field
    /// * `closure` - Diffusivities and sources
    pub(crate) fn advance<X, Y, S, C>(
        &mut self,
        fields: &mut [&mut [T]; N],
        grid: &Grid<X, Y>,
        flow: &impl FaceVelocity<T>,
        step: &S,
        floor: [T; N],
        closure: &mut C,
    ) -> T
    where
        X: Axis<T>,
        Y: Axis<T>,
        S: StepLength<T>,
        C: Closure<T, N>,
    {
        let (nx, ny) = (grid.x.nodes(), grid.y.nodes());
        let (mut change, mut total) = ([T::ZERO; N], [T::ZERO; N]);
        if nx < 3 || ny < 3 {
            return T::ZERO;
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
            for n in 0..N {
                self.set_conductance::<_, _, C>(n, grid, j);
                self.set_flux(n, fields[n], grid, j);
                if C::TENSOR {
                    self.add_cross_flux(n, fields[n], grid, j);
                }
                if j > 0 {
                    let row = &mut fields[n][j * nx + 1..][..nx - 2];
                    self.update_row::<_, _, _, C>(n, row, grid, j, step, floor[n]);
                    if S::MONITORED {
                        for (&new, &old) in row.iter().zip(&self.scalars[n].here[1..]) {
                            change[n] += <T as NumericElement>::abs(new - old);
                            total[n] += <T as NumericElement>::abs(new);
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
        if S::MONITORED {
            let [largest] = largest(N, |n| [change[n] / total[n]]);
            largest
        } else {
            T::ZERO
        }
    }

    /// Velocities at the faces of row `j` and north of it.
    #[inline]
    fn set_velocity(&mut self, flow: &impl FaceVelocity<T>, j: usize) {
        flow.along_y(j, &mut self.north_velocity);
        if j > 0 {
            flow.along_x(j, &mut self.row_velocity);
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
            rows.row
                .set_conductance([along, &along[1..]], |i| grid.x.face(i));
        }
        if C::TENSOR {
            let (here, above) = (&present.diffusivity_cross, &next.diffusivity_cross);
            rows.north
                .set_cross([&here[1..], &above[1..]], |_| face.weight);
            if j > 0 {
                rows.row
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
            let FaceRow { cross, flux, .. } = &mut rows.row;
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
            let (row, velocity) = (&mut rows.row, &self.row_velocity);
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

    /// New values of the interior nodes of row `j`.
    #[inline]
    fn update_row<X, Y, S, C>(
        &self,
        n: usize,
        new: &mut [T],
        grid: &Grid<X, Y>,
        j: usize,
        step: &S,
        floor: T,
    ) where
        X: Axis<T>,
        Y: Axis<T>,
        S: StepLength<T>,
        C: Closure<T, N>,
    {
        let count = new.len();
        let rows = &self.scalars[n];
        let old = &rows.here[1..][..count];
        let source = &self.present[n].source[1..][..count];
        let sink = &self.present[n].sink[1..][..count];
        let flux = &rows.row.flux[..=count];
        let velocity = &self.row_velocity[..=count];
        let (south_flux, north_flux) = (&rows.south.flux[..count], &rows.north.flux[..count]);
        let south_velocity = &self.south_velocity[..count];
        let north_velocity = &self.north_velocity[..count];
        let inverse_height = grid.y.inverse_width(j);
        for i in 0..count {
            let phi = old[i];
            let gain = (flux[i] - flux[i + 1] + phi * (velocity[i + 1] - velocity[i]))
                * grid.x.inverse_width(i + 1)
                + (south_flux[i] - north_flux[i] + phi * (north_velocity[i] - south_velocity[i]))
                    * inverse_height;
            let dt = step.at(|| self.rate::<_, _, C>(n, grid, i + 1, j));
            let value = (phi + dt * (gain + source[i])) / (T::ONE + dt * sink[i]);
            // A value that is not a number stays one.
            new[i] = larger(floor, value);
        }
    }

    /// Make the faces north of the present row the south ones of the next.
    #[inline]
    fn shift(&mut self, n: usize) {
        let rows = &mut self.scalars[n];
        std::mem::swap(&mut rows.south, &mut rows.north);
    }

    /// Transport rate of node `(i, j)`, whose faces are in the buffers.
    #[inline]
    fn rate<X, Y, C>(&self, n: usize, grid: &Grid<X, Y>, i: usize, j: usize) -> T
    where
        X: Axis<T>,
        Y: Axis<T>,
        C: Closure<T, N>,
    {
        let abs = <T as NumericElement>::abs;
        let rows = &self.scalars[n];
        let cross = if C::TENSOR {
            let steepest = |west: grid::Face<T>, east: grid::Face<T>| {
                larger(west.inverse_distance, east.inverse_distance)
            };
            let along = steepest(grid.x.face(i - 1), grid.x.face(i));
            let across = steepest(grid.y.face(j - 1), grid.y.face(j));
            let sum = (abs(rows.row.cross[i - 1]) + abs(rows.row.cross[i]))
                * across
                * grid.x.inverse_width(i)
                + (abs(rows.south.cross[i - 1]) + abs(rows.north.cross[i - 1]))
                    * along
                    * grid.y.inverse_width(j);
            sum + sum
        } else {
            T::ZERO
        };
        cross
            + (abs(self.row_velocity[i - 1])
                + abs(self.row_velocity[i])
                + rows.row.conductance[i - 1]
                + rows.row.conductance[i])
                * grid.x.inverse_width(i)
            + (abs(self.south_velocity[i - 1])
                + abs(self.north_velocity[i - 1])
                + rows.south.conductance[i - 1]
                + rows.north.conductance[i - 1])
                * grid.y.inverse_width(j)
    }
}
