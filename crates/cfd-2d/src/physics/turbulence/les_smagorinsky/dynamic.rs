//! Dynamic Smagorinsky procedure (Germano et al. 1991, Lilly 1992).
//!
//! # Germano identity
//!
//! Let `Δ` be the grid filter and `^` a test filter of width `αΔ`. The resolved
//! stress between the two filters follows from the velocity alone:
//!
//! ```text
//! L_ij = (u_i u_j)^ − û_i û_j
//! ```
//!
//! The Smagorinsky model `τ_ij − τ_kk δ_ij/n = −2 C_s² Δ² |S| S_ij`, applied at
//! both filter levels with one coefficient, predicts the same tensor:
//!
//! ```text
//! L_ij − L_kk δ_ij/n = C_s² M_ij,   M_ij = 2Δ² [ (|S| S_ij)^ − α² |Ŝ| Ŝ_ij ]
//! ```
//!
//! Lilly's least-squares solution contracts both sides with `M_ij`:
//!
//! ```text
//! C_s² = <L_ij M_ij> / <M_ij M_ij>
//! ```
//!
//! `C_s²` is dimensionless, does not change under a Galilean transformation, and
//! is zero in parallel shear. The stored field holds `C_s²`, not `C_s`: the
//! viscosity is `ν_sgs = C_s² Δ² |S|`.
//!
//! # Discrete choices
//!
//! - **Planar flow.** The tensors are 2×2 and the deviator removes `L_kk/2`. A
//!   planar field has no vortex stretching, so where the resolved flow transfers
//!   energy to larger scales the ratio is negative and is clipped to zero.
//! - **Test filter.** Simpson weights `(1, 4, 1)/6` along each axis. Their second
//!   moment, `h²/3`, is that of a top-hat of width `2h` (`(2h)²/12`), so `α = 2`
//!   holds by construction. An equal-weight three-point box has the second moment
//!   of a top-hat of width `√8 h` and would need `α = √8`.
//! - **Averaging.** `<·>` is one more application of the test filter, so the
//!   coefficient is local. No direction has to be homogeneous.
//! - **Bounds.** `0 ≤ C_s ≤ 0.23`: no negative viscosity, and no spikes where
//!   `M_ij` is close to zero.
//! - **Domain edge.** The stencil fits interior nodes only. An edge node takes the
//!   value of the nearest interior node.
//!
//! # References
//!
//! - Germano, M., Piomelli, U., Moin, P. & Cabot, W.H. (1991). A dynamic
//!   subgrid-scale eddy viscosity model. *Physics of Fluids A* 3(7), 1760-1765.
//! - Lilly, D.K. (1992). A proposed modification of the Germano subgrid-scale
//!   closure method. *Physics of Fluids A* 4(3), 633-635.
//! - ANSYS Fluent Theory Guide, "Dynamic Smagorinsky-Lilly Model": test filter of
//!   twice the grid width, both contractions averaged with the test filter, and
//!   the default bounds 0 and 0.23.

use eunomia::{NumericElement, RealField};
use leto::Array2;
use std::borrow::Cow;

/// Upper bound of `C_s`.
const MAX_SMAGORINSKY_COEFFICIENT: f64 = 0.23;

/// Fields that pass through the test filter; see [`ResolvedFlow::resolved_fields`].
const FILTERED_FIELDS: usize = 9;

/// Rows of the last three `x` positions, already filtered along `y`.
///
/// The test filter is a product of two three-point filters, so three rows are all
/// the state it needs and no full-size filtered field is stored.
struct FilterWindow<T, const N: usize> {
    rows: [Vec<[T; N]>; 3],
    side_weight: T,
    centre_weight: T,
}

impl<T: RealField, const N: usize> FilterWindow<T, N> {
    fn new(ny: usize) -> Self {
        Self {
            rows: std::array::from_fn(|_| vec![[T::ZERO; N]; ny]),
            side_weight: T::from_f64(1.0 / 6.0),
            centre_weight: T::from_f64(2.0 / 3.0),
        }
    }

    #[inline]
    fn combine(&self, before: &[T; N], centre: &[T; N], after: &[T; N]) -> [T; N] {
        std::array::from_fn(|n| {
            self.centre_weight * centre[n] + self.side_weight * (before[n] + after[n])
        })
    }

    /// Drops the oldest row and appends `row`, filtered along `y`.
    ///
    /// The first and last entries have no complete stencil and are left unset.
    fn push(&mut self, row: &[[T; N]]) {
        self.rows.rotate_left(1);
        let mut newest = std::mem::take(&mut self.rows[2]);
        for (filtered, stencil) in newest[1..].iter_mut().zip(row.windows(3)) {
            *filtered = self.combine(&stencil[0], &stencil[1], &stencil[2]);
        }
        self.rows[2] = newest;
    }

    /// The filtered value at the middle row.
    #[inline]
    fn at(&self, j: usize) -> [T; N] {
        self.combine(&self.rows[0][j], &self.rows[1][j], &self.rows[2][j])
    }
}

/// Second-order derivative of both velocity components on a uniform line of at
/// least three nodes.
///
/// The one-sided forms are written with differences, so a constant has the
/// derivative zero without rounding error.
#[inline]
fn derivative<T: RealField>(
    n: usize,
    at: usize,
    spacing: T,
    sample: impl Fn(usize) -> [T; 2],
) -> [T; 2] {
    let four = T::from_f64(4.0);
    let scale = T::from_f64(2.0) * spacing;
    let (edge, near, far, sign) = if at == 0 {
        (sample(0), sample(1), sample(2), T::ONE)
    } else if at + 1 == n {
        (sample(n - 1), sample(n - 2), sample(n - 3), -T::ONE)
    } else {
        let (before, after) = (sample(at - 1), sample(at + 1));
        return std::array::from_fn(|c| (after[c] - before[c]) / scale);
    };
    std::array::from_fn(|c| sign * (four * (near[c] - edge[c]) - (far[c] - edge[c])) / scale)
}

/// Uniform planar velocity samples, `x` index first.
struct ResolvedFlow<'a, T> {
    u: &'a [T],
    v: &'a [T],
    nx: usize,
    ny: usize,
    dx: T,
    dy: T,
}

impl<T: RealField> ResolvedFlow<'_, T> {
    /// Evaluates every field that the identity filters, along row `i`.
    ///
    /// With `d = (S₁₁ − S₂₂)/2` and `t = S₁₁ + S₂₂` the entries are
    /// `[u, v, (u² − v²)/2, uv, d, S₁₂, t, |S|d, |S|S₁₂]`. The deviator of a
    /// symmetric 2×2 tensor has two components, so `L` and `M` need no more.
    fn resolved_fields(&self, i: usize, fields: &mut [[T; FILTERED_FIELDS]]) {
        let half = T::from_f64(0.5);
        for (j, field) in fields.iter_mut().enumerate() {
            let velocity = |i: usize, j: usize| {
                let node = i * self.ny + j;
                [self.u[node], self.v[node]]
            };
            let [u, v] = velocity(i, j);
            let [s11, dv_dx] = derivative(self.nx, i, self.dx, |i| velocity(i, j));
            let [du_dy, s22] = derivative(self.ny, j, self.dy, |j| velocity(i, j));
            let s12 = half * (du_dy + dv_dx);
            let deviator = half * (s11 - s22);
            let trace = s11 + s22;
            let magnitude = strain_magnitude(deviator, s12, trace);
            *field = [
                u,
                v,
                half * (u * u - v * v),
                u * v,
                deviator,
                s12,
                trace,
                magnitude * deviator,
                magnitude * s12,
            ];
        }
    }
}

/// `|S| = √(2 S_ij S_ij)` from the deviator `d`, `S₁₂` and the trace.
#[inline]
fn strain_magnitude<T: RealField>(deviator: T, s12: T, trace: T) -> T {
    let four = T::from_f64(4.0);
    NumericElement::sqrt(four * (deviator * deviator + s12 * s12) + trace * trace)
}

/// `[L_ij M_ij, M_ij M_ij]`, both halved and divided by `Δ⁴`, from the filtered
/// fields of one node.
#[inline]
fn contract<T: RealField>(filtered: &[T; FILTERED_FIELDS], inverse_filter_area: T) -> [T; 2] {
    let half = T::from_f64(0.5);
    let two = T::from_f64(2.0);
    let alpha_squared = T::from_f64(4.0);
    let [
        u,
        v,
        uu_vv,
        uv,
        deviator,
        s12,
        trace,
        magnitude_deviator,
        magnitude_s12,
    ] = *filtered;

    let l_deviator = (uu_vv - half * (u * u - v * v)) * inverse_filter_area;
    let l12 = (uv - u * v) * inverse_filter_area;
    let scale = alpha_squared * strain_magnitude(deviator, s12, trace);
    let m_deviator = two * (magnitude_deviator - scale * deviator);
    let m12 = two * (magnitude_s12 - scale * s12);
    [
        l_deviator * m_deviator + l12 * m12,
        m_deviator * m_deviator + m12 * m12,
    ]
}

/// Computes the dynamic coefficient `C_s²` at every node.
///
/// `coefficient_squared` is overwritten: the coefficient depends on the present
/// velocity only. See the [module documentation](self) for the filter, the
/// averaging and the bounds.
///
/// Fewer than three nodes along an axis leave no node with a complete test
/// filter; the field is then left as it is.
///
/// # Arguments
/// * `coefficient_squared` - receives `C_s²`
/// * `velocity_u`, `velocity_v` - velocity components, `x` index first
/// * `dx`, `dy` - grid spacing; the grid filter width is `√(dx·dy)`
///
/// # Panics
/// Panics if the three fields do not have the same shape.
pub fn update_dynamic_constant<T: RealField>(
    coefficient_squared: &mut Array2<T>,
    velocity_u: &Array2<T>,
    velocity_v: &Array2<T>,
    dx: T,
    dy: T,
) {
    let [nx, ny] = velocity_u.shape();
    assert!(
        velocity_v.shape() == [nx, ny] && coefficient_squared.shape() == [nx, ny],
        "dynamic Smagorinsky fields must have one shape: u {:?}, v {:?}, coefficient {:?}",
        velocity_u.shape(),
        velocity_v.shape(),
        coefficient_squared.shape()
    );
    if nx < 3 || ny < 3 {
        return;
    }

    let (u, v) = (row_major(velocity_u), row_major(velocity_v));
    let flow = ResolvedFlow {
        u: &u,
        v: &v,
        nx,
        ny,
        dx,
        dy,
    };
    let inverse_filter_area = T::ONE / (dx * dy);
    let upper = T::from_f64(MAX_SMAGORINSKY_COEFFICIENT * MAX_SMAGORINSKY_COEFFICIENT);

    let mut fields = vec![[T::ZERO; FILTERED_FIELDS]; ny];
    let mut filtered = FilterWindow::<T, FILTERED_FIELDS>::new(ny);
    let mut contractions = vec![[T::ZERO; 2]; ny];
    let mut averaged = FilterWindow::<T, 2>::new(ny);

    let mut store = |i: usize, averaged: &FilterWindow<T, 2>| {
        for j in 0..ny {
            let [lm, mm] = averaged.at(j.clamp(1, ny - 2));
            // M = 0 only without strain, where the viscosity is zero anyway.
            coefficient_squared[[i, j]] = if mm > T::ZERO {
                (lm / mm).max_scalar(T::ZERO).min_scalar(upper)
            } else {
                T::ZERO
            };
        }
    };

    for i in 0..nx {
        flow.resolved_fields(i, &mut fields);
        filtered.push(&fields);
        if i < 2 {
            continue;
        }
        // Row i − 1 is now interior to the test filter.
        for j in 1..ny - 1 {
            contractions[j] = contract(&filtered.at(j), inverse_filter_area);
        }
        // The average replicates the outermost interior nodes.
        contractions[0] = contractions[1];
        contractions[ny - 1] = contractions[ny - 2];
        if i == 2 {
            averaged.push(&contractions);
        }
        averaged.push(&contractions);
        if i > 2 {
            store(i - 2, &averaged);
        }
        if i == 3 {
            store(0, &averaged);
        }
    }
    averaged.push(&contractions);
    store(nx - 2, &averaged);
    store(nx - 1, &averaged);
    if nx == 3 {
        store(0, &averaged);
    }
}

/// The elements in row-major order, borrowed when they are stored that way.
fn row_major<T: RealField>(field: &Array2<T>) -> Cow<'_, [T]> {
    field.as_slice().map_or_else(
        || Cow::Owned(field.iter().copied().collect()),
        Cow::Borrowed,
    )
}

/// Initialize the `C_s²` field with one value.
pub fn initialize_dynamic_constant<T: RealField>(
    nx: usize,
    ny: usize,
    coefficient_squared: T,
) -> Array2<T> {
    Array2::from_elem([nx, ny], coefficient_squared)
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    fn create_test_velocity_fields(nx: usize, ny: usize) -> (Array2<f64>, Array2<f64>) {
        let mut velocity_u = Array2::zeros([nx, ny]);
        let mut velocity_v = Array2::zeros([nx, ny]);

        // Simple shear flow
        for i in 0..nx {
            for j in 0..ny {
                velocity_u[[i, j]] = (j as f64) * 0.1; // Linear shear
                velocity_v[[i, j]] = 0.0;
            }
        }

        (velocity_u, velocity_v)
    }

    #[test]
    fn test_dynamic_constant_initialization() {
        let dynamic_constant = initialize_dynamic_constant(10, 10, 0.15);

        assert_eq!(dynamic_constant.shape()[0], 10);
        assert_eq!(dynamic_constant.shape()[1], 10);

        for &val in dynamic_constant.iter() {
            assert_relative_eq!(val, 0.15, epsilon = 1e-10);
        }
    }

    /// Parallel shear has `L_ij M_ij = 0`, so one update replaces any earlier value
    /// by zero. This test used to require a positive average, which came from a
    /// 90% share of the previous field.
    #[test]
    fn test_dynamic_constant_update() {
        let (velocity_u, velocity_v) = create_test_velocity_fields(10, 10);
        let mut coefficient_squared = initialize_dynamic_constant(10, 10, 0.1);

        update_dynamic_constant(&mut coefficient_squared, &velocity_u, &velocity_v, 0.1, 0.1);

        assert!(coefficient_squared.iter().all(|&value| value == 0.0));
    }

    #[test]
    fn test_dynamic_constant_bounds() {
        let velocity_u = Array2::from_shape_fn([20, 20], |[i, j]| ((i * 7 + j * 3) % 11) as f64);
        let velocity_v = Array2::from_shape_fn([20, 20], |[i, j]| ((i * 5 + j * 9) % 13) as f64);
        let mut coefficient_squared = initialize_dynamic_constant(20, 20, 0.1);
        update_dynamic_constant(&mut coefficient_squared, &velocity_u, &velocity_v, 0.1, 0.1);

        let bounds = 0.0..=MAX_SMAGORINSKY_COEFFICIENT * MAX_SMAGORINSKY_COEFFICIENT;
        assert!(
            coefficient_squared
                .iter()
                .all(|value| bounds.contains(value))
        );
        let first = coefficient_squared.clone();
        update_dynamic_constant(&mut coefficient_squared, &velocity_u, &velocity_v, 0.1, 0.1);
        // No memory of the previous field.
        assert!(coefficient_squared.iter().eq(first.iter()));
    }

    /// Second moments of the filter weights fix the filter ratio: a top-hat of
    /// width `W` has the second moment `W²/12`.
    #[test]
    fn test_filter_has_twice_the_grid_width() {
        let window = FilterWindow::<f64, 1>::new(3);
        let total = window.centre_weight + 2.0 * window.side_weight;
        let second_moment = 2.0 * window.side_weight;
        assert_relative_eq!(total, 1.0, epsilon = 1e-15);
        assert_relative_eq!((12.0 * second_moment).sqrt(), 2.0, epsilon = 1e-15);
    }

    #[test]
    fn test_smallest_grids() {
        // Three nodes give one interior node, whose value covers the field.
        let velocity_u = Array2::from_shape_fn([3, 3], |[i, _]| -(i as f64));
        let velocity_v = Array2::zeros([3, 3]);
        let mut coefficient_squared = initialize_dynamic_constant(3, 3, 0.5);
        update_dynamic_constant(&mut coefficient_squared, &velocity_u, &velocity_v, 1.0, 1.0);
        for &value in coefficient_squared.iter() {
            assert_relative_eq!(value, 1.0 / (18.0 * 2.0_f64.sqrt()), epsilon = 1e-15);
        }

        // Two nodes along an axis leave the field alone.
        let velocity = Array2::zeros([2, 5]);
        let mut coefficient_squared = initialize_dynamic_constant(2, 5, 0.01);
        update_dynamic_constant(&mut coefficient_squared, &velocity, &velocity, 1.0, 1.0);
        assert!(coefficient_squared.iter().all(|&value| value == 0.01));
    }
}
