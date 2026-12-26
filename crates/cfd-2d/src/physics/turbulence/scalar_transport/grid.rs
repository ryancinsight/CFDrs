//! Rectilinear node grids for the scalar transport kernel.

use cfd_core::error::{Error, Result};
use eunomia::{NumericElement, RealField};

/// Interpolation and gradient coefficients of the face between nodes `i` and `i + 1`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Face<T> {
    /// `1/d`, where `d = x_{i+1} − x_i`.
    pub(crate) inverse_distance: T,
    /// Weight of node `i + 1` in the linear interpolation to the face.
    pub(crate) weight: T,
    /// Coefficients of the central estimate `c̄` of the distance of the face value from
    /// the upstream value, for flow towards `i + 1` and towards `i`.
    ///
    /// The first multiplies the difference across the face and the second the one
    /// between the two upstream nodes. Each is half of the ratio of the distance
    /// between the upstream node and the face to the distance of the two nodes. Next to
    /// the end of the axis, where the second upstream node does not exist, the kernel
    /// repeats the first difference.
    pub(crate) central: [[T; 2]; 2],
}

/// Nodes and control volumes along one axis.
///
/// The first and the last node hold boundary values. Every other node has a control
/// volume, and consecutive control volumes share a face.
pub(crate) trait Axis<T: RealField> {
    /// Number of nodes, with the two at the ends.
    fn nodes(&self) -> usize;

    /// Face between nodes `i` and `i + 1`.
    fn face(&self, i: usize) -> Face<T>;

    /// Inverse width of the control volume of interior node `i`.
    fn inverse_width(&self, i: usize) -> T;

    /// Second-order derivative at interior node `i` from the values at `i − 1`, `i`
    /// and `i + 1`.
    fn derivative(&self, i: usize, values: [T; 3]) -> T;
}

/// Equidistant nodes, with faces halfway between them.
#[derive(Debug, Clone, Copy)]
pub(crate) struct UniformAxis<T> {
    nodes: usize,
    inverse_spacing: T,
}

impl<T: RealField> UniformAxis<T> {
    /// # Errors
    /// Rejects a spacing that is not positive and finite.
    pub(crate) fn try_new(nodes: usize, spacing: T) -> Result<Self> {
        if !(<T as NumericElement>::is_finite(spacing) && spacing > T::ZERO) {
            return Err(Error::InvalidConfiguration(format!(
                "scalar transport: grid spacing must be finite and positive, got {spacing:?}"
            )));
        }
        Ok(Self {
            nodes,
            inverse_spacing: T::ONE / spacing,
        })
    }
}

impl<T: RealField> Axis<T> for UniformAxis<T> {
    #[inline]
    fn nodes(&self) -> usize {
        self.nodes
    }

    #[inline]
    fn face(&self, _i: usize) -> Face<T> {
        Face {
            inverse_distance: self.inverse_spacing,
            weight: T::from_f64(0.5),
            central: [[T::from_f64(0.25); 2]; 2],
        }
    }

    #[inline]
    fn inverse_width(&self, _i: usize) -> T {
        self.inverse_spacing
    }

    #[inline]
    fn derivative(&self, _i: usize, [previous, _, next]: [T; 3]) -> T {
        (next - previous) * (T::from_f64(0.5) * self.inverse_spacing)
    }
}

/// Axis of a cell-centred grid with a node on each end face.
///
/// Node 0 and node `n + 1` lie on the first and the last face, and node `j` is the
/// centre of cell `j − 1`. A boundary value therefore acts at the boundary itself,
/// half a cell from the nearest centre.
#[derive(Debug, Clone)]
pub(crate) struct CellAxis<T> {
    faces: Vec<Face<T>>,
    inverse_width: Vec<T>,
    /// Weight of the forward difference in the derivative at each node.
    forward_weight: Vec<T>,
}

impl<T: RealField> CellAxis<T> {
    /// Axis of `cells` cells with the face coordinates `position(0)` to
    /// `position(cells)`.
    ///
    /// # Errors
    /// Rejects an axis without cells and a cell without a positive finite width.
    pub(crate) fn try_new(cells: usize, position: impl Fn(usize) -> T) -> Result<Self> {
        let half = T::from_f64(0.5);
        let node = |j: usize| {
            if j == 0 {
                position(0)
            } else if j > cells {
                position(cells)
            } else {
                half * (position(j - 1) + position(j))
            }
        };
        let valid = (0..cells).all(|cell| {
            let width = position(cell + 1) - position(cell);
            <T as NumericElement>::is_finite(width) && width > T::ZERO
        });
        if cells == 0 || !valid {
            return Err(Error::InvalidConfiguration(
                "scalar transport: cell faces must be finite and strictly increasing".to_string(),
            ));
        }
        let distance = |i: usize| node(i + 1) - node(i);
        let faces = (0..=cells)
            .map(|i| {
                // The face between nodes i and i + 1 is face i of the cells.
                let weight = (position(i) - node(i)) / distance(i);
                let opposite = T::ONE - weight;
                let ratio = |next: usize| distance(i) / distance(next);
                let forward = if i == 0 { T::ONE } else { ratio(i - 1) };
                let backward = if i == cells { T::ONE } else { ratio(i + 1) };
                Face {
                    inverse_distance: T::ONE / distance(i),
                    weight,
                    central: [
                        [half * weight, half * weight * forward],
                        [half * opposite, half * opposite * backward],
                    ],
                }
            })
            .collect();
        // The entries of the two end nodes are not used.
        let interior = |i: usize| i.clamp(1, cells);
        Ok(Self {
            faces,
            inverse_width: (0..cells + 2)
                .map(interior)
                .map(|i| T::ONE / (position(i) - position(i - 1)))
                .collect(),
            forward_weight: (0..cells + 2)
                .map(interior)
                .map(|i| distance(i - 1) / (distance(i - 1) + distance(i)))
                .collect(),
        })
    }
}

impl<T: RealField> Axis<T> for CellAxis<T> {
    #[inline]
    fn nodes(&self) -> usize {
        self.inverse_width.len()
    }

    #[inline]
    fn face(&self, i: usize) -> Face<T> {
        self.faces[i]
    }

    #[inline]
    fn inverse_width(&self, i: usize) -> T {
        self.inverse_width[i]
    }

    #[inline]
    fn derivative(&self, i: usize, [previous, here, next]: [T; 3]) -> T {
        let backward = (here - previous) * self.faces[i - 1].inverse_distance;
        let forward = (next - here) * self.faces[i].inverse_distance;
        backward + self.forward_weight[i] * (forward - backward)
    }
}

/// Product of two axes. Node `(i, j)` has the index `j * x.nodes() + i`.
#[derive(Debug, Clone, Copy)]
pub(crate) struct Grid<X, Y> {
    pub(crate) x: X,
    pub(crate) y: Y,
}
