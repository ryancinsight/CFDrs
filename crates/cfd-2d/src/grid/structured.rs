//! Structured grid implementation for 2D CFD
//!
//! # Theorem
//! The grid topology must form a valid, non-overlapping partition of the computational domain.
//!
//! **Proof sketch**:
//! For a finite volume discretization to be conservative, the control volumes $\Omega_i$
//! must satisfy $\cup_i \Omega_i = \Omega$ and $\Omega_i \cap \Omega_j = \emptyset$ for $i \neq j$.
//! The grid data structures enforce this by maintaining strict adjacency invariants
//! and ensuring that the sum of face area vectors for any closed cell is exactly zero:
//! $\sum_f \mathbf{A}_f = \mathbf{0}$.

use super::boundary::BoundaryType;
use super::traits::Grid2D;
use crate::scalar::from_usize;
use aequitas::systems::si::quantities::{Area, Length};
use cfd_core::error::{Error, Result};
use eunomia::FloatElement;
use gaia_cartesian::{
    AxisSpacing, WorldPosition, adjacent, uniform_interval_spacing, uniform_position,
};
use leto::geometry::Vector2;
use std::collections::HashMap;

/// Placement of samples on a uniform structured grid.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum GridPlacement {
    /// Samples lie on nodes, including the two ends of each axis.
    Nodes,
    /// Samples lie at the centers of control volumes.
    CellCenters,
}

/// 2D structured grid implementation
#[derive(Debug, Clone)]
pub struct StructuredGrid2D<T> {
    /// Number of samples in x direction
    pub nx: usize,
    /// Number of samples in y direction
    pub ny: usize,
    /// Domain bounds: (`x_min`, `x_max`, `y_min`, `y_max`)
    pub bounds: (T, T, T, T),
    /// Sample spacing in x direction
    pub dx: T,
    /// Sample spacing in y direction
    pub dy: T,
    /// Boundary conditions
    pub boundaries: HashMap<(usize, usize), BoundaryType>,
    placement: GridPlacement,
}

impl<T> StructuredGrid2D<T> {
    /// Construct a nodal grid with bounds in metres.
    /// # Errors
    /// Returns an error if either axis has fewer than two nodes or invalid bounds.
    pub fn new(nx: usize, ny: usize, x_min: T, x_max: T, y_min: T, y_max: T) -> Result<Self>
    where
        T: FloatElement,
    {
        Self::try_new_typed(
            [nx, ny],
            [[x_min, x_max], [y_min, y_max]].map(|axis| axis.map(Length::from_base)),
            GridPlacement::Nodes,
        )
    }

    /// Construct a finite-volume grid with bounds in metres.
    /// # Errors
    /// Returns an error if either axis has no cells or invalid bounds.
    pub fn new_cell_centered(
        nx: usize,
        ny: usize,
        x_min: T,
        x_max: T,
        y_min: T,
        y_max: T,
    ) -> Result<Self>
    where
        T: FloatElement,
    {
        Self::try_new_typed(
            [nx, ny],
            [[x_min, x_max], [y_min, y_max]].map(|axis| axis.map(Length::from_base)),
            GridPlacement::CellCenters,
        )
    }

    /// Construct a nodal or cell-centered grid from typed bounds.
    /// # Errors
    /// Returns an error for insufficient samples, invalid spans or unrepresentable spacing.
    pub fn try_new_typed(
        [nx, ny]: [usize; 2],
        [[x_min, x_max], [y_min, y_max]]: [[Length<T>; 2]; 2],
        placement: GridPlacement,
    ) -> Result<Self>
    where
        T: FloatElement,
    {
        let offset = usize::from(placement == GridPlacement::Nodes);
        if nx <= offset || ny <= offset || nx.checked_mul(ny).is_none() {
            return Err(Error::InvalidConfiguration(
                "Invalid structured grid sample counts".into(),
            ));
        }

        let x_span = *x_max.as_base() - *x_min.as_base();
        let y_span = *y_max.as_base() - *y_min.as_base();
        let dx =
            *uniform_interval_spacing(Length::from_base(x_span), from_usize(nx - offset)).as_base();
        let dy =
            *uniform_interval_spacing(Length::from_base(y_span), from_usize(ny - offset)).as_base();
        if !dx.is_finite() || !dy.is_finite() || dx <= T::ZERO || dy <= T::ZERO {
            return Err(Error::InvalidConfiguration(
                "Structured grid intervals must be finite and positive".into(),
            ));
        }

        Ok(Self {
            nx,
            ny,
            bounds: (
                *x_min.as_base(),
                *x_max.as_base(),
                *y_min.as_base(),
                *y_max.as_base(),
            ),
            dx,
            dy,
            boundaries: HashMap::new(),
            placement,
        })
    }

    /// Return the location represented by one stored sample.
    pub const fn placement(&self) -> GridPlacement {
        self.placement
    }

    pub(crate) fn into_cell_centered(mut self) -> Result<Self>
    where
        T: FloatElement,
    {
        if self.placement == GridPlacement::Nodes {
            let (x_min, x_max, y_min, y_max) = self.bounds;
            let mut grid = Self::new_cell_centered(self.nx, self.ny, x_min, x_max, y_min, y_max)?;
            core::mem::swap(&mut self.boundaries, &mut grid.boundaries);
            return Ok(grid);
        }
        Ok(self)
    }

    pub(crate) fn control_face_coordinate(&self, axis: usize, index: usize, face: bool) -> T
    where
        T: FloatElement,
    {
        let (lower, upper, count, spacing) = if axis == 0 {
            (self.bounds.0, self.bounds.1, self.nx, self.dx)
        } else {
            (self.bounds.2, self.bounds.3, self.ny, self.dy)
        };
        if face && index == count {
            return upper;
        }
        if face && index == 0 {
            return lower;
        }
        let offset = if face { T::ZERO } else { T::from_f64(0.5) };
        uniform_position(
            WorldPosition::from_base(lower),
            AxisSpacing::from_length(Length::from_base(spacing)),
            from_usize::<T>(index) + offset,
        )
        .base()
    }

    /// Create a unit square grid
    pub fn unit_square(nx: usize, ny: usize) -> Result<Self>
    where
        T: FloatElement,
    {
        Self::new(nx, ny, T::ZERO, T::ONE, T::ZERO, T::ONE)
    }

    /// Get the number of cells in x direction.
    pub fn nx(&self) -> usize {
        self.nx
    }

    /// Get the number of cells in y direction.
    pub fn ny(&self) -> usize {
        self.ny
    }

    /// Set boundary type for a cell
    pub fn set_boundary(&mut self, i: usize, j: usize, boundary_type: BoundaryType) {
        self.boundaries.insert((i, j), boundary_type);
    }

    /// Set boundaries for all edges
    pub fn set_edge_boundaries(&mut self, boundary_type: BoundaryType) {
        // Bottom edge
        for i in 0..self.nx {
            self.set_boundary(i, 0, boundary_type);
        }
        // Top edge
        for i in 0..self.nx {
            self.set_boundary(i, self.ny - 1, boundary_type);
        }
        // Left edge
        for j in 0..self.ny {
            self.set_boundary(0, j, boundary_type);
        }
        // Right edge
        for j in 0..self.ny {
            self.set_boundary(self.nx - 1, j, boundary_type);
        }
    }

    /// Get grid spacing
    pub fn spacing(&self) -> (T, T)
    where
        T: Copy,
    {
        (self.dx, self.dy)
    }

    /// Iterate over all grid cells
    pub fn iter(&self) -> impl Iterator<Item = (usize, usize)> + '_ {
        (0..self.nx).flat_map(move |i| (0..self.ny).map(move |j| (i, j)))
    }

    /// Check if indices are valid
    fn check_indices(&self, i: usize, j: usize) -> Result<()> {
        if i >= self.nx || j >= self.ny {
            return Err(Error::InvalidConfiguration(format!(
                "Cell indices ({}, {}) out of bounds for grid {}x{}",
                i, j, self.nx, self.ny
            )));
        }
        Ok(())
    }

    /// Get the sample position in metres.
    pub fn sample_position(&self, i: usize, j: usize) -> Result<Vector2<T>>
    where
        T: FloatElement,
    {
        let [x, y] = self.sample_position_typed(i, j)?;
        Ok(Vector2::new(*x.as_base(), *y.as_base()))
    }

    /// Get the typed physical position of a sample.
    ///
    /// Nodal grids include both declared endpoints. Cell-centered grids
    /// sample the midpoint of each control volume.
    pub fn sample_position_typed(&self, i: usize, j: usize) -> Result<[Length<T>; 2]>
    where
        T: FloatElement,
    {
        self.check_indices(i, j)?;
        let offset = match self.placement {
            GridPlacement::Nodes => T::ZERO,
            GridPlacement::CellCenters => T::from_f64(0.5),
        };
        let coordinate = |index: usize, count: usize, lower, upper, spacing| {
            if self.placement == GridPlacement::Nodes {
                if index == 0 {
                    return Length::from_base(lower);
                }
                if index == count - 1 {
                    return Length::from_base(upper);
                }
            }
            uniform_position(
                WorldPosition::from_base(lower),
                AxisSpacing::from_length(Length::from_base(spacing)),
                from_usize::<T>(index) + offset,
            )
            .length()
        };
        Ok([
            coordinate(i, self.nx, self.bounds.0, self.bounds.1, self.dx),
            coordinate(j, self.ny, self.bounds.2, self.bounds.3, self.dy),
        ])
    }

    /// Get the position of the grid sample associated with a control volume.
    pub fn cell_center(&self, i: usize, j: usize) -> Result<Vector2<T>>
    where
        T: FloatElement,
    {
        self.sample_position(i, j)
    }

    /// Get the control-volume area in square metres.
    pub fn cell_area(&self, i: usize, j: usize) -> Result<T>
    where
        T: FloatElement,
    {
        Ok(*self.cell_area_typed(i, j)?.as_base())
    }

    /// Get the typed control-volume area.
    /// A node on a domain face owns half an interval normal to that face.
    pub fn cell_area_typed(&self, i: usize, j: usize) -> Result<Area<T>>
    where
        T: FloatElement,
    {
        self.check_indices(i, j)?;
        let width = |index, count, step: T| {
            if self.placement == GridPlacement::Nodes && (index == 0 || index == count - 1) {
                step * T::from_f64(0.5)
            } else {
                step
            }
        };
        Ok(Area::from_base(
            width(i, self.nx, self.dx) * width(j, self.ny, self.dy),
        ))
    }

    /// Get neighboring cell indices.
    pub fn neighbors(&self, i: usize, j: usize) -> Vec<(usize, usize)> {
        self.neighbor_iter(i, j).collect()
    }

    /// Get neighboring cell indices as an iterator.
    pub fn neighbor_iter(&self, i: usize, j: usize) -> impl Iterator<Item = (usize, usize)> {
        let shape = [self.nx, self.ny, 1];
        [(0, false), (0, true), (1, false), (1, true)]
            .into_iter()
            .filter_map(move |(axis, positive)| {
                if i >= shape[0] || j >= shape[1] {
                    return None;
                }
                adjacent([i, j, 0], shape, axis, positive).map(|[x, y, _]| (x, y))
            })
    }

    /// Check if cell is on a structured-grid boundary.
    pub fn is_boundary(&self, i: usize, j: usize) -> bool {
        i == 0 || i == self.nx - 1 || j == 0 || j == self.ny - 1
    }

    /// Get the configured boundary type for a cell.
    pub fn boundary_type(&self, i: usize, j: usize) -> Option<BoundaryType> {
        self.boundaries.get(&(i, j)).copied()
    }
}

impl<T: FloatElement> Grid2D<T> for StructuredGrid2D<T> {
    fn nx(&self) -> usize {
        self.nx()
    }

    fn ny(&self) -> usize {
        self.ny()
    }

    fn cell_center(&self, i: usize, j: usize) -> Result<Vector2<T>> {
        self.cell_center(i, j)
    }

    fn cell_area(&self, i: usize, j: usize) -> Result<T> {
        self.cell_area(i, j)
    }

    fn neighbors(&self, i: usize, j: usize) -> Vec<(usize, usize)> {
        self.neighbors(i, j)
    }

    fn neighbor_iter(&self, i: usize, j: usize) -> impl Iterator<Item = (usize, usize)> {
        self.neighbor_iter(i, j)
    }

    fn is_boundary(&self, i: usize, j: usize) -> bool {
        self.is_boundary(i, j)
    }

    fn boundary_type(&self, i: usize, j: usize) -> Option<BoundaryType> {
        self.boundary_type(i, j)
    }
}

#[cfg(test)]
mod tests {
    use super::{GridPlacement, StructuredGrid2D};
    use aequitas::systems::si::{
        quantities::Length,
        units::{Meter, Millimeter},
    };

    #[test]
    fn typed_control_volume_and_provider_adjacency_match_the_bounds() {
        let grid = StructuredGrid2D::new_cell_centered(2, 3, 4.0_f64, 8.0, -1.0, 2.0)
            .expect("valid cell-centered domain");
        let position = grid.sample_position_typed(0, 1).expect("valid cell center");
        assert_eq!(
            position.map(|value| value.as_base().to_bits()),
            [5.0_f64.to_bits(), 0.5_f64.to_bits()]
        );
        assert_eq!(
            grid.cell_area_typed(0, 1)
                .expect("valid control volume")
                .as_base()
                .to_bits(),
            2.0_f64.to_bits()
        );
        assert_eq!(grid.neighbors(0, 1), [(1, 1), (0, 0), (0, 2)]);
        assert!(grid.neighbors(usize::MAX, 1).is_empty());
    }

    #[test]
    fn translated_nodal_and_cell_grids_close_the_same_area() {
        let m = Length::from_unit::<Meter>;
        let mm = Length::from_unit::<Millimeter>;
        let bounds = [[mm(2_000.0_f64), m(5.0)], [m(-2.0), mm(2_000.0)]];
        for placement in [GridPlacement::Nodes, GridPlacement::CellCenters] {
            let grid = StructuredGrid2D::try_new_typed([4, 3], bounds, placement)
                .expect("valid translated grid");
            let mut area = 0.0;
            for (i, j) in grid.iter() {
                let sample = grid.sample_position(i, j).expect("sample in bounds");
                assert!((2.0..=5.0).contains(&sample.x));
                assert!((-2.0..=2.0).contains(&sample.y));
                area += grid.cell_area(i, j).expect("valid control volume");
            }
            assert!((area - 12.0).abs() < 1e-12);
            let last = grid.sample_position(3, 2).expect("last sample");
            if placement == GridPlacement::Nodes {
                assert_eq!(
                    (last.x.to_bits(), last.y.to_bits()),
                    (5.0_f64.to_bits(), 2.0_f64.to_bits())
                );
            } else {
                assert_eq!(
                    grid.control_face_coordinate(1, 3, true).to_bits(),
                    2.0_f64.to_bits()
                );
                assert!(last.y < 2.0);
            }
        }
    }

    #[test]
    fn cell_centered_axes_admit_one_cell() {
        let grid = StructuredGrid2D::new_cell_centered(1, 1, -2.0_f32, 2.0, 3.0, 5.0)
            .expect("single cell covers the domain");
        let center = grid.cell_center(0, 0).expect("one center");
        assert_eq!(center.x.to_bits(), 0.0_f32.to_bits());
        assert_eq!(center.y.to_bits(), 4.0_f32.to_bits());
        assert_eq!(
            grid.cell_area(0, 0).expect("one cell").to_bits(),
            8.0_f32.to_bits()
        );
        assert!(StructuredGrid2D::new(1, 1, -2.0_f32, 2.0, 3.0, 5.0).is_err());
    }
}
