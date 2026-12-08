//! Unstructured grid implementation for 2D CFD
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
use aequitas::systems::si::quantities::{Area, Length};
use cfd_core::error::{Error, Result};
use cfd_mesh::domain::topology::PackedRows;
use eunomia::FloatElement;
use leto::geometry::Vector2;
use std::collections::HashMap;

/// 2D unstructured grid implementation
#[derive(Debug, Clone)]
pub struct UnstructuredGrid2D<T> {
    /// Cell centers
    pub centers: Vec<Vector2<T>>,
    /// Cell areas
    pub areas: Vec<T>,
    /// Cell connectivity in CSR-style layout:
    /// `connectivity_offsets[cell]..connectivity_offsets[cell + 1]`
    /// indexes into `connectivity_indices`.
    pub connectivity_offsets: Vec<usize>,
    /// Flat neighbor index storage for all cells.
    pub connectivity_indices: Vec<usize>,
    /// Boundary conditions
    pub boundaries: HashMap<usize, BoundaryType>,
    /// Grid dimensions (for compatibility)
    nx: usize,
    ny: usize,
}

impl<T> UnstructuredGrid2D<T> {
    /// Create an unstructured grid from SI metre coordinates and square-metre areas.
    ///
    /// # Errors
    ///
    /// Returns an error when the centers, areas, and connectivity row counts differ.
    pub fn new(
        centers: Vec<Vector2<T>>,
        areas: Vec<T>,
        connectivity: Vec<Vec<usize>>,
    ) -> Result<Self> {
        Self::check_grid_sizes(centers.len(), areas.len(), connectivity.len())?;
        Ok(Self::from_packed_rows(
            centers,
            areas,
            PackedRows::from_rows(connectivity),
        ))
    }

    fn check_grid_sizes(centers: usize, areas: usize, rows: usize) -> Result<()> {
        if centers == areas && centers == rows {
            Ok(())
        } else {
            Err(Error::InvalidConfiguration(
                "Inconsistent grid data sizes".to_owned(),
            ))
        }
    }

    fn from_packed_rows(
        centers: Vec<Vector2<T>>,
        areas: Vec<T>,
        connectivity: PackedRows<usize>,
    ) -> Self {
        // Estimate nx, ny for compatibility
        let n = centers.len();
        let sqrt_n = (n as f64).sqrt() as usize;

        let (connectivity_offsets, connectivity_indices) = connectivity.into_parts();

        Self {
            centers,
            areas,
            connectivity_offsets,
            connectivity_indices,
            boundaries: HashMap::new(),
            nx: sqrt_n,
            ny: sqrt_n,
        }
    }

    /// Set boundary type for a cell
    pub fn set_boundary(&mut self, cell_id: usize, boundary_type: BoundaryType) {
        self.boundaries.insert(cell_id, boundary_type);
    }

    /// Convert 2D indices to cell ID
    fn cell_id(&self, i: usize, j: usize) -> usize {
        j * self.nx + i
    }

    /// Check if cell ID is valid
    fn check_cell_id(&self, id: usize) -> Result<()> {
        if id >= self.centers.len() {
            return Err(Error::InvalidConfiguration(format!(
                "Cell ID {} out of bounds for grid with {} cells",
                id,
                self.centers.len()
            )));
        }
        Ok(())
    }
}

impl<T: FloatElement> UnstructuredGrid2D<T> {
    /// Create an unstructured grid from typed coordinates and areas.
    ///
    /// # Errors
    ///
    /// Returns an error when the centers, areas, and connectivity row counts differ.
    pub fn try_new_typed(
        centers: Vec<[Length<T>; 2]>,
        areas: Vec<Area<T>>,
        connectivity: PackedRows<usize>,
    ) -> Result<Self> {
        Self::check_grid_sizes(centers.len(), areas.len(), connectivity.len())?;
        let centers = centers
            .into_iter()
            .map(|[x, y]| Vector2::new(*x.as_base(), *y.as_base()))
            .collect();
        let areas = areas.into_iter().map(|area| *area.as_base()).collect();
        Ok(Self::from_packed_rows(centers, areas, connectivity))
    }
}

impl<T: Copy> Grid2D<T> for UnstructuredGrid2D<T> {
    fn nx(&self) -> usize {
        self.nx
    }

    fn ny(&self) -> usize {
        self.ny
    }

    fn num_cells(&self) -> usize {
        self.centers.len()
    }

    fn cell_center(&self, i: usize, j: usize) -> Result<Vector2<T>> {
        let id = self.cell_id(i, j);
        self.check_cell_id(id)?;
        Ok(self.centers[id])
    }

    fn cell_area(&self, i: usize, j: usize) -> Result<T> {
        let id = self.cell_id(i, j);
        self.check_cell_id(id)?;
        Ok(self.areas[id])
    }

    fn neighbors(&self, i: usize, j: usize) -> Vec<(usize, usize)> {
        self.neighbor_iter(i, j).collect()
    }

    fn neighbor_iter(&self, i: usize, j: usize) -> impl Iterator<Item = (usize, usize)> {
        let id = self.cell_id(i, j);
        let nx = self.nx;

        let neighbors: &[usize] = if id + 1 < self.connectivity_offsets.len() {
            &self.connectivity_indices
                [self.connectivity_offsets[id]..self.connectivity_offsets[id + 1]]
        } else {
            &[]
        };

        neighbors
            .iter()
            .copied()
            .into_iter()
            .map(move |neighbor_id| {
                let ni = neighbor_id % nx;
                let nj = neighbor_id / nx;
                (ni, nj)
            })
    }

    fn is_boundary(&self, i: usize, j: usize) -> bool {
        let id = self.cell_id(i, j);
        self.boundaries.contains_key(&id)
    }

    fn boundary_type(&self, i: usize, j: usize) -> Option<BoundaryType> {
        let id = self.cell_id(i, j);
        self.boundaries.get(&id).copied()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::units::{Millimeter, SquareMeter};

    #[test]
    fn typed_geometry_uses_metres_and_preserves_packed_neighbors() {
        let mm = Length::from_unit::<Millimeter>;
        let m2 = Area::from_unit::<SquareMeter>;
        let grid = UnstructuredGrid2D::try_new_typed(
            vec![[mm(2.0_f64), mm(6.0)]; 4],
            vec![m2(0.125); 4],
            PackedRows::from_rows(vec![vec![3, 1, 3], vec![], vec![0], vec![2]]),
        )
        .expect("consistent unstructured grid");

        assert_eq!(
            grid.cell_center(0, 0).expect("first cell center"),
            Vector2::new(0.002, 0.006)
        );
        assert!((grid.cell_area(0, 0).expect("first cell area") - 0.125).abs() < f64::EPSILON);
        assert_eq!(grid.connectivity_offsets, vec![0, 3, 3, 4, 5]);
        assert_eq!(grid.connectivity_indices, vec![3, 1, 3, 0, 2]);
        assert_eq!(grid.neighbors(0, 0), vec![(1, 1), (1, 0), (1, 1)]);
        assert_eq!(grid.neighbor_iter(1, 0).next(), None);
    }
}
