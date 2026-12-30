//! VTK creation and I/O, provided by the `ritk-vtk` crate.
//!
//! VTK is owned by the RITK toolkit (single source of truth); CFDrs does not
//! maintain its own VTK implementation. This module re-exports `ritk-vtk`'s
//! data model (image / poly / structured / unstructured grids, attributes,
//! cell types) and its format writers/readers (legacy VTK, VTU/VTP/VTI, glTF,
//! STL/OBJ/PLY) so they are reachable as `cfd_io::vtk::*`.
//!
//! Available behind the `vtk` feature, which pulls `ritk-vtk` from its remote.

pub use ritk_vtk::*;

#[cfg(test)]
mod tests {
    use super::{
        VtkCellType, VtkUnstructuredGrid, read_vtu_unstructured_grid, write_vtu_unstructured_grid,
    };
    use cfd_mesh::domain::geometry::contour::{Millimeter, Position};
    use cfd_mesh::domain::topology::PackedRows;

    #[test]
    fn vtu_preserves_millimetres_and_solver_connectivity() -> Result<(), Box<dyn std::error::Error>>
    {
        // VTU has no intrinsic length unit. Choose mm at this export boundary.
        let x = Position::<f64>::from_base(0.011).in_unit::<Millimeter>() as f32;
        let mut grid = VtkUnstructuredGrid::new();
        grid.points = vec![[x, -2., 0.], [x, 3., 0.], [15., 3., 0.]];
        // Direct assignment checks the type identity across the VTK re-export.
        grid.cells = PackedRows::from_rows(vec![vec![0u32, 2, 1]]);
        grid.cell_types = vec![VtkCellType::Triangle];
        let dir = tempfile::tempdir()?;
        let path = dir.path().join("contour.vtu");
        write_vtu_unstructured_grid(&path, &grid)?;
        let restored = read_vtu_unstructured_grid(&path)?;
        assert_eq!(
            restored.points,
            [[11., -2., 0.], [11., 3., 0.], [15., 3., 0.]]
        );
        assert_eq!(restored.cell_types, [VtkCellType::Triangle]);
        assert_eq!(restored.cells[0], [0, 2, 1]);
        Ok(())
    }
}
