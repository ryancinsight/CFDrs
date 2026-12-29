//! Face-based pressure correction equation assembly and solution.
//!
//! Separated from correction.rs to adhere to file length limits.

use super::pressure::PressureCorrectionSolver;
use crate::grid::array2d::Array2D;
use crate::physics::momentum::validate_boundary_consistency;
use crate::scalar;
use cfd_core::CfdScalar;
use eunomia::{FloatElement, NumericElement};
use leto::Array1;
use leto_ops::CsrMatrix;
use leto_ops::norm_l2;
use std::fmt::Debug;

struct FacePressureRow<T> {
    fluid: bool,
    diagonal: T,
    neighbors: [Option<(usize, T)>; 4],
}

fn map_pressure_index(idx: usize, reference_idx: Option<usize>) -> Option<usize> {
    if let Some(reference_idx) = reference_idx {
        match idx.cmp(&reference_idx) {
            std::cmp::Ordering::Equal => None,
            std::cmp::Ordering::Less => Some(idx),
            std::cmp::Ordering::Greater => Some(idx - 1),
        }
    } else {
        Some(idx)
    }
}

fn face_pressure_row<T: CfdScalar + Copy + FloatElement>(
    i: usize,
    j: usize,
    idx: usize,
    nx: usize,
    ny: usize,
    dx2_inv: T,
    dy2_inv: T,
    d_x: &Array2D<T>,
    d_y: &Array2D<T>,
    mask: &crate::fields::Field2D<bool>,
    dirichlet: [bool; 4],
    reference_idx: Option<usize>,
) -> FacePressureRow<T> {
    if !mask.at(i, j) {
        return FacePressureRow {
            fluid: false,
            diagonal: scalar::one(),
            neighbors: [None; 4],
        };
    }

    let mut diagonal = scalar::zero();
    let mut neighbors = [None; 4];

    let west = d_x[(i - 1, j)] * dx2_inv;
    if i > 1 && mask.at(i - 1, j) {
        diagonal += west;
        neighbors[0] =
            map_pressure_index(idx - (ny - 2), reference_idx).map(|column| (column, -west));
    } else if i == 1 && dirichlet[0] {
        diagonal += west;
    }

    let east = d_x[(i, j)] * dx2_inv;
    if i < nx - 2 && mask.at(i + 1, j) {
        diagonal += east;
        neighbors[1] =
            map_pressure_index(idx + (ny - 2), reference_idx).map(|column| (column, -east));
    } else if i == nx - 2 && dirichlet[1] {
        diagonal += east;
    }

    let south = d_y[(i, j - 1)] * dy2_inv;
    if j > 1 && mask.at(i, j - 1) {
        diagonal += south;
        neighbors[2] = map_pressure_index(idx - 1, reference_idx).map(|column| (column, -south));
    } else if j == 1 && dirichlet[2] {
        diagonal += south;
    }

    let north = d_y[(i, j)] * dy2_inv;
    if j < ny - 2 && mask.at(i, j + 1) {
        diagonal += north;
        neighbors[3] = map_pressure_index(idx + 1, reference_idx).map(|column| (column, -north));
    } else if j == ny - 2 && dirichlet[3] {
        diagonal += north;
    }

    FacePressureRow {
        fluid: true,
        diagonal,
        neighbors,
    }
}

fn set_face_matrix_row<T: CfdScalar + Copy>(
    matrix: &mut CsrMatrix<T>,
    row_idx: usize,
    row: &FacePressureRow<T>,
) -> cfd_core::error::Result<bool> {
    let start = matrix.row_ptr()[row_idx];
    let end = matrix.row_ptr()[row_idx + 1];
    // A fixed mask and anchor give exactly one diagonal plus these neighbors.
    // Check every slot as we update it, avoiding a full copy of the CSR values.
    if end - start != 1 + row.neighbors.iter().flatten().count() {
        return Err(cfd_core::error::Error::InvalidConfiguration(
            "cached face-pressure row changed width".to_string(),
        ));
    }
    let mut changed = false;

    let mut set_value = |column: usize, value: T| -> bool {
        for position in start..end {
            if matrix.col_indices()[position] == column {
                let slot = &mut matrix.values_mut()[position];
                changed |= *slot != value;
                *slot = value;
                return true;
            }
        }
        false
    };

    if !set_value(row_idx, row.diagonal) {
        return Err(cfd_core::error::Error::InvalidConfiguration(
            "cached face-pressure matrix lost its diagonal entry".to_string(),
        ));
    }
    for (column, value) in row.neighbors.iter().flatten().copied() {
        if !set_value(column, value) {
            return Err(cfd_core::error::Error::InvalidConfiguration(
                "cached face-pressure matrix lost a neighbor entry".to_string(),
            ));
        }
    }
    Ok(changed)
}

impl<T: CfdScalar + Copy + Debug + FloatElement> PressureCorrectionSolver<T> {
    /// Solve pressure correction equation using face velocities (Rhie-Chow)
    pub fn solve_pressure_correction_from_faces(
        &self,
        u_face: &Array2D<T>,
        v_face: &Array2D<T>,
        d_x: &Array2D<T>,
        d_y: &Array2D<T>,
        _rho: T,
        fields: &crate::fields::SimulationFields<T>,
        boundary_conditions: &std::collections::HashMap<
            String,
            cfd_core::physics::boundary::BoundaryCondition<T>,
        >,
        _rebuild_matrix: bool,
        output_correction: &mut Array2D<T>,
    ) -> cfd_core::error::Result<()> {
        let nx = self.grid.nx;
        let ny = self.grid.ny;
        let dx = self.grid.dx;
        let dy = self.grid.dy;

        validate_boundary_consistency(boundary_conditions, &self.grid)
            .map_err(|error| cfd_core::error::Error::InvalidConfiguration(error.to_string()))?;

        let n = (nx - 2) * (ny - 2);
        if n <= 1 {
            for i in 0..nx {
                for j in 0..ny {
                    output_correction[(i, j)] = scalar::zero::<T>();
                }
            }
            return Ok(());
        }

        let is_dirichlet = |side: &str| -> bool {
            if let Some(bc) = boundary_conditions.get(side) {
                matches!(
                    bc,
                    cfd_core::physics::boundary::BoundaryCondition::PressureOutlet { .. }
                        | cfd_core::physics::boundary::BoundaryCondition::PressureInlet { .. }
                        | cfd_core::physics::boundary::BoundaryCondition::CharacteristicOutlet { .. }
                )
            } else {
                false
            }
        };

        let dirichlet = [
            is_dirichlet("west"),
            is_dirichlet("east"),
            is_dirichlet("south"),
            is_dirichlet("north"),
        ];
        let has_dirichlet = dirichlet.into_iter().any(|value| value);

        let (system_size, reference_idx) = if has_dirichlet {
            (n, None)
        } else {
            let ref_idx = (1..nx - 1)
                .flat_map(|i| (1..ny - 1).map(move |j| (i, j)))
                .enumerate()
                .find(|(_, (i, j))| fields.mask.at(*i, *j))
                .map_or(0usize, |(idx, _)| idx);
            (n - 1, Some(ref_idx))
        };

        self.cache
            .enter(|cache| -> cfd_core::error::Result<()> {
                let rhs = match &mut cache.rhs {
                    Some(vector) if vector.shape()[0] == system_size => vector,
                    slot => slot.insert(Array1::from_elem([system_size], scalar::zero::<T>())),
                };
                rhs.fill(scalar::zero::<T>());

                let dx2_inv = scalar::one::<T>() / (dx * dx);
                let dy2_inv = scalar::one::<T>() / (dy * dy);

                let mut max_residual = scalar::zero::<T>();

                for i in 1..nx - 1 {
                    for j in 1..ny - 1 {
                        let idx = (i - 1) * (ny - 2) + (j - 1);
                        if Some(idx) == reference_idx {
                            continue;
                        }
                        let row_idx = map_pressure_index(idx, reference_idx)
                            .expect("invariant: non-reference pressure row has a system index");

                        if fields.mask.at(i, j) {
                            let div_u = (u_face[(i, j)] - u_face[(i - 1, j)]) / dx
                                + (v_face[(i, j)] - v_face[(i, j - 1)]) / dy;
                            rhs[row_idx] = -div_u;

                            let abs_rhs = NumericElement::abs(rhs[row_idx]);
                            if abs_rhs > max_residual {
                                max_residual = abs_rhs;
                            }
                        }
                    }
                }

                tracing::debug!(
                    "Pressure Solve (faces): n={n}, rhs_norm={:?}, max_residual={max_residual:?}",
                    norm_l2(&rhs.view())
                        .expect("invariant: face-pressure RHS Leto vector has a valid layout")
                );

                let mask_matches = cache
                    .face_matrix_mask
                    .as_deref()
                    .is_some_and(|mask| mask == fields.mask.as_slice());
                let boundary_matches = cache
                    .face_matrix_dirichlet
                    .as_ref()
                    .is_some_and(|cached| *cached == dirichlet);
                let mut coefficients_changed = false;
                let matrix = if cache.face_stencil && mask_matches && boundary_matches {
                    let matrix = cache.laplacian.as_mut().ok_or_else(|| {
                        cfd_core::error::Error::InvalidConfiguration(
                            "face-pressure matrix metadata has no cached matrix".to_string(),
                        )
                    })?;
                    for i in 1..nx - 1 {
                        for j in 1..ny - 1 {
                            let idx = (i - 1) * (ny - 2) + (j - 1);
                            if Some(idx) == reference_idx {
                                continue;
                            }
                            let row_idx = map_pressure_index(idx, reference_idx)
                                .expect("invariant: non-reference pressure row has a system index");
                            let row = face_pressure_row(
                                i,
                                j,
                                idx,
                                nx,
                                ny,
                                dx2_inv,
                                dy2_inv,
                                d_x,
                                d_y,
                                &fields.mask,
                                dirichlet,
                                reference_idx,
                            );
                            match set_face_matrix_row(matrix, row_idx, &row) {
                                Ok(changed) => coefficients_changed |= changed,
                                Err(error) => {
                                    // The partial update must never be reused by either stencil.
                                    cache.amg_preconditioner = None;
                                    cache.face_matrix_dirichlet = None;
                                    return Err(error);
                                }
                            }
                        }
                    }
                    matrix
                } else {
                    let builder = super::pressure::PressureSolverCache::reset_matrix_builder_mut(
                        &mut cache.matrix_builder,
                        system_size,
                        system_size,
                    );
                    for i in 1..nx - 1 {
                        for j in 1..ny - 1 {
                            let idx = (i - 1) * (ny - 2) + (j - 1);
                            if Some(idx) == reference_idx {
                                continue;
                            }
                            let row_idx = map_pressure_index(idx, reference_idx)
                                .expect("invariant: non-reference pressure row has a system index");
                            let row = face_pressure_row(
                                i,
                                j,
                                idx,
                                nx,
                                ny,
                                dx2_inv,
                                dy2_inv,
                                d_x,
                                d_y,
                                &fields.mask,
                                dirichlet,
                                reference_idx,
                            );
                            if row.fluid {
                                for (column, value) in row.neighbors.iter().flatten().copied() {
                                    builder.add_entry(row_idx, column, value)?;
                                }
                                builder.add_entry(row_idx, row_idx, row.diagonal)?;
                            } else {
                                builder.add_entry(row_idx, row_idx, row.diagonal)?;
                            }
                        }
                    }
                    let matrix = builder.build_reuse()?;
                    // Rebuilt sparsity invalidates a hierarchy even if its values match.
                    cache.amg_preconditioner = None;
                    cache.face_stencil = true;
                    let cached_mask = cache.face_matrix_mask.get_or_insert_with(Vec::new);
                    cached_mask.clear();
                    cached_mask.extend_from_slice(fields.mask.as_slice());
                    cache.face_matrix_dirichlet = Some(dirichlet);
                    cache.laplacian.insert(matrix)
                };

                let nrows = matrix.nrows();
                let p_correction_vec = match &mut cache.solution {
                    Some(vector) if vector.shape()[0] == nrows => vector,
                    slot => slot.insert(Array1::from_elem([nrows], scalar::zero::<T>())),
                };
                p_correction_vec.fill(scalar::zero::<T>());
                self.dispatch_solve(
                    &mut cache.krylov,
                    &mut cache.amg_preconditioner,
                    coefficients_changed,
                    matrix,
                    rhs,
                    p_correction_vec,
                )?;

                self.scatter_correction(
                    p_correction_vec,
                    reference_idx,
                    &|idx| map_pressure_index(idx, reference_idx),
                    Some(boundary_conditions),
                    output_correction,
                )?;

                Ok(())
            })
            .map_err(|_| {
                cfd_core::error::Error::InvalidConfiguration(
                    "re-entrant pressure solver access".to_string(),
                )
            })
            .and_then(|res| res)
    }

    /// Scatter solution vector back to 2D grid with appropriate boundary conditions
    pub(super) fn scatter_correction(
        &self,
        solution: &Array1<T>,
        reference_idx: Option<usize>,
        map_index: &dyn Fn(usize) -> Option<usize>,
        boundary_conditions: Option<
            &std::collections::HashMap<String, cfd_core::physics::boundary::BoundaryCondition<T>>,
        >,
        output_correction: &mut Array2D<T>,
    ) -> cfd_core::error::Result<()> {
        let nx = self.grid.nx;
        let ny = self.grid.ny;
        for i in 1..nx - 1 {
            for j in 1..ny - 1 {
                let idx = (i - 1) * (ny - 2) + (j - 1);
                let value = if Some(idx) == reference_idx {
                    scalar::zero::<T>()
                } else if let Some(col_idx) = map_index(idx) {
                    solution[col_idx]
                } else {
                    scalar::zero::<T>()
                };
                output_correction[(i, j)] = value;
            }
        }

        let is_dirichlet = |side: &str| -> bool {
            if let Some(bcs) = boundary_conditions
                && let Some(bc) = bcs.get(side)
            {
                return matches!(
                    bc,
                    cfd_core::physics::boundary::BoundaryCondition::PressureOutlet { .. }
                        | cfd_core::physics::boundary::BoundaryCondition::PressureInlet { .. }
                        | cfd_core::physics::boundary::BoundaryCondition::CharacteristicOutlet { .. }
                );
            }
            false
        };

        // South boundary
        if is_dirichlet("south") {
            for i in 0..nx {
                output_correction[(i, 0)] = scalar::zero::<T>();
            }
        } else {
            for i in 0..nx {
                output_correction[(i, 0)] = output_correction[(i, 1)];
            }
        }

        // North boundary
        if is_dirichlet("north") {
            for i in 0..nx {
                output_correction[(i, ny - 1)] = scalar::zero::<T>();
            }
        } else {
            for i in 0..nx {
                output_correction[(i, ny - 1)] = output_correction[(i, ny - 2)];
            }
        }

        // West boundary
        if is_dirichlet("west") {
            for j in 0..ny {
                output_correction[(0, j)] = scalar::zero::<T>();
            }
        } else {
            for j in 0..ny {
                output_correction[(0, j)] = output_correction[(1, j)];
            }
        }

        // East boundary
        if is_dirichlet("east") {
            for j in 0..ny {
                output_correction[(nx - 1, j)] = scalar::zero::<T>();
            }
        } else {
            for j in 0..ny {
                output_correction[(nx - 1, j)] = output_correction[(nx - 2, j)];
            }
        }

        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::fields::SimulationFields;
    use crate::grid::StructuredGrid2D;
    use crate::grid::array2d::Array2D;
    use crate::pressure_velocity::config::PressureLinearSolver;
    use cfd_core::physics::boundary::BoundaryCondition;
    use std::collections::HashMap;

    #[test]
    fn face_based_pressure_correction_with_walls_is_well_posed() {
        let grid = StructuredGrid2D::new(6, 6, 0.0, 1.0, 0.0, 1.0).expect("expected value");
        let solver = PressureCorrectionSolver::new(
            grid.clone(),
            PressureLinearSolver::GMRES { restart_dim: 10 },
        )
        .expect("expected value");
        let fields: SimulationFields<f64> = SimulationFields::new(6, 6);

        let boundary_conditions = HashMap::from([
            ("west".to_string(), BoundaryCondition::wall_no_slip()),
            ("east".to_string(), BoundaryCondition::wall_no_slip()),
            ("north".to_string(), BoundaryCondition::wall_no_slip()),
            ("south".to_string(), BoundaryCondition::wall_no_slip()),
        ]);

        let u_face = Array2D::new(grid.nx - 1, grid.ny, 0.0);
        let v_face = Array2D::new(grid.nx, grid.ny - 1, 0.0);
        let d_x = Array2D::new(grid.nx - 1, grid.ny, 1.0);
        let d_y = Array2D::new(grid.nx, grid.ny - 1, 1.0);
        let mut p_corr = Array2D::new(grid.nx, grid.ny, 1.0);

        solver
            .solve_pressure_correction_from_faces(
                &u_face,
                &v_face,
                &d_x,
                &d_y,
                1.0,
                &fields,
                &boundary_conditions,
                true,
                &mut p_corr,
            )
            .expect("expected value");

        for i in 0..grid.nx {
            for j in 0..grid.ny {
                let value = p_corr[(i, j)];
                assert!(value.is_finite(), "pressure correction must be finite");
                assert!(value.abs() < 1e-10, "expected zero correction, got {value}");
            }
        }
    }

    #[test]
    fn changing_face_coefficients_and_stencils_matches_fresh_solve() {
        let grid = StructuredGrid2D::new(8, 7, 0.0, 1.0, 0.0, 2.0).expect("grid");
        let make = || {
            PressureCorrectionSolver::new(
                grid.clone(),
                PressureLinearSolver::GMRES { restart_dim: 10 },
            )
            .expect("solver")
        };
        let solver = make();
        let fields: SimulationFields<f64> = SimulationFields::new(8, 7);
        let walls = ["west", "east", "north", "south"]
            .map(|s| (s.to_owned(), BoundaryCondition::wall_no_slip()))
            .into_iter()
            .collect();
        let mut u = Array2D::new(7, 7, 0.0);
        u[(3, 2)] = 0.75;
        let v = Array2D::new(8, 6, 0.0);
        let dy = Array2D::new(8, 6, 1.0);
        for scale in [1.0, 1.0, 1.25, 0.5, 1.0] {
            let dx = Array2D::new(7, 7, scale);
            let solve = |s: &PressureCorrectionSolver<f64>| {
                let mut out = Array2D::new(8, 7, 0.0);
                s.solve_pressure_correction_from_faces(
                    &u, &v, &dx, &dy, 1.0, &fields, &walls, false, &mut out,
                )
                .expect("face solve");
                out
            };
            let actual = solve(&solver);
            let expected = solve(&make());
            let mut peak = 0.0_f64;
            for i in 1..7 {
                for j in 1..6 {
                    peak = peak.max(expected[(i, j)].abs());
                    assert!((actual[(i, j)] - expected[(i, j)]).abs() < 1e-7);
                }
            }
            assert!(peak > 1e-6);
            if scale == 0.5 {
                let mut out = Array2D::new(8, 7, 0.0);
                solver
                    .solve_pressure_correction(&fields, 1.0, 1.0, Some(&walls), false, &mut out)
                    .expect("cell solve");
            }
        }
    }
}
