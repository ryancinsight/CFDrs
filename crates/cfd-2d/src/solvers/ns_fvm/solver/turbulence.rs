//! Coupling of the k-ω SST model to the SIMPLE solver.
//!
//! The model runs on the cells of the staggered grid, extended by one layer of nodes on
//! the boundary faces. Node `(i, j)` for `1 ≤ i ≤ nx`, `1 ≤ j ≤ ny` is the centre of
//! cell `(i − 1, j − 1)`, so rows of different height keep their own spacing, a wall
//! value acts on the wall, and the convecting velocities are those of the staggered
//! faces, which satisfy continuity.
//!
//! SIMPLE looks for a steady solution. Each outer iteration therefore advances `k` and
//! `ω` by the largest stable step of each cell instead of a step in physical time.

use crate::grid::array2d::Array2D;
use crate::physics::turbulence::constants::C_MU;
use crate::physics::turbulence::k_omega_sst::{KOmegaSSTModel, wall_specific_dissipation};
#[cfg(test)]
use crate::physics::turbulence::scalar_transport::Axis;
use crate::physics::turbulence::scalar_transport::{CellAxis, FaceVelocity, Grid};
use crate::solvers::ns_fvm::field::FlowField2D;
use crate::solvers::ns_fvm::grid::StaggeredGrid2D;
use aequitas::systems::si::quantities::KinematicViscosity;
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use eunomia::{FloatElement, NumericElement};
use leto::geometry::Vector2;

/// Turbulence intensity `u'/U` at the inlet.
const INLET_INTENSITY: f64 = 0.01;
/// Turbulent length scale at the inlet over the channel height (Versteeg &
/// Malalasekera 2007, §3.7.2).
const INLET_LENGTH_SCALE: f64 = 0.07;

/// Turbulence model coupling state for the SIMPLE solver.
pub(super) struct TurbulenceCoupling<T: CfdScalar + Copy> {
    model: KOmegaSSTModel<T>,
    /// Turbulent kinetic energy at the nodes. Empty before the first solve.
    k: Vec<T>,
    /// Specific dissipation rate at the nodes.
    omega: Vec<T>,
    velocity: Vec<Vector2<T>>,
    grid: Grid<CellAxis<T>, CellAxis<T>>,
    /// Inverse distance of every node from the nearest wall or solid cell. Infinite on a
    /// wall and in a solid cell.
    inverse_wall_distance: Vec<T>,
    /// Nodes in solid cells, with the distance from the surface of the cell at which a
    /// fluid cell next to it has its centre.
    solid: Vec<(usize, T)>,
}

/// Velocities of the staggered grid at the faces of the extended node grid.
struct StaggeredVelocity<'a, T: CfdScalar + Copy> {
    u: &'a Array2D<T>,
    v: &'a Array2D<T>,
}

impl<T: CfdScalar + Copy> FaceVelocity<T> for StaggeredVelocity<'_, T> {
    #[inline]
    fn along_x(&self, j: usize, faces: &mut [T]) {
        for (i, face) in faces.iter_mut().enumerate() {
            *face = self.u[(i, j - 1)];
        }
    }

    #[inline]
    fn along_y(&self, j: usize, faces: &mut [T]) {
        for (i, face) in faces.iter_mut().enumerate() {
            *face = self.v[(i, j)];
        }
    }
}

impl<T: CfdScalar + Copy + FloatElement> TurbulenceCoupling<T> {
    /// # Errors
    /// Returns an error if the grid is not valid.
    pub(super) fn try_new(grid: &StaggeredGrid2D<T>) -> Result<Self> {
        let (nx, ny) = (grid.nx + 2, grid.ny + 2);
        Ok(Self {
            model: KOmegaSSTModel::try_new(nx, ny)?,
            k: Vec::new(),
            omega: Vec::new(),
            velocity: vec![Vector2::new(T::ZERO, T::ZERO); nx * ny],
            grid: Self::node_grid(grid)?,
            inverse_wall_distance: Vec::new(),
            solid: Vec::new(),
        })
    }

    fn node_grid(grid: &StaggeredGrid2D<T>) -> Result<Grid<CellAxis<T>, CellAxis<T>>> {
        Ok(Grid {
            x: CellAxis::try_new(grid.nx, |i| grid.x_u_face(i))?,
            y: CellAxis::try_new(grid.ny, |j| grid.y_v_face(j))?,
        })
    }

    /// Set the geometry and the inlet values for a solve with the mean inlet velocity
    /// `u_inlet`. The first call fills the domain with the inlet values, and a later one
    /// continues from the present fields.
    pub(super) fn prepare(
        &mut self,
        grid: &StaggeredGrid2D<T>,
        field: &FlowField2D<T>,
        u_inlet: T,
    ) -> Result<()> {
        self.grid = Self::node_grid(grid)?;
        let (nx, ny) = (grid.nx + 2, grid.ny + 2);
        self.set_walls(grid, field);

        // k = 3/2 (I U)² and ω = √k/(C_μ^{1/4} l)
        let fluctuation = <T as FloatElement>::from_f64(INLET_INTENSITY * 1.5_f64.sqrt())
            * <T as NumericElement>::abs(u_inlet);
        let length = <T as FloatElement>::from_f64(INLET_LENGTH_SCALE * C_MU.powf(0.25)) * grid.ly;
        let (k_inlet, omega_inlet) = (fluctuation * fluctuation, fluctuation / length);
        if self.k.len() != nx * ny {
            self.k = vec![k_inlet; nx * ny];
            self.omega = vec![omega_inlet; nx * ny];
        }
        for j in 1..ny - 1 {
            self.k[j * nx] = k_inlet;
            self.omega[j * nx] = omega_inlet;
        }
        Ok(())
    }

    /// Distance of every node from the nearest wall, and the nodes in solid cells.
    ///
    /// The walls are the lines `y = 0` and `y = H` and the surfaces of the solid cells.
    fn set_walls(&mut self, grid: &StaggeredGrid2D<T>, field: &FlowField2D<T>) {
        let (nx, ny) = (grid.nx, grid.ny);
        let half = <T as FloatElement>::from_f64(0.5);
        let index = |i: usize, j: usize| (j + 1) * (nx + 2) + i + 1;

        // Vertical distance of each cell centre from the nearest wall in its column.
        let mut vertical = vec![T::ZERO; nx * ny];
        for i in 0..nx {
            let mut surface = T::ZERO;
            for j in 0..ny {
                if field.mask[(i, j)] {
                    vertical[i * ny + j] = grid.y_center(j) - surface;
                } else {
                    surface = grid.y_v_face(j + 1);
                }
            }
            let mut surface = grid.ly;
            for j in (0..ny).rev() {
                if field.mask[(i, j)] {
                    let distance = &mut vertical[i * ny + j];
                    *distance = distance.min_scalar(surface - grid.y_center(j));
                } else {
                    surface = grid.y_v_face(j);
                }
            }
        }

        self.inverse_wall_distance.clear();
        self.inverse_wall_distance
            .resize((nx + 2) * (ny + 2), T::INFINITY);
        self.solid.clear();
        for j in 0..ny {
            for i in 0..nx {
                if !field.mask[(i, j)] {
                    let fluid = |i: usize, j: usize| i < nx && j < ny && field.mask[(i, j)];
                    let beside = fluid(i.wrapping_sub(1), j) || fluid(i + 1, j);
                    let above = fluid(i, j.wrapping_sub(1)) || fluid(i, j + 1);
                    let distance = if beside && !above {
                        half * grid.dx
                    } else if above && !beside {
                        half * grid.dy_at(j)
                    } else {
                        half * grid.dx.min_scalar(grid.dy_at(j))
                    };
                    self.solid.push((index(i, j), distance));
                    continue;
                }
                // The nearest wall in the column at the horizontal distance s from the
                // cell is at √(s² + vertical²). Columns further than the best are skipped.
                let mut nearest = vertical[i * ny + j];
                for offset in 1..nx {
                    let horizontal =
                        (<T as FloatElement>::from_f64(offset as f64) - half) * grid.dx;
                    if horizontal >= nearest {
                        break;
                    }
                    for column in [i.checked_sub(offset), Some(i + offset).filter(|&c| c < nx)] {
                        let Some(column) = column else { continue };
                        let vertical = vertical[column * ny + j];
                        nearest = nearest.min_scalar(<T as NumericElement>::sqrt(
                            horizontal * horizontal + vertical * vertical,
                        ));
                    }
                }
                self.inverse_wall_distance[index(i, j)] = T::ONE / nearest;
            }
            // Inlet and outlet nodes
            let row = (j + 1) * (nx + 2);
            self.inverse_wall_distance[row] = self.inverse_wall_distance[row + 1];
            self.inverse_wall_distance[row + nx + 1] = self.inverse_wall_distance[row + nx];
        }
    }

    /// Distance of a cell centre from the nearest wall.
    #[cfg(test)]
    pub(super) fn wall_distance_of_cell(&self, i: usize, j: usize) -> T {
        T::ONE / self.inverse_wall_distance[(j + 1) * self.grid.x.nodes() + i + 1]
    }

    /// `k` and `ω` in a cell.
    #[cfg(test)]
    pub(super) fn values_in_cell(&self, i: usize, j: usize) -> [T; 2] {
        let node = (j + 1) * self.grid.x.nodes() + i + 1;
        [self.k[node], self.omega[node]]
    }

    /// Advance `k` and `ω` by one sweep on the present velocity field and store `ν_t`.
    ///
    /// Returns the relative change of the turbulence fields in the fluid cells.
    ///
    /// # Errors
    /// Returns an error if the fields are no longer finite.
    pub(super) fn update(
        &mut self,
        grid: &StaggeredGrid2D<T>,
        field: &mut FlowField2D<T>,
        density: T,
    ) -> Result<T> {
        let (nx, ny) = (grid.nx, grid.ny);
        let stride = nx + 2;
        let half = <T as FloatElement>::from_f64(0.5);
        // The nodes on the two walls are at rest.
        for j in 0..ny {
            let row = &mut self.velocity[(j + 1) * stride..][..stride];
            for (i, node) in row[1..=nx].iter_mut().enumerate() {
                *node = Vector2::new(
                    half * (field.u[(i, j)] + field.u[(i + 1, j)]),
                    half * (field.v[(i, j)] + field.v[(i, j + 1)]),
                );
            }
            row[0] = Vector2::new(field.u[(0, j)], T::ZERO);
            row[nx + 1] = Vector2::new(field.u[(nx, j)], row[nx][1]);
        }

        // A boundary node takes the viscosity of the cell next to it.
        let nu = |node: usize| {
            let (i, j) = (node % stride, node / stride);
            field.mu[(i.clamp(1, nx) - 1, j.clamp(1, ny) - 1)] / density
        };
        // The model holds the values inside a wall.
        for &(node, distance) in &self.solid {
            self.k[node] = T::ZERO;
            self.omega[node] =
                wall_specific_dissipation(KinematicViscosity::from_base(nu(node)), distance);
        }
        let flow = StaggeredVelocity {
            u: &field.u,
            v: &field.v,
        };
        let change = self.model.relax(
            &mut self.k,
            &mut self.omega,
            &self.velocity,
            &flow,
            &self.grid,
            nu,
            |node| self.inverse_wall_distance[node],
        );
        if !<T as NumericElement>::is_finite(change) {
            return Err(Error::Solver(
                "k-ω SST diverged: k, ω or the velocity is not finite".to_string(),
            ));
        }

        for j in 1..=ny {
            // Zero gradient at the outlet
            let outlet = j * stride + nx + 1;
            self.k[outlet] = self.k[outlet - 1];
            self.omega[outlet] = self.omega[outlet - 1];
        }

        for j in 0..ny {
            let row = self.model.eddy_viscosity_row(
                &self.k,
                &self.omega,
                &self.velocity,
                &self.grid,
                j + 1,
            );
            for (i, nu_t) in row.enumerate() {
                field.nu_t[(i, j)] = nu_t;
            }
        }
        Ok(change)
    }
}
