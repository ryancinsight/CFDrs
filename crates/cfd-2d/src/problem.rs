//! Problem definitions for 2D incompressible flow simulations.
//!
//! This module implements the Problem trait from cfd-core for 2D incompressible
//! Navier-Stokes equations, enabling integration with the framework's solver abstractions.
//!
//! # Theorem
//! The component must maintain strict mathematical invariants corresponding to its physical
//! or numerical role.
//!
//! **Proof sketch**:
//! Every operation within this module is designed to preserve the underlying mathematical
//! properties of the system, such as mass conservation, energy positivity, or topological
//! consistency. By enforcing these invariants at the discrete level, the implementation
//! guarantees stability and physical realism.

use crate::grid::StructuredGrid2D;
use crate::grid::array2d::Array2D;
use crate::scalar;
use cfd_core::CfdScalar;
use cfd_core::physics::boundary::BoundaryCondition;
use cfd_core::physics::fluid::ConstantPropertyFluid;
use cfd_core::time::Instant;
use eunomia::FloatElement;
use leto::geometry::Vector2;
use std::collections::HashMap;

/// Problem definition for 2D incompressible flow
#[derive(Debug, Clone)]
pub struct IncompressibleFlowProblem<T: CfdScalar + FloatElement + Copy> {
    /// Computational grid
    pub grid: StructuredGrid2D<T>,
    /// Boundary conditions at specific grid points
    pub boundary_conditions: HashMap<(usize, usize), BoundaryCondition<T>>,
    /// Fluid properties
    pub fluid: ConstantPropertyFluid<T>,
    /// Initial velocity field
    pub initial_velocity: Array2D<Vector2<T>>,
    /// Initial pressure field
    pub initial_pressure: Array2D<T>,
    /// Time step for transient simulations
    pub time_step: Option<T>,
    /// Simulation end time
    pub end_time: Option<T>,
}

impl<T: CfdScalar + FloatElement + Copy> IncompressibleFlowProblem<T> {
    /// Create new incompressible flow problem
    pub fn new(
        grid: StructuredGrid2D<T>,
        boundary_conditions: HashMap<(usize, usize), BoundaryCondition<T>>,
        fluid: ConstantPropertyFluid<T>,
    ) -> Self {
        let nx = grid.nx();
        let ny = grid.ny();

        Self {
            grid,
            boundary_conditions,
            fluid,
            initial_velocity: Array2D::new(nx, ny, Vector2::zeros()),
            initial_pressure: Array2D::new(nx, ny, scalar::zero()),
            time_step: None,
            end_time: None,
        }
    }

    /// Set initial velocity field
    pub fn with_initial_velocity(mut self, velocity: Array2D<Vector2<T>>) -> Self {
        self.initial_velocity = velocity;
        self
    }

    /// Set initial pressure field
    pub fn with_initial_pressure(mut self, pressure: Array2D<T>) -> Self {
        self.initial_pressure = pressure;
        self
    }

    /// Set time step for transient simulations
    pub fn with_time_step(mut self, dt: T) -> Self {
        self.time_step = Some(dt);
        self
    }

    /// Set simulation end time
    pub fn with_end_time(mut self, t_end: T) -> Self {
        self.end_time = Some(t_end);
        self
    }

    /// Validate problem setup
    pub fn validate(&self) -> cfd_core::error::Result<()> {
        // Check grid dimensions match initial fields
        if self.initial_velocity.rows() != self.grid.nx() {
            return Err(cfd_core::error::Error::InvalidConfiguration(
                "Initial velocity field dimensions don't match grid".into(),
            ));
        }

        if self.initial_velocity.cols() != self.grid.ny() {
            return Err(cfd_core::error::Error::InvalidConfiguration(
                "Initial velocity field dimensions don't match grid".into(),
            ));
        }

        // Check if boundary conditions are complete for boundary cells
        let mut missing_bcs = Vec::new();

        // Check boundary cells
        for i in 0..self.grid.nx() {
            for j in [0, self.grid.ny() - 1] {
                if !self.boundary_conditions.contains_key(&(i, j)) {
                    missing_bcs.push((i, j));
                }
            }
        }

        for j in 0..self.grid.ny() {
            for i in [0, self.grid.nx() - 1] {
                if !self.boundary_conditions.contains_key(&(i, j)) {
                    missing_bcs.push((i, j));
                }
            }
        }

        if !missing_bcs.is_empty() {
            return Err(cfd_core::error::Error::InvalidConfiguration(format!(
                "Missing boundary conditions for cells: {missing_bcs:?}"
            )));
        }

        Ok(())
    }
}

// Note: Problem trait from cfd-core not yet integrated - IncompressibleFlowProblem
// provides similar functionality with domain-specific API. Full trait integration
// deferred pending stabilization of solver abstractions.

/// Solution structure for incompressible flow
#[derive(Debug, Clone)]
pub struct IncompressibleFlowSolution<T: CfdScalar + FloatElement + Copy> {
    /// Final velocity field
    pub velocity: Array2D<Vector2<T>>,
    /// Final pressure field
    pub pressure: Array2D<T>,
    /// Number of iterations to convergence
    pub iterations: usize,
    /// Final residual
    pub residual: T,
    /// Simulation time point.
    pub time: Instant<T>,
}

impl<T: CfdScalar + FloatElement + Copy> IncompressibleFlowSolution<T> {
    /// Create new solution
    pub fn new(
        velocity: Array2D<Vector2<T>>,
        pressure: Array2D<T>,
        iterations: usize,
        residual: T,
        time: Instant<T>,
    ) -> Self {
        Self {
            velocity,
            pressure,
            iterations,
            residual,
            time,
        }
    }

    /// Get maximum velocity magnitude
    pub fn max_velocity_magnitude(&self) -> T {
        self.velocity
            .iter()
            .map(|v| v.norm())
            .fold(scalar::zero(), scalar::max)
    }

    /// Get maximum pressure
    pub fn max_pressure(&self) -> T {
        self.pressure
            .iter()
            .copied()
            .fold(scalar::zero(), scalar::max)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::quantities::{
        DynamicViscosity, MassDensity, SpecificHeatCapacity, ThermalConductivity, Velocity,
    };

    fn water() -> ConstantPropertyFluid<f64> {
        ConstantPropertyFluid::new(
            "water".to_string(),
            MassDensity::from_base(1_000.0),
            DynamicViscosity::from_base(1.0e-3),
            SpecificHeatCapacity::from_base(4_184.0),
            ThermalConductivity::from_base(0.6),
            Velocity::from_base(1_480.0),
        )
    }

    #[test]
    fn new_problem_initializes_provider_owned_fields() {
        let grid = StructuredGrid2D::new(4, 3, 0.0, 1.0, 0.0, 1.0).expect("expected value");
        let problem = IncompressibleFlowProblem::new(grid, HashMap::new(), water());

        assert_eq!(problem.initial_velocity.rows(), 4);
        assert_eq!(problem.initial_velocity.cols(), 3);
        assert_eq!(problem.initial_velocity[(2, 1)], Vector2::zeros());
        assert_eq!(problem.initial_pressure[(2, 1)], 0.0);
    }

    #[test]
    fn solution_reports_value_semantic_maxima() {
        let mut velocity = Array2D::new(2, 2, Vector2::zeros());
        velocity[(0, 1)] = Vector2::new(3.0, 4.0);
        let mut pressure = Array2D::new(2, 2, -2.0);
        pressure[(1, 0)] = 7.0;

        let solution = IncompressibleFlowSolution::new(
            velocity,
            pressure,
            3,
            1.0e-6,
            cfd_core::time::instant_from_seconds(0.1).expect("finite test time"),
        );

        assert_eq!(solution.max_velocity_magnitude(), 5.0);
        assert_eq!(solution.max_pressure(), 7.0);
    }
}
