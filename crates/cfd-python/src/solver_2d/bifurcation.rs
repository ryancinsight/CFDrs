//! 2D Bifurcation and Trifurcation solver `PyO3` wrappers.

use pyo3::exceptions::PyRuntimeError;
use pyo3::prelude::*;

use cfd_2d::solvers::ns_fvm::{BloodModel, SIMPLEConfig};
use cfd_core::physics::fluid::blood::{CarreauYasudaBlood, CassonBlood};

// ── Trifurcation Solver ──────────────────────────────────────────────────────

/// 2D flow solver for a parent channel with three daughter branches.
///
/// The daughters are 1.5 times as long as the parent. Their width follows Murray's law,
/// `w_p^3 = 3 w_d^3`, and the outer ones enclose `angle` with the parent.
///
/// The solution has two known faults. The outlets of the outer daughters close when the grid
/// is refined (issue #650), and the solver counts the convection across the stream twice
/// (issue #661).
#[pyclass(name = "TrifurcationSolver2D", skip_from_py_object)]
pub struct PyTrifurcationSolver2D {
    #[pyo3(get)]
    /// Channel width in metres.
    pub width: f64,
    #[pyo3(get)]
    /// Channel length in metres.
    pub length: f64,
    #[pyo3(get)]
    /// Angle between the parent and an outer daughter in radians.
    pub angle: f64,
    #[pyo3(get)]
    /// Grid cell count along the channel.
    pub nx: usize,
}

#[pymethods]
impl PyTrifurcationSolver2D {
    #[new]
    #[pyo3(signature = (width, length, angle, nx=128))]
    fn new(width: f64, length: f64, angle: f64, nx: usize) -> Self {
        PyTrifurcationSolver2D {
            width,
            length,
            angle,
            nx,
        }
    }

    /// Solve the flow with the Navier-Stokes solver on a masked Cartesian grid.
    ///
    /// `flow_rate` is the flow through the parent per unit depth in m²/s. `blood_type` is
    /// "casson", "carreau_yasuda" or anything else for a Newtonian fluid.
    ///
    /// Raises `RuntimeError` if the width or the length is not positive, a value is not finite,
    /// no row of cells fits into the parent, or the solver diverges. Issues #650 and #661
    /// affect the solution, see the class.
    fn solve(&self, flow_rate: f64, blood_type: &str) -> PyResult<PyTrifurcationResult2D> {
        use cfd_2d::solvers::n_furcation_flow::{NFurcationGeometry, NFurcationSolver2D};

        let error =
            |reason: &str| PyRuntimeError::new_err(format!("Trifurcation solver error: {reason}"));
        let positive = |value: f64| value.is_finite() && value > 0.0;
        if !positive(self.width) || !positive(self.length) {
            return Err(error("width and length must be positive and finite"));
        }
        if !self.angle.is_finite() || !flow_rate.is_finite() {
            return Err(error("angle and flow_rate must be finite"));
        }

        let geometry = NFurcationGeometry::new_symmetric(
            self.width,
            self.length,
            self.width / 3.0_f64.cbrt(),
            1.5 * self.length,
            3,
            2.0 * self.angle,
        );
        let [x_min, x_max, y_min, y_max] = geometry.bounding_box();
        let ny = (self.nx as f64 * (y_max - y_min) / (x_max - x_min)).ceil() as usize;
        // Lower cells than the parent is wide have at least one row of centres in it.
        if (y_max - y_min) / ny as f64 >= self.width {
            return Err(error(
                "nx is too small, no row of cells fits into the parent",
            ));
        }
        let density = cfd_core::physics::fluid::blood::constants::BLOOD_DENSITY.into_base();
        let mut solver = NFurcationSolver2D::new(
            geometry,
            blood_model(blood_type),
            density,
            self.nx,
            ny,
            branching_config(),
        );

        let start = std::time::Instant::now();
        let solution = solver
            .solve(flow_rate / self.width)
            .map_err(|e| error(&e.to_string()))?;
        Ok(PyTrifurcationResult2D {
            execution_time: start.elapsed().as_secs_f64(),
            q_parent: solution.q_parent,
            q_out: solution.q_total_out,
            mass_conservation_error: solution.mass_balance_error,
        })
    }
}

/// Rheology called `blood_type`
fn blood_model(blood_type: &str) -> BloodModel<f64> {
    match blood_type {
        "casson" => BloodModel::Casson(CassonBlood::normal_blood()),
        "carreau_yasuda" => BloodModel::CarreauYasuda(CarreauYasudaBlood::normal_blood()),
        _ => BloodModel::Newtonian(
            cfd_core::physics::fluid::blood::constants::INFINITE_SHEAR_VISCOSITY.into_base(),
        ),
    }
}

/// Settings of the Navier-Stokes solver for branching channels
fn branching_config() -> SIMPLEConfig<f64> {
    SIMPLEConfig {
        max_iterations: 5000,
        tolerance: 1e-5,
        alpha_u: 0.5,
        alpha_p: 0.2,
        ..SIMPLEConfig::default()
    }
}

/// Result from 2D trifurcation simulation
#[pyclass(name = "TrifurcationResult2D", skip_from_py_object)]
#[derive(Debug, Clone, Copy)]
pub struct PyTrifurcationResult2D {
    #[pyo3(get)]
    /// Wall-clock solve time in seconds.
    pub execution_time: f64,
    #[pyo3(get)]
    /// Flow through the parent per unit depth in m²/s.
    pub q_parent: f64,
    #[pyo3(get)]
    /// Flow out of the daughters per unit depth in m²/s.
    pub q_out: f64,
    #[pyo3(get)]
    /// Difference between the flows into the parent and out of the daughters, divided by the
    /// flow into the parent.
    pub mass_conservation_error: f64,
}

#[pymethods]
impl PyTrifurcationResult2D {
    fn __str__(&self) -> String {
        format!(
            "TrifurcationResult2D(time={:.2}s, mass_err={:.2e})",
            self.execution_time, self.mass_conservation_error
        )
    }
}

// ── Bifurcation Solver ───────────────────────────────────────────────────────

/// 2D bifurcation flow solver for branching microfluidic channels.
///
/// Solves Navier-Stokes equations on a staggered grid with geometry mask
/// defining the Y-shaped bifurcation domain. Validates mass conservation
/// at the junction and computes flow split between daughter branches.
///
/// # Physics
///
/// Mass conservation: `Q_parent` = `Q_daughter1` + `Q_daughter2`
/// Murray's law (optimal branching): `r_p^3` = `r_d1^3` + `r_d2^3`
#[pyclass(name = "BifurcationSolver2D", skip_from_py_object)]
pub struct PyBifurcationSolver2D {
    #[pyo3(get)]
    parent_width: f64,
    #[pyo3(get)]
    parent_length: f64,
    #[pyo3(get)]
    daughter_width: f64,
    #[pyo3(get)]
    daughter_length: f64,
    #[pyo3(get)]
    angle: f64,
    #[pyo3(get)]
    nx: usize,
    #[pyo3(get)]
    ny: usize,
}

#[pymethods]
impl PyBifurcationSolver2D {
    /// Create symmetric 2D bifurcation solver.
    #[new]
    #[pyo3(signature = (parent_width, parent_length, daughter_width, daughter_length, angle=0.5, nx=50, ny=30))]
    fn new(
        parent_width: f64,
        parent_length: f64,
        daughter_width: f64,
        daughter_length: f64,
        angle: f64,
        nx: usize,
        ny: usize,
    ) -> Self {
        PyBifurcationSolver2D {
            parent_width,
            parent_length,
            daughter_width,
            daughter_length,
            angle,
            nx,
            ny,
        }
    }

    /// Murray's law deviation for symmetric bifurcation.
    ///
    /// Returns relative deviation from Murray's law: |`w_p^3` - 2*`w_d^3`| / `w_p^3`
    fn murray_law_deviation(&self) -> f64 {
        let wp3 = self.parent_width.powi(3);
        let wd3 = 2.0 * self.daughter_width.powi(3);
        (wp3 - wd3).abs() / wp3
    }

    /// Solve 2D bifurcation flow.
    fn solve(&self, inlet_velocity: f64, blood_type: &str) -> PyResult<PyBifurcationResult2D> {
        use cfd_2d::solvers::bifurcation_flow::{BifurcationGeometry, BifurcationSolver2D};

        let geom = BifurcationGeometry::new_symmetric(
            self.parent_width,
            self.parent_length,
            self.daughter_width,
            self.daughter_length,
            self.angle,
        );

        let density = cfd_core::physics::fluid::blood::constants::BLOOD_DENSITY.into_base();
        let mut solver = BifurcationSolver2D::new(
            geom,
            blood_model(blood_type),
            density,
            self.nx,
            self.ny,
            branching_config(),
        );

        let sol = solver
            .solve(inlet_velocity)
            .map_err(|e| PyRuntimeError::new_err(format!("Bifurcation solver error: {e}")))?;

        let flow_split = if sol.q_parent.abs() > 1e-30 {
            sol.q_daughter1 / sol.q_parent
        } else {
            0.5
        };

        Ok(PyBifurcationResult2D {
            q_parent: sol.q_parent,
            q_daughter1: sol.q_daughter1,
            q_daughter2: sol.q_daughter2,
            mass_balance_error: sol.mass_balance_error,
            flow_split_ratio: flow_split,
        })
    }

    fn __str__(&self) -> String {
        format!(
            "BifurcationSolver2D(w_p={:.1} μm, w_d={:.1} μm, θ={:.1}°, grid={}×{})",
            self.parent_width * 1e6,
            self.daughter_width * 1e6,
            self.angle.to_degrees(),
            self.nx,
            self.ny
        )
    }
}

// ── Bifurcation Result ───────────────────────────────────────────────────────

/// Result from 2D bifurcation simulation
#[pyclass(name = "BifurcationResult2D", skip_from_py_object)]
#[derive(Debug, Clone, Copy)]
pub struct PyBifurcationResult2D {
    #[pyo3(get)]
    /// Parent-branch flow rate in m³/s.
    pub q_parent: f64,
    #[pyo3(get)]
    /// First daughter-branch flow rate in m³/s.
    pub q_daughter1: f64,
    #[pyo3(get)]
    /// Second daughter-branch flow rate in m³/s.
    pub q_daughter2: f64,
    #[pyo3(get)]
    /// Relative mass-balance residual (dimensionless).
    pub mass_balance_error: f64,
    #[pyo3(get)]
    /// First-daughter flow fraction `Q_d1 / Q_p` (dimensionless).
    pub flow_split_ratio: f64,
}

#[pymethods]
impl PyBifurcationResult2D {
    fn __str__(&self) -> String {
        format!(
            "BifurcationResult2D(Q_p={:.2e}, split={:.3}, mass_err={:.2e})",
            self.q_parent, self.flow_split_ratio, self.mass_balance_error
        )
    }
}
