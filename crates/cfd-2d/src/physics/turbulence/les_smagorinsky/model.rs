//! # Large Eddy Simulation (LES) Models
//!
//! ## Mathematical Foundation
//!
//! ### Large Eddy Simulation Theory
//!
//! Large Eddy Simulation resolves the large-scale turbulent motions while modeling
//! the effects of small-scale turbulence through sub-grid scale (SGS) models.
//!
//! **Filtering Operation:**
//! ```math
//! \bar{u}_i(\mathbf{x}, t) = \int_D u_i(\mathbf{x}', t) G(\mathbf{x} - \mathbf{x}', \Delta) d\mathbf{x}'
//! ```
//!
//! where $G$ is the filter kernel and $\Delta$ is the filter width.
//!
//! **Filtered Navier-Stokes Equations:**
//! ```math
//! \frac{\partial \bar{u}_i}{\partial t} + \bar{u}_j \frac{\partial \bar{u}_i}{\partial x_j} = -\frac{1}{\rho} \frac{\partial \bar{p}}{\partial x_i} + \nu \frac{\partial^2 \bar{u}_i}{\partial x_j \partial x_j} - \frac{\partial \tau_{ij}}{\partial x_j}
//! ```
//!
//! where $\tau_{ij}$ is the SGS stress tensor.
//!
//! ### Smagorinsky Model (1963)
//!
//! **SGS Stress Tensor:**
//! ```math
//! \tau_{ij} - \frac{1}{3} \tau_{kk} \delta_{ij} = -2\nu_{sgs} \bar{S}_{ij}
//! ```
//!
//! where $\bar{S}_{ij}$ is the filtered strain rate tensor:
//!
//! ```math
//! \bar{S}_{ij} = \frac{1}{2} \left( \frac{\partial \bar{u}_i}{\partial x_j} + \frac{\partial \bar{u}_j}{\partial x_i} \right)
//! ```
//!
//! **SGS Viscosity:**
//! ```math
//! \nu_{sgs} = (C_s \Delta)^2 |\bar{S}|
//! ```
//!
//! where $|\bar{S}| = \sqrt{2 \bar{S}_{ij} \bar{S}_{ij}}$ is the strain rate magnitude.
//!
//! ### Wall-Adapting Local Eddy-viscosity (WALE) Model (Nicoud & Ducros, 1999)
//!
//! **WALE SGS Stress Tensor:**
//! ```math
//! \tau_{ij} - \frac{1}{3} \tau_{kk} \delta_{ij} = -2\nu_{sgs} \bar{S}_{ij}
//! ```
//!
//! The viscosity is built from the traceless symmetric part of the square of the velocity gradient tensor:
//!
//! ```math
//! \bar{S}_{ij}^d = \frac{1}{2} \left( \bar{g}^2_{ij} + \bar{g}^2_{ji} \right) - \frac{1}{3} \bar{g}^2_{kk} \delta_{ij}, \quad \bar{g}^2_{ij} = \bar{g}_{ik} \bar{g}_{kj}
//! ```
//!
//! with $\bar{g}_{ij} = \frac{\partial \bar{u}_i}{\partial x_j}$ being the velocity gradient tensor.
//!
//! **WALE SGS Viscosity:**
//! ```math
//! \nu_{sgs} = (C_w \Delta)^2 \frac{(\bar{S}_{ij}^d \bar{S}_{ij}^d)^{3/2}}{(\bar{S}_{ij} \bar{S}_{ij})^{5/2} + (\bar{S}_{ij}^d \bar{S}_{ij}^d)^{5/4}}
//! ```
//!
//! where $C_w = 0.5$ is the WALE constant.
//!
//! ### Dynamic Smagorinsky Model (Germano et al., 1991; Lilly, 1992)
//!
//! **Germano Identity:**
//!
//! The stress resolved between the grid filter $\bar{\cdot}$ and a test filter
//! $\hat{\cdot}$ of width $\alpha \Delta$ is known from the velocity:
//!
//! ```math
//! L_{ij} = \widehat{\bar{u}_i \bar{u}_j} - \hat{\bar{u}}_i \hat{\bar{u}}_j
//! ```
//!
//! The Smagorinsky model at both levels, with one coefficient, gives
//! $L_{ij} - \frac{1}{n} L_{kk} \delta_{ij} = C_s^2 M_{ij}$ in $n$ dimensions, where:
//! ```math
//! M_{ij} = 2 \Delta^2 \left[ \widehat{|\bar{S}| \bar{S}_{ij}} - \alpha^2 |\hat{\bar{S}}| \hat{\bar{S}}_{ij} \right]
//! ```
//!
//! **Dynamic Coefficient:**
//! ```math
//! C_s^2 = \frac{\langle L_{ij} M_{ij} \rangle}{\langle M_{kl} M_{kl} \rangle}
//! ```
//!
//! The filter, the local average and the bounds are described in
//! [`dynamic`](super::dynamic).
//!
//! ## Model Implementation
//!
//! ### Filter Width Calculation
//!
//! The filter width $\Delta$ is computed as the geometric mean of grid spacings:
//!
//! ```math
//! \Delta = (\Delta x \cdot \Delta y)^{1/2}
//! ```
//!
//! ### Strain Rate Computation
//!
//! The strain rate magnitude is computed from velocity gradients:
//!
//! ```math
//! |\bar{S}| = \sqrt{2 S_{ij} S_{ij}}, \quad S_{ij} = \frac{1}{2} \left( \frac{\partial u_i}{\partial x_j} + \frac{\partial u_j}{\partial x_i} \right)
//! ```
//!
//! ### SGS Viscosity Calculation
//!
//! ```math
//! \nu_{sgs} = (C_s \Delta)^2 \sqrt{2 S_{ij} S_{ij}}
//! ```
//!
//! ### Wall Damping
//!
//! Near walls, the Smagorinsky constant is damped using van Driest damping:
//!
//! ```math
//! C_s = C_s^0 \left[1 - \exp\left(-\frac{y^+}{A^+}\right)\right]^{1/2}
//! ```
//!
//! where $y^+ = u_\tau y / \nu$ and $A^+ = 25$.
//!
//! ## Numerical Implementation
//!
//! ### Time Integration
//!
//! The SGS viscosity is computed at each time step based on the current velocity field:
//!
//! ```math
//! \nu_{sgs}^{n+1} = f(\mathbf{u}^{n+1}, \Delta, C_s)
//! ```
//!
//! ### Boundary Conditions
//!
//! - **Walls**: $\nu_{sgs} = 0$ (no-slip condition)
//! - **Inflow**: Recycling/rescaling or synthetic turbulence
//! - **Outflow**: Zero-gradient or convective outflow
//!
//! ### Stability Considerations
//!
//! 1. **Filter width limitation**: $\Delta \leq \min(\Delta x, \Delta y)$
//! 2. **Time step restriction**: CFL condition for SGS terms
//! 3. **Dynamic coefficient clipping**: $C_s \in [0, 0.23]$ to prevent instability
//!
//! ## Validation and Accuracy
//!
//! ### Theoretical Validation
//!
//! LES with Smagorinsky model has been validated against:
//! - **Homogeneous isotropic turbulence**: Energy spectra, dissipation rates
//! - **Channel flow**: Mean velocity profiles, Reynolds stresses
//! - **Turbulent boundary layers**: Skin friction, separation prediction
//! - **Free shear flows**: Jet spreading rates, vortex dynamics
//!
//! ### Grid Convergence
//!
//! LES solutions converge with grid refinement when:
//! - Grid resolves at least 80% of turbulent kinetic energy
//! - SGS model provides correct dissipation in unresolved scales
//! - Boundary conditions properly account for SGS effects
//!
//! ### Performance Metrics
//!
//! - **Resolution requirement**: $N \propto Re^{9/4}$ (vs $N \propto Re^3$ for DNS)
//! - **Computational cost**: 10-100x less than DNS for same Reynolds number
//! - **Accuracy**: Captures large-scale coherent structures and statistics
//!
//! ## Limitations and Extensions
//!
//! ### Known Limitations
//!
//! 1. **Model constant**: $C_s$ varies with flow type and requires tuning
//! 2. **Near-wall behavior**: Requires damping functions or wall models
//! 3. **Backscatter**: Standard Smagorinsky cannot produce backscatter
//! 4. **Compressible flows**: Requires modifications for high-speed flows
//!
//! ### Common Extensions
//!
//! 1. **Dynamic procedure**: Locally computes $C_s$ from resolved scales
//! 2. **Scale-similarity models**: Use resolved scales to model SGS stresses
//! 3. **Mixed models**: Combine Smagorinsky with scale-similarity
//! 4. **Wall-adapting models**: Adjust $C_s$ near walls (WALE model)
//!
//! ## Implementation Notes
//!
//! This implementation provides:
//! - Standard and dynamic Smagorinsky models
//! - Wall-Adapting Local Eddy-viscosity (WALE) model
//! - CPU and GPU acceleration support
//! - Wall damping for near-wall regions
//! - Comprehensive validation tests
//! - Efficient matrix-based computations
//!
//! The LES models are suitable for:
//! - High-Reynolds number flows with complex geometries
//! - Flows requiring accurate prediction of large-scale structures
//! - Industrial applications where DNS is computationally prohibitive
//! - Research studies of turbulent flow physics
//!
//! ## References
//!
//! - **Smagorinsky, J. (1963)**. "General circulation experiments with the primitive equations." *Monthly Weather Review*, 91(3), 99-164.
//! - **Nicoud, F., & Ducros, F. (1999)**. "Subgrid-scale stress modelling based on the square of the velocity gradient tensor." *Flow, Turbulence and Combustion*, 62(3), 183-200.
//! - **Germano, M., Piomelli, U., Moin, P., & Cabot, W. H. (1991)**. "A dynamic subgrid-scale eddy viscosity model." *Physics of Fluids A*, 3(7), 1760-1765.
//! - **Pope, S. B. (2000)**. *Turbulent Flows*. Cambridge University Press.
//! - **Sagaut, P. (2006)**. *Large Eddy Simulation for Incompressible Flows*. Springer.
//!
//! # Theorem
//! The turbulence model must satisfy the realizability conditions for the Reynolds stress tensor.
//!
//! **Proof sketch**:
//! For any turbulent flow, the Reynolds stress tensor $\tau_{ij} = -\rho \overline{u_i^\prime u_j^\prime}$
//! must be positive semi-definite. This requires that the turbulent kinetic energy $k \ge 0$
//! and the normal stresses $\overline{u_i^\prime u_i^\prime} \ge 0$. The implemented model
//! enforces these constraints either through exact transport equations or bounded eddy-viscosity
//! formulations, ensuring physical realizability and numerical stability.

use super::config::SmagorinskyConfig;
use super::dynamic::{initialize_dynamic_constant, update_dynamic_constant};
use super::strain::compute_strain_rate_magnitude;
use super::viscosity::fill_kinematic_sgs_viscosity;
use crate::physics::turbulence::boundary_conditions;
use crate::physics::turbulence::traits::LESTurbulenceModel;
use cfd_core::error::Error;
use leto::Array2;

const YOSHIZAWA_C_K: f64 = 0.094;
const SGS_DISSIPATION_C_EPSILON: f64 = 1.048;

/// Smagorinsky Large Eddy Simulation model
pub struct SmagorinskyLES {
    /// Model configuration
    config: SmagorinskyConfig,
    /// Grid dimensions
    nx: usize,
    ny: usize,
    /// Grid spacing
    dx: f64,
    dy: f64,
    /// Filter width (Δ = (dx·dy)^(1/2))
    filter_width: Array2<f64>,
    /// Molecular kinematic viscosity of the last update [m²/s]
    molecular_viscosity: f64,
    /// Kinematic SGS viscosity field [m²/s]
    sgs_viscosity: Array2<f64>,
    /// Diagnostic SGS turbulent kinetic energy field.
    sgs_kinetic_energy: Array2<f64>,
    /// Diagnostic SGS dissipation-rate field.
    sgs_dissipation_rate: Array2<f64>,
    /// Dynamic coefficient field `C_s²` (if using dynamic procedure)
    dynamic_coefficient_squared: Option<Array2<f64>>,
}

impl SmagorinskyLES {
    /// Create a new Smagorinsky LES model.
    ///
    /// # Panics
    /// Panics if any invariant is violated (see [`Self::try_new`]).
    #[must_use]
    pub fn new(nx: usize, ny: usize, dx: f64, dy: f64, config: SmagorinskyConfig) -> Self {
        Self::try_new(nx, ny, dx, dy, config).unwrap_or_else(|error| {
            panic!("SmagorinskyLES::new called with invalid arguments: {error}");
        })
    }

    /// Create a new Smagorinsky LES model with invariant validation.
    ///
    /// Validates:
    /// - `nx >= 1`, `ny >= 1` (Array2 has length `nx * ny`; zero dims
    ///   silently underflow every grid access).
    /// - `dx > 0`, `dy > 0` (filter width is `√(dx·dy)`; zero or negative
    ///   spacing collapses the filter width to zero, producing zero SGS
    ///   viscosity and turning the model into a no-op).
    /// - `smagorinsky_constant > 0` and finite (the SGS viscosity is
    ///   `ν_sgs = (C_S · Δ)² · |S|`; non-positive or non-finite `C_S`
    ///   is unphysical).
    /// - `min_sgs_viscosity` is finite (numerical regulariser).
    ///
    /// # Errors
    /// Returns `Error::InvalidConfiguration` if any invariant is violated.
    pub fn try_new(
        nx: usize,
        ny: usize,
        dx: f64,
        dy: f64,
        config: SmagorinskyConfig,
    ) -> cfd_core::error::Result<Self> {
        if nx == 0 {
            return Err(Error::InvalidConfiguration(
                "SmagorinskyLES::try_new: nx must be at least 1".to_string(),
            ));
        }
        if ny == 0 {
            return Err(Error::InvalidConfiguration(
                "SmagorinskyLES::try_new: ny must be at least 1".to_string(),
            ));
        }
        if !dx.is_finite() || dx <= 0.0 {
            return Err(Error::InvalidConfiguration(format!(
                "SmagorinskyLES::try_new: dx (grid spacing in x) must be finite and positive, got {dx:?}"
            )));
        }
        if !dy.is_finite() || dy <= 0.0 {
            return Err(Error::InvalidConfiguration(format!(
                "SmagorinskyLES::try_new: dy (grid spacing in y) must be finite and positive, got {dy:?}"
            )));
        }
        if !config.smagorinsky_constant.is_finite() || config.smagorinsky_constant <= 0.0 {
            return Err(Error::InvalidConfiguration(format!(
                "SmagorinskyLES::try_new: smagorinsky_constant must be finite and positive, got {:?}",
                config.smagorinsky_constant
            )));
        }
        if !config.min_sgs_viscosity.is_finite() {
            return Err(Error::InvalidConfiguration(format!(
                "SmagorinskyLES::try_new: min_sgs_viscosity must be finite, got {:?}",
                config.min_sgs_viscosity
            )));
        }
        let mut filter_width = Array2::zeros([nx, ny]);

        // Initialize filter width as geometric mean of grid spacings
        let delta = (dx * dy).sqrt();
        filter_width.fill(delta);

        // Replaced at the first update; kept only on grids too small for the test
        // filter.
        let dynamic_coefficient_squared = config.dynamic_procedure.then(|| {
            let c_s = config.smagorinsky_constant;
            initialize_dynamic_constant(nx, ny, c_s * c_s)
        });

        Ok(Self {
            config,
            nx,
            ny,
            dx,
            dy,
            filter_width,
            molecular_viscosity: 0.0,
            sgs_viscosity: Array2::zeros([nx, ny]),
            sgs_kinetic_energy: Array2::zeros([nx, ny]),
            sgs_dissipation_rate: Array2::zeros([nx, ny]),
            dynamic_coefficient_squared,
        })
    }

    /// CPU-based update implementation
    fn update_cpu(
        &mut self,
        velocity_u: &Array2<f64>,
        velocity_v: &Array2<f64>,
    ) -> cfd_core::error::Result<()> {
        // Compute strain rate magnitude
        let strain_magnitude =
            compute_strain_rate_magnitude(velocity_u, velocity_v, self.dx, self.dy);

        // Update the coefficient if using the dynamic procedure
        if let Some(coefficient_squared) = &mut self.dynamic_coefficient_squared {
            update_dynamic_constant(
                coefficient_squared,
                velocity_u,
                velocity_v,
                self.dx,
                self.dy,
            );
        }

        // Compute SGS viscosity
        fill_kinematic_sgs_viscosity(
            &mut self.sgs_viscosity,
            &strain_magnitude,
            &self.filter_width,
            self.dynamic_coefficient_squared.as_ref(),
            &self.config,
            self.dx,
            self.dy,
        );
        self.update_sgs_energy_diagnostics();

        Ok(())
    }

    /// Update SGS energy diagnostics from the eddy-viscosity field.
    ///
    /// # Theorem -- Yoshizawa SGS Energy and Dissipation Diagnostics
    ///
    /// For Smagorinsky-type LES, the Yoshizawa algebraic relation
    /// `nu_t = C_k Delta sqrt(k_sgs)` gives
    ///
    /// ```text
    /// k_sgs = (nu_t / (C_k Delta))^2.
    /// ```
    ///
    /// The inertial-range dissipation closure is
    ///
    /// ```text
    /// epsilon_sgs = C_epsilon k_sgs^(3/2) / Delta.
    /// ```
    ///
    /// **Proof.** `nu_t` has units `L^2/T`, and `Delta sqrt(k_sgs)` has the
    /// same units because `sqrt(k_sgs)` is a velocity scale. Algebraic
    /// inversion therefore gives the unique non-negative energy compatible
    /// with the resolved eddy viscosity and local filter width. The
    /// dissipation expression follows Kolmogorov dimensional scaling:
    /// energy per unit mass, `k`, divided by the eddy turnover time
    /// `Delta / sqrt(k)`, so `epsilon ~ k^(3/2)/Delta`; the closure
    /// coefficient is dimensionless. Zero eddy viscosity or zero filter width
    /// maps to zero diagnostics, preserving the laminar invariant.
    fn update_sgs_energy_diagnostics(&mut self) {
        for i in 0..self.nx {
            for j in 0..self.ny {
                let delta = self.filter_width[[i, j]];
                let kinematic_viscosity = self.sgs_viscosity[[i, j]];
                let k_sgs = if kinematic_viscosity > 0.0 && delta > 0.0 {
                    (kinematic_viscosity / (YOSHIZAWA_C_K * delta)).powi(2)
                } else {
                    0.0
                };
                self.sgs_kinetic_energy[[i, j]] = k_sgs;
                self.sgs_dissipation_rate[[i, j]] = if k_sgs > 0.0 && delta > 0.0 {
                    SGS_DISSIPATION_C_EPSILON * k_sgs.powf(1.5) / delta
                } else {
                    0.0
                };
            }
        }
    }

    /// Get the model configuration (for testing/debugging)
    pub const fn config(&self) -> &SmagorinskyConfig {
        &self.config
    }

    /// Get the filter width field
    pub const fn filter_width(&self) -> &Array2<f64> {
        &self.filter_width
    }
}

impl LESTurbulenceModel for SmagorinskyLES {
    fn update(
        &mut self,
        velocity_u: &Array2<f64>,
        velocity_v: &Array2<f64>,
        _pressure: &Array2<f64>,
        _density: f64,
        viscosity: f64,
        _dt: f64,
        dx: f64,
        dy: f64,
    ) -> cfd_core::error::Result<()> {
        // Update grid spacing if changed
        if (dx - self.dx).abs() > 1e-12 || (dy - self.dy).abs() > 1e-12 {
            self.dx = dx;
            self.dy = dy;
            let delta = (dx * dy).sqrt();
            self.filter_width.fill(delta);
        }

        self.molecular_viscosity = viscosity;
        self.update_cpu(velocity_u, velocity_v)
    }

    fn get_viscosity(&self, i: usize, j: usize) -> f64 {
        self.molecular_viscosity + self.sgs_viscosity[[i, j]]
    }

    fn get_turbulent_viscosity_field(&self) -> &Array2<f64> {
        &self.sgs_viscosity
    }

    fn get_turbulent_kinetic_energy(&self, i: usize, j: usize) -> f64 {
        self.sgs_kinetic_energy[[i, j]]
    }

    fn get_dissipation_rate(&self, i: usize, j: usize) -> f64 {
        self.sgs_dissipation_rate[[i, j]]
    }

    fn boundary_condition_update(
        &mut self,
        _boundary_manager: &boundary_conditions::TurbulenceBoundaryManager<f64>,
    ) -> cfd_core::error::Result<()> {
        // LES typically uses homogeneous boundary conditions
        // or recycling/rescaling methods for inflow
        Ok(())
    }

    fn get_model_name(&self) -> &'static str {
        "Smagorinsky LES"
    }

    fn get_model_constants(&self) -> Vec<(&str, f64)> {
        let mut constants = vec![
            ("Smagorinsky Constant", self.config.smagorinsky_constant),
            (
                "Wall Damping",
                if self.config.wall_damping { 1.0 } else { 0.0 },
            ),
        ];

        if let Some(coefficient_squared) = &self.dynamic_coefficient_squared {
            let average = coefficient_squared.iter().sum::<f64>() / (self.nx * self.ny) as f64;
            constants.push(("Average Dynamic C_s^2", average));
        }

        constants
    }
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
    fn test_smagorinsky_creation() {
        let config = SmagorinskyConfig::default();
        let les = SmagorinskyLES::new(10, 10, 0.1, 0.1, config);

        assert_eq!(les.sgs_viscosity.shape()[0], 10);
        assert_eq!(les.sgs_viscosity.shape()[1], 10);
        assert_eq!(les.filter_width.shape()[0], 10);
        assert_eq!(les.filter_width.shape()[1], 10);

        // Check filter width calculation
        let expected_delta = (0.1f64 * 0.1f64).sqrt();
        for &delta in les.filter_width.iter() {
            assert_relative_eq!(delta, expected_delta, epsilon = 1e-10);
        }
    }

    #[test]
    fn test_les_model_update() {
        let config = SmagorinskyConfig::default();
        let mut les = SmagorinskyLES::new(10, 10, 0.1, 0.1, config);
        let (velocity_u, velocity_v) = create_test_velocity_fields(10, 10);
        let pressure = Array2::zeros([10, 10]);

        let result = les.update(
            &velocity_u,
            &velocity_v,
            &pressure,
            1.0,
            0.01,
            0.001,
            0.1,
            0.1,
        );
        result
            .as_ref()
            .expect("the Smagorinsky sub-grid update must succeed");

        // Check that SGS viscosity was computed
        assert!(les.sgs_viscosity.iter().any(|&v| v > 0.0));
    }

    #[test]
    fn sgs_energy_diagnostics_follow_yoshizawa_relation() {
        let config = SmagorinskyConfig {
            wall_damping: false,
            ..Default::default()
        };
        let mut les = SmagorinskyLES::new(10, 10, 0.1, 0.1, config);
        let (velocity_u, velocity_v) = create_test_velocity_fields(10, 10);
        let pressure = Array2::zeros([10, 10]);
        les.update(
            &velocity_u,
            &velocity_v,
            &pressure,
            2.0,
            0.01,
            0.001,
            0.1,
            0.1,
        )
        .expect("LES update must evaluate SGS fields");

        // u = y at C_S = Δ = 0.1: ν_SGS = 1e-4 m²/s at any density (2.0 here).
        let nu_sgs = les.get_turbulent_viscosity_field()[[5, 5]];
        assert_relative_eq!(nu_sgs, 1e-4, epsilon = 1e-16);
        let delta = les.filter_width[[5, 5]];
        let expected_k = (nu_sgs / (YOSHIZAWA_C_K * delta)).powi(2);
        let expected_eps = SGS_DISSIPATION_C_EPSILON * expected_k.powf(1.5) / delta;

        assert_relative_eq!(
            les.get_turbulent_kinetic_energy(5, 5),
            expected_k,
            epsilon = 1e-14
        );
        assert_relative_eq!(
            les.get_dissipation_rate(5, 5),
            expected_eps,
            epsilon = 1e-14
        );
        assert!(les.get_turbulent_kinetic_energy(5, 5) > 0.0);
        assert!(les.get_dissipation_rate(5, 5) > 0.0);
    }

    #[test]
    fn test_dynamic_procedure_setup() {
        let config = SmagorinskyConfig {
            dynamic_procedure: true,
            ..Default::default()
        };
        let les = SmagorinskyLES::new(10, 10, 0.1, 0.1, config);

        // The dynamic constant is solved per cell, so the field must cover
        // the grid it was computed on.
        let dynamic = les
            .dynamic_coefficient_squared
            .as_ref()
            .expect("enabling the dynamic model must produce a constant field");
        assert_eq!(dynamic.len(), 10 * 10);
        // The seed is C_S², not C_S.
        assert!(dynamic.iter().all(|&value| value == 0.1 * 0.1));
    }

    #[test]
    fn test_model_name_and_constants() {
        let config = SmagorinskyConfig::default();
        let les = SmagorinskyLES::new(10, 10, 0.1, 0.1, config);

        assert_eq!(les.get_model_name(), "Smagorinsky LES");

        let constants = les.get_model_constants();
        assert!(!constants.is_empty());
        assert!(
            constants
                .iter()
                .any(|(name, _)| *name == "Smagorinsky Constant")
        );
    }

    #[test]
    fn test_grid_spacing_update() {
        let config = SmagorinskyConfig::default();
        let mut les = SmagorinskyLES::new(10, 10, 0.1, 0.1, config);
        let (velocity_u, velocity_v) = create_test_velocity_fields(10, 10);
        let pressure = Array2::zeros([10, 10]);

        // Update with different grid spacing
        let result = les.update(
            &velocity_u,
            &velocity_v,
            &pressure,
            1.0,
            0.01,
            0.001,
            0.2,
            0.2,
        );
        result
            .as_ref()
            .expect("updating the filter width must succeed");

        // Check that filter width was updated
        let expected_delta = (0.2f64 * 0.2f64).sqrt();
        for &delta in les.filter_width.iter() {
            assert_relative_eq!(delta, expected_delta, epsilon = 1e-10);
        }
    }

    #[test]
    fn zero_strain_default_remains_zero_sgs_state() {
        let config = SmagorinskyConfig {
            wall_damping: false,
            ..Default::default()
        };
        let mut les = SmagorinskyLES::new(4, 4, 0.1, 0.1, config);
        let velocity_u = Array2::zeros([4, 4]);
        let velocity_v = Array2::zeros([4, 4]);
        let pressure = Array2::zeros([4, 4]);

        les.update(
            &velocity_u,
            &velocity_v,
            &pressure,
            1.0,
            0.01,
            0.001,
            0.1,
            0.1,
        )
        .expect("zero-strain LES update must remain valid");

        assert!(les.sgs_viscosity.iter().all(|&value| value == 0.0));
        assert!(les.sgs_kinetic_energy.iter().all(|&value| value == 0.0));
        assert!(les.sgs_dissipation_rate.iter().all(|&value| value == 0.0));
    }

    /// **Positive**: `try_new` accepts valid arguments.
    #[test]
    fn smagorinsky_les_try_new_accepts_valid_arguments() {
        let les = SmagorinskyLES::try_new(8, 12, 1e-3, 1e-3, SmagorinskyConfig::default())
            .expect("valid must succeed");
        assert_eq!(les.nx, 8);
        assert_eq!(les.ny, 12);
    }

    /// **Adversarial**: zero `dx` is rejected.
    #[test]
    fn smagorinsky_les_try_new_rejects_zero_dx() {
        match SmagorinskyLES::try_new(8, 12, 0.0, 1e-3, SmagorinskyConfig::default()) {
            Err(e) => assert!(e.to_string().contains("dx"), "error must mention dx: {e}"),
            Ok(_) => panic!("zero dx must be rejected"),
        }
    }

    /// **Adversarial**: NaN `dy` is rejected.
    #[test]
    fn smagorinsky_les_try_new_rejects_nan_dy() {
        match SmagorinskyLES::try_new(8, 12, 1e-3, f64::NAN, SmagorinskyConfig::default()) {
            Err(e) => assert!(e.to_string().contains("dy"), "error must mention dy: {e}"),
            Ok(_) => panic!("NaN dy must be rejected"),
        }
    }

    /// **Adversarial**: zero `smagorinsky_constant` is rejected.
    #[test]
    fn smagorinsky_les_try_new_rejects_zero_smagorinsky_constant() {
        let mut cfg = SmagorinskyConfig::default();
        cfg.smagorinsky_constant = 0.0;
        match SmagorinskyLES::try_new(8, 12, 1e-3, 1e-3, cfg) {
            Err(e) => assert!(
                e.to_string().contains("smagorinsky_constant"),
                "error must mention smagorinsky_constant: {e}"
            ),
            Ok(_) => panic!("zero smagorinsky_constant must be rejected"),
        }
    }

    /// **Boundary**: `new` panics on invalid `dx` (thin wrapper contract).
    #[test]
    #[should_panic(expected = "dx")]
    fn smagorinsky_les_new_panics_on_invalid_dx() {
        let _ = SmagorinskyLES::new(8, 12, 0.0, 1e-3, SmagorinskyConfig::default());
    }
}
