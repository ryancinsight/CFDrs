//! SGS viscosity computation for Smagorinsky LES model
//!
//! Implements the Smagorinsky SGS viscosity formula with wall damping
//! and dynamic constant support.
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
use leto::Array2;

/// Fill `sgs_viscosity` with the kinematic Smagorinsky viscosity [m²/s].
///
/// `ν_SGS = C_S² Δ² |S|`, where Δ is the filter width and |S| is the strain rate
/// magnitude.
///
/// # Arguments
/// * `dynamic_coefficient_squared` - `C_S²` at every cell, from the dynamic
///   procedure. It is the squared constant and is used as it is. Without it the
///   configured `C_S` is squared once for the whole field.
/// * `dx`, `dy` - grid spacing, for the wall distance
///
/// # Theorem -- Laminar Zero-Strain Invariant
///
/// With `min_sgs_viscosity = 0`, a resolved zero-strain field produces exactly
/// zero SGS viscosity.
///
/// **Proof.** The Smagorinsky closure is `nu_sgs = C_s^2 Delta^2 |S|`.
/// If `|S| = 0`, multiplication by the non-negative model coefficients gives
/// `nu_sgs = 0`. The optional lower bound is applied only after this physical
/// evaluation, so the default configuration preserves the laminar invariant.
pub fn fill_kinematic_sgs_viscosity(
    sgs_viscosity: &mut Array2<f64>,
    strain_magnitude: &Array2<f64>,
    filter_width: &Array2<f64>,
    dynamic_coefficient_squared: Option<&Array2<f64>>,
    config: &SmagorinskyConfig,
    dx: f64,
    dy: f64,
) {
    match dynamic_coefficient_squared {
        Some(field) => fill_with(
            sgs_viscosity,
            strain_magnitude,
            filter_width,
            |i, j| field[[i, j]],
            config,
            dx,
            dy,
        ),
        None => {
            let c_s_squared = config.smagorinsky_constant * config.smagorinsky_constant;
            fill_with(
                sgs_viscosity,
                strain_magnitude,
                filter_width,
                |_, _| c_s_squared,
                config,
                dx,
                dy,
            );
        }
    }
}

fn fill_with(
    sgs_viscosity: &mut Array2<f64>,
    strain_magnitude: &Array2<f64>,
    filter_width: &Array2<f64>,
    coefficient_squared: impl Fn(usize, usize) -> f64,
    config: &SmagorinskyConfig,
    dx: f64,
    dy: f64,
) {
    let [nx, ny] = strain_magnitude.shape();
    for i in 0..nx {
        for j in 0..ny {
            let delta = filter_width[[i, j]];
            let mut nu_sgs = coefficient_squared(i, j) * delta * delta * strain_magnitude[[i, j]];

            // Apply wall damping if enabled
            if config.wall_damping {
                nu_sgs *= compute_wall_damping_factor(
                    i,
                    j,
                    nx,
                    ny,
                    delta,
                    dx,
                    dy,
                    config.van_driest_constant,
                );
            }

            // Apply an explicit user-selected regularization floor when configured.
            sgs_viscosity[[i, j]] = nu_sgs.max(config.min_sgs_viscosity);
        }
    }
}

/// Compute the dynamic SGS viscosity `ρ ν_SGS` [Pa·s] with the Smagorinsky model.
///
/// See [`fill_kinematic_sgs_viscosity`] for the closure and for
/// `dynamic_coefficient_squared`, which holds `C_S²`.
pub fn compute_sgs_viscosity(
    strain_magnitude: &Array2<f64>,
    filter_width: &Array2<f64>,
    dynamic_coefficient_squared: Option<&Array2<f64>>,
    config: &SmagorinskyConfig,
    dx: f64,
    dy: f64,
    density: f64,
) -> Array2<f64> {
    let mut viscosity = Array2::zeros(strain_magnitude.shape());
    fill_kinematic_sgs_viscosity(
        &mut viscosity,
        strain_magnitude,
        filter_width,
        dynamic_coefficient_squared,
        config,
        dx,
        dy,
    );
    viscosity.mapv(|nu_sgs| nu_sgs * density)
}

/// Compute van Driest wall damping factor
///
/// D = 1 - exp(-y / (A Δ)) where `y` is the exact distance to the nearest
/// axis-aligned wall and `Δ` is the LES filter width.
fn compute_wall_damping_factor(
    i: usize,
    j: usize,
    nx: usize,
    ny: usize,
    delta: f64,
    dx: f64,
    dy: f64,
    van_driest_constant: f64,
) -> f64 {
    let wall_distance = compute_wall_distance(i, j, nx, ny, dx, dy);

    // van Driest damping: D = 1 - exp(-wall_distance / (A * delta))
    // where A is related to van Driest constant
    let damping_argument = -wall_distance / (van_driest_constant * delta);
    1.0 - damping_argument.exp()
}

/// Compute exact wall distance to the nearest wall for an axis-aligned grid.
///
fn compute_wall_distance(i: usize, j: usize, nx: usize, ny: usize, dx: f64, dy: f64) -> f64 {
    let dist_to_left = i as f64 * dx;
    let dist_to_right = (nx - 1 - i) as f64 * dx;
    let dist_to_bottom = j as f64 * dy;
    let dist_to_top = (ny - 1 - j) as f64 * dy;

    // Use the minimum distance (closest wall)
    dist_to_left
        .min(dist_to_right)
        .min(dist_to_bottom)
        .min(dist_to_top)
}

/// Compute SGS viscosity without wall damping (for comparison/debugging)
pub fn compute_sgs_viscosity_no_damping(
    strain_magnitude: &Array2<f64>,
    filter_width: &Array2<f64>,
    smagorinsky_constant: f64,
    min_viscosity: f64,
    density: f64,
) -> Array2<f64> {
    let nx = strain_magnitude.shape()[0];
    let ny = strain_magnitude.shape()[1];
    let mut sgs_viscosity = Array2::zeros([nx, ny]);

    for i in 0..nx {
        for j in 0..ny {
            let delta = filter_width[[i, j]];
            let strain_mag = strain_magnitude[[i, j]];

            let nu_sgs = ((smagorinsky_constant * delta).powi(2) * strain_mag).max(min_viscosity);

            sgs_viscosity[[i, j]] = nu_sgs * density;
        }
    }

    sgs_viscosity
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    fn create_test_strain_and_filter(nx: usize, ny: usize) -> (Array2<f64>, Array2<f64>) {
        let mut strain = Array2::zeros([nx, ny]);
        let mut filter = Array2::zeros([nx, ny]);

        // Set up test data
        for i in 0..nx {
            for j in 0..ny {
                strain[[i, j]] = 1.0; // Unit strain rate
                filter[[i, j]] = 0.1; // Unit filter width
            }
        }

        (strain, filter)
    }

    #[test]
    fn test_sgs_viscosity_computation() {
        let (strain, filter) = create_test_strain_and_filter(10, 10);
        let config = SmagorinskyConfig {
            wall_damping: false, // Disable wall damping for this test
            ..SmagorinskyConfig::default()
        };
        let viscosity = compute_sgs_viscosity(&strain, &filter, None, &config, 1.0, 1.0, 1.0);

        // Check dimensions
        assert_eq!(viscosity.shape()[0], 10);
        assert_eq!(viscosity.shape()[1], 10);

        // Check that SGS viscosity is non-negative
        assert!(viscosity.iter().all(|&v| v >= 0.0));

        // For C_S = 0.1, Δ = 0.1, |S| = 1.0, ρ = 1.0:
        // ν_SGS = (0.1 * 0.1)² * 1.0 * 1.0 = 0.0001
        let expected = 0.0001;
        for &v in viscosity.iter() {
            assert_relative_eq!(v, expected, epsilon = 1e-10);
        }
    }

    #[test]
    fn test_wall_damping() {
        let (strain, filter) = create_test_strain_and_filter(10, 10);
        let config = SmagorinskyConfig::default();
        let viscosity_damped =
            compute_sgs_viscosity(&strain, &filter, None, &config, 0.1, 0.1, 1.0);

        let config_no_damping = SmagorinskyConfig {
            wall_damping: false,
            ..config
        };
        let viscosity_no_damping =
            compute_sgs_viscosity(&strain, &filter, None, &config_no_damping, 0.1, 0.1, 1.0);

        // Wall damping should reduce viscosity near walls using the exact
        // axis-aligned wall distance.
        let damped_sum: f64 = viscosity_damped.iter().sum();
        let no_damping_sum: f64 = viscosity_no_damping.iter().sum();
        assert!(damped_sum <= no_damping_sum);
    }

    #[test]
    fn test_dynamic_constant() {
        let (strain, filter) = create_test_strain_and_filter(10, 10);
        let config = SmagorinskyConfig {
            wall_damping: false, // Disable wall damping for this test
            ..SmagorinskyConfig::default()
        };
        // The field holds C_S², so C_S = 0.2 is stored as 0.04. This test used to
        // store 0.2 and pinned the second squaring.
        let dynamic_constant = Array2::from_elem([10, 10], 0.2 * 0.2);

        let viscosity_dynamic = compute_sgs_viscosity(
            &strain,
            &filter,
            Some(&dynamic_constant),
            &config,
            1.0,
            1.0,
            1.0,
        );
        let viscosity_fixed = compute_sgs_viscosity(&strain, &filter, None, &config, 1.0, 1.0, 1.0);

        // Twice the constant gives four times the viscosity: C_S² = 0.04 against 0.01.
        for i in 0..10 {
            for j in 0..10 {
                let ratio = viscosity_dynamic[[i, j]] / viscosity_fixed[[i, j]];
                assert_relative_eq!(ratio, 4.0, epsilon = 1e-10);
            }
        }
    }

    #[test]
    fn test_minimum_viscosity() {
        let mut strain = Array2::zeros([10, 10]);
        let filter = Array2::from_elem([10, 10], 0.1);

        // Very small strain rate
        strain.fill(1e-10);

        let config = SmagorinskyConfig {
            min_sgs_viscosity: 1e-6,
            ..Default::default()
        };
        let viscosity = compute_sgs_viscosity(&strain, &filter, None, &config, 1.0, 1.0, 1.0);

        // All viscosities should be at least the minimum
        for &v in viscosity.iter() {
            assert!(v >= 1e-6);
        }
    }

    #[test]
    fn test_zero_strain_rate() {
        let strain = Array2::zeros([10, 10]);
        let filter = Array2::from_elem([10, 10], 0.1);
        let config = SmagorinskyConfig::default();
        let viscosity = compute_sgs_viscosity(&strain, &filter, None, &config, 1.0, 1.0, 1.0);

        // Zero strain should give exactly zero SGS viscosity by default.
        for &v in viscosity.iter() {
            assert_relative_eq!(v, 0.0, epsilon = 1e-15);
        }
    }

    #[test]
    fn test_wall_distance_uses_physical_spacing() {
        let wall_distance = compute_wall_distance(2, 1, 5, 9, 0.2, 0.5);
        assert_relative_eq!(wall_distance, 0.4, epsilon = 1e-12);
    }
}
