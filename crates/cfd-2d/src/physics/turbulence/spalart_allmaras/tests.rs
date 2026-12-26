use super::*;
use crate::physics::turbulence::boundary_conditions::{
    TurbulenceBoundaryCondition, TurbulenceBoundaryManager,
};
use crate::physics::turbulence::constants::{KAPPA, SA_CB1, SA_CW1, SA_KAPPA_SQ};
use crate::physics::turbulence::traits::TurbulenceModel;
use eunomia::assert_relative_eq;
use leto::geometry::Vector2;

#[test]
fn test_spalart_allmaras_creation() {
    let model = SpalartAllmaras::<f64>::new(10, 10);
    assert_eq!(model.nx, 10);
    assert_eq!(model.ny, 10);
}

#[test]
fn test_eddy_viscosity_zero_nu_tilde() {
    let model = SpalartAllmaras::<f64>::new(10, 10);
    let nu_t = model.eddy_viscosity(0.0, 1e-5);
    assert_eq!(nu_t, 0.0);
}

#[test]
fn test_eddy_viscosity_large_nu_tilde() {
    let model = SpalartAllmaras::<f64>::new(10, 10);
    let nu = 1e-5;
    let nu_tilde = 1e-3;
    let nu_t = model.eddy_viscosity(nu_tilde, nu);

    // For χ >> 1, fv1 → 1, so νt → ν̃
    assert!(nu_t > 0.9 * nu_tilde);
    assert!(nu_t <= nu_tilde);
}

#[test]
fn test_vorticity_magnitude() {
    // Test case: uniform rotation
    let velocity_gradient = [[0.0, 1.0], [-1.0, 0.0]];
    let vorticity = SpalartAllmaras::<f64>::vorticity_magnitude(&velocity_gradient);

    // Ω = |∂v/∂x - ∂u/∂y| = |-1 - 1| = 2
    assert_relative_eq!(vorticity, 2.0, epsilon = 1e-10);
}

#[test]
fn test_production_term() {
    let model = SpalartAllmaras::<f64>::new(10, 10);
    let nu_tilde = 1e-4;
    let s_tilde = 100.0;

    let production = model.production(nu_tilde, s_tilde);

    // P = Cb1 * S̃ * ν̃
    let expected = SA_CB1 * s_tilde * nu_tilde;
    assert_relative_eq!(production, expected, epsilon = 1e-10);
}

#[test]
fn test_destruction_term() {
    let model = SpalartAllmaras::<f64>::new(10, 10);
    let nu_tilde = 1e-4;
    let wall_distance = 0.01;
    let fw = 1.0;

    let destruction = model.destruction(nu_tilde, wall_distance, fw);

    // D = Cw1 * fw * (ν̃/d)²
    let ratio = nu_tilde / wall_distance;
    let expected = SA_CW1 * fw * ratio * ratio;
    assert_relative_eq!(destruction, expected, epsilon = 1e-10);
}

#[test]
fn test_dissipation_term_mapping() {
    let model = SpalartAllmaras::<f64>::new(10, 10);
    let nu_tilde = 1e-4;
    let wall_distance = 0.01;
    let dissipation = model.dissipation_term(nu_tilde, wall_distance);
    let ratio = nu_tilde / wall_distance;
    let expected = SA_CW1 * ratio * ratio;
    assert_relative_eq!(dissipation, expected, epsilon = 1e-10);
}

/// `f_w(r)` from its formula in NumPy. It is 1 in the log layer, where `r = 1`, and
/// tends to `(1 + c_w3⁶)^{1/6} = 2.005`. The former sixth root did not converge: it gave
/// `f_w = 3.98` at `r = 1.5`, 2.3e7 at `r = 3` and zero from `r = 5`.
#[test]
fn test_wall_destruction_function() {
    let model = SpalartAllmaras::<f64>::new(3, 3);
    let (s_tilde, distance) = (3.0, 0.05);
    let scale = s_tilde * SA_KAPPA_SQ * distance * distance;
    for (r, expected) in [
        (0.1, 0.070_181_416_834_973_96),
        (0.5, 0.355_603_364_950_615_84),
        (1.0, 1.0),
        (1.5, 2.002_495_930_374_750_3),
        (2.0, 2.005_174_465_266_845_3),
        (3.0, 2.005_174_745_150_237_3),
        (5.0, 2.005_174_745_150_422_5),
        (10.0, 2.005_174_745_150_423),
        // r is limited to 10.
        (1e9, 2.005_174_745_150_423),
    ] {
        let fw = model.wall_destruction_function(r * scale, s_tilde, distance);
        assert_relative_eq!(fw, expected, epsilon = 1e-13);
    }
    // Without vorticity r is at its limit.
    let fw = model.wall_destruction_function(1e-5, 0.0, distance);
    assert_relative_eq!(fw, 2.005_174_745_150_423, epsilon = 1e-13);
}

/// Values of the limited `S̃` from NumPy, and `S̃ ≥ 0` where `f_v2 < 0`. At `Ω = 0`
/// the sum `Ω + ν̃ f_v2/(κ²d²)` is −0.044 for `χ = 2` and −0.14 for `χ = 5`.
#[test]
fn test_modified_vorticity_is_not_negative() {
    let model = SpalartAllmaras::<f64>::new(3, 3);
    let (nu, distance) = (1e-5, 0.05);
    let s_tilde =
        |chi: f64, vorticity: f64| model.modified_vorticity(vorticity, chi * nu, nu, distance);
    for (chi, vorticity, expected) in [
        (2.0, 0.0, 0.0),
        (5.0, 0.0, 0.0),
        (5.0, 0.01, 0.001_029_559_907_618_023_5),
        (5.0, 0.2, 0.059_684_094_571_083_62),
        (20.0, 0.0, 0.003_391_237_031_869_809),
        (20.0, 0.01, 0.013_391_237_031_869_81),
    ] {
        assert_relative_eq!(s_tilde(chi, vorticity), expected, epsilon = 1e-16);
    }
    for step in 0..=190 {
        let chi = 1.0 + 0.1 * f64::from(step);
        for vorticity in [0.0, 1e-6, 1e-3, 0.1, 10.0] {
            let value = s_tilde(chi, vorticity);
            assert!(
                value >= 0.1 * vorticity,
                "χ = {chi}, Ω = {vorticity}: {value}"
            );
            let fw = model.wall_destruction_function(chi * nu, value, distance);
            assert!(fw >= 0.0, "χ = {chi}, Ω = {vorticity}: f_w = {fw}");
        }
    }
    // The two branches meet with the same value.
    let chi = 5.0_f64;
    let s_bar = s_tilde(chi, 1e3) - 1e3;
    let threshold = -s_bar / 0.7;
    assert_relative_eq!(
        s_tilde(chi, threshold * (1.0 - 1e-9)) / s_tilde(chi, threshold * (1.0 + 1e-9)),
        1.0,
        epsilon = 1e-7
    );
}

/// `f_t2 = 1.2 exp(−χ²/2)` for every χ. It used to be zero below χ = 0.7.
#[test]
fn test_laminar_suppression_function() {
    let model = SpalartAllmaras::<f64>::new(3, 3);
    let nu = 1e-5;
    for (chi, expected) in [
        (0.0, 1.2),
        (0.5, 1.2 * (-0.125_f64).exp()),
        (0.7, 1.2 * (-0.245_f64).exp()),
        (3.0, 1.2 * (-4.5_f64).exp()),
    ] {
        assert_relative_eq!(model.ft2(chi * nu, nu), expected, epsilon = 1e-15);
    }
}

/// The log layer `ν̃ = κ u_τ y`, `Ω = u_τ/(κ y)` is a steady solution far above the
/// viscous sublayer, because `c_w1 = c_b1/κ² + (1 + c_b2)/σ`. The neighbour-cell face
/// coefficient added `|∇ν̃|²/σ`, 62% of the cross-diffusion, and broke the balance.
#[test]
fn test_log_layer_is_steady() {
    let (nx, ny, spacing) = (5, 21, 0.01);
    let (u_tau, nu, offset) = (0.4, 1e-9, 1.0);
    let height = |j: usize| offset + j as f64 * spacing;
    // The velocity whose central difference is u_τ/(κy).
    let mut profile = vec![0.0, 0.0];
    for j in 1..ny - 1 {
        profile.push(profile[j - 1] + 2.0 * spacing * u_tau / (KAPPA * height(j)));
    }
    let velocity: Vec<_> = (0..nx * ny)
        .map(|k| Vector2::new(profile[k / nx], 0.0))
        .collect();
    let start: Vec<_> = (0..nx * ny)
        .map(|k| KAPPA * u_tau * height(k / nx))
        .collect();
    let distances: Vec<_> = (0..nx * ny).map(|k| height(k / nx)).collect();
    let mut nu_tilde = start.clone();
    let mut model = SpalartAllmaras::<f64>::new(nx, ny);
    model.set_boundaries(Vec::new());
    let dt = 1e-6;
    model
        .update_with_distance(
            &mut nu_tilde,
            &velocity,
            nu,
            &distances,
            spacing,
            spacing,
            dt,
        )
        .expect("invariant: valid SA grid");
    // Each term of the balance is of the order u_τ².
    for (after, before) in nu_tilde.iter().zip(&start) {
        let imbalance = (after - before) / (dt * u_tau * u_tau);
        assert!(imbalance.abs() < 1e-4, "relative imbalance {imbalance}");
    }
}

/// One step on a field with χ from 2 to 18 against a NumPy evaluation of the scheme.
#[test]
fn test_step_matches_an_independent_evaluation() {
    let (nx, ny, dx, dy) = (8, 9, 0.02, 0.01);
    let at = |k: usize| ((k % nx) as f64 * dx, (k / nx) as f64 * dy);
    let velocity: Vec<_> = (0..nx * ny)
        .map(|k| {
            let (x, y) = at(k);
            Vector2::new(
                1.5 * (20.0 * y).sin() + 0.4 * (12.0 * x).cos(),
                0.3 * (15.0 * x + 8.0 * y).sin(),
            )
        })
        .collect();
    let mut nu_tilde: Vec<_> = (0..nx * ny)
        .map(|k| {
            let (x, y) = at(k);
            1e-4 * (1.0 + 0.8 * (9.0 * x + 25.0 * y).sin())
        })
        .collect();
    let mut model = SpalartAllmaras::<f64>::new(nx, ny);
    model
        .update(&mut nu_tilde, &velocity, 1e-5, dx, dy, 1e-3)
        .expect("invariant: valid SA grid");
    for (i, j, expected) in [
        (1, 1, 0.000_133_120_102_013_627_7),
        (3, 4, 0.000_180_388_094_209_936_53),
        (6, 7, 0.000_126_054_084_801_862_78),
    ] {
        assert_relative_eq!(nu_tilde[j * nx + i], expected, epsilon = 1e-17);
    }
}

/// An inlet and an outlet let ν̃ pass. All four sides used to be reset to zero.
#[test]
fn test_boundaries_other_than_walls() {
    let (nx, ny, spacing) = (21, 5, 0.01);
    let inlet = TurbulenceBoundaryCondition::Inlet {
        turbulence_intensity: 0.05,
        turbulence_length_scale: 0.01,
        reference_velocity: 1.0,
    };
    let mut model = SpalartAllmaras::<f64>::new(nx, ny);
    model.set_boundaries(vec![
        ("west".to_string(), inlet),
        ("east".to_string(), TurbulenceBoundaryCondition::Outlet),
        ("south".to_string(), TurbulenceBoundaryCondition::Outlet),
        ("north".to_string(), TurbulenceBoundaryCondition::Outlet),
    ]);
    let velocity = vec![Vector2::new(1.0, 0.0); nx * ny];
    let distances = vec![1e3; nx * ny];
    let mut nu_tilde = vec![0.0; nx * ny];
    // Three flow-through times, far from any wall.
    model
        .update_with_distance(
            &mut nu_tilde,
            &velocity,
            1e-9,
            &distances,
            spacing,
            spacing,
            0.6,
        )
        .expect("invariant: valid SA grid");
    // ν̃ = 1.5 I² U l / C_μ^{3/4}
    let expected = 1.5 * 0.05 * 0.05 * 0.01 / 0.09_f64.powf(0.75);
    for value in &nu_tilde {
        assert_relative_eq!(value / expected, 1.0, epsilon = 1e-3);
    }
}

#[test]
fn test_wall_distance_field() {
    let model = SpalartAllmaras::<f64>::new(5, 5);
    let distances = model.wall_distance_field(0.1, 0.1);

    assert_eq!(distances.len(), 25);

    // Corner should have minimum distance
    // Center should have maximum distance
    let center_idx = 2 * 5 + 2;
    let corner_idx = 0;

    assert!(distances[center_idx] > distances[corner_idx]);
    assert_relative_eq!(distances[corner_idx], 0.05, epsilon = 1e-10);
}

#[test]
fn test_boundary_conditions() {
    let model = SpalartAllmaras::<f64>::new(5, 5);
    let mut nu_tilde = vec![1.0; 25];

    let manager = TurbulenceBoundaryManager::new(5, 5, 0.1, 0.1);
    model.apply_boundary_conditions(&manager, &mut nu_tilde);

    // Check walls are zero
    for i in 0..5 {
        assert_eq!(nu_tilde[i], 0.0); // Bottom
        assert_eq!(nu_tilde[4 * 5 + i], 0.0); // Top
    }
    for j in 0..5 {
        assert_eq!(nu_tilde[j * 5], 0.0); // Left
        assert_eq!(nu_tilde[j * 5 + 4], 0.0); // Right
    }
}

#[test]
fn test_trip_term_zero() {
    let model = SpalartAllmaras::<f64>::new(10, 10);
    let trip = model.trip_term(1e-4, 0.01);

    // For fully turbulent flows, trip term should be zero
    assert_eq!(trip, 0.0);
}
