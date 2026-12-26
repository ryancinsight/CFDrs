use super::manager::{TurbulenceBoundaryCondition, TurbulenceBoundaryManager};
use crate::physics::turbulence::wall_functions::{WallFunction, WallTreatment};
use aequitas::systems::si::quantities::KinematicViscosity;
use eunomia::assert_relative_eq;
use leto::geometry::Vector2;

#[test]
fn test_wall_distance_calculation() {
    let manager = TurbulenceBoundaryManager::<f64>::new(5, 5, 0.1, 0.1);
    let wall_distances = manager.wall_distances();

    assert!(wall_distances[0] > 0.0);
    assert!(wall_distances[0] < 0.1);

    let center_idx = 2 * 5 + 2;
    assert!(wall_distances[center_idx] > wall_distances[0]);
}

/// The first cell centre carries the equilibrium log-layer values of the requested
/// wall function: `k = u_τ²/√C_μ` and `ε = u_τ³/(κy)`. They used to be zero for
/// every wall function.
#[test]
fn test_k_epsilon_wall_boundaries() {
    let (nu, spacing) = (1e-5, 2e-3);
    // SciPy: U = 10 m/s at y = 1 mm has u_τ = 0.63934 m/s with the standard law.
    let u_tau: f64 = 0.639_341_031_864_007_7;
    let (expected_k, expected_epsilon) = (u_tau.powi(2) / 0.3, u_tau.powi(3) / (0.41 * 1e-3));

    for (side, dx, dy, velocity) in [
        ("south", 0.3, spacing, Vector2::new(10.0, 3.0)),
        ("north", 0.3, spacing, Vector2::new(-10.0, 3.0)),
        ("west", spacing, 0.3, Vector2::new(3.0, 10.0)),
        ("east", spacing, 0.3, Vector2::new(3.0, -10.0)),
    ] {
        for (wall_function, speed_is_zero) in [
            (WallFunction::Standard, false),
            (WallFunction::Standard, true),
            (WallFunction::LowReynolds, false),
        ] {
            let manager = TurbulenceBoundaryManager::<f64>::new(5, 4, dx, dy);
            let boundaries = vec![(
                side.to_string(),
                TurbulenceBoundaryCondition::Wall {
                    wall_treatment: WallTreatment::new(wall_function),
                },
            )];
            let velocity = vec![
                if speed_is_zero {
                    Vector2::zeros()
                } else {
                    velocity
                };
                20
            ];
            let mut k = vec![1.0; 20];
            let mut epsilon = vec![1.0; 20];
            manager.apply_k_epsilon_boundaries(
                &mut k,
                &mut epsilon,
                &velocity,
                KinematicViscosity::from_base(nu),
                &boundaries,
            );
            let uses_wall_function =
                matches!(wall_function, WallFunction::Standard) && !speed_is_zero;
            for idx in 0..20 {
                if !on_side(side, idx) {
                    assert_eq!((k[idx], epsilon[idx]), (1.0, 1.0));
                } else if uses_wall_function {
                    assert_relative_eq!(k[idx] / expected_k, 1.0, epsilon = 1e-12);
                    assert_relative_eq!(epsilon[idx] / expected_epsilon, 1.0, epsilon = 1e-12);
                } else {
                    assert_eq!(k[idx], 0.0);
                    assert!(epsilon[idx] > 0.0 && epsilon[idx] < 1e-6);
                }
            }
        }
    }
}

/// Whether node `idx` of the 5 × 4 grid lies on `side`.
fn on_side(side: &str, idx: usize) -> bool {
    match side {
        "south" => idx < 5,
        "north" => idx >= 15,
        "west" => idx.is_multiple_of(5),
        _ => idx % 5 == 4,
    }
}

/// Menter (1994): `ω_w = 10·6ν/(β₁ y₁²)`, for two fluids and two spacings. The first
/// cell centre is half a cell from the wall.
#[test]
fn test_k_omega_wall_boundaries() {
    let nu_water = 1.0e-6;
    let nu_air = 1.5e-5;
    for (nu, spacing, expected) in [
        // 60·1e-6 / (0.075·(1e-5)²)
        (nu_water, 2.0e-5, 8.0e6),
        (nu_water, 2.0e-4, 8.0e4),
        (nu_air, 2.0e-5, 1.2e8),
        (nu_air, 2.0e-4, 1.2e6),
    ] {
        // The other spacing must not matter: only the wall-normal one does.
        for (side, dx, dy) in [
            ("south", 0.3, spacing),
            ("north", 0.3, spacing),
            ("west", spacing, 0.3),
            ("east", spacing, 0.3),
        ] {
            let manager = TurbulenceBoundaryManager::<f64>::new(5, 4, dx, dy);
            let boundaries = vec![(
                side.to_string(),
                TurbulenceBoundaryCondition::Wall {
                    wall_treatment: WallTreatment::new(WallFunction::LowReynolds),
                },
            )];
            let mut k = vec![1.0; 20];
            let mut omega = vec![1.0; 20];
            manager.apply_k_omega_sst_boundaries(
                &mut k,
                &mut omega,
                KinematicViscosity::from_base(nu),
                &boundaries,
            );

            for idx in 0..20 {
                if on_side(side, idx) {
                    assert_eq!(k[idx], 0.0);
                    assert_relative_eq!(omega[idx] / expected, 1.0, epsilon = 1e-12);
                } else {
                    assert_eq!((k[idx], omega[idx]), (1.0, 1.0));
                }
            }
        }
    }
}

#[test]
fn test_sa_wall_boundaries() {
    let manager = TurbulenceBoundaryManager::<f64>::new(5, 5, 0.1, 0.1);
    let boundaries = vec![(
        "south".to_string(),
        TurbulenceBoundaryCondition::Wall {
            wall_treatment: WallTreatment::new(WallFunction::Standard),
        },
    )];

    let mut nu_tilde = vec![1.0; 25];

    manager.apply_spalart_allmaras_boundaries(&mut nu_tilde, &boundaries);

    for i in 0..5 {
        assert_eq!(nu_tilde[i], 0.0);
    }
}

#[test]
fn test_inlet_boundaries() {
    let manager = TurbulenceBoundaryManager::<f64>::new(5, 5, 0.1, 0.1);
    let boundaries = vec![(
        "west".to_string(),
        TurbulenceBoundaryCondition::Inlet {
            turbulence_intensity: 0.05,
            turbulence_length_scale: 0.01,
            reference_velocity: 1.0,
        },
    )];

    let mut k = vec![0.0; 25];
    let mut epsilon = vec![0.0; 25];

    manager.apply_k_epsilon_boundaries(
        &mut k,
        &mut epsilon,
        &[Vector2::zeros(); 25],
        KinematicViscosity::from_base(1e-5),
        &boundaries,
    );

    for j in 0..5 {
        let idx = j * 5;
        assert!(k[idx] > 0.0);
        assert!(epsilon[idx] > 0.0);
    }
}
