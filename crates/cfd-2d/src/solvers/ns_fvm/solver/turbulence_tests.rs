//! Turbulent and variable-viscosity channel flow against closed forms, the momentum
//! balance and the log law.

use super::NavierStokesSolver2D;
use super::turbulence::TurbulenceCoupling;
use crate::solvers::ns_fvm::boundary::BoundaryCondition;
use crate::solvers::ns_fvm::field::FlowField2D;
use crate::solvers::ns_fvm::{BloodModel, SIMPLEConfig, StaggeredGrid2D};
use eunomia::assert_relative_eq;

/// Rows that grow from the walls to the middle.
fn faces(ny: usize, height: f64, beta: f64) -> Vec<f64> {
    (0..=ny)
        .map(|j| {
            let (eta, turn) = (j as f64 / ny as f64, std::f64::consts::TAU);
            height * (eta - beta * (turn * eta).sin() / turn)
        })
        .collect()
}

struct Channel {
    solver: NavierStokesSolver2D<f64>,
    height: f64,
    velocity: f64,
    /// Wall shear stress near the outlet from the velocity of the first cells.
    wall_stress: f64,
    /// The one that balances the pressure gradient there.
    balanced_stress: f64,
}

/// Turbulent flow with the bulk Reynolds number `reynolds` from a uniform inlet.
fn solve_channel(
    (viscosity, density): (f64, f64),
    height: f64,
    reynolds: f64,
    grid: StaggeredGrid2D<f64>,
) -> Channel {
    let config = SIMPLEConfig {
        max_iterations: 6000,
        tolerance: 1e-5,
        pressure_sweep_cap: Some(40),
        pressure_sor_relaxation: Some(1.8),
        ..SIMPLEConfig::default()
    };
    let velocity = reynolds * viscosity / (density * height);
    let mut solver =
        NavierStokesSolver2D::new(grid, BloodModel::Newtonian(viscosity), density, config);
    solver.enable_turbulence();
    let result = solver.solve(velocity).expect("the solver must not diverge");
    assert!(
        result.converged,
        "ν = {}, H = {height}: residual {} after {} iterations",
        viscosity / density,
        result.residual,
        result.iterations
    );

    let (grid, field) = (&solver.grid, &solver.field);
    let (nx, ny) = (grid.nx, grid.ny);
    let at_wall = |j: usize| viscosity * field.u[(nx - 2, j)] / (0.5 * grid.dy_at(j));
    let wall_stress = 0.5 * (at_wall(0) + at_wall(ny - 1));
    let pressure = |i: usize| field.p[(i, ny / 2)];
    let gradient = (pressure(nx - 7) - pressure(nx - 2)) / (5.0 * grid.dx);
    Channel {
        height,
        velocity,
        wall_stress,
        balanced_stress: 0.5 * height * gradient,
        solver,
    }
}

const WATER: (f64, f64) = (1.0e-3, 1000.0);
const BLOOD: (f64, f64) = (3.5e-3, 1060.0);

/// Channels of 1 mm and 10 mm with water and blood at a Reynolds number of 10⁴ on cells
/// far above the viscous limit of the former step of 1e-3 s: the solver diverged in the
/// 1 mm channels. The flow depends on the Reynolds number alone, and the wall stress
/// balances the pressure gradient.
#[test]
fn turbulent_channels_converge_for_water_and_blood() {
    let mut friction = Vec::new();
    for fluid in [WATER, BLOOD] {
        for height in [1e-3, 1e-2] {
            let grid = StaggeredGrid2D::new(30, 16, 20.0 * height, height);
            let channel = solve_channel(fluid, height, 1e4, grid);
            assert_relative_eq!(
                channel.wall_stress / channel.balanced_stress,
                1.0,
                epsilon = 0.02
            );
            assert!(channel.solver.field.nu_t.iter().all(|&nu_t| nu_t > 0.0));
            friction.push(channel.wall_stress / (fluid.1 * channel.velocity.powi(2)));
        }
    }
    for value in &friction {
        assert_relative_eq!(value / friction[0], 1.0, epsilon = 1e-3);
    }
}

/// With the first cell centre at `y⁺ = 0.7`, the mean profile follows `u⁺ = y⁺` and the
/// log law of Pope (2000, eq. 7.44), and the friction is that of Dean (1978),
/// `C_f = 0.073 Re^(−1/4)`. The rows differ in height by a factor of 19. With the
/// viscosity of the cell centre on its north and south faces, the momentum equation gave
/// a laminar profile with a centre velocity of 1.46 times the mean one.
#[test]
fn resolved_channel_follows_the_log_law() {
    let height = 1e-3;
    let reynolds = 1.2e4;
    let grid = StaggeredGrid2D::new_stretched_y(40, 48, 60.0 * height, faces(48, height, 0.9));
    let channel = solve_channel(WATER, height, reynolds, grid);
    let (grid, field) = (&channel.solver.grid, &channel.solver.field);
    let nu = WATER.0 / WATER.1;
    let friction_velocity = (channel.wall_stress / WATER.1).sqrt();
    let dean = 0.073 * reynolds.powf(-0.25);
    let friction = 2.0 * (friction_velocity / channel.velocity).powi(2);
    assert_relative_eq!(friction / dean, 1.0, epsilon = 0.1);
    let mut logarithmic = 0;
    for j in 0..grid.ny / 2 {
        let y_plus = grid.y_center(j) * friction_velocity / nu;
        let u_plus = field.u[(grid.nx - 2, j)] / friction_velocity;
        if y_plus < 3.0 {
            assert_relative_eq!(u_plus / y_plus, 1.0, epsilon = 0.02);
        }
        if (40.0..200.0).contains(&y_plus) {
            logarithmic += 1;
            assert_relative_eq!(u_plus / (y_plus.ln() / 0.41 + 5.2), 1.0, epsilon = 0.06);
        }
    }
    assert!(logarithmic >= 4, "{logarithmic} cells in the log layer");
    assert_relative_eq!(channel.height, grid.ly);
}

/// Plane flow with `μ = μ₀(1 + y/H)` under the pressure gradient `G`:
/// `u = (G H²/μ₀) [ln(1 + η)/ln 2 − η]`. The momentum equation has to contain
/// `∂μ/∂y ∂u/∂y`, so that the shear stress is linear.
#[test]
fn momentum_diffusion_is_conservative_for_a_variable_viscosity() {
    let error = |ny: usize| {
        let grid = StaggeredGrid2D::new_stretched_y(4, ny, 4.0, faces(ny, 1.0, 0.5));
        let config = SIMPLEConfig {
            alpha_u: 1.0,
            ..SIMPLEConfig::default()
        };
        let mut solver = NavierStokesSolver2D::new(grid, BloodModel::Newtonian(1.0), 1.0, config);
        for i in 0..4 {
            for j in 0..ny {
                solver.field.mu[(i, j)] = 1.0 + solver.grid.y_center(j);
                solver.field.p[(i, j)] = -solver.grid.x_center(i);
            }
        }
        let open = BoundaryCondition::pressure_outlet(0.0);
        for _ in 0..40 * ny * ny {
            solver
                .solve_u_momentum(&open, &open, 0.0)
                .expect("valid momentum system");
            for j in 0..ny {
                solver.field.u[(0, j)] = solver.field.u[(1, j)];
            }
        }
        (0..ny).fold(0.0_f64, |largest, j| {
            let eta = solver.grid.y_center(j);
            let exact = (1.0 + eta).ln() / std::f64::consts::LN_2 - eta;
            largest.max((solver.field.u[(2, j)] - exact).abs())
        })
    };
    let (coarse, fine) = (error(8), error(16));
    // The largest velocity is 0.086.
    assert!(fine < 1e-3, "error {fine}");
    assert!(coarse / fine > 3.4, "errors {coarse} and {fine}");
}

/// Distances to a block in a channel on rows of unequal height, against the distance to
/// the rectangle of the block.
#[test]
fn wall_distance_accounts_for_solid_cells() {
    let (nx, ny) = (12, 10);
    let grid = StaggeredGrid2D::new_stretched_y(nx, ny, 3.0, faces(ny, 1.0, 0.4));
    let mut field = FlowField2D::new(nx, ny);
    let (columns, rows) = (4..7, 0..4);
    for i in columns.clone() {
        for j in rows.clone() {
            field.mask[(i, j)] = false;
        }
    }
    let mut coupling = TurbulenceCoupling::try_new(&grid).expect("valid grid");
    coupling.prepare(&grid, &field, 1.0).expect("valid grid");
    let right = grid.x_u_face(columns.end);
    let (left, top) = (grid.x_u_face(columns.start), grid.y_v_face(rows.end));
    for i in 0..nx {
        for j in 0..ny {
            let (x, y) = (grid.x_center(i), grid.y_center(j));
            let gap = (left - x).max(x - right).max(0.0);
            let expected = gap.hypot((y - top).max(0.0)).min(y).min(grid.ly - y);
            let distance = coupling.wall_distance_of_cell(i, j);
            assert_relative_eq!(distance, expected, epsilon = 1e-14);
        }
    }
}

/// The change that decides about convergence is that of the fluid cells. `ω` is fixed in a
/// solid cell at a value far above that of the flow, which used to hide most of the change.
#[test]
fn turbulence_change_covers_the_fluid_cells() {
    let (nx, ny) = (12, 10);
    let grid = StaggeredGrid2D::new_stretched_y(nx, ny, 3e-3, faces(ny, 1e-3, 0.4));
    let mut field = FlowField2D::new(nx, ny);
    field.mu.fill(1e-3);
    for i in 0..nx {
        for j in 0..ny {
            field.mask[(i, j)] = !(3..9).contains(&i) || (3..7).contains(&j);
        }
    }
    for i in 0..=nx {
        for j in 0..ny {
            let height = grid.y_center(j) / grid.ly;
            field.u[(i, j)] = 6.0 * height * (1.0 - height);
        }
    }
    let mut coupling = TurbulenceCoupling::try_new(&grid).expect("valid grid");
    coupling.prepare(&grid, &field, 1.0).expect("valid grid");
    let values = |coupling: &TurbulenceCoupling<f64>| -> Vec<[f64; 2]> {
        (0..nx)
            .flat_map(|i| (0..ny).map(move |j| (i, j)))
            .filter(|&cell| field.mask[cell])
            .map(|(i, j)| coupling.values_in_cell(i, j))
            .collect()
    };
    let mut present = field.clone();
    for _ in 0..5 {
        let before = values(&coupling);
        let change = coupling
            .update(&grid, &mut present, 1000.0)
            .expect("finite fields");
        let after = values(&coupling);
        let expected = [0, 1]
            .map(|n| {
                let cells = before.iter().zip(&after);
                let moved: f64 = cells.map(|(old, new)| (new[n] - old[n]).abs()).sum();
                moved / after.iter().map(|new| new[n].abs()).sum::<f64>()
            })
            .into_iter()
            .fold(0.0, f64::max);
        assert_relative_eq!(change / expected, 1.0, epsilon = 1e-12);
    }
}

/// A velocity that is not a number is an error. The result of the model used to be
/// discarded.
#[test]
fn an_invalid_velocity_is_reported() {
    let grid = StaggeredGrid2D::new(5, 4, 1.0, 1.0);
    let mut field = FlowField2D::new(5, 4);
    field.mu.fill(1e-3);
    let mut coupling = TurbulenceCoupling::try_new(&grid).expect("valid grid");
    coupling.prepare(&grid, &field, 1.0).expect("valid grid");
    coupling
        .update(&grid, &mut field, 1.0)
        .expect("fluid at rest");
    field.u[(2, 2)] = f64::NAN;
    let error = coupling
        .update(&grid, &mut field, 1.0)
        .expect_err("NaN must be reported");
    assert!(error.to_string().contains("not finite"), "{error}");
}
