//! Fully developed plane channel at Re_τ = 395.
//!
//! The reference is a separate solution of the SST-2003 equations in Python: finite
//! differences on 1600 nodes of a half channel, banded implicit solves (SciPy) and
//! iteration to a change of 1e-9. Its values at 800 nodes differ by 0.1%.
//!
//! The error of this grid is 1.1%. It is 2.6% with half as many cells and 0.7% with 240,
//! because the wall value of ω depends on the height of the first cell.

use super::KOmegaSSTModel;
use crate::physics::turbulence::constants::KAPPA;
use crate::physics::turbulence::scalar_transport::{CellAxis, FaceVelocity, Grid};
use leto::geometry::Vector2;

const RE_TAU: f64 = 395.0;
/// Cells over the full height.
const CELLS: usize = 160;

/// Nothing is convected in a fully developed flow.
struct NoConvection;

impl FaceVelocity<f64> for NoConvection {
    fn along_x(&self, _: usize, faces: &mut [f64]) {
        faces.fill(0.0);
    }
    fn along_y(&self, _: usize, faces: &mut [f64]) {
        faces.fill(0.0);
    }
}

/// Solve `d/dy[(ν + ν_t) dU/dy] = −1` between the walls in wall units of velocity and
/// half heights, with the tridiagonal algorithm.
fn mean_velocity(face: &[f64], nu: f64, nu_t: &[f64]) -> Vec<f64> {
    let centre = |j: usize| 0.5 * (face[j] + face[j + 1]);
    // Conductance of face j. ν_t is zero on the walls.
    let conductance = |j: usize| {
        if j == 0 {
            nu / (centre(0) - face[0])
        } else if j == CELLS {
            nu / (face[CELLS] - centre(CELLS - 1))
        } else {
            let weight = (face[j] - centre(j - 1)) / (centre(j) - centre(j - 1));
            let nu_t = nu_t[j - 1] + weight * (nu_t[j] - nu_t[j - 1]);
            (nu + nu_t) / (centre(j) - centre(j - 1))
        }
    };
    let (mut upper, mut velocity) = (vec![0.0; CELLS], vec![0.0; CELLS]);
    for j in 0..CELLS {
        let (south, north) = (conductance(j), conductance(j + 1));
        let (last_upper, last) = if j == 0 {
            (0.0, 0.0)
        } else {
            (upper[j - 1], velocity[j - 1])
        };
        let below = if j == 0 { 0.0 } else { south };
        let pivot = south + north - below * last_upper;
        upper[j] = north / pivot;
        velocity[j] = (face[j + 1] - face[j] + below * last) / pivot;
    }
    for j in (0..CELLS - 1).rev() {
        velocity[j] += upper[j] * velocity[j + 1];
    }
    velocity
}

#[test]
fn channel_profile_matches_an_independent_solution_and_the_log_law() {
    let nu = 1.0 / RE_TAU;
    // Heights that grow from the walls by a factor of 39, with y₁⁺ = 0.13.
    let face: Vec<f64> = (0..=CELLS)
        .map(|j| {
            let eta = j as f64 / CELLS as f64;
            let turn = std::f64::consts::TAU;
            2.0 * (eta - 0.95 * (turn * eta).sin() / turn)
        })
        .collect();
    let (nx, ny) = (3, CELLS + 2);
    let grid = Grid {
        x: CellAxis::try_new(1, |i| i as f64).expect("valid axis"),
        y: CellAxis::try_new(CELLS, |j| face[j]).expect("valid axis"),
    };
    let centre = |j: usize| 0.5 * (face[j] + face[j + 1]);
    let wall_distance = |node: usize| match node / nx {
        0 => 0.0,
        j if j == ny - 1 => 0.0,
        j => centre(j - 1).min(2.0 - centre(j - 1)),
    };

    let mut model = KOmegaSSTModel::<f64>::new(nx, ny);
    // k and k/ω of the order of the solution
    let mut k = vec![1.0; nx * ny];
    let mut omega = vec![1.0 / (30.0 * nu); nx * ny];
    let mut nu_t = vec![30.0 * nu; CELLS];
    let mut velocity = vec![Vector2::new(0.0, 0.0); nx * ny];
    let mut change = f64::MAX;
    for _ in 0..40_000 {
        for (j, u) in mean_velocity(&face, nu, &nu_t).into_iter().enumerate() {
            velocity[(j + 1) * nx..(j + 2) * nx].fill(Vector2::new(u, 0.0));
        }
        let kinematic = |_| nu;
        change = model
            .relax(
                &mut k,
                &mut omega,
                &velocity,
                &NoConvection,
                &grid,
                kinematic,
                |node| 1.0 / wall_distance(node),
            )
            .expect("finite fields");
        for j in 1..ny - 1 {
            for side in [j * nx, j * nx + 2] {
                (k[side], omega[side]) = (k[j * nx + 1], omega[j * nx + 1]);
            }
        }
        for (j, nu_t) in nu_t.iter_mut().enumerate() {
            let mut row = model.eddy_viscosity_row(&k, &omega, &velocity, &grid, j + 1);
            *nu_t = row.next().expect("invariant: one interior node");
        }
        if change < 1e-9 {
            break;
        }
    }
    assert!(change < 1e-9, "not steady: {change}");

    // Values at y⁺ by linear interpolation between the cell centres
    let at = |y_plus: f64, value: &dyn Fn(usize) -> f64| {
        let y = y_plus * nu;
        let j = (1..CELLS).find(|&j| centre(j) >= y).expect("inside");
        let weight = (y - centre(j - 1)) / (centre(j) - centre(j - 1));
        value(j - 1) + weight * (value(j) - value(j - 1))
    };
    let u = |j: usize| velocity[(j + 1) * nx + 1][0];
    let energy = |j: usize| k[(j + 1) * nx + 1];
    for (y_plus, expected) in [
        (1.0, 0.999),
        (5.0, 4.871),
        (15.0, 10.052),
        (30.0, 12.753),
        (50.0, 14.460),
        (100.0, 16.584),
        (150.0, 17.730),
        (200.0, 18.462),
        (394.0, 19.481),
    ] {
        let value = at(y_plus, &u);
        let error = (value / expected - 1.0).abs();
        assert!(
            error < 0.015,
            "U⁺({y_plus}) = {value}, reference {expected}"
        );
        if (50.0..=200.0).contains(&y_plus) {
            // Pope (2000), eq. 7.44
            let log_law = y_plus.ln() / KAPPA + 5.2;
            let error = (value / log_law - 1.0).abs();
            assert!(error < 0.03, "U⁺({y_plus}) = {value}, log law {log_law}");
        }
    }
    for (y_plus, expected) in [(15.0, 2.173), (30.0, 2.602), (100.0, 2.314)] {
        let value = at(y_plus, &energy);
        let error = (value / expected - 1.0).abs();
        assert!(error < 0.02, "k⁺({y_plus}) = {value}, reference {expected}");
    }
    let largest = nu_t.iter().fold(0.0_f64, |a, &b| a.max(b)) / nu;
    assert!((largest / 52.85 - 1.0).abs() < 0.02, "ν_t/ν = {largest}");
}
