#![allow(missing_docs)]
//! Reference flows checked against the equations they claim to solve.
//!
//! Every flow is substituted into the momentum and continuity equations with
//! fourth-order central differences, so velocity, pressure and sign convention
//! are tested together. Quantities that have an independent closed form (wall
//! traction, drag, flow rate, textbook speeds) are compared with it as well.

use aequitas::systems::si::quantities::{
    Angle, Dimensionless, DynamicViscosity, KinematicViscosity, Length, MassDensity, Pressure,
    PressureGradient, ReciprocalTime, Time, Velocity,
};
use cfd_core::physics::fluid::blood::CassonBlood;
use cfd_validation::analytical::poiseuille::PoiseuilleFlowRate;
use cfd_validation::analytical::poiseuille_2d::PowerLawConsistency;
use cfd_validation::analytical::{
    AnalyticalSolution, CassonPoiseuille, CouetteFlow, EthierSteinmanFlow, PoiseuilleFlow,
    PoiseuilleGeometry, PowerLawPoiseuille, RheologicalModel, StokesFlow, TaylorGreen3dInitial,
    TaylorGreenVortex, WomersleyFlow,
};
use cfd_validation::manufactured::TaylorGreenManufactured;
use cfd_validation::manufactured::navier_stokes::KovasznayFlow;
use eunomia::assert_relative_eq;
use std::f64::consts::PI;

/// Relative residual admitted by the difference stencils: truncation is
/// `(kh)⁴/90` for the step sizes below and rounding is `ε/h²`, both < 1e-7.
const RESIDUAL_TOLERANCE: f64 = 1.0e-6;

/// Space-time sample point `[x, y, z, t]`.
type Point = [f64; 4];

/// Fluid constants and difference steps for one residual evaluation.
#[derive(Clone, Copy)]
struct Setup {
    /// Zero selects the Stokes equations (no inertia).
    density: f64,
    viscosity: f64,
    space_step: f64,
    time_step: f64,
}

fn shifted(mut at: Point, axis: usize, offset: f64) -> Point {
    at[axis] += offset;
    at
}

/// First and second derivative at `s = 0` by fourth-order central differences.
fn derivatives<const N: usize>(step: f64, f: impl Fn(f64) -> [f64; N]) -> ([f64; N], [f64; N]) {
    let [m2, m1, c, p1, p2] = [-2.0, -1.0, 0.0, 1.0, 2.0].map(|s| f(s * step));
    let first =
        std::array::from_fn(|i| (m2[i] - 8.0 * m1[i] + 8.0 * p1[i] - p2[i]) / (12.0 * step));
    let second = std::array::from_fn(|i| {
        (-m2[i] + 16.0 * m1[i] - 30.0 * c[i] + 16.0 * p1[i] - p2[i]) / (12.0 * step * step)
    });
    (first, second)
}

fn largest<'a>(values: impl Iterator<Item = &'a f64>) -> f64 {
    values.fold(0.0, |largest, value| value.abs().max(largest))
}

/// Assert `ρ(∂u/∂t + u·∇u) = −∇p + μ∇²u` and `∇·u = 0` at `at`, relative to
/// the largest term of either equation.
fn assert_momentum_and_continuity(
    name: &str,
    velocity: impl Fn(Point) -> [f64; 3],
    pressure: impl Fn(Point) -> f64,
    setup: Setup,
    at: Point,
) {
    let u = velocity(at);
    let acceleration = derivatives(setup.time_step, |s| velocity(shifted(at, 3, s))).0;
    let along: [_; 3] = std::array::from_fn(|axis| {
        derivatives(setup.space_step, |s| velocity(shifted(at, axis, s)))
    });

    // [local acceleration, advection, pressure, viscosity] for each component.
    let terms: [[f64; 4]; 3] = std::array::from_fn(|i| {
        [
            setup.density * acceleration[i],
            setup.density * (0..3).map(|j| u[j] * along[j].0[i]).sum::<f64>(),
            derivatives(setup.space_step, |s| [pressure(shifted(at, i, s))]).0[0],
            -setup.viscosity * along.iter().map(|(_, second)| second[i]).sum::<f64>(),
        ]
    });
    let scale = largest(terms.iter().flatten());
    for (i, component) in terms.iter().enumerate() {
        let residual = component.iter().sum::<f64>();
        assert!(
            residual.abs() <= RESIDUAL_TOLERANCE * scale,
            "{name}: momentum residual {residual:e} (component {i}, terms {terms:?}) at {at:?}"
        );
    }

    let gradient_scale = largest(along.iter().flat_map(|(first, _)| first));
    let divergence = (0..3).map(|i| along[i].0[i]).sum::<f64>();
    assert!(
        divergence.abs() <= RESIDUAL_TOLERANCE * gradient_scale,
        "{name}: divergence {divergence:e} at {at:?}"
    );
}

/// [`assert_momentum_and_continuity`] for an [`AnalyticalSolution`].
fn assert_solves<S: AnalyticalSolution<f64>>(flow: &S, setup: Setup, points: &[Point]) {
    for &at in points {
        assert_momentum_and_continuity(
            flow.name(),
            |[x, y, z, t]| {
                let u = flow.evaluate(x, y, z, t);
                [u[0], u[1], u[2]]
            },
            |[x, y, z, t]| flow.pressure(x, y, z, t),
            setup,
            at,
        );
    }
}

/// Composite Simpson rule on `[a, b]` with `2n` panels.
fn simpson(a: f64, b: f64, n: usize, f: impl Fn(f64) -> f64) -> f64 {
    let h = (b - a) / (2 * n) as f64;
    let interior: f64 = (1..2 * n)
        .map(|i| if i % 2 == 0 { 2.0 } else { 4.0 } * f(a + i as f64 * h))
        .sum();
    h / 3.0 * (f(a) + interior + f(b))
}

fn couette(wall_velocity: f64, driving_gradient: f64) -> CouetteFlow<f64> {
    CouetteFlow::create(
        Velocity::from_base(wall_velocity),
        Length::from_base(1.0e-3),
        PressureGradient::from_base(driving_gradient),
        DynamicViscosity::from_base(1.0e-3),
    )
}

fn poiseuille(driving_gradient: f64, geometry: PoiseuilleGeometry) -> PoiseuilleFlow<f64> {
    let size = Length::from_base(0.01);
    let viscosity = DynamicViscosity::from_base(1.0e-3);
    let gradient = PressureGradient::from_base(driving_gradient);
    PoiseuilleFlow::create(
        PoiseuilleFlow::velocity_from_pressure_gradient(gradient, size, viscosity, geometry),
        size,
        gradient,
        viscosity,
        geometry,
    )
}

#[test]
fn couette_balances_its_own_pressure_gradient() {
    for (wall_velocity, gradient) in [(0.0, 1000.0), (0.2, 1000.0), (0.2, -1000.0)] {
        let flow = couette(wall_velocity, gradient);
        let setup = Setup {
            density: 1000.0,
            viscosity: 1.0e-3,
            space_step: 1.0e-5,
            time_step: 1.0e-3,
        };
        assert_solves(
            &flow,
            setup,
            &[
                [0.1, 2.0e-4, 0.0, 0.0],
                [0.3, 5.0e-4, 0.1, 1.0],
                [0.0, 9.0e-4, 0.0, 2.0],
            ],
        );
    }

    // Plane Poiseuille across a gap h: u(h/2) = G·h²/(8μ), along +x.
    let centre = couette(0.0, 1000.0).evaluate(0.0, 5.0e-4, 0.0, 0.0)[0];
    assert_relative_eq!(centre, 0.125, epsilon = 1.0e-14);

    // μ·du/dy at each wall from the profile; the stencil is exact for a parabola.
    let flow = couette(0.2, 1000.0);
    let stress =
        |y: f64| 1.0e-3 * derivatives(1.0e-5, |s| [flow.evaluate(0.0, y + s, 0.0, 0.0)[0]]).0[0];
    let (lower, upper) = (0.2 + 0.5, 0.2 - 0.5); // μU/h ± Gh/2
    assert_relative_eq!(stress(0.0), lower, epsilon = 1.0e-10);
    assert_relative_eq!(stress(1.0e-3), upper, epsilon = 1.0e-10);
    assert_relative_eq!(
        flow.lower_wall_shear_stress().into_base(),
        lower,
        epsilon = 1.0e-14
    );
    assert_relative_eq!(
        flow.upper_wall_shear_stress().into_base(),
        upper,
        epsilon = 1.0e-14
    );
}

#[test]
fn poiseuille_balances_its_own_pressure_gradient() {
    for geometry in [PoiseuilleGeometry::Plates, PoiseuilleGeometry::Pipe] {
        for gradient in [100.0, -100.0] {
            let setup = Setup {
                density: 1000.0,
                viscosity: 1.0e-3,
                space_step: 1.0e-4,
                time_step: 1.0e-3,
            };
            assert_solves(
                &poiseuille(gradient, geometry),
                setup,
                &[
                    [0.0, 0.0, 0.0, 0.0],
                    [0.2, 4.0e-3, -5.0e-3, 0.0],
                    [0.1, -3.0e-3, 7.0e-3, 1.0],
                ],
            );
        }
    }
}

#[test]
fn plate_poiseuille_is_at_rest_outside_the_channel() {
    let flow = poiseuille(100.0, PoiseuilleGeometry::Plates);
    for y in [-0.02, -0.0101, 0.0101, 0.015] {
        assert_eq!(flow.evaluate(0.0, y, 0.0, 0.0)[0], 0.0);
    }
}

#[test]
fn womersley_solves_the_pipe_equations_off_the_y_axis() {
    let flow = WomersleyFlow::<f64>::physiological_blood_flow();
    let radius = flow.radius.into_base();
    let setup = Setup {
        density: flow.density.into_base(),
        viscosity: flow.viscosity.into_base(),
        space_step: 1.0e-2 * radius,
        time_step: 1.0e-2 / flow.omega.into_base(),
    };
    assert_solves(
        &flow,
        setup,
        &[
            [0.0, 0.3 * radius, 0.4 * radius, 0.05],
            [0.01, 0.0, 0.9 * radius, 0.2],
            [0.02, -0.6 * radius, 0.6 * radius, 0.37],
        ],
    );

    for [y, z] in [[0.0, 1.0], [0.0, 1.5], [0.8, 0.8], [-1.2, 0.0]] {
        let u = flow.evaluate(0.0, y * radius, z * radius, 0.05)[0];
        assert!(u.abs() < 1.0e-12, "flow {u} at (y, z) = ({y}R, {z}R)");
    }
}

#[test]
fn womersley_reduces_to_pipe_poiseuille_at_low_frequency() {
    // α² = R²ω/ν = 1e-6, so the unsteady correction is O(α²).
    let (radius, gradient, viscosity) = (0.01, 100.0, 1.0e-3);
    let flow = WomersleyFlow::<f64>::new(
        Length::from_base(radius),
        MassDensity::from_base(1000.0),
        DynamicViscosity::from_base(viscosity),
        ReciprocalTime::from_base(1.0e-8),
        PressureGradient::from_base(gradient),
    );
    let steady = poiseuille(gradient, PoiseuilleGeometry::Pipe);
    for [y, z] in [[0.0, 0.0], [0.0, 0.9], [0.5, -0.5], [0.8, 0.8]] {
        let (y, z) = (y * radius, z * radius);
        assert_relative_eq!(
            flow.evaluate(0.0, y, z, 0.0)[0],
            steady.evaluate(0.0, y, z, 0.0)[0],
            epsilon = 1.0e-5
        );
    }
    // Hagen–Poiseuille centreline speed G·R²/(4μ) = 2.5 m/s, along +x.
    assert_relative_eq!(
        flow.characteristic_velocity().into_base(),
        2.5,
        epsilon = 1.0e-12
    );
}

#[test]
fn taylor_green_2d_solves_navier_stokes_on_a_periodic_domain() {
    let (length, density, nu) = (1.3, 1.0, 0.02);
    let flow = TaylorGreenVortex::create_2d(
        Length::from_base(length),
        Velocity::from_base(1.7),
        KinematicViscosity::from_base(nu),
    );
    let setup = Setup {
        density,
        viscosity: density * nu,
        space_step: 0.01,
        time_step: 0.01,
    };
    assert_solves(
        &flow,
        setup,
        &[
            [0.21, 0.37, 0.0, 0.0],
            [1.1, 0.4, 0.0, 0.3],
            [2.0, 2.3, 0.0, 1.0],
        ],
    );

    // The advertised box must hold a whole number of periods.
    let [x0, x1, y0, y1, ..] = flow.domain_bounds();
    for s in [0.13, 0.5, 0.81] {
        let (x, y) = (x0 + s * (x1 - x0), y0 + s * (y1 - y0));
        for i in 0..2 {
            assert_relative_eq!(
                flow.evaluate(x0, y, 0.0, 0.1)[i],
                flow.evaluate(x1, y, 0.0, 0.1)[i],
                epsilon = 1.0e-12
            );
            assert_relative_eq!(
                flow.evaluate(x, y0, 0.0, 0.1)[i],
                flow.evaluate(x, y1, 0.0, 0.1)[i],
                epsilon = 1.0e-12
            );
        }
    }
}

fn taylor_green_3d(length: f64, speed: f64, nu: f64, density: f64) -> TaylorGreen3dInitial<f64> {
    TaylorGreen3dInitial::create(
        Length::from_base(length),
        Velocity::from_base(speed),
        KinematicViscosity::from_base(nu),
        MassDensity::from_base(density),
    )
}

#[test]
fn taylor_green_3d_initial_state_is_solenoidal_with_consistent_pressure() {
    let (length, density) = (1.3, 2.0);
    let flow = taylor_green_3d(length, 1.7, 0.01, density);
    let velocity = |[x, y, z, _]: Point| {
        let u = flow.velocity(x, y, z);
        [u[0], u[1], u[2]]
    };
    for at in [
        [0.21, 0.37, 0.55, 0.0],
        [1.1, 0.4, 2.1, 0.0],
        [2.0, 2.3, 1.7, 0.0],
    ] {
        let gradient: [[f64; 3]; 3] =
            std::array::from_fn(|j| derivatives(0.01, |s| velocity(shifted(at, j, s))).0);
        let divergence: f64 = (0..3).map(|i| gradient[i][i]).sum();
        assert_relative_eq!(divergence, 0.0, epsilon = 1.0e-6);

        // Pressure Poisson equation ∇²p = −ρ·∂ⱼuᵢ·∂ᵢuⱼ.
        let laplacian: f64 = (0..3)
            .map(|axis| {
                derivatives(0.01, |s| {
                    let [x, y, z, _] = shifted(at, axis, s);
                    [flow.pressure(x, y, z)]
                })
                .1[0]
            })
            .sum();
        let source: f64 = (0..3)
            .flat_map(|i| (0..3).map(move |j| (i, j)))
            .map(|(i, j)| gradient[j][i] * gradient[i][j])
            .sum();
        assert_relative_eq!(laplacian, -density * source, epsilon = 1.0e-4);
    }
}

#[test]
fn taylor_green_3d_metrics_equal_averages_over_its_period() {
    let (length, density) = (1.3, 2.0);
    let flow = taylor_green_3d(length, 1.7, 0.01, density);
    let [x0, x1, ..] = flow.domain_bounds();
    // Uniform samples integrate these low-order trigonometric polynomials exactly.
    let n = 6;
    let step = (x1 - x0) / f64::from(n);
    let (mut kinetic, mut vorticity_squared) = (0.0, 0.0);
    for index in 0..n * n * n {
        let at = [index % n, index / n % n, index / (n * n)].map(|i| x0 + step * f64::from(i));
        let velocity = |axis: usize, s: f64| {
            let mut at = at;
            at[axis] += s;
            let u = flow.velocity(at[0], at[1], at[2]);
            [u[0], u[1], u[2]]
        };
        let u = velocity(0, 0.0);
        let [dx, dy, dz] = [0, 1, 2].map(|axis| derivatives(0.01, |s| velocity(axis, s)).0);
        let curl = [dy[2] - dz[1], dz[0] - dx[2], dx[1] - dy[0]];
        kinetic += 0.5 * density * u.iter().map(|c| c * c).sum::<f64>();
        vorticity_squared += curl.iter().map(|c| c * c).sum::<f64>();
    }
    let samples = f64::from(n * n * n);
    assert_relative_eq!(
        flow.kinetic_energy().into_base(),
        kinetic / samples * length.powi(3),
        epsilon = 1.0e-12
    );
    assert_relative_eq!(
        flow.enstrophy().into_base(),
        vorticity_squared / samples,
        epsilon = 1.0e-5
    );

    // dE/dt = −ρν·L³·⟨|ω|²⟩ (energy equation) fixes the initial decay.
    let dissipation = density * 0.01 * length.powi(3) * flow.enstrophy().into_base();
    let slope = derivatives(1.0e-3, |t| {
        [flow.viscous_decay_energy(Time::from_base(t)).into_base()]
    })
    .0[0];
    assert_relative_eq!(slope, -dissipation, epsilon = 1.0e-9);
}

#[test]
fn ethier_steinman_solves_navier_stokes() {
    let (length, density, nu) = (1.3, 2.1, 0.07);
    let flow = EthierSteinmanFlow::<f64>::benchmark(
        Length::from_base(length),
        Velocity::from_base(1.7),
        KinematicViscosity::from_base(nu),
        MassDensity::from_base(density),
    );
    let setup = Setup {
        density,
        viscosity: density * nu,
        space_step: 0.01,
        time_step: 0.01,
    };
    assert_solves(
        &flow,
        setup,
        &[
            [0.31, -0.27, 0.44, 0.0],
            [-1.1, 0.9, 0.2, 0.6],
            [0.7, 1.2, -1.25, 3.0],
        ],
    );

    // Published form (L = U = ρ = ν = 1, a = π/4, d = π/2) at (0.1, 0.2, 0.3),
    // t = 0, evaluated to 16 digits with SymPy.
    let unit = EthierSteinmanFlow::<f64>::benchmark(
        Length::from_base(1.0),
        Velocity::from_base(1.0),
        KinematicViscosity::from_base(1.0),
        MassDensity::from_base(1.0),
    );
    let u = unit.evaluate(0.1, 0.2, 0.3, 0.0);
    let expected = [
        -1.417_768_195_697_101,
        -1.038_997_318_844_722,
        -1.229_447_090_975_046,
    ];
    for (i, value) in expected.into_iter().enumerate() {
        assert_relative_eq!(u[i], value, epsilon = 1.0e-14);
    }
    assert_relative_eq!(
        unit.pressure(0.1, 0.2, 0.3, 0.0),
        -2.300_561_117_401_869,
        epsilon = 1.0e-14
    );
}

#[test]
fn manufactured_taylor_green_solves_navier_stokes() {
    let nu = 0.05;
    let flow = TaylorGreenManufactured::<f64>::new(nu);
    let setup = Setup {
        density: 1.0,
        viscosity: nu,
        space_step: 0.005,
        time_step: 0.01,
    };
    for at in [
        [0.21, 0.37, 0.0, 0.0],
        [0.8, 0.15, 0.0, 0.3],
        [1.4, 0.65, 0.0, 1.0],
    ] {
        let velocity = |[x, y, _, t]: Point| {
            let u = flow.velocity(x, y, t);
            [u[0], u[1], 0.0]
        };
        assert_momentum_and_continuity(
            "manufactured Taylor-Green",
            velocity,
            |[x, y, _, t]| flow.pressure(x, y, t),
            setup,
            at,
        );

        let dv_dx = derivatives(setup.space_step, |s| velocity(shifted(at, 0, s))).0[1];
        let du_dy = derivatives(setup.space_step, |s| velocity(shifted(at, 1, s))).0[0];
        assert_relative_eq!(
            flow.vorticity(at[0], at[1], at[3]),
            dv_dx - du_dy,
            epsilon = 1.0e-6
        );
    }
}

#[test]
fn kovasznay_solves_navier_stokes() {
    let reynolds = 40.0;
    let flow = KovasznayFlow::<f64>::new(reynolds);
    let setup = Setup {
        density: 1.0,
        viscosity: 1.0 / reynolds,
        space_step: 0.002,
        time_step: 1.0,
    };
    for at in [
        [0.0, 0.2, 0.0, 0.0],
        [0.5, -0.35, 0.0, 0.0],
        [1.0, 0.8, 0.0, 0.0],
    ] {
        assert_momentum_and_continuity(
            "Kovasznay",
            |[x, y, ..]| {
                let u = flow.velocity(x, y);
                [u[0], u[1], 0.0]
            },
            |[x, ..]| flow.pressure(x),
            setup,
            at,
        );
    }
}

const SPHERE_RADIUS: f64 = 0.02;
const SPHERE_SPEED: f64 = 0.3;
const SPHERE_VISCOSITY: f64 = 1.5;

fn sphere() -> StokesFlow<f64> {
    StokesFlow::create(
        Length::from_base(SPHERE_RADIUS),
        Velocity::from_base(SPHERE_SPEED),
        DynamicViscosity::from_base(SPHERE_VISCOSITY),
        MassDensity::from_base(1000.0),
    )
}

/// Unit vector with polar angle `theta` from the +x free stream.
fn direction(theta: f64, phi: f64) -> [f64; 3] {
    [
        theta.cos(),
        theta.sin() * phi.cos(),
        theta.sin() * phi.sin(),
    ]
}

#[test]
fn stokes_sphere_solves_the_stokes_equations_with_no_slip() {
    let flow = sphere();
    let a = SPHERE_RADIUS;
    let setup = Setup {
        density: 0.0,
        viscosity: SPHERE_VISCOSITY,
        space_step: 5.0e-3 * a,
        time_step: 1.0,
    };
    assert_solves(
        &flow,
        setup,
        &[
            [2.0 * a, a, 0.5 * a, 0.0],
            [-1.2 * a, 0.3 * a, -0.7 * a, 0.0],
            [0.1 * a, -1.5 * a, 0.9 * a, 0.0],
        ],
    );

    for i in 0..=6 {
        let n = direction(f64::from(i) * PI / 6.0, 0.7 + f64::from(i));
        let surface = flow.evaluate(a * n[0], a * n[1], a * n[2], 0.0);
        // Far field: the leading correction is the Stokeslet, 3a/(4r)·U(1 + cos²θ).
        let r = 1.0e6 * a;
        let far = flow.evaluate(r * n[0], r * n[1], r * n[2], 0.0);
        for (c, stream) in [SPHERE_SPEED, 0.0, 0.0].into_iter().enumerate() {
            assert_relative_eq!(surface[c], 0.0, epsilon = 1.0e-14);
            assert_relative_eq!(far[c], stream, epsilon = 2.0e-6 * SPHERE_SPEED);
        }
    }
}

#[test]
fn stokes_sphere_traction_integrates_to_the_drag_law() {
    let flow = sphere();
    let a = SPHERE_RADIUS;
    // On a no-slip surface ∇u = n ⊗ ∂u/∂n and ∂(u·n)/∂n = 0, so the traction is
    // −p·n + μ·∂u/∂n. For this flow it is the uniform vector 3μU/(2a)·e_x
    // (Batchelor, An Introduction to Fluid Dynamics, §4.9).
    let uniform = 1.5 * SPHERE_VISCOSITY * SPHERE_SPEED / a;
    let h = 1.0e-3 * a;
    let traction = |n: [f64; 3]| -> [f64; 3] {
        let sample = |k: f64| {
            let r = a + k * h;
            flow.evaluate(r * n[0], r * n[1], r * n[2], 0.0)
        };
        // One-sided fourth-order difference; the sphere surface velocity is zero.
        let [u1, u2, u3, u4] = [1.0, 2.0, 3.0, 4.0].map(sample);
        let surface = a * (1.0 + 1.0e-15);
        let p = flow.pressure(surface * n[0], surface * n[1], surface * n[2], 0.0);
        std::array::from_fn(|i| {
            let du_dn = (48.0 * u1[i] - 36.0 * u2[i] + 16.0 * u3[i] - 3.0 * u4[i]) / (12.0 * h);
            -p * n[i] + SPHERE_VISCOSITY * du_dn
        })
    };

    let (polar, azimuthal) = (16, 12);
    let mut force = [0.0; 3];
    for j in 0..azimuthal {
        let phi = 2.0 * PI * f64::from(j) / f64::from(azimuthal);
        for i in 0..polar {
            // Equal-area midpoints in cosθ.
            let cos_theta = -1.0 + (2.0 * f64::from(i) + 1.0) / f64::from(polar);
            let stress = traction(direction(cos_theta.acos(), phi));
            for (c, expected) in [uniform, 0.0, 0.0].into_iter().enumerate() {
                assert_relative_eq!(stress[c], expected, epsilon = 1.0e-6 * uniform);
                force[c] += stress[c] * 4.0 * PI * a * a / f64::from(polar * azimuthal);
            }
        }
    }

    let drag = 6.0 * PI * SPHERE_VISCOSITY * a * SPHERE_SPEED;
    assert_relative_eq!(flow.drag_force().into_base(), drag, epsilon = 1.0e-14);
    assert_relative_eq!(force[0], drag, epsilon = 1.0e-6 * drag);
    assert!(force[1].hypot(force[2]) < 1.0e-6 * drag);
}

#[test]
fn stokes_sphere_velocity_matches_its_stream_function() {
    let flow = sphere();
    for (r, theta, phi) in [(1.1, 0.4, 0.0), (2.0, 1.3, 2.0), (5.0, 2.6, -1.0)] {
        let r = r * SPHERE_RADIUS;
        let n = direction(theta, phi);
        let u = flow.evaluate(r * n[0], r * n[1], r * n[2], 0.0);
        let radial = (0..3).map(|i| u[i] * n[i]).sum::<f64>();
        // u_r = ∂ψ/∂θ / (r²·sinθ)
        let dpsi = derivatives(1.0e-3, |s| {
            [flow
                .stream_function(Length::from_base(r), Angle::from_base(theta + s))
                .into_base()]
        })
        .0[0];
        assert_relative_eq!(radial, dpsi / (r * r * theta.sin()), epsilon = 1.0e-10);
    }
}

#[test]
fn stokes_drag_coefficient_follows_24_over_re_at_vanishing_re() {
    // Re = ρ·U·2a/μ = 1e-4, below the former cut-off at 0.01.
    let flow = StokesFlow::create(
        Length::from_base(1.0e-3),
        Velocity::from_base(5.0e-5),
        DynamicViscosity::from_base(1.0),
        MassDensity::from_base(1000.0),
    );
    let (area, dynamic_pressure) = (PI * 1.0e-6, 0.5 * 1000.0 * 5.0e-5 * 5.0e-5);
    let from_drag = flow.drag_force().into_base() / (dynamic_pressure * area);
    assert_relative_eq!(from_drag, 240_000.0, epsilon = 1.0e-6);
    assert_relative_eq!(
        flow.drag_coefficient().into_base(),
        from_drag,
        epsilon = 1.0e-6
    );
}

const CHANNEL_HALF_WIDTH: f64 = 1.0e-3;
const CHANNEL_GRADIENT: f64 = 1.0e4;

fn power_law(index: f64) -> PowerLawPoiseuille<f64> {
    PowerLawPoiseuille::new(
        PowerLawConsistency::new(3.5e-3),
        Dimensionless::from_base(index),
        Length::from_base(CHANNEL_HALF_WIDTH),
        PressureGradient::from_base(CHANNEL_GRADIENT),
        Length::from_base(0.1),
    )
}

fn casson() -> CassonPoiseuille<f64> {
    CassonPoiseuille::new(
        CassonBlood::new(
            MassDensity::from_base(1060.0),
            Pressure::from_base(0.5),
            DynamicViscosity::from_base(3.45e-3),
            Dimensionless::from_base(0.45),
        ),
        Length::from_base(CHANNEL_HALF_WIDTH),
        PressureGradient::from_base(CHANNEL_GRADIENT),
        Length::from_base(0.1),
    )
}

/// Assert `d/dy τ(du/dy) = dp/dx` for a generalised Newtonian channel flow.
fn assert_channel_momentum<S, M>(flow: &S, model: &M)
where
    S: AnalyticalSolution<f64>,
    M: RheologicalModel<f64>,
{
    let step = 1.0e-2 * CHANNEL_HALF_WIDTH;
    let stress = |y: f64| {
        let shear = derivatives(step, |s| [flow.evaluate(0.0, y + s, 0.0, 0.0)[0]]).0[0];
        model
            .shear_stress(ReciprocalTime::from_base(shear))
            .into_base()
    };
    for y in [-0.8, -0.35, 0.3, 0.55, 0.9].map(|s| s * CHANNEL_HALF_WIDTH) {
        let divergence = derivatives(step, |s| [stress(y + s)]).0[0];
        let gradient = derivatives(step, |s| [flow.pressure(s, y, 0.0, 0.0)]).0[0];
        assert_relative_eq!(divergence, gradient, epsilon = 1.0e-4 * CHANNEL_GRADIENT);
    }
}

#[test]
fn non_newtonian_channels_balance_their_pressure_gradient() {
    for index in [0.5, 0.7, 1.0, 1.5] {
        let flow = power_law(index);
        assert_channel_momentum(&flow, &flow.model);
    }
    let flow = casson();
    assert_channel_momentum(&flow, &flow.model);
}

#[test]
fn flow_rates_equal_the_integral_of_the_velocity_profile() {
    for index in [0.5, 0.7, 1.0, 1.5] {
        let flow = power_law(index);
        let integral = 2.0
            * simpson(0.0, CHANNEL_HALF_WIDTH, 2000, |y| {
                flow.evaluate(0.0, y, 0.0, 0.0)[0]
            });
        assert_relative_eq!(
            flow.flow_rate_per_depth().into_base(),
            integral,
            epsilon = 1.0e-8 * integral
        );
    }
    // Newtonian plane Poiseuille: Q' = 2G·H³/(3μ).
    assert_relative_eq!(
        power_law(1.0).flow_rate_per_depth().into_base(),
        2.0 * CHANNEL_GRADIENT * CHANNEL_HALF_WIDTH.powi(3) / (3.0 * 3.5e-3),
        epsilon = 1.0e-15
    );

    let flow = casson();
    let integral = 2.0
        * simpson(0.0, CHANNEL_HALF_WIDTH, 500, |y| {
            flow.evaluate(0.0, y, 0.0, 0.0)[0]
        });
    assert_relative_eq!(
        flow.flow_rate_per_depth().into_base(),
        integral,
        epsilon = 1.0e-5 * integral
    );

    let plates = poiseuille(100.0, PoiseuilleGeometry::Plates);
    let PoiseuilleFlowRate::PerWidth(per_width) = plates.flow_rate() else {
        panic!("plates report flow per unit width");
    };
    assert_relative_eq!(
        per_width.into_base(),
        simpson(-0.01, 0.01, 2, |y| plates.evaluate(0.0, y, 0.0, 0.0)[0]),
        epsilon = 1.0e-14
    );

    let pipe = poiseuille(100.0, PoiseuilleGeometry::Pipe);
    let PoiseuilleFlowRate::Volumetric(volumetric) = pipe.flow_rate() else {
        panic!("a pipe reports volumetric flow");
    };
    assert_relative_eq!(
        volumetric.into_base(),
        simpson(0.0, 0.01, 2, |r| 2.0
            * PI
            * r
            * pipe.evaluate(0.0, 0.0, r, 0.0)[0]),
        epsilon = 1.0e-14
    );
}
