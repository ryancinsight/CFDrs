//! Order, conservation, monotonicity and stability of the transport kernel.
//!
//! The reference values are closed forms: a manufactured solution, a translated pulse
//! and quadratic polynomials.

use super::{
    Axis, CellAxis, Closure, Coefficients, FaceVelocity, GlobalStep, Grid, LocalStep,
    NodalVelocity, ScalarTransport, SubSteps, UniformAxis, admissible_diffusivity, check_edge,
    everywhere, largest, largest_velocity, within,
};
use eunomia::assert_relative_eq;
use leto::geometry::Vector2;

/// Coefficients that do not depend on the field.
struct Given {
    diffusivity: Vec<f64>,
    source: Vec<f64>,
    sink: Vec<f64>,
}

impl Given {
    fn without_sources(diffusivity: Vec<f64>) -> Self {
        let zero = vec![0.0; diffusivity.len()];
        Self {
            diffusivity,
            source: zero.clone(),
            sink: zero,
        }
    }
}

impl Closure<f64, 1> for Given {
    fn evaluate(&mut self, j: usize, _: [&[f64]; 1], [row]: &mut [Coefficients<f64>; 1]) {
        let nodes = j * row.sink.len()..(j + 1) * row.sink.len();
        row.diffusivity
            .copy_from_slice(&self.diffusivity[nodes.clone()]);
        row.source.copy_from_slice(&self.source[nodes.clone()]);
        row.sink.copy_from_slice(&self.sink[nodes]);
    }

    fn limiting_diffusivity(&mut self, j: usize, _: [&[f64]; 1], row: &mut Coefficients<f64>) {
        let nx = row.diffusivity.len();
        row.diffusivity
            .copy_from_slice(&self.diffusivity[j * nx..][..nx]);
    }
}

/// Velocity at the faces from closures of the face index.
struct FaceField<U, V>(U, V);

impl<U: Fn(usize, usize) -> f64, V: Fn(usize, usize) -> f64> FaceVelocity<f64> for FaceField<U, V> {
    fn along_x(&self, j: usize, faces: &mut [f64]) {
        for (i, face) in faces.iter_mut().enumerate() {
            *face = (self.0)(i, j);
        }
    }
    fn along_y(&self, j: usize, faces: &mut [f64]) {
        for (i, face) in faces.iter_mut().enumerate() {
            *face = (self.1)(i + 1, j);
        }
    }
}

/// Deterministic values in `[0, 1)` backed by `tyche_core::Counter<UserDomain<2>, SplitMix64>`.
struct Noise(u64);

impl Noise {
    fn next(&mut self) -> f64 {
        let word = tyche_core::Counter::<tyche_core::UserDomain<2>, tyche_core::SplitMix64>::word(
            tyche_core::Seed::new(0x5CA1_A701),
            self.0,
            0,
        );
        self.0 = self.0.wrapping_add(1);
        (word >> 11) as f64 / (1_u64 << 53) as f64
    }
}

/// Node coordinates of an axis, from its distances.
fn coordinates(axis: &impl Axis<f64>) -> Vec<f64> {
    let mut x = vec![0.0];
    for i in 0..axis.nodes() - 1 {
        x.push(x[i] + 1.0 / axis.face(i).inverse_distance);
    }
    x
}

fn stretched_face(cells: usize) -> impl Fn(usize) -> f64 {
    move |j| {
        let eta = j as f64 / cells as f64;
        eta - 0.5 * (std::f64::consts::TAU * eta).sin() / std::f64::consts::TAU
    }
}

/// Largest error of the steady solution of `U·∇φ = ∇·(Γ∇φ) + s − pφ` with the
/// manufactured solution `φ = exp(x + y/2)`, `Γ = 0.3 (1 + x) (1 + y²)` and the
/// solenoidal velocity of the stream function `ψ = (1 + x) y (1 + y/2)`.
fn manufactured_error<X: Axis<f64>, Y: Axis<f64>>(grid: &Grid<X, Y>) -> f64 {
    let (x, y) = (coordinates(&grid.x), coordinates(&grid.y));
    let (nx, ny) = (x.len(), y.len());
    let exact = |x: f64, y: f64| (x + 0.5 * y).exp();
    let gamma = |x: f64, y: f64| 0.3 * (1.0 + x) * (1.0 + y * y);
    let velocity = |x: f64, y: f64| ((1.0 + x) * (1.0 + y), -y * (1.0 + 0.5 * y));
    let sink = 6.0;
    let source = |x: f64, y: f64| {
        let phi = exact(x, y);
        let (u, v) = velocity(x, y);
        let advection = (u + 0.5 * v) * phi;
        let (gamma_x, gamma_y) = (0.3 * (1.0 + y * y), 0.3 * (1.0 + x) * 2.0 * y);
        let diffusion = (gamma(x, y) * 1.25 + gamma_x + 0.5 * gamma_y) * phi;
        advection - diffusion + sink * phi
    };
    let node = |k: usize| (x[k % nx], y[k / nx]);
    let sample = |f: &dyn Fn(f64, f64) -> f64| -> Vec<f64> {
        (0..nx * ny).map(|k| f(node(k).0, node(k).1)).collect()
    };
    let solution = sample(&exact);
    let mut closure = Given {
        diffusivity: sample(&gamma),
        source: sample(&source),
        sink: vec![sink; nx * ny],
    };
    let face = |c: &[f64], axis_weight: f64, i: usize| c[i] + axis_weight * (c[i + 1] - c[i]);
    let flow = FaceField(
        |i, j| velocity(face(&x, grid.x.face(i).weight, i), y[j]).0,
        |i, j| velocity(x[i], face(&y, grid.y.face(j).weight, j)).1,
    );

    let mut field = solution.clone();
    for (k, value) in field.iter_mut().enumerate() {
        let (i, j) = (k % nx, k / nx);
        if i > 0 && i + 1 < nx && j > 0 && j + 1 < ny {
            *value = 1.0;
        }
    }
    let mut transport = ScalarTransport::<_, 1>::new(nx);
    for _ in 0..200_000 {
        let change = transport
            .advance(
                &mut [&mut field],
                grid,
                &flow,
                &LocalStep,
                [f64::MIN],
                &mut closure,
            )
            .expect("finite fields");
        if change < 1e-12 {
            break;
        }
    }
    field
        .iter()
        .zip(&solution)
        .fold(0.0, |m: f64, (a, b)| m.max((a - b).abs()))
}

/// The error of the steady manufactured solution falls with the square of the spacing,
/// on equidistant nodes and on stretched cells with a height ratio of three.
#[test]
fn steady_manufactured_solution_converges_with_second_order() {
    let uniform = [8, 16, 32].map(|n: usize| {
        let axis = || UniformAxis::try_new(n + 1, 1.0 / n as f64).expect("valid axis");
        manufactured_error(&Grid {
            x: axis(),
            y: axis(),
        })
    });
    let stretched = [8, 16, 32].map(|n: usize| {
        manufactured_error(&Grid {
            x: CellAxis::try_new(n, |i| i as f64 / n as f64).expect("valid axis"),
            y: CellAxis::try_new(n, stretched_face(n)).expect("valid axis"),
        })
    });
    for errors in [uniform, stretched] {
        let order = (errors[1] / errors[2]).log2();
        assert!(order > 1.75, "order {order} from {errors:?}");
        assert!(errors[2] < 1e-3, "{errors:?}");
    }
}

/// `∫φ` is constant in a closed box and in a periodic one, with a solenoidal flow and a
/// diffusivity that varies by a factor of ten.
#[test]
fn transport_conserves_the_integral() {
    use std::f64::consts::TAU;
    let n = 24;
    let h = 1.0 / n as f64;
    // Two layers of images on each side give a periodic face the same stencil on both
    // ends of the box.
    let halo = 2;
    let nodes = n + 2 * halo;
    let axis = || UniformAxis::try_new(nodes, h).expect("valid axis");
    let grid = Grid {
        x: axis(),
        y: axis(),
    };
    let corner = |i: usize| (i as f64 - halo as f64 + 1.0) * h;
    let cell = |k: usize| {
        let centre = |i: usize| (i as f64 - halo as f64 + 0.5) * h;
        (centre(k % nodes), centre(k / nodes))
    };
    // Stream function at the corners. Without the mean flow, ψ = 0 on the box.
    for (mean, periodic) in [(0.0, false), (0.7, true)] {
        let psi = |i: usize, j: usize| {
            let (x, y) = (corner(i), corner(j));
            mean * (y - 0.4 * x) + 0.3 * (TAU * x).sin() * (TAU * y).sin()
        };
        let flow = FaceField(
            |i: usize, j: usize| (psi(i, j) - psi(i, j - 1)) / h,
            |i: usize, j: usize| -(psi(i, j) - psi(i - 1, j)) / h,
        );
        let field = |f: &dyn Fn(f64, f64) -> f64| -> Vec<f64> {
            (0..nodes * nodes)
                .map(|k| f(cell(k).0, cell(k).1))
                .collect()
        };
        let mut closure = Given::without_sources(field(&|x, y| {
            0.01 * (1.1 + (TAU * x).cos() * (TAU * y).cos())
        }));
        let mut phi = field(&|x, y| {
            if (x.rem_euclid(1.0) - 0.4).hypot(y.rem_euclid(1.0) - 0.6) < 0.2 {
                1.0
            } else {
                0.1
            }
        });
        let fill_images = |phi: &mut [f64]| {
            for k in 0..nodes * nodes {
                let image = |i: usize| {
                    if periodic {
                        (i + n - halo) % n + halo
                    } else {
                        i.clamp(halo, halo + n - 1)
                    }
                };
                phi[k] = phi[image(k / nodes) * nodes + image(k % nodes)];
            }
        };
        let integral = |phi: &[f64]| -> f64 {
            (halo..halo + n)
                .flat_map(|j| (halo..halo + n).map(move |i| j * nodes + i))
                .map(|k| phi[k] * h * h)
                .sum()
        };
        let mut transport = ScalarTransport::<_, 1>::new(nodes);
        fill_images(&mut phi);
        let (start, initial) = (integral(&phi), phi.clone());
        let rate = transport.largest_rate([&phi], &grid, &flow, &mut closure);
        let step = GlobalStep(1.0 / rate);
        for _ in 0..200 {
            transport
                .advance(
                    &mut [&mut phi],
                    &grid,
                    &flow,
                    &step,
                    [f64::MIN],
                    &mut closure,
                )
                .expect("finite fields");
            fill_images(&mut phi);
        }
        assert_relative_eq!(integral(&phi) / start, 1.0, epsilon = 1e-13);
        let moved: f64 = phi.iter().zip(&initial).map(|(a, b)| (a - b).abs()).sum();
        assert!(moved > 10.0, "the field did not change: {moved}");
    }
}

/// With the largest stable step, random data stay between their extremes for any
/// velocity, also one that is not solenoidal, and sources and sinks keep them positive.
#[test]
fn transport_is_monotone_at_the_stability_limit() {
    let mut noise = Noise(7);
    let (nx, ny) = (13, 11);
    let grid = Grid {
        x: UniformAxis::try_new(nx, 0.3).expect("valid axis"),
        y: CellAxis::try_new(ny - 2, |j| stretched_face(ny - 2)(j)).expect("valid axis"),
    };
    let mut transport = ScalarTransport::<_, 1>::new(nx);
    for case in 0..200 {
        let mut random =
            |scale: f64| -> Vec<f64> { (0..nx * ny).map(|_| scale * noise.next()).collect() };
        let mut phi = random(1.0);
        if case % 2 == 0 {
            for value in &mut phi {
                *value = value.round();
            }
        }
        let diffusivity = random(if case % 3 == 0 { 0.0 } else { 0.02 });
        let (u, v) = (random(2.0), random(2.0));
        let (sources, sinks) = (random(5.0), random(1e6));
        let flow = FaceField(|i, j| u[j * nx + i] - 1.0, |i, j| v[j * nx + i] - 1.0);
        let mut plain = Given::without_sources(diffusivity.clone());
        let rate = transport.largest_rate([&phi], &grid, &flow, &mut plain);
        let step = GlobalStep(1.0 / rate);

        let mut moved = phi.clone();
        transport
            .advance(
                &mut [&mut moved],
                &grid,
                &flow,
                &step,
                [f64::MIN],
                &mut plain,
            )
            .expect("finite fields");
        for j in 1..ny - 1 {
            for i in 1..nx - 1 {
                // The stencil of the limiter reaches two nodes.
                let mut range = [f64::MAX, f64::MIN];
                for (di, dj) in [(0, 0), (1, 0), (2, 0), (0, 1), (0, 2)] {
                    for (p, q) in [(i + di, j + dj), (i.max(di) - di, j.max(dj) - dj)] {
                        if p < nx && q < ny {
                            let value = phi[q * nx + p];
                            range = [range[0].min(value), range[1].max(value)];
                        }
                    }
                }
                let value = moved[j * nx + i];
                assert!(
                    value >= range[0] - 1e-14 && value <= range[1] + 1e-14,
                    "case {case}, node ({i}, {j}): {value} outside {range:?}"
                );
            }
        }

        let mut closure = Given {
            diffusivity,
            source: sources,
            sink: sinks,
        };
        transport
            .advance(
                &mut [&mut phi],
                &grid,
                &flow,
                &step,
                [f64::MIN],
                &mut closure,
            )
            .expect("finite fields");
        assert!(phi.iter().all(|&value| value >= 0.0), "case {case}");
    }
}

/// A pulse in a uniform flow moves by `U t`. The models used to leave it in place.
#[test]
fn a_pulse_moves_with_the_flow() {
    let (nx, ny, h) = (101, 5, 0.01);
    let pulse = |centre: f64| -> Vec<f64> {
        (0..nx * ny)
            .map(|k| 1e-3 + 1e-2 * (-(((k % nx) as f64 * h - centre) / 0.08).powi(2)).exp())
            .collect()
    };
    let axis = |nodes| UniformAxis::try_new(nodes, h).expect("valid axis");
    let grid = Grid {
        x: axis(nx),
        y: axis(ny),
    };
    let velocity = vec![Vector2::new(1.0, 0.0); nx * ny];
    let flow = NodalVelocity::new(&velocity, nx);
    let mut closure = Given::without_sources(vec![0.0; nx * ny]);
    let mut transport = ScalarTransport::<_, 1>::new(nx);
    let mut phi = pulse(0.3);
    for _ in 0..200 {
        // A Courant number of 0.2.
        transport
            .advance(
                &mut [&mut phi],
                &grid,
                &flow,
                &GlobalStep(2e-3),
                [0.0],
                &mut closure,
            )
            .expect("finite fields");
    }
    let (exact, start) = (pulse(0.7), pulse(0.3));
    // The edge rows keep their values.
    let distance =
        |a: &[f64], b: &[f64]| -> f64 { (2 * nx..3 * nx).map(|k| (a[k] - b[k]).abs()).sum() };
    let error = distance(&phi, &exact) / distance(&start, &exact);
    assert!(error < 0.08, "relative L1 error {error}");
}

/// The derivative on stretched cells is exact for a quadratic, and the face weights
/// interpolate a linear function.
#[test]
fn stretched_axis_is_second_order() {
    let axis = CellAxis::try_new(9, stretched_face(9)).expect("valid axis");
    let y = coordinates(&axis);
    let face = stretched_face(9);
    assert_eq!(axis.nodes(), 11);
    assert_relative_eq!(y[10], 1.0, epsilon = 1e-15);
    let f = |y: f64| 2.0 - 3.0 * y + 5.0 * y * y;
    for i in 1..10 {
        assert_relative_eq!(y[i], 0.5 * (face(i - 1) + face(i)), epsilon = 1e-15);
        assert_relative_eq!(
            1.0 / axis.inverse_width(i),
            face(i) - face(i - 1),
            epsilon = 1e-15
        );
        let slope = axis.derivative(i, [f(y[i - 1]), f(y[i]), f(y[i + 1])]);
        assert_relative_eq!(slope, -3.0 + 10.0 * y[i], epsilon = 1e-12);
    }
    for i in 0..10 {
        let at_face = y[i] + axis.face(i).weight * (y[i + 1] - y[i]);
        assert_relative_eq!(at_face, face(i), epsilon = 1e-15);
    }
}

/// Sub-steps cover the interval, respect the limit when it changes, and refuse an
/// interval that cannot be covered.
#[test]
fn sub_steps_respect_the_stability_limit() {
    let field = [1.0; 3];
    let mut steps = SubSteps::try_new(1.0, [0.0; 2]).expect("valid interval");
    let (mut time, mut count, mut rate) = (0.0, 0, 3.5);
    while !steps.is_done() {
        let GlobalStep(step) = steps
            .next([&field], |step| step * rate * 1.2 <= 1.0, || rate)
            .expect("finite rate");
        assert!(step * rate <= 1.0 + 1e-15);
        time += step;
        count += 1;
        rate *= 1.3;
    }
    assert_relative_eq!(time, 1.0, epsilon = 1e-15);
    assert!(count > 4);

    let GlobalStep(step) = SubSteps::try_new(0.1, [0.0; 2])
        .and_then(|mut steps| steps.next([&field], |step| step * 2.0 <= 1.0, || unreachable!()))
        .expect("finite rate");
    assert_relative_eq!(step, 0.1, epsilon = 1e-17);

    for interval in [-1.0, f64::NAN, f64::INFINITY] {
        assert!(SubSteps::try_new(interval, [0.0; 2]).is_err());
    }
    for fastest in [[f64::NAN, 0.0], [0.0, f64::INFINITY]] {
        assert!(SubSteps::try_new(1.0, fastest).is_err());
    }
    for rate in [f64::NAN, f64::INFINITY, 1e7] {
        let mut steps = SubSteps::try_new(1.0, [0.0; 2]).expect("valid interval");
        assert!(
            steps
                .next([&field], |step| step * rate <= 1.0, || rate)
                .is_err(),
            "rate {rate}"
        );
    }
}

/// The admission test accepts no step beyond the stability limit, accepts one within a
/// quarter of it, and rejects fields that are not finite.
#[test]
fn admitted_steps_are_stable() {
    let (nx, ny) = (9, 7);
    let mut noise = Noise(3);
    let mut random =
        |scale: f64| -> Vec<f64> { (0..nx * ny).map(|_| scale * (noise.next() - 0.3)).collect() };
    let (u, v, gamma) = (random(2.0), random(3.0), random(0.1));
    let mut velocity: Vec<_> = u
        .iter()
        .zip(&v)
        .map(|(&u, &v)| Vector2::new(u, v))
        .collect();
    let mut closure = Given::without_sources(gamma.iter().map(|g| g.abs()).collect());
    let grid = Grid {
        x: UniformAxis::try_new(nx, 0.1).expect("valid axis"),
        y: UniformAxis::try_new(ny, 0.2).expect("valid axis"),
    };
    let field = vec![1.0; nx * ny];
    let rate = |velocity: &[Vector2<f64>], closure: &mut Given| {
        let flow = NodalVelocity::new(velocity, nx);
        ScalarTransport::new(nx).largest_rate([&field], &grid, &flow, closure)
    };
    let admits = |velocity: &[Vector2<f64>], closure: &Given, dt: f64| {
        let limit = admissible_diffusivity(&grid, largest_velocity(velocity), dt);
        everywhere([&closure.diffusivity], |[gamma]| gamma <= limit)
    };
    let largest_rate = rate(&velocity, &mut closure);
    assert!(admits(&velocity, &closure, 0.25 / largest_rate));
    assert!(!admits(&velocity, &closure, 1.0 / largest_rate));

    velocity[3 * nx + 4] = Vector2::new(f64::NAN, 0.0);
    assert!(rate(&velocity, &mut closure).is_nan());
    assert!(!admits(&velocity, &closure, 0.0));
    velocity[3 * nx + 4] = Vector2::zeros();
    for value in [f64::NAN, f64::INFINITY] {
        closure.diffusivity[2 * nx + 1] = value;
        assert!(!rate(&velocity, &mut closure).is_finite());
        assert!(!admits(&velocity, &closure, 1e-9));
    }
}

/// The blocks and lanes of the reductions leave out no item.
#[test]
fn reductions_visit_every_item() {
    for count in [1, 3, 4, 7, 255, 256, 257, 600] {
        for position in 0..count {
            let mut items = vec![-1.0; count];
            items[position] = 2.0;
            assert_eq!(
                largest(&items, |&item| [item, -item]),
                [2.0, if count > 1 { 1.0 } else { 0.0 }]
            );
            assert!(!everywhere([&items], |[item]| item < 0.0));
            items[position] = f64::NAN;
            assert!(!largest(&items, |&item| [item])[0].is_finite());
        }
        assert!(everywhere([&vec![-1.0; count]], |[item]| item < 0.0));
    }
}

/// Coefficients of a tensor diffusivity that does not depend on the field.
struct GivenTensor {
    /// `Γ_xx`, `Γ_xy` and `Γ_yy`
    diffusivity: [Vec<f64>; 3],
    source: Vec<f64>,
    sink: f64,
}

impl Closure<f64, 1> for GivenTensor {
    const TENSOR: bool = true;

    fn evaluate(&mut self, j: usize, fields: [&[f64]; 1], [row]: &mut [Coefficients<f64>; 1]) {
        self.limiting_diffusivity(j, fields, row);
        let nx = row.source.len();
        row.source.copy_from_slice(&self.source[j * nx..][..nx]);
        row.sink.fill(self.sink);
    }

    fn limiting_diffusivity(&mut self, j: usize, _: [&[f64]; 1], row: &mut Coefficients<f64>) {
        let nodes = j * row.sink.len()..(j + 1) * row.sink.len();
        let [xx, xy, yy] = &self.diffusivity;
        row.diffusivity.copy_from_slice(&xx[nodes.clone()]);
        row.diffusivity_cross.copy_from_slice(&xy[nodes.clone()]);
        row.diffusivity_across.copy_from_slice(&yy[nodes]);
    }
}

/// Steady `0 = ∇·(D ∇φ) + s − pφ` with `φ = exp(x + y/2)` and
/// `D = [[1 + x, 0.6], [0.6, 1 + y]]`, for which `∇·(D∇φ) = [(1 + x) + 0.6 + (1 + y)/4 +
/// 3/2] φ`. Without the off-diagonal terms the error does not fall with the spacing.
#[test]
fn tensor_diffusion_converges_with_second_order() {
    let errors = [8, 16, 32].map(|n: usize| {
        let nodes = n + 1;
        let h = 1.0 / n as f64;
        let sample = |f: &dyn Fn(f64, f64) -> f64| -> Vec<f64> {
            (0..nodes * nodes)
                .map(|k| f((k % nodes) as f64 * h, (k / nodes) as f64 * h))
                .collect()
        };
        let exact = |x: f64, y: f64| (x + 0.5 * y).exp();
        let sink = 10.0;
        let divergence = |x: f64, y: f64| (1.0 + x) + 0.6 + 0.25 * (1.0 + y) + 1.0 + 0.5;
        let mut closure = GivenTensor {
            diffusivity: [
                sample(&|x, _| 1.0 + x),
                sample(&|_, _| 0.6),
                sample(&|_, y| 1.0 + y),
            ],
            source: sample(&|x, y| (sink - divergence(x, y)) * exact(x, y)),
            sink,
        };
        let solution = sample(&exact);
        let mut field = solution.clone();
        for j in 1..n {
            field[j * nodes + 1..(j + 1) * nodes - 1].fill(1.0);
        }
        let axis = || UniformAxis::try_new(nodes, h).expect("valid axis");
        let grid = Grid {
            x: axis(),
            y: axis(),
        };
        let rest = FaceField(|_, _| 0.0, |_, _| 0.0);
        let mut transport = ScalarTransport::with_tensor_diffusivity(nodes);
        for _ in 0..100_000 {
            let floor = [f64::MIN];
            let fields = &mut [field.as_mut_slice()];
            let change = transport
                .advance(fields, &grid, &rest, &LocalStep, floor, &mut closure)
                .expect("finite fields");
            if change < 1e-12 {
                break;
            }
        }
        field
            .iter()
            .zip(&solution)
            .fold(0.0_f64, |m, (a, b)| m.max((a - b).abs()))
    });
    let order = (errors[1] / errors[2]).log2();
    assert!(order > 1.9, "order {order} from {errors:?}");
    assert!(errors[2] < 1e-3, "{errors:?}");
}

/// Random fields and positive semi-definite tensors at the stability limit: the integral
/// changes only by the fluxes through the boundary, which are zero here, and no new
/// extremes appear.
#[test]
fn tensor_diffusion_is_conservative_and_monotone() {
    let mut noise = Noise(23);
    let (nx, ny) = (12, 10);
    let grid = Grid {
        x: UniformAxis::try_new(nx, 0.3).expect("valid axis"),
        y: UniformAxis::try_new(ny, 0.2).expect("valid axis"),
    };
    let rest = FaceField(|_, _| 0.0, |_, _| 0.0);
    let mut transport = ScalarTransport::with_tensor_diffusivity(nx);
    for case in 0..200 {
        let mut phi: Vec<f64> = (0..nx * ny).map(|_| noise.next()).collect();
        if case % 2 == 0 {
            for value in &mut phi {
                *value = value.round();
            }
        }
        let mut diffusivity = [vec![0.0; nx * ny], vec![0.0; nx * ny], vec![0.0; nx * ny]];
        for j in 2..ny - 2 {
            for i in 2..nx - 2 {
                // The nodes next to the boundary have no diffusivity.
                let (a, b) = (noise.next(), noise.next());
                diffusivity[0][j * nx + i] = a;
                diffusivity[1][j * nx + i] = (2.0 * noise.next() - 1.0) * (a * b).sqrt();
                diffusivity[2][j * nx + i] = b;
            }
        }
        let mut closure = GivenTensor {
            diffusivity,
            source: vec![0.0; nx * ny],
            sink: 0.0,
        };
        let before = phi.clone();
        let rate = transport.largest_rate([&phi], &grid, &rest, &mut closure);
        let step = GlobalStep(1.0 / rate);
        let floor = [f64::MIN];
        transport
            .advance(
                &mut [phi.as_mut_slice()],
                &grid,
                &rest,
                &step,
                floor,
                &mut closure,
            )
            .expect("finite fields");

        let sum = |phi: &[f64]| phi.iter().sum::<f64>();
        assert_relative_eq!(sum(&phi) / sum(&before), 1.0, epsilon = 1e-13);
        assert_ne!(phi, before);
        for j in 1..ny - 1 {
            for i in 1..nx - 1 {
                let near = [0, 1, nx].into_iter().flat_map(|step| {
                    let node = j * nx + i;
                    [before[node - step], before[node + step]]
                });
                let range = near.fold([f64::MAX, f64::MIN], |[low, high], value| {
                    [low.min(value), high.max(value)]
                });
                let value = phi[j * nx + i];
                assert!(
                    value >= range[0] - 1e-14 && value <= range[1] + 1e-14,
                    "case {case}, node ({i}, {j}): {value} outside {range:?}"
                );
            }
        }
    }
}

/// The cheap test and the search for a stable step reject every value that is not finite,
/// also an infinite one in the denominator of the diffusivity.
#[test]
fn fields_that_are_not_finite_are_rejected() {
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert!(!within(value.abs(), 1.0) && !within(1.0, value) && !within(value.abs(), value));
        let field = [1.0, value, 2.0];
        let mut steps = SubSteps::try_new(1.0, [0.0; 2]).expect("valid interval");
        assert!(steps.next([&field], |_| false, || 0.5).is_err());
        assert!(steps.check([&[1.0], &field]).is_err());
        for node in 0..20 {
            let mut field = [1.0; 20];
            field[node] = value;
            let on_edge = node / 5 % 3 == 0 || node % 5 % 4 == 0;
            assert_eq!(check_edge([&[1.0; 20], &field], 5).is_err(), on_edge);
        }
    }
    assert!(within(1.0, 1.0) && !within(2.0, 1.0));
}

/// A value that overflows in the step is an error and not hidden by the floor.
#[test]
fn an_overflow_is_reported() {
    let (nx, ny) = (5, 4);
    let grid = Grid {
        x: UniformAxis::try_new(nx, 1.0).expect("valid axis"),
        y: UniformAxis::try_new(ny, 1.0).expect("valid axis"),
    };
    for source in [f64::MAX, -f64::MAX] {
        let mut closure = Given::without_sources(vec![0.0; nx * ny]);
        closure.source[2 * nx + 2] = source;
        let mut phi = vec![1.0; nx * ny];
        let rest = FaceField(|_, _| 0.0, |_, _| 0.0);
        ScalarTransport::new(nx)
            .advance(
                &mut [&mut phi],
                &grid,
                &rest,
                &GlobalStep(4.0),
                [0.0],
                &mut closure,
            )
            .expect_err("the new value overflows");
    }
}

/// Compare [`Closure::limiting_diffusivity`] with the diffusivity of every scalar in
/// [`Closure::evaluate`]. A step limit from a smaller value would not be stable.
pub(crate) fn assert_diffusivity_is_bounded<const N: usize, C: Closure<f64, N>>(
    closure: &mut C,
    fields: [&[f64]; N],
    [nx, ny]: [usize; 2],
) {
    let mut rows: [Coefficients<f64>; N] =
        std::array::from_fn(|_| Coefficients::new(nx, C::TENSOR));
    let mut limit = Coefficients::new(nx, C::TENSOR);
    for j in 0..ny {
        closure.evaluate(j, fields, &mut rows);
        closure.limiting_diffusivity(j, fields, &mut limit);
        for (n, row) in rows.iter().enumerate() {
            for (component, bound) in [
                (&row.diffusivity, &limit.diffusivity),
                (&row.diffusivity_across, &limit.diffusivity_across),
                (&row.diffusivity_cross, &limit.diffusivity_cross),
            ] {
                for (i, (&value, &bound)) in component.iter().zip(bound).enumerate() {
                    assert!(
                        value.abs() <= bound.abs() * (1.0 + 1e-14),
                        "scalar {n} at ({i}, {j}): {value} exceeds {bound}"
                    );
                }
            }
        }
    }
}

/// Positive values spread evenly over the decades between `10^low` and `10^high`.
pub(crate) fn random_field(seed: u64, count: usize, [low, high]: [f64; 2]) -> Vec<f64> {
    let mut noise = Noise(seed);
    (0..count)
        .map(|_| 10.0_f64.powf(low + (high - low) * noise.next()))
        .collect()
}
