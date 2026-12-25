//! Laminar closed forms checked against exact references.
//!
//! Every expected value comes from outside the crate. Unless a test says
//! otherwise, the numbers were generated with NumPy and SciPy from the
//! formula in the doc comment of the constant that holds them.

use aequitas::systems::si::quantities::{
    DynamicViscosity, Length, MassDensity, Pressure, PressureGradient, ReciprocalTime,
    SpecificHeatCapacity, ThermalConductivity, Time, Velocity,
};
use cfd_1d::domain::channel::{Channel, ChannelGeometry, CrossSection};
use cfd_1d::domain::junctions::branching::{ThreeWayBranchJunction, TwoWayBranchJunction};
use cfd_1d::physics::vascular::murrays_law::MurraysLaw;
use cfd_1d::physics::vascular::womersley::{WomersleyFlow, WomersleyProfile};
use cfd_core::physics::fluid::ConstantPropertyFluid;
use cfd_core::physics::fluid::blood::CassonBlood;
use eunomia::assert_relative_eq;
use std::f64::consts::PI;

const MU: f64 = 1.0e-3;
const LENGTH: f64 = 1.0e-2;

fn water() -> ConstantPropertyFluid<f64> {
    ConstantPropertyFluid::new(
        "water".to_string(),
        MassDensity::from_base(1000.0),
        DynamicViscosity::from_base(MU),
        SpecificHeatCapacity::from_base(4186.0),
        ThermalConductivity::from_base(0.598),
        Velocity::from_base(1480.0),
    )
}

fn channel(cross_section: CrossSection<f64>) -> Channel<f64> {
    let mut geometry = ChannelGeometry::circular(LENGTH, 1.0, 0.0);
    geometry.cross_section = cross_section;
    Channel::new(geometry)
}

fn circle(diameter: f64) -> CrossSection<f64> {
    CrossSection::Circular {
        diameter: Length::from_base(diameter),
    }
}

fn rectangle(width: f64, height: f64) -> CrossSection<f64> {
    CrossSection::Rectangular {
        width: Length::from_base(width),
        height: Length::from_base(height),
    }
}

/// Ellipse given by its full axes.
fn ellipse(major: f64, minor: f64) -> CrossSection<f64> {
    CrossSection::Elliptical {
        major_axis: Length::from_base(major),
        minor_axis: Length::from_base(minor),
    }
}

// ── Womersley impedance ─────────────────────────────────────────────────────

const RADIUS: f64 = 3.0e-3;
const VESSEL_LENGTH: f64 = 0.1;
const BLOOD_DENSITY: f64 = 1060.0;
const BLOOD_VISCOSITY: f64 = 3.5e-3;

fn vessel(alpha: f64) -> WomersleyFlow<f64> {
    let omega = alpha * alpha * BLOOD_VISCOSITY / (BLOOD_DENSITY * RADIUS * RADIUS);
    WomersleyFlow::new(
        Length::from_base(RADIUS),
        Length::from_base(VESSEL_LENGTH),
        MassDensity::from_base(BLOOD_DENSITY),
        DynamicViscosity::from_base(BLOOD_VISCOSITY),
        ReciprocalTime::from_base(omega),
        Pressure::from_base(133.0),
        PressureGradient::from_base(-1000.0),
    )
}

/// `μL/(πR⁴)`, the scale in which the steady resistance is 8.
fn impedance_scale() -> f64 {
    BLOOD_VISCOSITY * VESSEL_LENGTH / (PI * RADIUS.powi(4))
}

fn scaled_impedance(alpha: f64) -> f64 {
    vessel(alpha).impedance_magnitude().into_base() / impedance_scale()
}

/// `(α, |Z|·πR⁴/(μL))` from the Bessel solution
/// `Z = iωρL/(πR²(1 − F₁₀))`, `F₁₀ = 2J₁(z)/(z J₀(z))`, `z = α i^{3/2}`:
///
/// ```python
/// from scipy.special import jve
/// z = a*np.exp(0.75j*np.pi); abs(1j*a*a/(1 - 2*jve(1, z)/(z*jve(0, z))))
/// ```
const BESSEL_IMPEDANCE: [(f64, f64); 13] = [
    (0.5, 8.007_374_901_02),
    (0.999, 8.116_689_419_88),
    (1.0, 8.117_153_797_18),
    (1.001, 8.117_619_541_63),
    (1.5, 8.575_813_651_39),
    (2.0, 9.697_724_257_55),
    (3.0, 14.589_106_654_4),
    (5.0, 33.085_865_699_2),
    (10.0, 115.160_847_911),
    (20.0, 429.293_240_197),
    (100.0, 10_142.423_125_0),
    (1.0e3, 1_001_415.213_74),
    (1.0e4, 100_014_143.136),
];

#[test]
fn womersley_impedance_matches_the_bessel_solution() {
    for (alpha, expected) in BESSEL_IMPEDANCE {
        assert_relative_eq!(scaled_impedance(alpha), expected, max_relative = 1e-11);
    }
}

/// `|Z|` runs from a constant to `α²`, so between neighbouring `α` it never
/// falls and never grows faster than `α²`. A step, such as the former factor
/// of eight at `α = 1`, breaks one bound or the other. The magnitude also
/// stays at or above the steady resistance.
#[test]
fn womersley_impedance_is_continuous_and_monotone_in_alpha() {
    let steps = 4000;
    let alpha_at = |i: i32| 10.0_f64.powf(-3.0 + 7.0 * f64::from(i) / f64::from(steps));
    let slack = 1.0 + 1e-14;
    let mut previous = scaled_impedance(alpha_at(0));
    for i in 1..=steps {
        let current = scaled_impedance(alpha_at(i));
        let growth = current / previous;
        let bound = (alpha_at(i) / alpha_at(i - 1)).powi(2);
        assert!(
            growth * slack >= 1.0 && growth <= bound * slack,
            "|Z| changes by {growth} at α = {}, outside [1, {bound}]",
            alpha_at(i)
        );
        assert!(current * slack >= 8.0, "|Z| below 8μL/(πR⁴): {current}");
        previous = current;
    }
}

/// For small `α`, `Z·πR⁴/(μL) = 8 + (4/3)iα² + O(α⁴)`: the magnitude leaves
/// the steady resistance at order `α⁴` and equals it at `ω = 0`. The factor 4/3
/// is the momentum correction factor of the parabolic profile.
#[test]
fn womersley_impedance_tends_to_the_steady_resistance() {
    assert_eq!(scaled_impedance(0.0), 8.0);
    for alpha in [1e-8, 1e-5, 1e-3, 1e-2] {
        let excess = scaled_impedance(alpha) / 8.0 - 1.0;
        assert!(
            excess.abs() <= 0.02 * alpha.powi(4) + 1e-15,
            "α = {alpha}: {excess}"
        );
        let reactance = vessel(alpha).complex_impedance().im.into_base() / impedance_scale();
        assert_relative_eq!(
            reactance / (alpha * alpha),
            4.0 / 3.0,
            max_relative = 0.01 * alpha.powi(4) + 1e-13
        );
    }
}

/// For `α → ∞`, `F₁₀ → 2/(α√i)`, hence `|Z|/(ωρL/(πR²)) = 1 + √2/α + O(α⁻²)`.
#[test]
fn womersley_impedance_tends_to_the_inertial_limit() {
    for alpha in [1e2, 1e3, 1e4, 1e5] {
        let ratio = scaled_impedance(alpha) / (alpha * alpha);
        let remainder = ratio - 1.0 - 2.0_f64.sqrt() / alpha;
        assert!(
            remainder.abs() <= 2.0 / (alpha * alpha) + 1e-15,
            "α = {alpha}: ratio {ratio}, remainder {remainder}"
        );
    }
}

/// `|Z| = ΔP/|Q|` with the amplitude of `Q` taken from two samples of
/// `WomersleyProfile::flow_rate` a quarter period apart.
#[test]
fn womersley_impedance_is_pressure_over_the_profile_flow_rate() {
    for alpha in [0.5, 1.0, 3.3, 12.0] {
        let flow = vessel(alpha);
        let profile: WomersleyProfile<f64> = flow.profile();
        let quarter = 0.5 * PI / flow.omega.into_base();
        let in_phase = profile.flow_rate(Time::from_base(0.0)).into_base();
        let quadrature = profile.flow_rate(Time::from_base(quarter)).into_base();
        let expected = 133.0 / in_phase.hypot(quadrature);
        assert_relative_eq!(
            flow.impedance_magnitude().into_base(),
            expected,
            max_relative = 1e-12
        );
    }
}

// ── Murray's law ────────────────────────────────────────────────────────────

/// Two equal-length tubes under one pressure drop carry `Q ∝ 1/R_HP ∝ D⁴`,
/// whatever exponent sized their diameters.
#[test]
fn newtonian_flow_split_follows_hagen_poiseuille() {
    let hagen_poiseuille = |d: f64| 128.0 * MU * LENGTH / (PI * d.powi(4));
    let (d1, d2) = (1.3e-3, 0.7e-3);
    let expected = hagen_poiseuille(d2) / hagen_poiseuille(d1);
    for law in [
        MurraysLaw::<f64>::new(),
        MurraysLaw::turbulent(),
        MurraysLaw::area_preserving(),
        MurraysLaw::with_exponent(2.33),
    ] {
        let newtonian = law.flow_split_ratio(d1, d2, None);
        assert_relative_eq!(newtonian, expected, max_relative = 1e-13);
        assert_eq!(newtonian, law.flow_split_ratio(d1, d2, Some(1.0)));
        // Continuous in the power-law index at the Newtonian point.
        for n in [1.0 - 1e-9, 1.0 + 1e-9] {
            let power_law = law.flow_split_ratio(d1, d2, Some(n));
            assert_relative_eq!(power_law, expected, max_relative = 1e-8);
        }
    }
}

// ── Elliptical ducts ────────────────────────────────────────────────────────

/// `u = G a²b²/(2μ(a²+b²))·(1 − x²/a² − y²/b²)` solves `μ∇²u = −G` with no
/// slip on the ellipse and integrates to `Q = πa³b³G/(4μ(a²+b²))`.
#[test]
fn elliptical_resistance_matches_the_poisson_solution() {
    let a = 80.0e-6_f64;
    for ratio in [1.0, 0.9, 0.5, 0.25, 0.1, 0.01] {
        let b = ratio * a;
        let expected = 4.0 * MU * LENGTH * (a * a + b * b) / (PI * (a * b).powi(3));
        for section in [
            ellipse(2.0 * a, 2.0 * b),
            // The axes may come in either order.
            ellipse(2.0 * b, 2.0 * a),
        ] {
            let resistance = channel(section)
                .laminar_resistance(&water())
                .expect("valid ellipse");
            assert_relative_eq!(resistance, expected, max_relative = 1e-12);
        }
    }
}

// ── Branch junctions ────────────────────────────────────────────────────────

/// `(width, height, R)` for `μ = 1 mPa·s` and `L = 10 mm` from the Fourier
/// series of the velocity in a rectangular duct, `R = Po·μL/(2AD_h²)` with
/// `Po = 96/[(1+ε)²(1 − 192ε/π⁵ Σ tanh(nπ/2ε)/n⁵)]` summed over the first 10⁴
/// odd `n` in NumPy.
const RECTANGLE_RESISTANCE: [(f64, f64, f64); 4] = [
    (100e-6, 100e-6, 2.845_415_376_956e12),
    (200e-6, 100e-6, 8.745_781_582_467e11),
    (500e-6, 50e-6, 2.049_147_276_858e12),
    (1000e-6, 50e-6, 9.912_362_775_014e11),
];

fn pressure_drop(section: CrossSection<f64>, q: f64) -> f64 {
    TwoWayBranchJunction::pressure_drop(&water(), q, &channel(section), 293.15, 101_325.0)
}

#[test]
fn junction_pressure_drop_uses_the_resistance_of_the_shape() {
    let q = 1.0e-11;
    for (width, height, resistance) in RECTANGLE_RESISTANCE {
        let expected = resistance * q;
        for section in [rectangle(width, height), rectangle(height, width)] {
            assert_relative_eq!(pressure_drop(section, q), expected, max_relative = 1e-11);
        }
    }

    let (a, b) = (80.0e-6_f64, 40.0e-6_f64);
    let expected = 4.0 * MU * LENGTH * (a * a + b * b) / (PI * (a * b).powi(3)) * q;
    let actual = pressure_drop(ellipse(2.0 * a, 2.0 * b), q);
    assert_relative_eq!(actual, expected, max_relative = 1e-12);

    let d = 100.0e-6_f64;
    let expected = 128.0 * MU * q * LENGTH / (PI * d.powi(4));
    let actual = pressure_drop(circle(d), q);
    assert_relative_eq!(actual, expected, max_relative = 1e-14);
}

/// Daughters 100×100 µm and 200×50 µm (equal area and length) carry
/// `Q₁/Q₀ = R₂/(R₁+R₂) = 0.666936…` by the series above; a third daughter of
/// 150×60 µm gives the split `1/R₁ : 1/R₂ : 1/R₃`. The 128μQL/(πD_h⁴) law
/// gives 0.709 instead of 0.667.
#[test]
fn junction_flow_split_follows_the_exact_rectangular_resistances() {
    let duct = |w: f64, h: f64| channel(rectangle(w, h));
    let parent = duct(200e-6, 100e-6);
    let square = duct(100e-6, 100e-6);
    let flat = duct(200e-6, 50e-6);
    let middle = duct(150e-6, 60e-6);
    // Without a yield stress the Casson viscosity is constant.
    let mut newtonian = CassonBlood::<f64>::normal_blood();
    newtonian.yield_stress = Pressure::from_base(0.0);

    let two = TwoWayBranchJunction::new(parent.clone(), square.clone(), flat.clone(), 0.5)
        .solve(newtonian, 1.0e-10, 1.0e4, 310.15, 101_325.0)
        .expect("two-way solve");
    assert_relative_eq!(
        two.q_1 / two.q_parent,
        0.666_936_356_383,
        max_relative = 1e-8
    );

    let three = ThreeWayBranchJunction::new(parent, square, flat, middle, (0.4, 0.3, 0.3))
        .solve(newtonian, 1.0e-10, 1.0e4, 310.15, 101_325.0)
        .expect("three-way solve");
    for (flow, share) in [
        (three.q_1, 0.482_130_63),
        (three.q_2, 0.240_772_87),
        (three.q_3, 0.277_096_50),
    ] {
        assert_relative_eq!(flow / three.q_parent, share, max_relative = 5e-8);
    }
}

/// Force balance on the fluid column: `Δp·A = τ̄_w·P·L`. The reported wall
/// shear rate and viscosity must reproduce the reported pressure drop for
/// every cross-section and for a shear-thinning fluid.
#[test]
fn junction_wall_shear_balances_the_pressure_force() {
    let blood = CassonBlood::<f64>::normal_blood();
    let sections = [
        circle(100e-6),
        rectangle(200e-6, 50e-6),
        ellipse(200e-6, 80e-6),
        CrossSection::Trapezoidal {
            top_width: Length::from_base(150e-6),
            bottom_width: Length::from_base(90e-6),
            height: Length::from_base(60e-6),
        },
    ];
    let parent = channel(circle(200e-6));
    for first in &sections {
        for second in &sections {
            let (d1, d2) = (channel(first.clone()), channel(second.clone()));
            let solution = TwoWayBranchJunction::new(parent.clone(), d1.clone(), d2.clone(), 0.5)
                .solve(blood, 1.0e-10, 1.0e4, 310.15, 101_325.0)
                .expect("blood solve");
            for (duct, dp, gamma, mu) in [
                (&d1, solution.dp_1, solution.gamma_1, solution.mu_1),
                (&d2, solution.dp_2, solution.gamma_2, solution.mu_2),
            ] {
                let pressure_force = dp * duct.geometry.area().into_base();
                let perimeter = duct.geometry.wetted_perimeter().into_base();
                let shear_force = mu * gamma * perimeter * LENGTH;
                assert_relative_eq!(shear_force / pressure_force, 1.0, max_relative = 1e-13);
            }
        }
    }
}
