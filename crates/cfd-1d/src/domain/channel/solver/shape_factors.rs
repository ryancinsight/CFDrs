//! Cross-section shape factor (Poiseuille number) computation.
//!
//! # Theorem: Laminar Poiseuille Number (Shah-London 1978, Table 48)
//!
//! For fully-developed laminar flow in a duct of arbitrary cross-section,
//! the product of the Darcy friction factor `f` and the Reynolds number
//! `Re` is a geometric constant called the **Poiseuille number** `Po`:
//!
//! ```text
//! f · Re = Po
//! ```
//!
//! `Po` depends only on the cross-section shape, not on fluid properties
//! or flow conditions.
//!
//! ## Canonical cross-section values
//!
//! | Shape                    | Poiseuille number Po |
//! |--------------------------|---------------------|
//! | Circular                 | 64 (exact)          |
//! | Square (AR = 1)          | 56.908              |
//! | Infinite plates (AR → ∞) | 96                  |
//! | Ellipse (b/a = 1/2)      | 67.293              |
//! | Flat ellipse (b/a → 0)   | 8π² = 78.957        |
//!
//! ## Elliptical ducts
//!
//! With semi-axes `a ≥ b`, `u = G a²b²/(2μ(a²+b²))·(1 − x²/a² − y²/b²)` solves
//! `μ∇²u = −G` with no slip, so `Q = π a³b³ G/(4μ(a²+b²))` and
//!
//! ```text
//! Po = 8 D_h² (a² + b²)/(a² b²),   D_h = π b/E(m),   m = 1 − (b/a)²
//! ```
//!
//! ## Rectangular and trapezoidal ducts
//!
//! Rectangles use the exact series solution through
//! [`rectangular_duct_poiseuille_number`], shared with the resistance
//! models. Trapezoids use the rectangle of equal mean width (Muzychka &
//! Yovanovich 2002).
//!
//! # Theorem: First-Order Slip Coefficient
//!
//! Let `u₀` be the no-slip velocity, `Q₀` its flow rate and `n` the inward wall
//! normal. For the Maxwell condition `u = λ ∂u/∂n` with full accommodation,
//! Green's second identity gives the flow rate to first order in `λ`:
//!
//! ```text
//! Q/Q₀ = 1 + C_s·Kn,   Kn = λ/D_h,   C_s = (μ D_h/(G Q₀)) ∮ (∂u₀/∂n)² ds
//! ```
//!
//! | Shape                        | `C_s`                                      |
//! |------------------------------|--------------------------------------------|
//! | Circle                       | 8 (`Q/Q₀ = 1 + 4λ/R`)                      |
//! | Parallel plates, gap `h`     | 12 (`Q/Q₀ = 1 + 6λ/h`)                     |
//! | Ellipse, `r = b/a`           | `(16/3)·[2 − r² K(m)/((1 + r²) E(m))]`     |
//! | Rectangle, `ε = short/long`  | `16/(1+ε) − (4/π⁴)(1−ε²)·Po(ε)·S(ε)`       |
//!
//! with `S(ε) = Σ_{n odd} tanh²(nπ/2ε)/n⁴ = π⁴/96 − Σ_{n odd} sech²(nπ/2ε)/n⁴`.
//!
//! **Rectangle.** The cosine series of the shear on the two short walls gives
//! their part of the integral as `S(ε)`. The long walls follow from the
//! identity `∮ (x·n_out)(∂u₀/∂n)² ds = 4 G Q₀/μ`, in which `x·n_out` is constant
//! on each wall. The square has `C_s = 8`, as does any polygon with an inscribed
//! circle, because `x·n_out = D_h/2` on its whole boundary. The remaining `sech²`
//! terms after `n = 7` are below `4e-16`.
//!
//! The exact solution of the slip problem is concave in `Kn`, so the linear law
//! reads up to 1.7% high in `Q` for a square at `Kn = 0.1` and is exact for the
//! circle and for plates. The slip condition itself holds to `O(Kn²)`.
//!
//! # References
//! - Shah, R. K. & London, A. L. (1978). *Laminar Flow Forced Convection in Ducts*.
//!   Academic Press, Supplement 1 to Advances in Heat Transfer. Table 48.
//! - Dryden, H. L., Murnaghan, F. D. & Bateman, H. (1932). *Hydrodynamics*.
//!   NRC Bulletin No. 84 (elliptical exact solution).
//! - Ebert, W. A. & Sparrow, E. M. (1965). Slip flow in rectangular and annular
//!   ducts. *J. Basic Eng.*, 87(4), 1018–1024.
//! - Muzychka, Y. S. & Yovanovich, M. M. (2002). Laminar forced convection
//!   heat transfer in the combined entry region of non-circular ducts.
//!   *ASME J. Heat Transfer*, 124(2), 260–267.

use super::geometry_impls::complete_elliptic_integrals;
use crate::domain::channel::cross_section::CrossSection;
use crate::physics::resistance::models::rectangular_duct_poiseuille_number;
use cfd_core::CfdScalar;
use eunomia::FloatElement;

/// A cross-section reduced to what its laminar flow depends on besides size.
enum LaminarShape<T> {
    /// Circle, also assumed for custom and degenerate cross-sections
    Round,
    /// Rectangle with short-to-long side ratio `ε ∈ (0, 1]`
    Rectangle(T),
    /// Ellipse with minor-to-major axis ratio `r ∈ (0, 1]`
    Ellipse(T),
}

impl<T: CfdScalar> LaminarShape<T> {
    fn of(cross_section: &CrossSection<T>) -> Self {
        match cross_section {
            CrossSection::Circular { .. } | CrossSection::Custom { .. } => Self::Round,
            CrossSection::Rectangular { width, height } => {
                Self::from_sides(width.into_base(), height.into_base(), Self::Rectangle)
            }
            CrossSection::Elliptical {
                major_axis,
                minor_axis,
            } => Self::from_sides(
                major_axis.into_base(),
                minor_axis.into_base(),
                Self::Ellipse,
            ),
            // Muzychka & Yovanovich (2002): the rectangle of equal mean width.
            CrossSection::Trapezoidal {
                top_width,
                bottom_width,
                height,
            } => {
                let mean_width =
                    (top_width.into_base() + bottom_width.into_base()) / (T::ONE + T::ONE);
                Self::from_sides(mean_width, height.into_base(), Self::Rectangle)
            }
        }
    }

    fn from_sides(first: T, second: T, shape: impl FnOnce(T) -> Self) -> Self {
        let (long, short) = if first >= second {
            (first, second)
        } else {
            (second, first)
        };
        if short <= T::ZERO {
            return Self::Round;
        }
        shape(short / long)
    }
}

/// Compute the Poiseuille number `Po = f·Re` for a given cross-section shape.
///
/// Dispatches to the appropriate analytical formula based on cross-section type.
///
/// See module-level documentation for the governing theorems and references.
pub fn poiseuille_number<T: CfdScalar>(cross_section: &CrossSection<T>) -> T {
    match LaminarShape::of(cross_section) {
        LaminarShape::Round => <T as FloatElement>::from_f64(64.0),
        LaminarShape::Rectangle(epsilon) => rectangular_duct_poiseuille_number(epsilon),
        LaminarShape::Ellipse(ratio) => {
            // Po = 8 D_h² (a² + b²)/(a² b²) with D_h = π b/E
            let (_, e) = complete_elliptic_integrals(ratio);
            let pi_over_e = T::pi() / e;
            <T as FloatElement>::from_f64(8.0) * pi_over_e * pi_over_e * (T::ONE + ratio * ratio)
        }
    }
}

/// First-order slip coefficient `C_s` of a cross-section: `Q/Q₀ = 1 + C_s·Kn`
/// with `Kn = λ/D_h` and full accommodation (`σ_v = 1`).
///
/// See the module-level theorem for the derivation. A tube has `C_s = 8` and
/// parallel plates have `C_s = 12`.
pub fn slip_coefficient<T: CfdScalar>(cross_section: &CrossSection<T>) -> T {
    let from = <T as FloatElement>::from_f64;
    match LaminarShape::of(cross_section) {
        LaminarShape::Round => from(8.0),
        LaminarShape::Rectangle(epsilon) => {
            let pi = T::pi();
            let mut sech_sum = T::ZERO;
            for n in [1.0, 3.0, 5.0, 7.0] {
                let cosh = <T as FloatElement>::cosh(from(n) * pi / (from(2.0) * epsilon));
                sech_sum += T::ONE / (from(n * n * n * n) * cosh * cosh);
            }
            // (4/π⁴)·S(ε)
            let short_walls =
                T::ONE / from(24.0) - from(4.0) / <T as FloatElement>::powi(pi, 4) * sech_sum;
            from(16.0) / (T::ONE + epsilon)
                - (T::ONE - epsilon * epsilon)
                    * rectangular_duct_poiseuille_number(epsilon)
                    * short_walls
        }
        LaminarShape::Ellipse(ratio) => {
            let (k, e) = complete_elliptic_integrals(ratio);
            let ratio_squared = ratio * ratio;
            from(16.0 / 3.0) * (from(2.0) - ratio_squared * k / ((T::ONE + ratio_squared) * e))
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::quantities::Length;
    use eunomia::assert_relative_eq;

    fn rectangle(width: f64, height: f64) -> CrossSection<f64> {
        CrossSection::Rectangular {
            width: Length::from_base(width),
            height: Length::from_base(height),
        }
    }

    /// Square channel (α = 1): Po = 56.908 per Shah-London Table 48.
    #[test]
    fn test_square_po() {
        let po: f64 = poiseuille_number(&rectangle(0.001, 0.001));
        assert!(
            (po - 56.908).abs() < 1e-3,
            "Square channel Po should be 56.908, got {po}"
        );
    }

    /// As α → ∞, Po → 96 (parallel plate limit).
    #[test]
    fn test_wide_aspect_ratio_po() {
        let po: f64 = poiseuille_number(&rectangle(1.0, 1e-4));
        assert!(
            (po - 96.0).abs() < 0.1,
            "Wide aspect ratio Po should approach 96, got {po}"
        );
    }

    /// Po increases monotonically with aspect ratio.
    #[test]
    fn test_po_monotonic_in_aspect_ratio() {
        let mut prev: f64 = poiseuille_number(&rectangle(0.001, 0.001));
        for alpha in [1.5, 2.0, 3.0, 5.0, 10.0, 50.0] {
            let po: f64 = poiseuille_number(&rectangle(0.001 * alpha, 0.001));
            assert!(
                po > prev,
                "Po should increase with α: Po({alpha}) = {po} <= {prev}"
            );
            prev = po;
        }
    }

    /// Circular cross-section gives Po = 64 exactly.
    #[test]
    fn test_circular_po() {
        let cs = CrossSection::Circular {
            diameter: Length::from_base(0.001),
        };
        let po: f64 = poiseuille_number(&cs);
        assert!(
            (po - 64.0).abs() < 1e-12,
            "Circular Po should be exactly 64, got {po}"
        );
    }

    /// Rectangular cross-section delegates to the shared exact series,
    /// independent of orientation.
    #[test]
    fn test_rectangular_po() {
        let po: f64 = poiseuille_number(&rectangle(0.002, 0.001));
        let expected: f64 = rectangular_duct_poiseuille_number(0.5);
        assert!(
            (po - expected).abs() < 1e-12,
            "got {po}, expected {expected}"
        );
        let rotated: f64 = poiseuille_number(&rectangle(0.001, 0.002));
        assert!((rotated - expected).abs() < 1e-12);
    }

    fn ellipse(major: f64, minor: f64) -> CrossSection<f64> {
        CrossSection::Elliptical {
            major_axis: Length::from_base(major),
            minor_axis: Length::from_base(minor),
        }
    }

    /// `8π²(1 + r²)/E(1 − r²)²` with SciPy's `ellipe`; the circle gives 64 and
    /// `r = 1/2` gives four times Shah & London's Fanning `f·Re` = 16.823.
    #[test]
    fn elliptical_po_matches_the_exact_solution() {
        for (ratio, expected) in [
            (1.0, 64.0),
            (0.9, 64.088_473_994_008_21),
            (0.5, 67.293_214_480_505_54),
            (0.25, 72.959_836_876_700_8),
            (0.1, 77.255_464_613_003_18),
            (0.01, 78.921_384_090_967_68),
        ] {
            for section in [ellipse(1.0e-4, ratio * 1.0e-4), ellipse(ratio, 1.0)] {
                assert_relative_eq!(poiseuille_number(&section), expected, max_relative = 1e-14);
            }
        }
    }

    /// Rectangles: `dQ/dKn` at `Kn = 0` of the slip-flow series of Ebert &
    /// Sparrow (1965), Richardson-extrapolated from `Kn = 1e-4, 2e-4`.
    /// Ellipses: `(μ D_h/(G Q₀)) ∮ (∂u₀/∂n)² ds` by trapezoidal quadrature.
    #[test]
    fn slip_coefficient_matches_the_maxwell_solution() {
        for (ratio, expected) in [
            (1.0, 8.0),
            (0.8, 8.090_661_8),
            (0.5, 8.737_414_2),
            (0.25, 9.951_168_4),
            (0.1, 11.052_590_7),
            (0.05, 11.501_292_8),
            (0.01, 11.895_925_7),
        ] {
            let slip: f64 = slip_coefficient(&rectangle(ratio, 1.0));
            assert_relative_eq!(slip, expected, max_relative = 2e-7);
        }
        for (ratio, expected) in [
            (1.0, 8.0),
            (0.5, 8.767_263_744_779_207),
            (0.1, 10.474_589_493_895_07),
            (0.01, 10.663_472_348_974_73),
        ] {
            let slip: f64 = slip_coefficient(&ellipse(1.0, ratio));
            assert_relative_eq!(slip, expected, max_relative = 1e-13);
        }
        let plates: f64 = slip_coefficient(&rectangle(1.0, 1.0e-12));
        assert_relative_eq!(plates, 12.0, max_relative = 1e-11);
    }

    #[test]
    fn shape_factors_evaluate_in_single_precision() {
        let duct = |major: f32, minor: f32| CrossSection::Elliptical {
            major_axis: Length::from_base(major),
            minor_axis: Length::from_base(minor),
        };
        let po: f32 = poiseuille_number(&duct(2.0, 1.0));
        assert_relative_eq!(po, 67.293_21, max_relative = 1e-6);
        let slip: f32 = slip_coefficient(&duct(2.0, 1.0));
        assert_relative_eq!(slip, 8.767_264, max_relative = 1e-6);
    }
}
