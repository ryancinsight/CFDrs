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
//!
//! ## Rectangular and trapezoidal ducts
//!
//! Rectangles use the exact series solution through
//! [`rectangular_duct_poiseuille_number`], shared with the resistance
//! models. Trapezoids use the rectangle of equal mean width (Muzychka &
//! Yovanovich 2002).
//!
//! # References
//! - Shah, R. K. & London, A. L. (1978). *Laminar Flow Forced Convection in Ducts*.
//!   Academic Press, Supplement 1 to Advances in Heat Transfer. Table 48.
//! - Dryden, H. L., Murnaghan, F. D. & Bateman, H. (1932). *Hydrodynamics*.
//!   NRC Bulletin No. 84 (elliptical exact solution).
//! - Muzychka, Y. S. & Yovanovich, M. M. (2002). Laminar forced convection
//!   heat transfer in the combined entry region of non-circular ducts.
//!   *ASME J. Heat Transfer*, 124(2), 260–267.

use crate::domain::channel::cross_section::CrossSection;
use cfd_core::CfdScalar;
use cfd_core::conversion::SafeFromF64;

use crate::physics::resistance::models::rectangular_duct_poiseuille_number;

/// Compute the Poiseuille number `Po = f·Re` for a given cross-section shape.
///
/// Dispatches to the appropriate analytical formula based on cross-section type.
///
/// See module-level documentation for the governing theorems and references.
pub fn poiseuille_number<T: CfdScalar + Copy + SafeFromF64>(cross_section: &CrossSection<T>) -> T {
    match cross_section {
        CrossSection::Circular { .. } => {
            // Exact Hagen-Poiseuille: Po = 64
            T::from_f64_or_one(64.0)
        }
        CrossSection::Rectangular { width, height } => {
            // Exact series solution for rectangular ducts
            let width = width.into_base();
            let height = height.into_base();
            let (a, b) = if width >= height {
                (width, height)
            } else {
                (height, width)
            };
            if b <= T::ZERO {
                return T::from_f64_or_one(64.0);
            }
            rectangular_duct_poiseuille_number(b / a)
        }
        CrossSection::Elliptical {
            major_axis,
            minor_axis,
        } => {
            // Exact Stokes solution: Po = 2π(a² + b²) / (a·b)
            // (Dryden, Murnaghan & Bateman 1932)
            let two = T::ONE + T::ONE;
            let a = major_axis.into_base() / two;
            let b = minor_axis.into_base() / two;
            if a <= T::ZERO || b <= T::ZERO {
                return T::from_f64_or_one(64.0);
            }
            T::from_f64_or_one(2.0 * std::f64::consts::PI) * (a * a + b * b) / (a * b)
        }
        CrossSection::Trapezoidal {
            top_width,
            bottom_width,
            height,
        } => {
            // Muzychka & Yovanovich (2002) equivalent rectangle method:
            // use mean width as the effective rectangular width.
            let top_width = top_width.into_base();
            let bottom_width = bottom_width.into_base();
            let height = height.into_base();
            let avg_width = (top_width + bottom_width) / (T::ONE + T::ONE);
            if height <= T::ZERO || avg_width <= T::ZERO {
                return T::from_f64_or_one(64.0);
            }
            let (a, b) = if avg_width >= height {
                (avg_width, height)
            } else {
                (height, avg_width)
            };
            rectangular_duct_poiseuille_number(b / a)
        }
        CrossSection::Custom { .. } => {
            // For custom cross-sections, assume circular (Po = 64).
            T::from_f64_or_one(64.0)
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use aequitas::systems::si::quantities::Length;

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
}
