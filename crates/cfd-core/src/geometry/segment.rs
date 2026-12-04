//! Point membership in a rotated straight channel segment.
//!
//! Bifurcation and n-furcation geometries are unions of straight branches,
//! each a rectangle of a given length and width anchored at the midpoint of
//! one short side and rotated by an angle from the `+x` axis. The 2-D solvers
//! and the validation geometries all mask cells with the same test, so it
//! lives here once.

use eunomia::{FloatElement, NumericElement, RealField};

/// Whether `(x, y)` lies inside the closed rectangle that starts at
/// `(start_x, start_y)`, runs `length` along direction `angle` (radians from
/// `+x`), and spans `width` symmetrically across that direction.
///
/// The point is rotated into the segment frame:
/// `ξ = Δx cos θ + Δy sin θ` along the axis and `η = −Δx sin θ + Δy cos θ`
/// across it. Membership is `0 ≤ ξ ≤ length` and `|η| ≤ width / 2`.
#[must_use]
pub fn in_rotated_segment<T: RealField>(
    x: T,
    y: T,
    start_x: T,
    start_y: T,
    angle: T,
    length: T,
    width: T,
) -> bool {
    let dx = x - start_x;
    let dy = y - start_y;
    let (sin_a, cos_a) = (FloatElement::sin(angle), FloatElement::cos(angle));
    let along = dx * cos_a + dy * sin_a;
    let across = dy * cos_a - dx * sin_a;
    let half_width = width * <T as FloatElement>::from_f64(0.5);
    along >= T::ZERO && along <= length && NumericElement::abs(across) <= half_width
}

#[cfg(test)]
mod tests {
    use super::in_rotated_segment;
    use core::f64::consts::FRAC_PI_4;

    #[test]
    fn axis_aligned_segment_is_closed_rectangle() {
        assert!(in_rotated_segment(0.0, 0.0, 0.0, 0.0, 0.0, 2.0, 1.0));
        assert!(in_rotated_segment(2.0, 0.5, 0.0, 0.0, 0.0, 2.0, 1.0));
        assert!(!in_rotated_segment(2.01, 0.0, 0.0, 0.0, 0.0, 2.0, 1.0));
        assert!(!in_rotated_segment(-0.01, 0.0, 0.0, 0.0, 0.0, 2.0, 1.0));
        assert!(!in_rotated_segment(1.0, 0.51, 0.0, 0.0, 0.0, 2.0, 1.0));
    }

    #[test]
    fn rotated_segment_follows_its_axis() {
        let (s, c) = FRAC_PI_4.sin_cos();
        // One unit along the 45° axis from (1, 1), then 0.4 across it.
        let (x, y) = (1.0 + c - 0.4 * s, 1.0 + s + 0.4 * c);
        assert!(in_rotated_segment(x, y, 1.0, 1.0, FRAC_PI_4, 2.0, 1.0));
        let (x, y) = (1.0 + c - 0.6 * s, 1.0 + s + 0.6 * c);
        assert!(!in_rotated_segment(x, y, 1.0, 1.0, FRAC_PI_4, 2.0, 1.0));
        // Behind the start along the axis.
        assert!(!in_rotated_segment(
            1.0 - c,
            1.0 - s,
            1.0,
            1.0,
            FRAC_PI_4,
            2.0,
            1.0
        ));
    }
}
