use crate::geometry::{ChannelTypeCategory, Point2D};
use std::borrow::Cow;

pub(super) fn render_path_for_display(
    path: Cow<'_, [Point2D]>,
    category: ChannelTypeCategory,
    box_dims: (f64, f64),
) -> Vec<Point2D> {
    if path.len() <= 2 {
        return path.into_owned();
    }

    let tolerance_mm = (box_dims.0.max(box_dims.1) / 1200.0).clamp(0.10, 0.40);
    let simplified = simplify_polyline(path.as_ref(), tolerance_mm);

    if !matches!(category, ChannelTypeCategory::Curved) || simplified.len() < 4 {
        return simplified;
    }

    let smoothed = catmull_rom_resample(&simplified, 5);
    simplify_polyline(&smoothed, tolerance_mm * 0.75)
}

fn simplify_polyline(path: &[Point2D], tolerance_mm: f64) -> Vec<Point2D> {
    use cfd_mesh::domain::geometry::{
        contour::{Length, Millimeter, Position},
        polyline::simplify_polyline_by,
    };
    simplify_polyline_by(
        path,
        Length::from_unit::<Millimeter>(tolerance_mm),
        |(x, y)| [x, y].map(Position::from_unit::<Millimeter>),
    )
}

fn catmull_rom_resample(path: &[Point2D], samples_per_segment: usize) -> Vec<Point2D> {
    if path.len() < 4 || samples_per_segment == 0 {
        return path.to_vec();
    }

    let mut out = Vec::with_capacity((path.len() - 1) * samples_per_segment + 1);
    out.push(path[0]);

    for idx in 0..path.len() - 1 {
        let p0 = if idx == 0 { path[idx] } else { path[idx - 1] };
        let p1 = path[idx];
        let p2 = path[idx + 1];
        let p3 = if idx + 2 < path.len() {
            path[idx + 2]
        } else {
            path[idx + 1]
        };

        for sample_idx in 1..=samples_per_segment {
            let t = sample_idx as f64 / samples_per_segment as f64;
            out.push(catmull_rom_point(p0, p1, p2, p3, t));
        }
    }

    out
}

fn catmull_rom_point(p0: Point2D, p1: Point2D, p2: Point2D, p3: Point2D, t: f64) -> Point2D {
    let t2 = t * t;
    let t3 = t2 * t;
    let x = 0.5
        * ((2.0 * p1.0)
            + (-p0.0 + p2.0) * t
            + (2.0 * p0.0 - 5.0 * p1.0 + 4.0 * p2.0 - p3.0) * t2
            + (-p0.0 + 3.0 * p1.0 - 3.0 * p2.0 + p3.0) * t3);
    let y = 0.5
        * ((2.0 * p1.1)
            + (-p0.1 + p2.1) * t
            + (2.0 * p0.1 - 5.0 * p1.1 + 4.0 * p2.1 - p3.1) * t2
            + (-p0.1 + 3.0 * p1.1 - 3.0 * p2.1 + p3.1) * t3);
    (x, y)
}

#[cfg(test)]
mod contour_units {
    use super::simplify_polyline;

    #[test]
    fn schematic_tolerance_is_in_mm_and_retains_exact_records() {
        let p = [(0.1, 0.0), (1.0, 0.25), (2.3, 0.0)];
        assert_eq!(simplify_polyline(&p, 0.2), p);
        assert_eq!(simplify_polyline(&p, 0.3), [p[0], p[2]]);
        let turn = [(0.0, 0.0), (3.0, 0.0), (2.0, 0.0)];
        assert_eq!(simplify_polyline(&turn, 0.1), turn);
    }
}
