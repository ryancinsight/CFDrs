//! Staggered grid geometry for finite volume methods.
//!
//! ## Mathematical Invariant
//! For an (nx × ny) staggered grid with spacing (dx, dy):
//! - U-velocity nodes: (nx+1) × ny faces at x = i·dx, y = (j+0.5)·dy
//! - V-velocity nodes: nx × (ny+1) faces at x = (i+0.5)·dx, y = j·dy
//! - Pressure / scalar nodes: nx × ny cells at x = (i+0.5)·dx, y = (j+0.5)·dy
//!
//! Supports non-uniform y-spacing via optional `y_faces` array for resolving
//! extreme contraction ratios (e.g. 45 µm throat in 4 mm channel).
//!
//! This layout satisfies the discrete inf-sup (LBB) condition and prevents
//! checkerboard pressure oscillations without Rhie-Chow correction on the grid itself.
//!
//! ## Reference
//! Harlow, F.H. & Welch, J.E. (1965). Numerical Calculation of Time-Dependent
//! Viscous Incompressible Flow of Fluid with Free Surface. *Physics of Fluids*, 8(12), 2182.

use crate::error::{Error, Result};
use aequitas::systems::si::units::Meter;
use eunomia::RealField;
use eunomia::{FloatElement, NumericElement};
use gaia_cartesian::ExplicitAxis;
use serde::{Deserialize, Serialize};

/// Staggered (MAC) grid descriptor for 2D finite volume methods.
///
/// Stores only the topology and spacing; field data lives in the solver.
/// This is a pure geometry primitive and carries no solver state.
///
/// When `y_faces` is `Some`, the grid is non-uniform in y — use [`StaggeredGrid2D::dy_at`],
/// [`StaggeredGrid2D::y_center`], and [`StaggeredGrid2D::y_v_face`] which dispatch correctly for both cases.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "StaggeredGridWire<T>")]
pub struct StaggeredGrid2D<T: RealField + Copy> {
    /// Number of pressure cells in x
    pub nx: usize,
    /// Number of pressure cells in y
    pub ny: usize,
    /// Uniform cell width \[m]
    pub dx: T,
    /// Uniform (or reference) cell height \[m].
    /// For non-uniform grids, use [`StaggeredGrid2D::dy_at`] for the per-cell height.
    pub dy: T,
    /// Physical domain width (nx * dx) \[m]
    pub lx: T,
    /// Physical domain height \[m]
    pub ly: T,
    /// Non-uniform y-face coordinates (ny+1 entries, from 0 to ly).
    /// When `None`, the grid is uniform in y and `dy` is used everywhere.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_faces: Option<Vec<T>>,
}

// The original wire shape remains valid, including uniform grids that omit faces.
#[derive(Deserialize)]
#[serde(rename = "StaggeredGrid2D")]
struct StaggeredGridWire<T> {
    nx: usize,
    ny: usize,
    dx: T,
    dy: T,
    lx: T,
    ly: T,
    #[serde(default = "Option::default")]
    y_faces: Option<Vec<T>>,
}

impl<T: RealField> TryFrom<StaggeredGridWire<T>> for StaggeredGrid2D<T> {
    type Error = Error;

    fn try_from(wire: StaggeredGridWire<T>) -> Result<Self> {
        let grid = Self {
            nx: wire.nx,
            ny: wire.ny,
            dx: wire.dx,
            dy: wire.dy,
            lx: wire.lx,
            ly: wire.ly,
            y_faces: wire.y_faces,
        };
        grid.validate_geometry()?;
        Ok(grid)
    }
}

impl<T: RealField> StaggeredGrid2D<T> {
    #[inline]
    fn exact_grid_index(value: usize) -> Option<T> {
        const MAX_EXACT_INTEGER_IN_F64: usize = if usize::BITS <= f64::MANTISSA_DIGITS {
            usize::MAX
        } else {
            1usize << f64::MANTISSA_DIGITS
        };
        if value > MAX_EXACT_INTEGER_IN_F64 {
            return None;
        }
        let as_f64 = value as f64;
        let scalar = <T as FloatElement>::from_f64(as_f64);
        (<T as NumericElement>::is_finite(scalar)
            && <T as NumericElement>::to_f64(scalar) == as_f64)
            .then_some(scalar)
    }

    #[inline]
    fn grid_index(value: usize, label: &str) -> T {
        Self::exact_grid_index(value).unwrap_or_else(|| {
            panic!("{label} must be exactly representable in the grid scalar type")
        })
    }

    fn checked_counts(nx: usize, ny: usize) -> Result<[T; 2]> {
        if nx == 0 || ny == 0 {
            return Err(Error::InvalidInput(
                "Grid dimensions must be positive".into(),
            ));
        }
        if nx.checked_add(1).and_then(|u| u.checked_mul(ny)).is_none()
            || ny.checked_add(1).and_then(|v| nx.checked_mul(v)).is_none()
        {
            return Err(Error::InvalidInput(
                "Staggered grid shape overflows usize".into(),
            ));
        }
        // In binary floating point, two consecutive integers are exactly
        // representable only within the range where all smaller counts fit.
        let exact_axis_count = |count| {
            Self::exact_grid_index(count - 1)?;
            Self::exact_grid_index(count)
        };
        let [Some(x), Some(y)] = [exact_axis_count(nx), exact_axis_count(ny)] else {
            return Err(Error::InvalidInput(
                "Every grid index must be exactly representable in the grid scalar type".into(),
            ));
        };
        Ok([x, y])
    }

    fn checked_step(extent: T, count: T) -> Result<T> {
        let step = extent / count;
        if step.is_finite() && step > T::ZERO {
            Ok(step)
        } else {
            Err(Error::InvalidInput(
                "Grid extents and reference spacing must be finite and positive".into(),
            ))
        }
    }

    fn matches_step(stored: T, expected: T) -> bool {
        // Coordinate round trips can perturb the division inputs independently.
        stored.is_finite()
            && stored > T::ZERO
            && (stored - expected).abs() / expected <= T::EPSILON * T::from_f64(4.0)
    }

    fn checked_axis(ny: usize, faces: &[T]) -> Result<ExplicitAxis<'_, T, Meter>> {
        if ny.checked_add(1) != Some(faces.len()) {
            return Err(Error::InvalidInput(format!(
                "Grid with {ny} rows requires ny + 1 y faces, got {}",
                faces.len()
            )));
        }
        let axis = ExplicitAxis::try_from_coordinates(faces)
            .map_err(|error| Error::InvalidInput(format!("Invalid stretched y axis: {error}")))?;
        if axis.bounds()[0] != T::ZERO {
            return Err(Error::InvalidInput(
                "Stretched grid y faces must start at zero metres".into(),
            ));
        }
        Ok(axis)
    }

    /// Construct a uniform grid from cell counts and total domain size.
    ///
    /// # Panics
    ///
    /// Panics if the shape or spacings are invalid or unrepresentable.
    #[must_use]
    pub fn new(nx: usize, ny: usize, lx: T, ly: T) -> Self {
        let [x, y] = Self::checked_counts(nx, ny).expect("invalid uniform grid dimensions");
        let dx = Self::checked_step(lx, x).expect("invalid uniform grid width");
        let dy = Self::checked_step(ly, y).expect("invalid uniform grid height");
        Self {
            nx,
            ny,
            dx,
            dy,
            lx,
            ly,
            y_faces: None,
        }
    }

    /// Construct a grid with explicit y faces in metres.
    ///
    /// # Panics
    ///
    /// Panics when [`Self::try_new_stretched_y`] rejects the geometry.
    #[must_use]
    pub fn new_stretched_y(nx: usize, ny: usize, lx: T, y_face_coords: Vec<T>) -> Self {
        Self::try_new_stretched_y(nx, ny, lx, y_face_coords).expect("invalid stretched grid")
    }

    /// Construct a checked grid with explicit y faces in metres.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid shape or spacing, or when the face array
    /// does not contain `ny + 1` finite, strictly increasing faces starting at zero.
    pub fn try_new_stretched_y(nx: usize, ny: usize, lx: T, y_face_coords: Vec<T>) -> Result<Self> {
        let [x, y] = Self::checked_counts(nx, ny)?;
        let dx = Self::checked_step(lx, x)?;
        let ly = Self::checked_axis(ny, &y_face_coords)?.bounds()[1];
        let dy = Self::checked_step(ly, y)?;
        Ok(Self {
            nx,
            ny,
            dx,
            dy,
            lx,
            ly,
            y_faces: Some(y_face_coords),
        })
    }

    /// Validate the stored explicit axis and borrow its faces without copying.
    ///
    /// Uniform grids return `Ok(None)`. Prepare the view outside query loops.
    ///
    /// # Errors
    ///
    /// Returns an error for malformed faces or a mismatched stored height.
    pub fn try_stretched_y_axis(&self) -> Result<Option<ExplicitAxis<'_, T, Meter>>> {
        self.y_faces
            .as_deref()
            .map(|faces| {
                let axis = Self::checked_axis(self.ny, faces)?;
                if axis.bounds()[1] != self.ly {
                    return Err(Error::InvalidInput(
                        "The final stretched face must equal the stored grid height".into(),
                    ));
                }
                Ok(axis)
            })
            .transpose()
    }

    /// Validate geometry after deserialization or changes to public fields.
    ///
    /// # Errors
    ///
    /// Returns an error if the shape, spacings or explicit faces are invalid,
    /// or if stored reference spacings disagree with the extents and shape.
    pub fn validate_geometry(&self) -> Result<()> {
        let [x, y] = Self::checked_counts(self.nx, self.ny)?;
        if !Self::matches_step(self.dx, Self::checked_step(self.lx, x)?)
            || !Self::matches_step(self.dy, Self::checked_step(self.ly, y)?)
        {
            return Err(Error::InvalidInput(
                "Stored grid spacings disagree with the extents and shape".into(),
            ));
        }
        self.try_stretched_y_axis()?;
        Ok(())
    }

    // ── Per-cell y-spacing ──────────────────────────────────────────────────

    /// Height of pressure cell j.  Returns `y_faces[j+1] - y_faces[j]` for
    /// non-uniform grids, or the uniform `dy` otherwise.
    #[inline]
    pub fn dy_at(&self, j: usize) -> T {
        match &self.y_faces {
            Some(yf) => yf[j + 1] - yf[j],
            None => self.dy,
        }
    }

    /// Distance between the centres of pressure cells j and j+1.
    /// For uniform grids this equals `dy`; for non-uniform grids it is
    /// `(dy[j] + dy[j+1]) / 2`.
    ///
    /// # Panics
    ///
    /// Both grid forms require `j < ny - 1`. A singleton axis has no interior pairs.
    #[inline]
    pub fn dy_face(&self, j: usize) -> T {
        assert!(
            j < self.ny.saturating_sub(1),
            "dy_face needs an interior cell pair"
        );
        let half = <T as FloatElement>::from_f64(0.5);
        match &self.y_faces {
            Some(yf) => {
                let dy_j = yf[j + 1] - yf[j];
                let dy_jp1 = yf[j + 2] - yf[j + 1];
                let sum = dy_j + dy_jp1;
                if sum.is_finite() {
                    sum * half
                } else {
                    (yf[j + 2] - yf[j]) * half
                }
            }
            None => self.dy,
        }
    }

    // ── Pressure cell centres ──────────────────────────────────────────────

    /// x-coordinate of pressure cell centre (i, j)
    #[inline]
    pub fn x_center(&self, i: usize) -> T {
        let half = <T as FloatElement>::from_f64(0.5);
        (Self::grid_index(i, "i") + half) * self.dx
    }

    /// y-coordinate of pressure cell centre at index j.
    /// For non-uniform grids, returns the midpoint of the two bounding faces.
    #[inline]
    pub fn y_center(&self, j: usize) -> T {
        let half = <T as FloatElement>::from_f64(0.5);
        match &self.y_faces {
            Some(yf) => {
                let (lower, upper) = (yf[j], yf[j + 1]);
                let sum = lower + upper;
                if sum.is_finite() {
                    sum * half
                } else {
                    lower * half + upper * half
                }
            }
            None => (Self::grid_index(j, "j") + half) * self.dy,
        }
    }

    // ── U-face (east/west) x-coordinates ──────────────────────────────────

    /// x-coordinate of the U-velocity face between cells (i-1, j) and (i, j)
    #[inline]
    pub fn x_u_face(&self, i: usize) -> T {
        Self::grid_index(i, "i") * self.dx
    }

    // ── V-face (north/south) y-coordinates ────────────────────────────────

    /// y-coordinate of the V-velocity face between cells (i, j-1) and (i, j).
    /// For non-uniform grids, returns `y_faces[j]`.
    #[inline]
    pub fn y_v_face(&self, j: usize) -> T {
        match &self.y_faces {
            Some(yf) => yf[j],
            None => Self::grid_index(j, "j") * self.dy,
        }
    }

    // ── Convenience ───────────────────────────────────────────────────────

    /// Cell-centred index: `j * nx + i`
    #[inline]
    pub fn cell_idx(&self, i: usize, j: usize) -> usize {
        j * self.nx + i
    }

    /// Total number of pressure cells
    #[inline]
    pub fn n_cells(&self) -> usize {
        self.nx * self.ny
    }

    /// True if this grid uses non-uniform y-spacing.
    #[inline]
    pub fn is_stretched_y(&self) -> bool {
        self.y_faces.is_some()
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    #[test]
    fn cell_centres_are_staggered_from_faces() {
        let g = StaggeredGrid2D::<f64>::new(4, 4, 1.0, 1.0);
        // First cell centre at 0.5 * dx = 0.125
        assert_relative_eq!(g.x_center(0), 0.125, epsilon = 1e-12);
        // U-face at i=0 is at x=0.0 (left boundary)
        assert_relative_eq!(g.x_u_face(0), 0.0, epsilon = 1e-12);
        // U-face at i=1 is at x=0.25 (between cells 0 and 1)
        assert_relative_eq!(g.x_u_face(1), 0.25, epsilon = 1e-12);
    }

    #[test]
    fn n_cells_matches_dimensions() {
        let g = StaggeredGrid2D::<f64>::new(8, 6, 2.0, 1.5);
        assert_eq!(g.n_cells(), 48);
    }

    #[test]
    fn uniform_dy_at_matches_dy() {
        let g = StaggeredGrid2D::<f64>::new(4, 4, 1.0, 1.0);
        for j in 0..4 {
            assert_relative_eq!(g.dy_at(j), g.dy, epsilon = 1e-12);
        }
    }

    #[test]
    fn stretched_grid_preserves_domain_height() {
        let yf = vec![0.0, 0.1, 0.3, 0.6, 1.0];
        let g = StaggeredGrid2D::<f64>::new_stretched_y(4, 4, 1.0, yf);
        assert_relative_eq!(g.ly, 1.0, epsilon = 1e-12);
        assert_relative_eq!(g.dy_at(0), 0.1, epsilon = 1e-12);
        assert_relative_eq!(g.dy_at(1), 0.2, epsilon = 1e-12);
        assert_relative_eq!(g.dy_at(2), 0.3, epsilon = 1e-12);
        assert_relative_eq!(g.dy_at(3), 0.4, epsilon = 1e-12);
    }

    #[test]
    fn stretched_y_center_is_midpoint() {
        let yf = vec![0.0, 0.1, 0.3, 0.6, 1.0];
        let g = StaggeredGrid2D::<f64>::new_stretched_y(4, 4, 1.0, yf);
        assert_relative_eq!(g.y_center(0), 0.05, epsilon = 1e-12);
        assert_relative_eq!(g.y_center(1), 0.20, epsilon = 1e-12);
        assert_relative_eq!(g.y_center(2), 0.45, epsilon = 1e-12);
        assert_relative_eq!(g.y_center(3), 0.80, epsilon = 1e-12);
    }

    #[test]
    fn stretched_constructor_rejects_bad_geometry() {
        for faces in [
            vec![0.0, 0.25],
            vec![0.0, 0.75, 0.5],
            vec![0.0, 0.25, 0.25],
            vec![0.0, f64::INFINITY, 1.0],
            vec![0.0, f64::NAN, 1.0],
            vec![2.0, 2.5, 3.0],
        ] {
            assert!(StaggeredGrid2D::try_new_stretched_y(4, 2, 1.0, faces).is_err());
        }
        assert!(StaggeredGrid2D::try_new_stretched_y(4, 1, f64::INFINITY, vec![0.0, 1.0]).is_err());
        assert!(StaggeredGrid2D::try_new_stretched_y(4, usize::MAX, 1.0_f64, vec![]).is_err());
        for nx in [16_777_217, 16_777_218] {
            assert!(StaggeredGrid2D::try_new_stretched_y(nx, 1, 1.0_f32, vec![0.0, 1.0]).is_err());
        }
        let grid = StaggeredGrid2D::new_stretched_y(16_777_216, 1, 1.0_f32, vec![0.0, 1.0]);
        assert_relative_eq!(grid.x_u_face(grid.nx), grid.lx);
    }

    #[test]
    fn dy_face_contract_matches_for_both_grid_forms() {
        for grid in [
            StaggeredGrid2D::new(4, 2, 1.0_f64, 1.0),
            StaggeredGrid2D::new_stretched_y(4, 2, 1.0_f64, vec![0.0, 0.25, 1.0]),
        ] {
            assert_relative_eq!(grid.dy_face(0), 0.5);
            assert!(std::panic::catch_unwind(|| grid.dy_face(1)).is_err());
            assert!(std::panic::catch_unwind(|| grid.dy_face(usize::MAX)).is_err());
        }
        for grid in [
            StaggeredGrid2D::new(4, 1, 1.0_f64, 1.0),
            StaggeredGrid2D::new_stretched_y(4, 1, 1.0_f64, vec![0.0, 1.0]),
        ] {
            assert!(std::panic::catch_unwind(|| grid.dy_face(0)).is_err());
        }
    }

    #[test]
    fn legacy_json_grids_keep_the_wire_shape_and_validate_geometry() {
        let uniform = serde_json::json!({"nx":4,"ny":2,"dx":0.25,"dy":0.5,"lx":1.0,"ly":1.0});
        let decoded: StaggeredGrid2D<f64> =
            serde_json::from_value(uniform.clone()).expect("valid legacy uniform grid");
        assert!(!decoded.is_stretched_y());
        assert_eq!(
            serde_json::to_value(decoded).expect("serialize unchanged fields"),
            uniform
        );
        let mut adjacent_spacing = uniform.clone();
        adjacent_spacing["dx"] = serde_json::json!(0.25_f64.next_up());
        assert!(serde_json::from_value::<StaggeredGrid2D<f64>>(adjacent_spacing).is_ok());
        let mut stretched = uniform;
        stretched["y_faces"] = serde_json::json!([0.0, 0.25, 1.0]);
        let decoded: StaggeredGrid2D<f64> =
            serde_json::from_value(stretched.clone()).expect("valid legacy stretched grid");
        let axis = decoded
            .try_stretched_y_axis()
            .expect("validated faces")
            .expect("stretched axis");
        assert_eq!(axis.locate(0.30), Some(1));
        assert_relative_eq!(axis.cell_width(1).expect("second cell"), 0.75);
        assert_eq!(
            serde_json::to_value(decoded).expect("serialize unchanged fields"),
            stretched
        );
        for bad_faces in [
            serde_json::json!([0.0, 1.5, 1.0]),
            serde_json::json!([0.0, 0.25, 1.5]),
            serde_json::json!([0.0, 1.0]),
        ] {
            stretched["y_faces"] = bad_faces;
            assert!(serde_json::from_value::<StaggeredGrid2D<f64>>(stretched.clone()).is_err());
        }
        stretched["y_faces"] = serde_json::json!([0.0, 0.25, 1.0]);
        stretched["dy"] = serde_json::json!(0.25);
        assert!(serde_json::from_value::<StaggeredGrid2D<f64>>(stretched).is_err());
    }

    #[test]
    fn legacy_json_preserves_adjacent_binary64_faces() {
        let legacy = r#"{"nx":4,"ny":2,"dx":0.25,"dy":0.4659750506906274,"lx":1.0,"ly":0.9319501013812548,"y_faces":[0.0,0.9319501013812547,0.9319501013812548]}"#;
        let grid: StaggeredGrid2D<f64> =
            serde_json::from_str(legacy).expect("valid adjacent legacy faces");
        let encoded = serde_json::to_string(&grid).expect("serialize valid grid");
        let restored: StaggeredGrid2D<f64> =
            serde_json::from_str(&encoded).expect("round trip preserves adjacent faces");
        let upper = 0.931_950_101_381_254_8_f64;
        assert_eq!(restored.y_v_face(1).to_bits(), upper.next_down().to_bits());
        assert_eq!(restored.y_v_face(2).to_bits(), upper.to_bits());
    }

    #[test]
    fn stretched_queries_stay_finite_at_large_coordinates() {
        let interior = 3.0 * 2.0_f64.powi(970);
        let spacing_grid =
            StaggeredGrid2D::new_stretched_y(1, 2, 1.0, vec![0.0, interior, f64::MAX]);
        assert_eq!(
            spacing_grid.dy_face(0).to_bits(),
            (f64::MAX * 0.5).to_bits()
        );
        let axis = StaggeredGrid2D::new_stretched_y(1, 2, 1.0, vec![0.0, f64::MAX * 0.5, f64::MAX]);
        let center = axis.y_center(1);
        assert!(center.is_finite());
        assert_eq!(
            center.to_bits(),
            axis.try_stretched_y_axis()
                .expect("validated faces")
                .expect("stretched axis")
                .cell_center(1)
                .expect("second cell")
                .to_bits()
        );
    }
}
