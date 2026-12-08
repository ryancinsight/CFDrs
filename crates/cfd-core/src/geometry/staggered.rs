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
use aequitas::systems::si::{quantities::Length, units::Meter};
use eunomia::{FloatElement, RealField};
use gaia_cartesian::{ExplicitAxis, uniform_displacement, uniform_interval_spacing};
use serde::{Deserialize, Serialize};

/// Staggered (MAC) grid descriptor for 2D finite volume methods.
///
/// Stores only the topology and spacing; field data lives in the solver.
/// This is a pure geometry primitive and carries no solver state.
///
/// When `y_faces` is `Some`, the grid is non-uniform in y — use [`StaggeredGrid2D::dy_at`],
/// [`StaggeredGrid2D::y_center`], and [`StaggeredGrid2D::y_v_face`] which dispatch correctly for both cases.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "StaggeredGridData<T>")]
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

#[derive(Deserialize)]
struct StaggeredGridData<T> {
    nx: usize,
    ny: usize,
    dx: T,
    dy: T,
    lx: T,
    ly: T,
    #[serde(default)]
    y_faces: Option<Vec<T>>,
}

impl<T: RealField> TryFrom<StaggeredGridData<T>> for StaggeredGrid2D<T> {
    type Error = Error;

    fn try_from(data: StaggeredGridData<T>) -> Result<Self> {
        let grid = Self {
            nx: data.nx,
            ny: data.ny,
            dx: data.dx,
            dy: data.dy,
            lx: data.lx,
            ly: data.ly,
            y_faces: data.y_faces,
        };
        grid.validate_geometry()?;
        Ok(grid)
    }
}

impl<T: RealField> StaggeredGrid2D<T> {
    #[inline]
    fn try_grid_index(value: usize, label: &str) -> Result<T> {
        let binary64 = f64::from_count(value);
        let native = T::from_f64(binary64);
        if u64::try_from(value).is_ok_and(|count| count <= 1_u64 << f64::MANTISSA_DIGITS)
            && native.is_finite()
            && native.to_f64() == binary64
        {
            Ok(native)
        } else {
            Err(Error::InvalidConfiguration(format!(
                "{label} must be exactly representable in the grid scalar type"
            )))
        }
    }

    #[inline]
    fn grid_index(value: usize, label: &str) -> T {
        Self::try_grid_index(value, label).expect("grid index fits the scalar")
    }

    /// Construct a uniform MAC grid from counts and Aequitas domain lengths.
    /// # Errors
    /// Returns an error for invalid extents, counts or computed spacing.
    pub fn try_new_typed(nx: usize, ny: usize, lx: Length<T>, ly: Length<T>) -> Result<Self> {
        Self::from_extents(nx, ny, lx, ly, None)
    }

    /// Construct a uniform grid using domain extents in metres.
    /// # Panics
    /// Panics for invalid counts, domain extents or spacing.
    #[must_use]
    pub fn new(nx: usize, ny: usize, lx: T, ly: T) -> Self {
        Self::try_new_typed(nx, ny, Length::from_base(lx), Length::from_base(ly))
            .expect("valid uniform MAC grid")
    }

    /// Construct a stretched grid from a typed width and face coordinates in metres.
    /// # Errors
    /// Returns an error for malformed faces, invalid counts or invalid spacing.
    pub fn try_new_stretched_y(
        nx: usize,
        ny: usize,
        lx: Length<T>,
        y_faces: Vec<T>,
    ) -> Result<Self> {
        let upper = Self::validated_y_upper(ny, &y_faces)?;
        Self::from_extents(nx, ny, lx, Length::from_base(upper), Some(y_faces))
    }

    /// Construct a stretched grid from Aequitas lengths.
    /// # Errors
    /// Returns an error for malformed faces, invalid counts or invalid spacing.
    pub fn try_new_stretched_y_typed(
        nx: usize,
        ny: usize,
        lx: Length<T>,
        y_faces: Vec<Length<T>>,
    ) -> Result<Self> {
        Self::try_new_stretched_y(
            nx,
            ny,
            lx,
            y_faces.into_iter().map(|face| *face.as_base()).collect(),
        )
    }

    /// Construct a stretched grid using metres for lengths and face coordinates.
    /// # Panics
    /// Panics for invalid counts, extents, spacing or non-monotone faces.
    #[must_use]
    pub fn new_stretched_y(nx: usize, ny: usize, lx: T, y_faces: Vec<T>) -> Self {
        Self::try_new_stretched_y(nx, ny, Length::from_base(lx), y_faces)
            .expect("valid stretched MAC grid")
    }

    fn from_extents(
        nx: usize,
        ny: usize,
        lx: Length<T>,
        ly: Length<T>,
        y_faces: Option<Vec<T>>,
    ) -> Result<Self> {
        let (nx_scalar, ny_scalar) = Self::validate_counts(nx, ny)?;
        let grid = Self {
            nx,
            ny,
            dx: *uniform_interval_spacing(lx, nx_scalar).as_base(),
            dy: *uniform_interval_spacing(ly, ny_scalar).as_base(),
            lx: *lx.as_base(),
            ly: *ly.as_base(),
            y_faces,
        };
        grid.validate_lengths()?;
        Ok(grid)
    }

    fn validate_counts(nx: usize, ny: usize) -> Result<(T, T)> {
        if nx == 0
            || ny == 0
            || nx.checked_add(1).is_none()
            || ny.checked_add(1).is_none()
            || nx.checked_add(1).and_then(|x| x.checked_mul(ny)).is_none()
            || ny.checked_add(1).and_then(|y| nx.checked_mul(y)).is_none()
        {
            return Err(Error::InvalidConfiguration("invalid MAC grid shape".into()));
        }
        Ok((
            Self::try_grid_index(nx, "nx")?,
            Self::try_grid_index(ny, "ny")?,
        ))
    }

    fn validate_lengths(&self) -> Result<()> {
        if [self.dx, self.dy, self.lx, self.ly]
            .into_iter()
            .any(|length| !length.is_finite() || length <= T::ZERO)
        {
            return Err(Error::InvalidConfiguration(
                "MAC grid extents and spacings must be finite and positive".into(),
            ));
        }
        Ok(())
    }

    fn validated_y_upper(ny: usize, faces: &[T]) -> Result<T> {
        if ny.checked_add(1) != Some(faces.len()) {
            return Err(Error::InvalidConfiguration(
                "stretched MAC grids need ny + 1 faces".into(),
            ));
        }
        let axis = ExplicitAxis::<_, Meter>::try_from_coordinates(faces)
            .map_err(|error| Error::InvalidConfiguration(error.to_string()))?;
        let [lower, upper] = axis.bounds();
        if lower != T::ZERO {
            return Err(Error::InvalidConfiguration(
                "the first stretched MAC face must be at zero".into(),
            ));
        }
        Ok(upper)
    }

    /// Validate the grid at a deserialization or solver boundary.
    /// # Errors
    /// Returns an error for inconsistent dimensions, lengths or stretched faces.
    pub fn validate_geometry(&self) -> Result<()> {
        Self::validate_counts(self.nx, self.ny)?;
        self.validate_lengths()?;
        if let Some(faces) = &self.y_faces {
            if Self::validated_y_upper(self.ny, faces)? != self.ly {
                return Err(Error::InvalidConfiguration(
                    "the final stretched MAC face must equal the domain height".into(),
                ));
            }
        }
        Ok(())
    }

    /// Height of pressure cell `j` in metres.
    #[inline]
    pub fn dy_at(&self, j: usize) -> T {
        match &self.y_faces {
            Some(faces) => ExplicitAxis::<_, Meter>::cell_width_at(faces, j)
                .expect("pressure cell j is in the stretched grid"),
            None => self.dy,
        }
    }

    /// Distance in metres between pressure cell centers `j` and `j + 1`.
    /// # Panics
    /// Panics without an interior pair. The valid range is `j < ny - 1`.
    #[inline]
    pub fn dy_face(&self, j: usize) -> T {
        assert!(
            j < self.ny.saturating_sub(1),
            "missing interior y-cell pair"
        );
        match &self.y_faces {
            Some(faces) => ExplicitAxis::<_, Meter>::center_spacing_from_widths_at(faces, j)
                .expect("interior pressure cell pair is in the stretched grid"),
            None => self.dy,
        }
    }

    /// X coordinate of a pressure center in metres.
    #[inline]
    pub fn x_center(&self, i: usize) -> T {
        *uniform_displacement(
            Self::grid_index(i, "i") + T::from_f64(0.5),
            Length::from_base(self.dx),
        )
        .as_base()
    }

    /// Y coordinate of a pressure center in metres.
    #[inline]
    pub fn y_center(&self, j: usize) -> T {
        match &self.y_faces {
            Some(faces) => ExplicitAxis::<_, Meter>::cell_center_at(faces, j)
                .expect("pressure cell j is in the stretched grid"),
            None => *uniform_displacement(
                Self::grid_index(j, "j") + T::from_f64(0.5),
                Length::from_base(self.dy),
            )
            .as_base(),
        }
    }

    /// X coordinate of a U-velocity face in metres.
    #[inline]
    pub fn x_u_face(&self, i: usize) -> T {
        *uniform_displacement(Self::grid_index(i, "i"), Length::from_base(self.dx)).as_base()
    }

    /// Y coordinate of a V-velocity face in metres.
    #[inline]
    pub fn y_v_face(&self, j: usize) -> T {
        match &self.y_faces {
            Some(faces) => faces[j],
            None => *uniform_displacement(Self::grid_index(j, "j"), Length::from_base(self.dy))
                .as_base(),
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
    fn typed_stretched_venturi_cells_close_the_domain() {
        let width = Length::from_unit::<aequitas::systems::si::units::Millimeter>(4.0_f64);
        let faces = [0.0, 0.045, 0.18, 0.9, 2.0]
            .map(Length::from_unit::<aequitas::systems::si::units::Millimeter>);
        let grid = StaggeredGrid2D::try_new_stretched_y_typed(7, 4, width, faces.to_vec())
            .expect("valid stretched cross-section");
        let mut total = 0.0;
        for j in 0..grid.ny {
            let width = grid.dy_at(j);
            assert!(width > 0.0);
            assert_relative_eq!(
                grid.y_center(j) - grid.y_v_face(j),
                width * 0.5,
                epsilon = 1e-18
            );
            total += width;
        }
        assert_relative_eq!(total * grid.lx, grid.lx * grid.ly, epsilon = 1e-19);
        assert_eq!(grid.cell_idx(6, 3), 27);
    }

    #[test]
    fn both_grid_forms_reject_a_missing_interior_pair() {
        let uniform = StaggeredGrid2D::new(4, 1, 1.0_f32, 1.0);
        let stretched = StaggeredGrid2D::new_stretched_y(4, 1, 1.0_f32, vec![0.0, 1.0]);
        for grid in [&uniform, &stretched] {
            assert!(std::panic::catch_unwind(|| grid.dy_face(0)).is_err());
        }
    }

    #[test]
    fn malformed_faces_are_rejected_at_construction_and_admission() {
        let lx = Length::from_base(1.0_f64);
        for faces in [
            vec![0.0, 0.5, 0.2],
            vec![0.0, 0.0, 1.0],
            vec![0.0, f64::NAN, 1.0],
            vec![0.0, 0.2, f64::INFINITY],
            vec![1.0, 1.5, 2.0],
        ] {
            assert!(StaggeredGrid2D::try_new_stretched_y(2, 2, lx, faces.clone()).is_err());
            let mut grid = StaggeredGrid2D::new(2, 2, 1.0, 1.0);
            grid.y_faces = Some(faces);
            assert!(grid.validate_geometry().is_err());
        }

        let legacy = r#"{"nx":2,"ny":2,"dx":0.5,"dy":0.5,"lx":1.0,"ly":1.0}"#;
        let grid: StaggeredGrid2D<f64> = serde_json::from_str(legacy).expect("legacy uniform grid");
        assert!(!grid.is_stretched_y());
        let malformed = legacy.replace("}", r#","y_faces":[0.0,1.5,1.0]}"#);
        assert!(serde_json::from_str::<StaggeredGrid2D<f64>>(&malformed).is_err());
    }
}
