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
use eunomia::RealField;
use eunomia::{FloatElement, NumericElement};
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
        let step = *uniform_interval_spacing(Length::from_base(extent), count).as_base();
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
        Self::try_new_typed(nx, ny, Length::from_base(lx), Length::from_base(ly))
            .expect("invalid uniform grid")
    }

    /// Construct a uniform staggered grid from typed domain extents.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid or unrepresentable counts or spacings.
    pub fn try_new_typed(nx: usize, ny: usize, lx: Length<T>, ly: Length<T>) -> Result<Self> {
        let [x, y] = Self::checked_counts(nx, ny)?;
        let lx = *lx.as_base();
        let ly = *ly.as_base();
        let dx = Self::checked_step(lx, x)?;
        let dy = Self::checked_step(ly, y)?;
        Ok(Self {
            nx,
            ny,
            dx,
            dy,
            lx,
            ly,
            y_faces: None,
        })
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

    /// Construct a stretched staggered grid from a typed width and face coordinates.
    ///
    /// # Errors
    ///
    /// Returns an error for invalid counts, spacings, or face coordinates.
    pub fn try_new_stretched_y_typed(
        nx: usize,
        ny: usize,
        lx: Length<T>,
        y_face_coords: Vec<Length<T>>,
    ) -> Result<Self> {
        let faces = y_face_coords
            .into_iter()
            .map(|face| *face.as_base())
            .collect();
        Self::try_new_stretched_y(nx, ny, *lx.as_base(), faces)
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
            Some(yf) => ExplicitAxis::<T, Meter>::cell_width_at(yf, j)
                .expect("pressure cell index must be in the stretched grid"),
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
        match &self.y_faces {
            Some(yf) => ExplicitAxis::<T, Meter>::center_spacing_from_widths_at(yf, j)
                .expect("pressure cell pair must be in the stretched grid"),
            None => self.dy,
        }
    }

    // ── Pressure cell centres ──────────────────────────────────────────────

    /// x-coordinate of pressure cell centre (i, j)
    #[inline]
    pub fn x_center(&self, i: usize) -> T {
        let half = <T as FloatElement>::from_f64(0.5);
        *uniform_displacement(Self::grid_index(i, "i") + half, Length::from_base(self.dx)).as_base()
    }

    /// y-coordinate of pressure cell centre at index j.
    /// For non-uniform grids, returns the midpoint of the two bounding faces.
    #[inline]
    pub fn y_center(&self, j: usize) -> T {
        let half = <T as FloatElement>::from_f64(0.5);
        match &self.y_faces {
            Some(yf) => ExplicitAxis::<T, Meter>::cell_center_at(yf, j)
                .expect("pressure cell index must be in the stretched grid"),
            None => {
                *uniform_displacement(Self::grid_index(j, "j") + half, Length::from_base(self.dy))
                    .as_base()
            }
        }
    }

    // ── U-face (east/west) x-coordinates ──────────────────────────────────

    /// x-coordinate of the U-velocity face between cells (i-1, j) and (i, j)
    #[inline]
    pub fn x_u_face(&self, i: usize) -> T {
        *uniform_displacement(Self::grid_index(i, "i"), Length::from_base(self.dx)).as_base()
    }

    // ── V-face (north/south) y-coordinates ────────────────────────────────

    /// y-coordinate of the V-velocity face between cells (i, j-1) and (i, j).
    /// For non-uniform grids, returns `y_faces[j]`.
    #[inline]
    pub fn y_v_face(&self, j: usize) -> T {
        match &self.y_faces {
            Some(yf) => yf[j],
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
#[path = "staggered_tests.rs"]
mod tests;
