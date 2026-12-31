//! Scheme import: read millifluidic chip designs from cfd-schematics JSON.
//!
//! Provides two import paths:
//!
//! 1. **Raw JSON** — `import_schematic()` parses a simple JSON format with
//!    `substrate` and `channels` keys (no dependency on `cfd-schematics`).
//!
//! 2. **`cfd-schematics` interchange** — `from_blueprint()` converts
//!    a `cfd_schematics::domain::model::NetworkBlueprint` into a `Schematic` that the
//!    channel/sweep pipeline can mesh directly.

use std::io::Read;

use aequitas::systems::si::quantities::Length;
use aequitas::systems::si::units::Millimeter;
use cfd_mesh::application::channel::path::ChannelPath;
use cfd_mesh::application::channel::profile::ChannelProfile;
use cfd_mesh::domain::core::error::{MeshError, MeshResult};
use cfd_mesh::domain::core::scalar::{Point3r, Real};

/// A parsed channel definition from a schematic.
#[derive(Clone, Debug)]
pub struct ChannelDef {
    /// Channel identifier.
    pub id: String,
    /// Channel path (centerline).
    pub path: ChannelPath,
    /// Channel cross-section profile.
    pub profile: ChannelProfile,
    /// Optional width scaling factors along the path (for variable-width channels).
    pub width_scales: Option<Vec<Real>>,
}

/// A parsed substrate definition.
#[derive(Clone, Debug)]
pub struct SubstrateDef {
    /// Width (X).
    pub width: Real,
    /// Depth (Y).
    pub depth: Real,
    /// Height (Z).
    pub height: Real,
    /// Origin.
    pub origin: Point3r,
}

/// A fully parsed millifluidic schematic.
#[derive(Clone, Debug)]
pub struct Schematic {
    /// Substrate definition.
    pub substrate: SubstrateDef,
    /// Channel definitions.
    pub channels: Vec<ChannelDef>,
}

/// Import a schematic from a JSON reader.
///
/// Expected JSON format:
/// ```json
/// {
///   "substrate": { "width": 30.0, "depth": 20.0, "height": 10.0 },
///   "channels": [
///     {
///       "id": "ch1",
///       "diameter": 1.0,
///       "segments": 16,
///       "path": [[0,0,5], [10,0,5], [20,0,5]]
///     }
///   ]
/// }
/// ```
///
/// # Errors
/// Returns `Err` if the JSON is malformed or missing required fields.
pub fn import_schematic<R: Read>(reader: R) -> MeshResult<Schematic> {
    let value: serde_json::Value = serde_json::from_reader(reader).map_err(MeshError::Json)?;

    let substrate = parse_substrate(&value)?;
    let channels = parse_channels(&value)?;

    Ok(Schematic {
        substrate,
        channels,
    })
}

fn parse_substrate(value: &serde_json::Value) -> MeshResult<SubstrateDef> {
    let sub = value
        .get("substrate")
        .ok_or_else(|| MeshError::Other("missing 'substrate' key".to_string()))?;

    let width = sub["width"]
        .as_f64()
        .ok_or_else(|| MeshError::Other("missing substrate width".to_string()))?
        as Real;
    let depth = sub["depth"]
        .as_f64()
        .ok_or_else(|| MeshError::Other("missing substrate depth".to_string()))?
        as Real;
    let height = sub["height"]
        .as_f64()
        .ok_or_else(|| MeshError::Other("missing substrate height".to_string()))?
        as Real;

    let origin = sub.get("origin").map_or_else(
        || Ok(Point3r::origin()),
        |o| parse_point(o, "substrate origin"),
    )?;

    Ok(SubstrateDef {
        width,
        depth,
        height,
        origin,
    })
}

/// Parse a `[x, y, z]` array into a point.
///
/// Every coordinate is required: a missing or non-numeric component is an
/// error, never a silent zero, since a defaulted coordinate relocates the
/// geometry without any signal to the caller.
fn parse_point(value: &serde_json::Value, what: &str) -> MeshResult<Point3r> {
    let components = value
        .as_array()
        .ok_or_else(|| MeshError::Other(format!("{what} must be an array")))?;
    let coordinate = |index: usize| {
        components
            .get(index)
            .and_then(serde_json::Value::as_f64)
            .map(|component| component as Real)
            .ok_or_else(|| MeshError::Other(format!("{what} coordinate {index} must be numeric")))
    };
    if components.len() != 3 {
        return Err(MeshError::Other(format!(
            "{what} must have exactly 3 coordinates, found {}",
            components.len()
        )));
    }
    Ok(Point3r::new(coordinate(0)?, coordinate(1)?, coordinate(2)?))
}

fn parse_channels(value: &serde_json::Value) -> MeshResult<Vec<ChannelDef>> {
    let channels = value
        .get("channels")
        .and_then(|c| c.as_array())
        .ok_or_else(|| MeshError::Other("missing 'channels' array".to_string()))?;

    let mut defs = Vec::with_capacity(channels.len());

    for ch in channels {
        let id = ch["id"].as_str().unwrap_or("unnamed").to_string();

        let diameter = ch["diameter"]
            .as_f64()
            .ok_or_else(|| MeshError::Other("missing channel diameter".to_string()))?
            as Real;
        let segments = ch["segments"]
            .as_u64()
            .map_or(Ok(16), usize::try_from)
            .map_err(|_| MeshError::Other("channel segments exceed platform limits".to_string()))?;

        let path_arr = ch["path"]
            .as_array()
            .ok_or_else(|| MeshError::Other("missing channel path".to_string()))?;

        let points: Vec<Point3r> = path_arr
            .iter()
            .map(|p| parse_point(p, "path point"))
            .collect::<MeshResult<Vec<_>>>()?;

        defs.push(ChannelDef {
            id,
            path: ChannelPath::new(points).map_err(|error| MeshError::ChannelError {
                message: format!("invalid schematic channel path: {error}"),
            })?,
            profile: ChannelProfile::Circular {
                radius: Length::from_unit::<Millimeter>(diameter / 2.0),
                segments,
            },
            width_scales: None,
        });
    }

    Ok(defs)
}

// =========================================================================
// cfd-schematics bridge
// =========================================================================

/// Convert a `cfd_schematics::domain::model::NetworkBlueprint` into a `Schematic`.
///
/// 2D channel centerlines are lifted to 3D at `z = height / 2` so channels
/// run through the centre of the substrate.
///
/// # Arguments
/// - `blueprint` — the network blueprint from `cfd_schematics`
/// - `height` — substrate height in mm (also used as z-centering)
/// - `channel_segments` — number of cross-section segments per channel
///
/// # Errors
/// Returns `Err` if a channel references an unknown node, has an
/// unsupported cross-section type, or has a centerline that is not a valid
/// channel path (non-finite or coincident consecutive points).
pub fn from_blueprint(
    blueprint: &cfd_schematics::domain::model::NetworkBlueprint,
    height: Real,
    channel_segments: usize,
) -> MeshResult<Schematic> {
    let (bw, bd) = blueprint.box_dims;

    let substrate = SubstrateDef {
        width: bw as Real,
        depth: bd as Real,
        height,
        origin: Point3r::origin(),
    };

    let mut channels = Vec::with_capacity(blueprint.channels.len());
    let node_points: hashbrown::HashMap<&str, (f64, f64)> = blueprint
        .nodes
        .iter()
        .map(|node| (node.id.as_str(), node.point))
        .collect();

    for ch in &blueprint.channels {
        let centerline_2d: Vec<(f64, f64)> = match ch.path.as_slice() {
            [] => node_points
                .get(ch.from.as_str())
                .zip(node_points.get(ch.to.as_str()))
                .map_or_else(Vec::new, |(&start, &end)| vec![start, end]),
            [midpoint] => {
                let mut points = Vec::with_capacity(3);
                if let Some(&start) = node_points.get(ch.from.as_str()) {
                    points.push(start);
                }
                points.push(*midpoint);
                if let Some(&end) = node_points.get(ch.to.as_str()) {
                    points.push(end);
                }
                points
            }
            points => points.to_vec(),
        };

        if centerline_2d.len() < 2 {
            continue;
        }

        let mid_z = height / 2.0;

        // Lift 2D centerline to 3D at z = mid_z
        let points: Vec<Point3r> = centerline_2d
            .iter()
            .map(|&(x, y)| Point3r::new(x as Real, y as Real, mid_z))
            .collect();

        let mut width_scales = None;

        let profile = if let Some(vg) = &ch.venturi_geometry {
            let inlet_w = (vg.inlet_width_m.into_base() * 1000.0) as Real;
            let throat_w = (vg.throat_width_m.into_base() * 1000.0) as Real;
            let outlet_w = (vg.outlet_width_m.into_base() * 1000.0) as Real;

            // Reconstruct frustum width profile matching the lifted centerline.
            let n = centerline_2d.len();
            let mut scales = Vec::with_capacity(n);
            for idx in 0..n {
                let t = idx as f64 / (n - 1).max(1) as f64;
                let w = if t <= 0.5 {
                    let local = t / 0.5;
                    inlet_w + (throat_w - inlet_w) * local as Real
                } else {
                    let local = (t - 0.5) / 0.5;
                    throat_w + (outlet_w - throat_w) * local as Real
                };
                scales.push(w / inlet_w);
            }
            width_scales = Some(scales);

            ChannelProfile::Rectangular {
                width: vg.inlet_width_m,
                height: match ch.cross_section {
                    cfd_schematics::domain::model::CrossSectionSpec::Rectangular {
                        height_m,
                        ..
                    } => height_m,
                    cfd_schematics::domain::model::CrossSectionSpec::Circular { .. } => {
                        vg.inlet_width_m
                    }
                },
            }
        } else {
            match ch.cross_section {
                cfd_schematics::domain::model::CrossSectionSpec::Circular { diameter_m } => {
                    ChannelProfile::Circular {
                        radius: Length::from_base(diameter_m.into_base() / 2.0),
                        segments: channel_segments,
                    }
                }
                cfd_schematics::domain::model::CrossSectionSpec::Rectangular {
                    width_m,
                    height_m,
                } => ChannelProfile::Rectangular {
                    width: width_m,
                    height: height_m,
                },
            }
        };

        channels.push(ChannelDef {
            id: ch.id.as_str().to_string(),
            path: ChannelPath::new(points).map_err(|error| MeshError::ChannelError {
                message: format!(
                    "invalid blueprint channel path `{}`: {error}",
                    ch.id.as_str()
                ),
            })?,
            profile,
            width_scales,
        });
    }

    if channels.is_empty() {
        return Err(MeshError::ChannelError {
            message: "no channels with >= 2 centerline points".to_string(),
        });
    }

    Ok(Schematic {
        substrate,
        channels,
    })
}

#[cfg(test)]
mod tests {
    use super::import_schematic;
    use cfd_mesh::domain::core::error::MeshError;

    fn schematic_json(origin: &str, path: &str) -> String {
        format!(
            r#"{{"substrate": {{"width": 30.0, "depth": 20.0, "height": 10.0{origin}}},
                "channels": [{{"id": "ch1", "diameter": 1.0, "segments": 8, "path": {path}}}]}}"#
        )
    }

    fn import_error(json: &str) -> String {
        match import_schematic(json.as_bytes()) {
            Ok(_) => panic!("schematic must be rejected: {json}"),
            Err(error) => error.to_string(),
        }
    }

    #[test]
    fn imports_every_coordinate_as_written() {
        let json = schematic_json(
            r#", "origin": [1.0, 2.0, 3.0]"#,
            "[[0, 0, 5], [10, 0, 5], [20, 4, 5]]",
        );
        let schematic = import_schematic(json.as_bytes()).expect("well-formed schematic imports");
        let origin = schematic.substrate.origin;
        assert_eq!((origin.x, origin.y, origin.z), (1.0, 2.0, 3.0));
        let points: Vec<_> = schematic.channels[0]
            .path
            .points()
            .iter()
            .map(|point| (point.x, point.y, point.z))
            .collect();
        assert_eq!(
            points,
            [(0.0, 0.0, 5.0), (10.0, 0.0, 5.0), (20.0, 4.0, 5.0)]
        );
    }

    #[test]
    fn rejects_a_path_point_missing_a_coordinate() {
        let message = import_error(&schematic_json("", "[[0, 0, 5], [10, 0]]"));
        assert_eq!(
            message,
            "path point must have exactly 3 coordinates, found 2"
        );
    }

    #[test]
    fn rejects_a_non_numeric_path_coordinate() {
        let message = import_error(&schematic_json("", r#"[[0, 0, 5], [10, "x", 5]]"#));
        assert_eq!(message, "path point coordinate 1 must be numeric");
    }

    #[test]
    fn rejects_a_short_substrate_origin() {
        let message = import_error(&schematic_json(
            r#", "origin": [1.0, 2.0]"#,
            "[[0, 0, 5], [10, 0, 5]]",
        ));
        assert_eq!(
            message,
            "substrate origin must have exactly 3 coordinates, found 2"
        );
    }

    #[test]
    fn reports_a_degenerate_path_instead_of_panicking() {
        let json = schematic_json("", "[[0, 0, 5], [0, 0, 5]]");
        let error = import_schematic(json.as_bytes()).err();
        assert!(
            matches!(&error, Some(MeshError::ChannelError { message }) if message.starts_with("invalid schematic channel path")),
            "coincident points must surface as a channel error, got {error:?}"
        );
    }
}
