//! CSV data types and structures

use aequitas::systems::si::quantities::Time;
use cfd_core::time::{self, Instant};
use eunomia::{FloatElement, RealField};
use serde::{Deserialize, Deserializer, Serialize, Serializer};

/// One CSV sample.
///
/// Simulation time and the iteration count are separate fields. A single
/// scalar used to mean either, so a restart could read an iteration as seconds.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(bound(
    serialize = "T: serde::Serialize + FloatElement",
    deserialize = "T: serde::Deserialize<'de> + FloatElement"
))]
pub struct CsvRecord<T: RealField + FloatElement> {
    /// Simulation time point, stored as SI seconds.
    #[serde(serialize_with = "time::serialize_instant")]
    #[serde(deserialize_with = "time::deserialize_instant")]
    pub time: Instant<T>,
    /// Iteration count. This is not a time.
    pub iteration: usize,
    /// Data values
    pub values: Vec<T>,
}

/// Field data structure for 2D/3D fields
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct FieldData<T: RealField> {
    /// X coordinates
    pub x: Vec<T>,
    /// Y coordinates
    pub y: Vec<T>,
    /// Z coordinates (optional)
    pub z: Option<Vec<T>>,
    /// Field values
    pub field: Vec<T>,
    /// Field name
    pub name: String,
}

/// Time series data structure
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(bound(
    serialize = "T: serde::Serialize + FloatElement",
    deserialize = "T: serde::Deserialize<'de> + FloatElement"
))]
pub struct TimeSeriesData<T: RealField + FloatElement> {
    /// Simulation time points, stored as SI seconds.
    #[serde(serialize_with = "serialize_instants")]
    #[serde(deserialize_with = "deserialize_instants")]
    pub time: Vec<Instant<T>>,
    /// Data columns
    pub data: Vec<Vec<T>>,
    /// Column headers
    pub headers: Vec<String>,
}

impl<T: RealField> FieldData<T> {
    /// Create new 2D field data
    pub fn new_2d(x: Vec<T>, y: Vec<T>, field: Vec<T>, name: String) -> Self {
        Self {
            x,
            y,
            z: None,
            field,
            name,
        }
    }

    /// Create new 3D field data
    pub fn new_3d(x: Vec<T>, y: Vec<T>, z: Vec<T>, field: Vec<T>, name: String) -> Self {
        Self {
            x,
            y,
            z: Some(z),
            field,
            name,
        }
    }

    /// Check if data is 3D
    pub fn is_3d(&self) -> bool {
        self.z.is_some()
    }

    /// Get number of points
    pub fn num_points(&self) -> usize {
        self.field.len()
    }
}

impl<T: RealField + FloatElement> TimeSeriesData<T> {
    /// Create new time series data
    pub fn new(time: Vec<Instant<T>>, data: Vec<Vec<T>>, headers: Vec<String>) -> Self {
        Self {
            time,
            data,
            headers,
        }
    }

    /// Get number of time steps
    pub fn num_timesteps(&self) -> usize {
        self.time.len()
    }

    /// Get number of variables
    pub fn num_variables(&self) -> usize {
        self.data.len()
    }

    /// Get data for a specific variable
    pub fn get_variable(&self, index: usize) -> Option<&[T]> {
        self.data.get(index).map(Vec::as_slice)
    }

    /// Get data for a specific time step
    pub fn get_timestep(&self, index: usize) -> Option<Vec<T>> {
        if index >= self.time.len() {
            return None;
        }

        Some(self.data.iter().map(|col| col[index]).collect())
    }
}

fn serialize_instants<S, T>(times: &[Instant<T>], serializer: S) -> Result<S::Ok, S::Error>
where
    S: Serializer,
    T: FloatElement + Serialize,
{
    let seconds: Vec<&T> = times
        .iter()
        .map(|instant| instant.as_time().as_base())
        .collect();
    seconds.serialize(serializer)
}

fn deserialize_instants<'de, D, T>(deserializer: D) -> Result<Vec<Instant<T>>, D::Error>
where
    D: Deserializer<'de>,
    T: FloatElement + Deserialize<'de>,
{
    Vec::<T>::deserialize(deserializer)?
        .into_iter()
        .map(|seconds| Instant::new(Time::from_base(seconds)).map_err(serde::de::Error::custom))
        .collect()
}
