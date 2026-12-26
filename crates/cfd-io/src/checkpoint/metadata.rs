//! Checkpoint metadata structures

use crate::error::{Error, Result};
use aequitas::systems::si::quantities::Length;
use cfd_core::time::{self, Instant};
use horae_civil_time::UtcTimestamp;
use serde::{Deserialize, Deserializer, Serialize, Serializer};

/// Version for checkpoint format compatibility
pub const CHECKPOINT_VERSION: u32 = 1;

/// Named grid counts.
///
/// Array storage is row-major `[ny, nx]`: `ny` is the row count and `nx` is
/// the column count. Naming the fields rejects the `(nx, ny)` / `(ny, nx)`
/// swap that an anonymous tuple allowed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub struct GridDims {
    /// Column count (x).
    pub nx: usize,
    /// Row count (y).
    pub ny: usize,
}

fn serialize_unix_seconds<S>(
    timestamp: &UtcTimestamp,
    serializer: S,
) -> std::result::Result<S::Ok, S::Error>
where
    S: Serializer,
{
    let seconds = u64::try_from(timestamp.unix_seconds()).map_err(serde::ser::Error::custom)?;
    seconds.serialize(serializer)
}

fn deserialize_unix_seconds<'de, D>(deserializer: D) -> std::result::Result<UtcTimestamp, D::Error>
where
    D: Deserializer<'de>,
{
    let seconds = u64::deserialize(deserializer)?;
    let seconds = i64::try_from(seconds).map_err(serde::de::Error::custom)?;
    UtcTimestamp::from_unix_parts(seconds, 0).map_err(serde::de::Error::custom)
}

/// Checkpoint metadata
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct CheckpointMetadata {
    /// Version of checkpoint format
    pub version: u32,
    /// Simulation time point, stored as SI seconds.
    #[serde(serialize_with = "time::serialize_instant")]
    #[serde(deserialize_with = "time::deserialize_instant")]
    pub time: Instant<f64>,
    /// Iteration number
    pub iteration: usize,
    /// Grid dimensions
    pub dimensions: GridDims,
    /// Physical domain size `(x, y)` in metres.
    pub domain_size: (Length<f64>, Length<f64>),
    /// Wall-clock time of checkpoint creation, stored as Unix seconds.
    #[serde(serialize_with = "serialize_unix_seconds")]
    #[serde(deserialize_with = "deserialize_unix_seconds")]
    pub timestamp: UtcTimestamp,
    /// Bit-exact checksum of data fields
    pub checksum: u128,
}

impl CheckpointMetadata {
    /// Create new metadata
    pub fn new(
        time: Instant<f64>,
        iteration: usize,
        dimensions: GridDims,
        domain_size: (Length<f64>, Length<f64>),
    ) -> Self {
        let timestamp = UtcTimestamp::try_from(std::time::SystemTime::now()).unwrap_or_else(|_| {
            match UtcTimestamp::from_unix_parts(0, 0) {
                Ok(epoch) => epoch,
                Err(_) => unreachable!("the Unix epoch is inside the civil range"),
            }
        });
        Self {
            version: CHECKPOINT_VERSION,
            time,
            iteration,
            dimensions,
            domain_size,
            timestamp,
            checksum: 0,
        }
    }

    /// Check if version is compatible
    pub fn is_version_compatible(&self) -> bool {
        self.version == CHECKPOINT_VERSION
    }

    /// Validate metadata consistency
    ///
    /// # Errors
    /// Returns [`Error::InvalidInput`] when the version is incompatible, the
    /// grid dimensions are zero, or the domain size is non-positive.
    pub fn validate(&self) -> Result<()> {
        if !self.is_version_compatible() {
            return Err(Error::InvalidInput(format!(
                "Incompatible checkpoint version: {} (expected {})",
                self.version, CHECKPOINT_VERSION
            )));
        }

        if self.dimensions.nx == 0 || self.dimensions.ny == 0 {
            return Err(Error::InvalidInput("Invalid grid dimensions".to_string()));
        }

        if self.domain_size.0.into_base() <= 0.0 || self.domain_size.1.into_base() <= 0.0 {
            return Err(Error::InvalidInput("Invalid domain size".to_string()));
        }

        Ok(())
    }
}
