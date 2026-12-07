//! Versioned binary stream I/O for CFD data.
//!
//! A stream starts with the eight-byte magic `CFDIOBIN` and one format
//! version byte. Each following value is one frame: a `u64` little-endian
//! payload length, then a [bincode] payload with fixed-width little-endian
//! integers. Floats keep their exact IEEE-754 bit pattern, so NaN,
//! infinities and signed zero round-trip, unlike the undelimited JSON text
//! this module previously wrote.
//!
//! [bincode]: https://docs.rs/bincode

use crate::error::{Error, Result};
use crate::leto_arrays::row_major_values;
use eunomia::RealField;
use leto::{Array1, Array2};
use serde::{Serialize, de::DeserializeOwned};
use std::fs::File;
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::Path;

/// Stream magic identifying a cfd-io binary stream.
const MAGIC: [u8; 8] = *b"CFDIOBIN";
/// Current stream layout version.
const VERSION: u8 = 1;
/// Bytes in the length prefix of every frame.
const LENGTH_PREFIX_BYTES: usize = 8;
/// Largest accepted frame payload, bounding decoder allocations.
const MAX_FRAME_BYTES: usize = 1 << 30;

/// Fixed-width little-endian codec with a decode limit that caps allocation
/// from corrupt length fields.
fn codec() -> impl bincode::config::Config {
    bincode::config::standard()
        .with_fixed_int_encoding()
        .with_limit::<MAX_FRAME_BYTES>()
}

fn frame_too_large(len: u64) -> Error {
    Error::InvalidInput(format!(
        "frame of {len} bytes exceeds the {MAX_FRAME_BYTES}-byte limit"
    ))
}

/// Binary writer emitting the versioned, length-delimited frame format.
pub struct BinaryWriter<W: Write> {
    writer: BufWriter<W>,
    header_written: bool,
    scratch: Vec<u8>,
}

impl<W: Write> BinaryWriter<W> {
    /// Create a new binary writer
    pub fn new(writer: W) -> Self {
        Self {
            writer: BufWriter::new(writer),
            header_written: false,
            scratch: Vec::new(),
        }
    }

    fn ensure_header(&mut self) -> Result<()> {
        if !self.header_written {
            self.writer.write_all(&MAGIC)?;
            self.writer.write_all(&[VERSION])?;
            self.header_written = true;
        }
        Ok(())
    }

    /// Write one serializable value as a single length-delimited frame.
    pub fn write<T: Serialize>(&mut self, data: &T) -> Result<()> {
        self.ensure_header()?;
        self.scratch.clear();
        bincode::serde::encode_into_std_write(data, &mut self.scratch, codec())
            .map_err(|error| Error::Serialization(format!("bincode encode error: {error}")))?;
        let len = u64::try_from(self.scratch.len())
            .map_err(|_| Error::InvalidInput("frame length exceeds u64".to_string()))?;
        if self.scratch.len() > MAX_FRAME_BYTES {
            return Err(frame_too_large(len));
        }
        self.writer.write_all(&len.to_le_bytes())?;
        self.writer.write_all(&self.scratch)?;
        Ok(())
    }

    /// Write vector data as one frame carrying the shape and the elements.
    pub fn write_vector<T: RealField + Serialize>(&mut self, vector: &Array1<T>) -> Result<()> {
        let shape = vector.shape();
        let [len] = shape;
        if let Some(values) = vector.as_slice() {
            return self.write(&(shape, values));
        }
        let values: Vec<T> = (0..len)
            .map(|index| {
                vector
                    .get([index])
                    .copied()
                    .expect("invariant: generated Leto vector index is in bounds")
            })
            .collect();
        self.write(&(shape, values.as_slice()))
    }

    /// Write matrix data in logical row-major order as one frame carrying the
    /// shape and the elements.
    pub fn write_matrix<T: RealField + Serialize>(&mut self, matrix: &Array2<T>) -> Result<()> {
        let shape = matrix.shape();
        if let Some(values) = matrix.as_slice() {
            return self.write(&(shape, values));
        }
        self.write(&(shape, row_major_values(matrix).as_slice()))
    }

    /// Flush the writer
    pub fn flush(&mut self) -> Result<()> {
        self.writer.flush().map_err(Error::Io)
    }
}

impl BinaryWriter<File> {
    /// Create a binary writer for a file
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::create(path).map_err(Error::Io)?;
        Ok(Self::new(file))
    }
}

/// Binary reader for the versioned, length-delimited frame format.
pub struct BinaryReader<R: Read> {
    reader: BufReader<R>,
    header_read: bool,
    scratch: Vec<u8>,
}

impl<R: Read> BinaryReader<R> {
    /// Create a new binary reader
    pub fn new(reader: R) -> Self {
        Self {
            reader: BufReader::new(reader),
            header_read: false,
            scratch: Vec::new(),
        }
    }

    fn ensure_header(&mut self) -> Result<()> {
        if self.header_read {
            return Ok(());
        }
        let mut magic = [0u8; MAGIC.len()];
        self.reader.read_exact(&mut magic)?;
        if magic != MAGIC {
            return Err(Error::InvalidInput(
                "not a cfd-io binary stream: bad magic".to_string(),
            ));
        }
        let mut version = [0u8; 1];
        self.reader.read_exact(&mut version)?;
        if version[0] != VERSION {
            return Err(Error::InvalidInput(format!(
                "unsupported cfd-io binary stream version {}",
                version[0]
            )));
        }
        self.header_read = true;
        Ok(())
    }

    /// Read exactly one frame as one deserializable value.
    pub fn read<T: DeserializeOwned>(&mut self) -> Result<T> {
        self.ensure_header()?;
        let mut len_bytes = [0u8; LENGTH_PREFIX_BYTES];
        self.reader.read_exact(&mut len_bytes)?;
        let len_u64 = u64::from_le_bytes(len_bytes);
        let len = usize::try_from(len_u64).map_err(|_| frame_too_large(len_u64))?;
        if len > MAX_FRAME_BYTES {
            return Err(frame_too_large(len_u64));
        }
        self.scratch.clear();
        let read = (&mut self.reader)
            .take(len_u64)
            .read_to_end(&mut self.scratch)?;
        if read != len {
            return Err(Error::Io(std::io::Error::new(
                std::io::ErrorKind::UnexpectedEof,
                format!("frame declares {len} bytes but the stream ended after {read}"),
            )));
        }
        let (value, consumed) = bincode::serde::decode_from_slice(&self.scratch, codec())
            .map_err(|error| Error::Serialization(format!("bincode decode error: {error}")))?;
        if consumed != self.scratch.len() {
            return Err(Error::InvalidInput(format!(
                "frame carries {} trailing bytes",
                self.scratch.len() - consumed
            )));
        }
        Ok(value)
    }

    /// Read vector data written by [`BinaryWriter::write_vector`].
    pub fn read_vector<T: RealField + DeserializeOwned>(&mut self) -> Result<Array1<T>> {
        let (shape, data): ([usize; 1], Vec<T>) = self.read()?;
        Array1::from_shape_vec(shape, data).map_err(|error| {
            Error::InvalidInput(format!("Invalid Leto vector payload shape: {error}"))
        })
    }

    /// Read matrix data written by [`BinaryWriter::write_matrix`].
    pub fn read_matrix<T: RealField + DeserializeOwned>(&mut self) -> Result<Array2<T>> {
        let (shape, data): ([usize; 2], Vec<T>) = self.read()?;
        Array2::from_shape_vec(shape, data).map_err(|error| {
            Error::InvalidInput(format!("Invalid Leto matrix payload shape: {error}"))
        })
    }
}

impl BinaryReader<File> {
    /// Create a binary reader for a file
    pub fn from_path<P: AsRef<Path>>(path: P) -> Result<Self> {
        let file = File::open(path).map_err(Error::Io)?;
        Ok(Self::new(file))
    }
}

#[cfg(test)]
mod tests {
    use super::{BinaryReader, BinaryWriter, MAGIC, VERSION};
    use std::io::Cursor;

    fn decode<T: serde::de::DeserializeOwned>(bytes: &[u8]) -> crate::error::Result<T> {
        BinaryReader::new(Cursor::new(bytes)).read()
    }

    #[test]
    fn frames_round_trip_in_order() {
        let mut bytes = Vec::new();
        let mut writer = BinaryWriter::new(&mut bytes);
        writer.write(&7_usize).expect("write into Vec");
        writer.write(&2.5_f64).expect("write into Vec");
        writer.write(&"label".to_string()).expect("write into Vec");
        writer.flush().expect("flush Vec");
        drop(writer);

        let mut reader = BinaryReader::new(Cursor::new(bytes));
        assert_eq!(reader.read::<usize>().expect("read usize"), 7);
        assert_eq!(reader.read::<f64>().expect("read f64"), 2.5);
        assert_eq!(reader.read::<String>().expect("read string"), "label");
    }

    #[test]
    fn vector_and_matrix_round_trip() {
        let values = [1.0_f64, 2.0, 3.0, 4.0, 5.0, 6.0];
        let vector = leto::Array1::from_vec([6], values.to_vec()).expect("valid vector");
        let matrix = leto::Array2::from_shape_vec([2, 3], values.to_vec()).expect("valid matrix");

        let mut bytes = Vec::new();
        let mut writer = BinaryWriter::new(&mut bytes);
        writer.write_vector(&vector).expect("write vector");
        writer.write_matrix(&matrix).expect("write matrix");
        writer.flush().expect("flush Vec");
        drop(writer);

        let mut reader = BinaryReader::new(Cursor::new(bytes));
        let read_vector = reader.read_vector::<f64>().expect("read vector");
        let read_matrix = reader.read_matrix::<f64>().expect("read matrix");
        assert_eq!(read_vector, vector);
        assert_eq!(read_matrix, matrix);
    }

    #[test]
    fn special_values_round_trip_bitwise() {
        let values = [
            f64::NAN,
            f64::INFINITY,
            f64::NEG_INFINITY,
            -0.0,
            0.0,
            f64::MIN_POSITIVE,
            f64::MAX,
        ];
        let vector = leto::Array1::from_vec([values.len()], values.to_vec()).expect("valid vector");

        let mut bytes = Vec::new();
        {
            let mut writer = BinaryWriter::new(&mut bytes);
            writer.write_vector(&vector).expect("write vector");
            writer.flush().expect("flush Vec");
        }
        let read = BinaryReader::new(Cursor::new(bytes))
            .read_vector::<f64>()
            .expect("read vector");
        let read = read.as_slice().expect("standard layout");
        for (expected, actual) in values.iter().zip(read) {
            assert_eq!(expected.to_bits(), actual.to_bits());
        }
    }

    #[test]
    fn empty_vector_round_trips() {
        let vector = leto::Array1::<f32>::from_vec([0], Vec::new()).expect("valid vector");
        let mut bytes = Vec::new();
        let mut writer = BinaryWriter::new(&mut bytes);
        writer.write_vector(&vector).expect("write vector");
        writer.flush().expect("flush Vec");
        drop(writer);
        let read = BinaryReader::new(Cursor::new(bytes))
            .read_vector::<f32>()
            .expect("read vector");
        assert_eq!(read.size(), 0);
    }

    #[test]
    fn rejects_bad_magic() {
        let error = decode::<usize>(&[0u8; 16]).expect_err("bad magic must fail");
        assert!(matches!(error, crate::error::Error::InvalidInput(_)));
    }

    #[test]
    fn rejects_unsupported_version() {
        let mut bytes = MAGIC.to_vec();
        bytes.push(VERSION + 1);
        bytes.extend_from_slice(&[0u8; 8]);
        let error = decode::<usize>(&bytes).expect_err("wrong version must fail");
        assert!(matches!(error, crate::error::Error::InvalidInput(_)));
    }

    #[test]
    fn rejects_oversized_frame_before_allocating() {
        let mut bytes = MAGIC.to_vec();
        bytes.push(VERSION);
        bytes.extend_from_slice(&u64::MAX.to_le_bytes());
        let error = decode::<usize>(&bytes).expect_err("oversized frame must fail");
        assert!(matches!(error, crate::error::Error::InvalidInput(_)));
    }

    #[test]
    fn rejects_truncated_payload() {
        let mut bytes = MAGIC.to_vec();
        bytes.push(VERSION);
        bytes.extend_from_slice(&8_u64.to_le_bytes());
        bytes.extend_from_slice(&[0u8; 3]);
        let error = decode::<usize>(&bytes).expect_err("truncated frame must fail");
        assert!(matches!(error, crate::error::Error::Io(_)));
    }

    #[test]
    fn rejects_trailing_bytes_inside_frame() {
        let mut bytes = MAGIC.to_vec();
        bytes.push(VERSION);
        bytes.extend_from_slice(&2_u64.to_le_bytes());
        bytes.extend_from_slice(&[1, 0]);
        let error = decode::<u8>(&bytes).expect_err("trailing frame bytes must fail");
        assert!(matches!(error, crate::error::Error::InvalidInput(_)));
    }

    proptest::proptest! {
        #[test]
        fn vector_round_trips_arbitrary_floats(values in proptest::collection::vec(proptest::arbitrary::any::<f64>(), 0..64)) {
            let vector = leto::Array1::from_vec([values.len()], values.clone()).expect("valid vector");
            let mut bytes = Vec::new();
            let mut writer = BinaryWriter::new(&mut bytes);
            writer.write_vector(&vector).expect("write vector");
            writer.flush().expect("flush Vec");
            drop(writer);
            let read = BinaryReader::new(Cursor::new(bytes))
                .read_vector::<f64>()
                .expect("read vector");
            let read = read.as_slice().expect("standard layout");
            proptest::prop_assert_eq!(read.len(), values.len());
            for (expected, actual) in values.iter().zip(read) {
                proptest::prop_assert_eq!(expected.to_bits(), actual.to_bits());
            }
        }
    }
}
