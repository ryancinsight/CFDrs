//! A frame is committed only after serialization succeeds. Reject writes
//! beyond the wire limit before reserving memory. During decoding only
//! bytes actually received may grow the retained Mnemosyne allocation.
use super::{Error, Result, frame_too_large};
use mnemosyne::AlignedVec;
use std::io::{self, BufRead, Write};

pub(super) struct Frame<const LIMIT: usize> {
    bytes: AlignedVec<u8>,
    overflow: Option<u64>,
}

impl<const LIMIT: usize> Frame<LIMIT> {
    pub(super) fn new() -> Self {
        Self {
            bytes: AlignedVec::dangling(),
            overflow: None,
        }
    }
    pub(super) fn bytes(&self) -> &[u8] {
        &self.bytes
    }
    pub(super) fn encode<T: serde::Serialize>(&mut self, value: &T) -> Result<()> {
        self.bytes.clear();
        self.overflow = None;
        let encoded = bincode::serde::encode_into_std_write(value, self, super::codec());
        if let Some(len) = self.overflow {
            return Err(frame_too_large(len));
        }
        encoded
            .map(|_| ())
            .map_err(|err| Error::Serialization(format!("bincode encode error: {err}")))
    }

    pub(super) fn receive(&mut self, reader: &mut impl BufRead, len: usize) -> Result<()> {
        if len > LIMIT {
            return Err(frame_too_large(len as u64));
        }
        self.bytes.clear();
        while self.bytes.len() < len {
            let source = match reader.fill_buf() {
                Err(err) if err.kind() == io::ErrorKind::Interrupted => continue,
                result => result?,
            };
            if source.is_empty() {
                return Err(Error::Io(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!(
                        "frame declares {len} bytes but the stream ended after {}",
                        self.bytes.len()
                    ),
                )));
            }
            let take = source.len().min(len - self.bytes.len());
            self.bytes.extend_from_slice(&source[..take]);
            reader.consume(take);
        }
        Ok(())
    }
}

impl<const LIMIT: usize> Write for Frame<LIMIT> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if bytes.len() > LIMIT - self.bytes.len() {
            self.overflow = Some((self.bytes.len() as u64).saturating_add(bytes.len() as u64));
            return Err(io::ErrorKind::InvalidInput.into());
        }
        self.bytes.extend_from_slice(bytes);
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        // All accepted bytes already reside in the in-memory frame.
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::{Error, Frame};

    #[test]
    fn limit_precedes_growth_and_the_next_frame_starts_clean() {
        let mut frame = Frame::<8>::new();
        frame.encode(&u64::MAX).expect("exact limit");
        let capacity = frame.bytes.capacity();
        assert!(matches!(
            frame.encode(&[1u8; 9]),
            Err(Error::InvalidInput(_))
        ));
        assert_eq!(frame.bytes.capacity(), capacity);
        frame.encode(&0x0102u16).expect("retry");
        assert_eq!(frame.bytes(), [2, 1]);
    }

    #[test]
    fn declared_length_does_not_drive_growth() {
        use super::super::{BinaryReader, MAX_FRAME_BYTES};
        let mut input = b"CFDIOBIN\x01".to_vec();
        input.extend_from_slice(&(MAX_FRAME_BYTES as u64).to_le_bytes());
        input.extend_from_slice(&[2, 3, 5]);
        let mut reader = BinaryReader::new(input.as_slice());
        assert!(
            matches!(reader.read::<Vec<u8>>(),Err(Error::Io(err)) if err.kind()==std::io::ErrorKind::UnexpectedEof)
        );
        assert_eq!(reader.scratch.bytes(), [2, 3, 5]);
        assert!(reader.scratch.bytes.capacity() < MAX_FRAME_BYTES);
    }
}
