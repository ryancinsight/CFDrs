//! Serialize the logical Leto view exactly like a slice. The known element
//! count lets length-prefixed codecs stream strided values in one pass.
use serde::{Serialize, Serializer, ser::SerializeSeq};

pub(crate) struct Values<'a, T, const N: usize>(pub(crate) leto::ArrayView<'a, T, N>);

impl<T: Serialize, const N: usize> Serialize for Values<'_, T, N> {
    fn serialize<S: Serializer>(&self, serializer: S) -> Result<S::Ok, S::Error> {
        if let Some(slice) = self.0.as_slice() {
            return slice.serialize(serializer);
        }
        let mut seq = serializer.serialize_seq(Some(self.0.size()))?;
        for value in self.0.iter() {
            seq.serialize_element(value)?;
        }
        seq.end()
    }
}
