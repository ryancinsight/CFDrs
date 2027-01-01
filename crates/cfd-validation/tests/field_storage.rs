//! One process isolates allocation counts from other tests.
use aequitas::systems::si::quantities::{Length, Time};
use cfd_io::{
    binary::{BinaryReader, BinaryWriter},
    checkpoint::{Checkpoint, CheckpointMetadata, GridDims},
};
use cfd_validation::benchmarking::TrackingAllocator;
use horae::time::Instant;
use leto::{Array1, Array2, Layout, VecStorage};
use tracing::info_span;

#[global_allocator]
static TRACKER: TrackingAllocator = TrackingAllocator::new();

fn measured(run: impl FnOnce()) -> u64 {
    let before = TRACKER.stats().snapshot().total_allocated;
    run();
    TRACKER.stats().snapshot().total_allocated - before
}

#[test]
fn logical_fields_stream_without_staging() {
    let _trace = tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .without_time()
            .with_test_writer()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .finish(),
    );
    let arrange = info_span!("arrange").entered();
    let field = |base: f64| {
        Array2::new(
            Layout::try_new([2, 3], [4, -1], 3).expect("reverse columns"),
            VecStorage::new(vec![
                f64::NAN,
                base + 2.,
                base + 1.,
                base,
                f64::NAN,
                base + 5.,
                base + 4.,
                base + 3.,
            ]),
        )
        .expect("padded matrix")
    };
    let vector = Array1::new(
        Layout::try_new([3], [-2], 5).expect("reverse"),
        VecStorage::new(vec![
            0.,
            f64::from_bits(0x7ff8_0000_0000_002a),
            0.,
            -0.,
            0.,
            1.,
        ]),
    )
    .expect("reverse vector");
    let metadata = CheckpointMetadata::new(
        Instant::new(Time::from_base(0.125)).expect("finite"),
        7,
        GridDims { nx: 3, ny: 2 },
        (Length::from_base(3.), Length::from_base(2.)),
    );
    let mut state = Checkpoint::new(metadata, field(1.), field(11.), field(21.));
    state.temperature = Some(field(31.));
    state.turbulence_k = Some(field(41.));
    state.turbulence_epsilon = Some(field(51.));
    let expected_field = |n: f64| ([2usize, 3], vec![n, n + 1., n + 2., n + 3., n + 4., n + 5.]);
    let mut expected = Vec::new();
    {
        let mut writer = BinaryWriter::new(&mut expected);
        writer
            .write(&(
                &state.metadata,
                expected_field(1.),
                expected_field(11.),
                expected_field(21.),
                Some(expected_field(31.)),
                Some(expected_field(41.)),
                Some(expected_field(51.)),
            ))
            .expect("wire record");
        writer
            .write(&(
                [3usize],
                vec![1., -0., f64::from_bits(0x7ff8_0000_0000_002a)],
            ))
            .expect("vector");
        writer.write(&expected_field(21.)).expect("matrix");
        writer.flush().expect("flush");
    }
    let mut bytes = Vec::with_capacity(2 * expected.len());
    let mut writer = BinaryWriter::new(&mut bytes);
    writer.write(&state).expect("warm writer");
    writer.flush().expect("flush warm");
    drop(arrange);
    let act = info_span!("act").entered();
    let checkpoint = measured(|| writer.write(&state).expect("write checkpoint"));
    let line = measured(|| writer.write_vector(&vector).expect("write vector"));
    let matrix = measured(|| writer.write_matrix(&state.pressure).expect("write matrix"));
    writer.flush().expect("flush");
    drop(writer);
    let mut reader = BinaryReader::new(bytes.as_slice());
    for _ in 0..2 {
        let read: Checkpoint<f64> = reader.read().expect("read checkpoint");
        assert_eq!(read.compute_checksum(), state.compute_checksum());
    }
    let read = reader.read_vector::<f64>().expect("read vector");
    let pressure = reader.read_matrix::<f64>().expect("read matrix");
    drop(act);
    let _assert = info_span!("assert").entered();
    let header = b"CFDIOBIN\x01";
    assert!(bytes.starts_with(header));
    assert_eq!(
        &bytes[bytes.len() - (expected.len() - header.len())..],
        &expected[header.len()..]
    );
    assert!(read.iter().map(|x| x.to_bits()).eq([
        1f64.to_bits(),
        (-0f64).to_bits(),
        0x7ff8_0000_0000_002a
    ]));
    assert_eq!(pressure.as_slice(), Some(expected_field(21.).1.as_slice()));
    assert_eq!([checkpoint, line, matrix], [0, 0, 0]);
    drop(_assert);
    chunked_input();
    failed_frame_is_not_committed();
}

fn chunked_input() {
    let arrange = info_span!("arrange", operation = "frame_boundary").entered();
    let n = 16385usize;
    let mut stream = b"CFDIOBIN\x01".to_vec();
    stream.extend_from_slice(&(n as u64 + 8).to_le_bytes());
    stream.extend_from_slice(&(n as u64).to_le_bytes());
    let payload: Vec<_> = (0..n).map(|i| i.to_le_bytes()[0]).collect();
    stream.extend_from_slice(&payload);
    stream.extend_from_slice(&4_u64.to_le_bytes());
    stream.extend_from_slice(&0x1234_5678u32.to_le_bytes());
    drop(arrange);
    let act = info_span!("act", operation = "frame_boundary").entered();
    let mut reader = BinaryReader::new(stream.as_slice());
    let decoded = reader.read::<Vec<u8>>().expect("multi-buffer frame");
    let marker = reader.read::<u32>().expect("following frame");
    drop(act);
    let _assert = info_span!("assert", operation = "frame_boundary").entered();
    assert_eq!(decoded, payload);
    assert_eq!(marker, 0x1234_5678);
}

fn failed_frame_is_not_committed() {
    use std::time::{Duration, UNIX_EPOCH};
    let arrange = info_span!("arrange", operation = "serialization_failure").entered();
    let mut bytes = Vec::new();
    let mut writer = BinaryWriter::new(&mut bytes);
    let before_epoch = UNIX_EPOCH
        .checked_sub(Duration::from_secs(1))
        .expect("representable instant");
    drop(arrange);
    let act = info_span!("act", operation = "serialization_failure").entered();
    // Serde rejects a pre-epoch SystemTime after encoding the first tuple field.
    let failure = writer.write(&(u64::MAX, before_epoch));
    writer.write(&0x1234u16).expect("valid retry");
    writer.flush().expect("flush retry");
    drop(writer);
    drop(act);
    let _assert = info_span!("assert", operation = "serialization_failure").entered();
    assert!(matches!(
        failure,
        Err(cfd_io::error::Error::Serialization(_))
    ));
    assert_eq!(
        bytes,
        b"CFDIOBIN\x01\x02\x00\x00\x00\x00\x00\x00\x00\x34\x12"
    );
}
