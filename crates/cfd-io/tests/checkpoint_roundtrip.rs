#![allow(missing_docs)]
//! Bit-exact roundtrip tests for [`CheckpointManager`]

use aequitas::systems::si::quantities::{Length, Time};
use cfd_io::checkpoint::{
    Checkpoint, CheckpointManager, CheckpointMetadata, CompressionStrategy, GridDims,
};
use horae::time::Instant;
use leto::Array2;
use proptest::prelude::*;
use std::f64::consts::E;
use tempfile::tempdir;

fn matrix_from_rows<const R: usize, const C: usize>(rows: [[f64; C]; R]) -> Array2<f64> {
    Array2::from_shape_vec([R, C], rows.into_iter().flatten().collect())
        .expect("test matrix shape and values must match")
}

fn instant(seconds: f64) -> Instant<f64> {
    Instant::new(Time::from_base(seconds)).expect("finite checkpoint time")
}

fn metres(value: f64) -> Length<f64> {
    Length::from_base(value)
}

fn assert_array_eq(left: &Array2<f64>, right: &Array2<f64>) {
    assert_eq!(left.shape(), right.shape());
    assert_eq!(left.clone().into_vec(), right.clone().into_vec());
}

#[test]
fn checkpoint_roundtrip_no_compression() {
    let dir = tempdir().expect("tmpdir creation");
    let manager = CheckpointManager::new(dir.path()).expect("CheckpointManager creation");

    let ny = 10;
    let nx = 10;
    let metadata = CheckpointMetadata::new(
        instant(1.234),
        100,
        GridDims { nx, ny },
        (metres(1.0), metres(1.0)),
    );

    let u = Array2::from_elem([ny, nx], 1.0);
    let v = Array2::from_elem([ny, nx], 2.0);
    let p = Array2::from_elem([ny, nx], 3.0);

    let checkpoint = Checkpoint::new(metadata, u.clone(), v.clone(), p.clone());

    let path = manager.save(&checkpoint).expect("checkpoint save");
    let loaded = manager.load(&path).expect("checkpoint load");

    assert_eq!(loaded.metadata.iteration, 100);
    assert_eq!(
        loaded.metadata.time.into_time().into_base().to_bits(),
        1.234f64.to_bits()
    );
    assert_array_eq(&loaded.u_velocity, &u);
    assert_array_eq(&loaded.v_velocity, &v);
    assert_array_eq(&loaded.pressure, &p);
    assert_eq!(loaded.compute_checksum(), checkpoint.compute_checksum());
}

#[test]
fn checkpoint_roundtrip_zstd() {
    let dir = tempdir().expect("tmpdir creation");
    let mut manager = CheckpointManager::new(dir.path()).expect("CheckpointManager creation");
    manager.set_compression(CompressionStrategy::Zstd(3));

    let ny = 5;
    let nx = 5;
    let metadata = CheckpointMetadata::new(
        instant(E),
        200,
        GridDims { nx, ny },
        (metres(2.0), metres(2.0)),
    );

    let u = matrix_from_rows([[1.0, 2.0], [3.0, 4.0], [5.0, 6.0], [7.0, 8.0], [9.0, 10.0]]);
    let v = matrix_from_rows([[10.0, 9.0], [8.0, 7.0], [6.0, 5.0], [4.0, 3.0], [2.0, 1.0]]);
    let p = Array2::from_elem([5, 5], 42.0);

    let checkpoint = Checkpoint::new(metadata, u.clone(), v.clone(), p.clone());

    let path = manager.save(&checkpoint).expect("checkpoint save");
    let loaded = manager.load(&path).expect("checkpoint load");

    assert_eq!(loaded.metadata.iteration, 200);
    assert_eq!(
        loaded.metadata.time.into_time().into_base().to_bits(),
        E.to_bits()
    );
    assert_array_eq(&loaded.u_velocity, &u);
    assert_array_eq(&loaded.v_velocity, &v);
    assert_array_eq(&loaded.pressure, &p);
    assert_eq!(loaded.compute_checksum(), checkpoint.compute_checksum());
}

proptest::proptest! {
    #[test]
    fn proptest_roundtrip_small_grid(
        time in proptest::prelude::any::<f64>(),
        iteration in 0..1000usize,
        u_data in proptest::collection::vec(proptest::prelude::any::<f64>(), 1..25),
        v_data in proptest::collection::vec(proptest::prelude::any::<f64>(), 1..25),
        p_data in proptest::collection::vec(proptest::prelude::any::<f64>(), 1..25),
    ) {
        let n = (u_data.len() as f64).sqrt() as usize;
        if n * n != u_data.len() || n * n != v_data.len() || n * n != p_data.len() {
            return Ok(());
        }

        let ny = n;
        let nx = n;
        let Ok(time) = Instant::new(Time::from_base(time)) else {
            return Ok(());
        };
        let metadata = CheckpointMetadata::new(
            time,
            iteration,
            GridDims { nx, ny },
            (metres(1.0), metres(1.0)),
        );

        let u = Array2::from_shape_vec([ny, nx], u_data.clone()).expect("u array shape");
        let v = Array2::from_shape_vec([ny, nx], v_data.clone()).expect("v array shape");
        let p = Array2::from_shape_vec([ny, nx], p_data.clone()).expect("p array shape");

        let checkpoint = Checkpoint::new(metadata, u.clone(), v.clone(), p.clone());

        let dir = tempdir().expect("tmpdir creation");
        let manager = CheckpointManager::new(dir.path()).expect("CheckpointManager creation");

        let path = manager.save(&checkpoint).expect("checkpoint save");
        let loaded = manager.load(&path).expect("checkpoint load");

        prop_assert_eq!(loaded.metadata.iteration, iteration);
        prop_assert_eq!(
            loaded.metadata.time.into_time().into_base().to_bits(),
            time.into_time().into_base().to_bits()
        );
        prop_assert_eq!(loaded.u_velocity.shape(), u.shape());
        prop_assert_eq!(loaded.v_velocity.shape(), v.shape());
        prop_assert_eq!(loaded.pressure.shape(), p.shape());
        prop_assert_eq!(loaded.u_velocity.clone().into_vec(), u.clone().into_vec());
        prop_assert_eq!(loaded.v_velocity.clone().into_vec(), v.clone().into_vec());
        prop_assert_eq!(loaded.pressure.clone().into_vec(), p.clone().into_vec());
        prop_assert_eq!(loaded.compute_checksum(), checkpoint.compute_checksum());
    }
}
