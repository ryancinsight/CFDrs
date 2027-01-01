//! One test per process so unrelated tests cannot enter the allocation totals.
use apollo_fft::{fft_1d_array, ifft_1d_array};
use cfd_3d::spectral::{FourierTransform, probe_signal_spectrum};
use cfd_validation::benchmarking::TrackingAllocator;
use eunomia::Complex;
use leto::{Array1, Layout, VecStorage};
use tracing::info_span;

#[global_allocator]
static TRACKER: TrackingAllocator = TrackingAllocator::new();

fn measured<T>(run: impl FnOnce() -> T) -> (T, u64) {
    let before = TRACKER.stats().snapshot().total_allocated;
    let result = run();
    (result, TRACKER.stats().snapshot().total_allocated - before)
}

#[test]
fn normalization_reuses_apollo_outputs() {
    let _trace = tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .without_time()
            .with_test_writer()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .finish(),
    );
    let (fft, samples, bins) = info_span!("arrange").in_scope(|| {
        // A shifted impulse of height four minus its mean. The normalized
        // non-DC bins are successive powers of -i, exactly representable.
        let samples = Array1::from(vec![-1., 3., -1., -1.]);
        let bins = Array1::from(vec![
            Complex::new(0., 0.),
            Complex::new(0., -1.),
            Complex::new(-1., 0.),
            Complex::new(0., 1.),
        ]);
        let fft = FourierTransform::<f64>::new(4).expect("four modes");
        fft.forward(&samples).expect("warm forward");
        fft.inverse(&bins).expect("warm inverse");
        probe_signal_spectrum(samples.as_slice().expect("dense signal"), 0.25).expect("warm probe");
        (fft, samples, bins)
    });
    let _act = info_span!("act").entered();
    let (_, forward_bytes) = measured(|| fft_1d_array(&samples));
    let (_, inverse_bytes) = measured(|| ifft_1d_array::<f64>(&bins));
    let (actual, forward) = measured(|| fft.forward(&samples).expect("forward transform"));
    let (restored, inverse) = measured(|| fft.inverse(&bins).expect("inverse transform"));
    let (probe, diagnostic) = measured(|| {
        probe_signal_spectrum(samples.as_slice().expect("dense signal"), 0.25)
            .expect("probe spectrum")
    });
    let mut backing = vec![Complex::new(23., -5.); 8];
    for (slot, bin) in backing.iter_mut().skip(1).step_by(2).zip(bins.iter()) {
        *slot = *bin;
    }
    let strided = Array1::new(
        Layout::try_new([4], [2], 1).expect("legal odd indices"),
        VecStorage::new(backing),
    )
    .expect("full strided backing");
    let gathered = fft.inverse(&strided).expect("strided inverse");
    drop(_act);
    let _assert = info_span!("assert").entered();
    assert!(fft.forward(&Array1::from(vec![1., 2., 3.])).is_err());
    assert!(
        fft.inverse(&Array1::from(vec![Complex::new(1., 2.)]))
            .is_err()
    );
    assert_eq!(actual.as_slice(), bins.as_slice());
    assert_eq!(restored.as_slice(), samples.as_slice());
    assert_eq!(gathered.as_slice(), samples.as_slice());
    assert_eq!(probe.spectral_energy, [0., 4., 4., 4.]);
    assert_eq!(probe.variance, 3.);
    // The diagnostic additionally owns demeaned samples, frequencies and energies.
    let payload = u64::try_from(std::mem::size_of_val(
        samples.as_slice().expect("dense signal"),
    ))
    .expect("small payload fits counter");
    assert_eq!(
        [forward, inverse, diagnostic],
        [forward_bytes, inverse_bytes, forward_bytes + 3 * payload]
    );

    drop(_assert);
    odd_inverse_subrange();
    marker_transfer();
}

fn marker_transfer() {
    use cfd_3d::ibm::{LagrangianPoint, NufftMarkerCoupler3D};
    use leto::Vector3;
    // The type-1 transform of an origin impulse is constant. Inverting
    // that spectrum must put all three weighted components at index zero.
    let (coupler, markers, positions) = info_span!("arrange", operation = "marker_transfer")
        .in_scope(|| {
            let coupler = NufftMarkerCoupler3D::from_dimensions((2, 4, 2), (1., 2., 4.))
                .expect("positive dimensions and lengths");
            let mut source = LagrangianPoint::new(Vector3::zeros(), 0.5);
            source.force = Vector3::new(4., -6., 1.);
            let wrapped = LagrangianPoint::new(Vector3::new(-1., 2., 4.), 1.);
            let positions = [source.position, wrapped.position];
            (coupler, [source, wrapped], positions)
        });
    let _act = info_span!("act", operation = "marker_transfer").entered();
    let field = coupler
        .spread_marker_forces(&markers)
        .expect("spread impulse");
    coupler
        .sample_velocity_at_positions(&field, &positions)
        .expect("warm periodic sampling");
    let (direct, direct_bytes) = measured(|| {
        coupler
            .sample_velocity_at_positions(&field, &positions)
            .expect("sample probes")
    });
    let (sampled, marker_bytes) = measured(|| {
        coupler
            .sample_velocity_at_markers(&field, &markers)
            .expect("sample markers")
    });
    drop(_act);
    let _assert = info_span!("assert", operation = "marker_transfer").entered();
    let expected = Vector3::new(2., -3., 0.5);
    assert_eq!(field.dimensions, (2, 4, 2));
    assert_eq!(field.components.len(), 16);
    assert_eq!(field.components[0], expected);
    assert!(field.components[1..].iter().all(|v| *v == Vector3::zeros()));
    assert_eq!(direct, [expected, expected]);
    assert_eq!(sampled, direct);
    assert_eq!(marker_bytes, direct_bytes);
}

fn odd_inverse_subrange() {
    let arrange = info_span!("arrange", operation = "odd_inverse").entered();
    let fft = FourierTransform::<f64>::new(3).expect("odd plan");
    // Unit DC under CFD normalization produces exactly one at every sample.
    let bins = Array1::from(vec![
        Complex::new(1., 0.),
        Complex::default(),
        Complex::default(),
    ]);
    let padded = |stride: usize| {
        let mut data = vec![Complex::new(f64::NAN, f64::NAN); 4096];
        for (slot, value) in data.iter_mut().skip(1).step_by(stride).zip(bins.iter()) {
            *slot = *value;
        }
        Array1::new(
            Layout::try_new([3], [isize::try_from(stride).expect("small stride")], 1)
                .expect("subrange"),
            VecStorage::new(data),
        )
        .expect("padded backing")
    };
    let dense = padded(1);
    let strided = padded(2);
    for input in [&bins, &dense, &strided] {
        fft.inverse(input).expect("warm inverse");
    }
    drop(arrange);
    let act = info_span!("act", operation = "odd_inverse").entered();
    let (expected, base) = measured(|| fft.inverse(&bins).expect("compact"));
    let (offset, dense_bytes) = measured(|| fft.inverse(&dense).expect("offset"));
    let (gathered, strided_bytes) = measured(|| fft.inverse(&strided).expect("strided"));
    drop(act);
    let _assert = info_span!("assert", operation = "odd_inverse").entered();
    assert_eq!(expected.as_slice(), Some([1.; 3].as_slice()));
    assert_eq!(offset.as_slice(), expected.as_slice());
    assert_eq!(gathered.as_slice(), expected.as_slice());
    assert_eq!([dense_bytes, strided_bytes], [base, base]);
}
