//! Admission must finish before the first grid-sized allocation.
use aequitas::systems::si::quantities::Length;
use apollo_nufft::{AxisSpacing, GridShape, UniformGrid3D};
use cfd_3d::{NufftMarkerCoupler3D, PeriodicPseudospectralDns3D, PeriodicPseudospectralDnsConfig};
use cfd_core::{error::Error, physics::fluid_dynamics::VelocityField};
use leto::{Array3, Vector3};
use tracing::info_span;

const LENGTHS: (f64, f64, f64) = (1., 2., 4.);
fn trace() -> tracing::subscriber::DefaultGuard {
    tracing::subscriber::set_default(
        tracing_subscriber::fmt()
            .without_time()
            .with_test_writer()
            .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
            .finish(),
    )
}

#[test]
fn reject_unrepresentable_shapes_before_planning() {
    let _trace = trace();
    let arrange = info_span!("arrange").entered();
    let b = usize::BITS / 3;
    let limit = isize::MAX as usize / size_of::<Vector3<f64>>();
    let shapes = [
        (1usize << (usize::BITS - 2 * b), 1usize << b, 1usize << b),
        (limit + 1, 1, 1),
        (
            1,
            isize::MAX as usize / size_of::<apollo_fft::Complex64>() + 1,
            1,
        ),
        (1, 2, 0),
    ];
    drop(arrange);
    for dimensions in shapes {
        let act = info_span!("act", ?dimensions).entered();
        let marker = NufftMarkerCoupler3D::from_dimensions(dimensions, LENGTHS);
        let dns = PeriodicPseudospectralDnsConfig::new(dimensions, LENGTHS, 0., 1.);
        drop(act);
        let _assert = info_span!("assert").entered();
        assert!(
            matches!(marker, Err(Error::InvalidConfiguration(_))),
            "{marker:?}"
        );
        assert!(
            matches!(dns, Err(Error::InvalidConfiguration(_))),
            "{dns:?}"
        );
    }
}

#[test]
fn direct_grid_and_public_config_cannot_bypass_admission() {
    let _trace = trace();
    let arrange = info_span!("arrange").entered();
    let n = 1usize << ((usize::BITS - 4).div_ceil(3));
    let h = Length::from_base(1.);
    let grid = UniformGrid3D::new(
        GridShape { x: n, y: n, z: n },
        AxisSpacing { x: h, y: h, z: h },
    )
    .expect("positive axes");
    let coupler = NufftMarkerCoupler3D::new(grid);
    let scalar = Array3::from_elem([1, 1, 1], 1.);
    let field = VelocityField {
        dimensions: (1, 1, 1),
        components: vec![Vector3::new(1., 2., 3.)],
    };
    let config = PeriodicPseudospectralDnsConfig {
        dimensions: (n, n, n),
        lengths: LENGTHS,
        kinematic_viscosity: 0.,
        time_step: 1.,
    };
    drop(arrange);
    let act = info_span!("act").entered();
    let sample = coupler.sample_scalar_field(&scalar, &[]);
    let velocity = coupler.sample_velocity_at_positions(&field, &[]);
    drop(act);
    let _assert = info_span!("assert").entered();
    assert!(
        matches!(sample, Err(Error::InvalidConfiguration(_))),
        "{sample:?}"
    );
    assert!(
        matches!(velocity, Err(Error::InvalidConfiguration(_))),
        "{velocity:?}"
    );
    assert!(matches!(
        coupler.spread_marker_forces(&[]),
        Err(Error::InvalidConfiguration(_))
    ));
    assert!(matches!(
        PeriodicPseudospectralDns3D::new(config),
        Err(Error::InvalidConfiguration(_))
    ));
}

#[test]
fn legal_storage_boundary_and_field_mismatch() {
    let _trace = trace();
    let arrange = info_span!("arrange").entered();
    let limit = isize::MAX as usize / size_of::<Vector3<f64>>();
    let grid = NufftMarkerCoupler3D::from_dimensions((2, 3, 1), LENGTHS).expect("small grid");
    let mut field = VelocityField {
        dimensions: (3, 2, 1),
        components: vec![Vector3::new(1., 2., 3.); 6],
    };
    drop(arrange);
    let act = info_span!("act").entered();
    let boundary = NufftMarkerCoupler3D::from_dimensions((limit, 1, 1), LENGTHS)
        .expect("last legal vector layout");
    let config = PeriodicPseudospectralDnsConfig::new((limit, 1, 1), LENGTHS, 0., 1.)
        .expect("metadata only");
    let wrong_shape = grid.sample_velocity_at_positions(&field, &[]);
    field.dimensions = (2, 3, 1);
    field.components.pop();
    let short = grid.sample_velocity_at_markers(&field, &[]);
    drop(act);
    let _assert = info_span!("assert").entered();
    assert_eq!(boundary.grid().nx(), limit);
    assert_eq!(config.dimensions, (limit, 1, 1));
    assert!(matches!(
        wrong_shape,
        Err(Error::DimensionMismatch {
            expected: 6,
            actual: 6
        })
    ));
    assert!(matches!(
        short,
        Err(Error::DimensionMismatch {
            expected: 6,
            actual: 5
        })
    ));
}

#[test]
fn reject_invalid_physics_at_both_dns_entry_points() {
    let _trace = trace();
    let arrange = info_span!("arrange").entered();
    let valid =
        PeriodicPseudospectralDnsConfig::new((2, 3, 4), LENGTHS, 0., 1.).expect("valid domain");
    let mut invalid = Vec::new();
    for length in [
        0.,
        -1.,
        f64::NAN,
        f64::INFINITY,
        f64::from_bits(1),
        f64::MAX,
        1e-200,
        1e160,
    ] {
        invalid.push(PeriodicPseudospectralDnsConfig {
            lengths: (1., length, 4.),
            ..valid
        });
    }
    for value in [-1., f64::NAN, f64::INFINITY] {
        invalid.push(PeriodicPseudospectralDnsConfig {
            kinematic_viscosity: value,
            ..valid
        });
        invalid.push(PeriodicPseudospectralDnsConfig {
            time_step: value,
            ..valid
        });
    }
    invalid.push(PeriodicPseudospectralDnsConfig {
        time_step: 0.,
        ..valid
    });
    drop(arrange);
    for config in invalid {
        let act = info_span!("act", ?config).entered();
        let checked = PeriodicPseudospectralDnsConfig::new(
            config.dimensions,
            config.lengths,
            config.kinematic_viscosity,
            config.time_step,
        );
        let solver = PeriodicPseudospectralDns3D::new(config);
        drop(act);
        let _assert = info_span!("assert").entered();
        assert!(
            matches!(solver, Err(Error::InvalidConfiguration(_))),
            "{config:?}"
        );
        assert!(
            matches!(checked, Err(Error::InvalidConfiguration(_))),
            "{config:?}"
        );
    }
}

#[test]
fn transverse_wave_decays_and_singleton_axes_have_only_dc() {
    let _trace = trace();
    let arrange = info_span!("arrange").entered();
    // u=(0,cos(x),0) has zero advection and k²=1. With ν dt = 1,
    // the semi-implicit step multiplies the two occupied modes by 1/2.
    let config = PeriodicPseudospectralDnsConfig::new(
        (4, 1, 1),
        (std::f64::consts::TAU, f64::from_bits(1), 1.),
        1.,
        1.,
    )
    .expect("DC needs no reciprocal length");
    let solver = PeriodicPseudospectralDns3D::new(config).expect("four x samples");
    let field = VelocityField {
        dimensions: config.dimensions,
        components: [1., 0., -1., 0.].map(|y| Vector3::new(0., y, 0.)).to_vec(),
    };
    let mut forcing = field.clone();
    forcing.dimensions = (1, 4, 1);
    drop(arrange);
    let act = info_span!("act").entered();
    let wave = solver.advance_euler(&field).expect("valid field");
    let wrong = solver.advance_euler_with_forcing(&field, &forcing);
    forcing.dimensions = config.dimensions;
    forcing.components.pop();
    let short = solver.nonlinear_advection(&forcing);
    drop(act);
    let _assert = info_span!("assert").entered();
    assert_eq!(wave.dimensions, field.dimensions);
    assert_eq!(
        wave.components,
        [0.5, 0., -0.5, 0.].map(|y| Vector3::new(0., y, 0.))
    );
    assert!(matches!(wrong, Err(Error::InvalidConfiguration(_))));
    assert!(matches!(short, Err(Error::InvalidConfiguration(_))));
}

#[test]
fn denominator_at_last_finite_time_step() {
    let _trace = trace();
    let arrange = info_span!("arrange").entered();
    // k²_max = 1 and ν = 2. Doubling the adjacent larger step overflows.
    let dt = f64::MAX / 2.;
    let config = |step| {
        PeriodicPseudospectralDnsConfig::new((2, 1, 1), (std::f64::consts::TAU, 1., 1.), 2., step)
    };
    drop(arrange);
    let act = info_span!("act").entered();
    let legal = config(dt);
    let rejected = config(dt.next_up());
    drop(act);
    let _assert = info_span!("assert").entered();
    assert_eq!(legal.expect("last finite denominator").time_step, dt);
    assert!(matches!(rejected, Err(Error::InvalidConfiguration(_))));
}
