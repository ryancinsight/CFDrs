//! Public SI value invariants and independent unit definitions.
use cfd_core::physics::values::{Pressure, Temperature};
use eunomia::{F4, F16};
use tracing::info_span;

#[test]
fn validated_si_values() {
    let subscriber = tracing_subscriber::fmt()
        .with_test_writer()
        .with_span_events(tracing_subscriber::fmt::format::FmtSpan::FULL)
        .finish();
    let _guard = tracing::subscriber::set_default(subscriber);
    let invalid = info_span!("arrange").in_scope(|| [f64::NAN, f64::INFINITY, f64::NEG_INFINITY]);
    let (atm, bar, psi, absolute_zero) = info_span!("act").in_scope(|| {
        (
            Pressure::from_pascals(101325.0_f64).expect("valid SI fixture"),
            Pressure::from_bar(-1.0_f32).expect("valid SI fixture"),
            Pressure::from_psi(1.0_f64).expect("valid SI fixture"),
            Temperature::from_kelvin(0.0_f64).expect("valid SI fixture"),
        )
    });
    let _span = info_span!("assert").entered();
    for value in invalid {
        assert!(Temperature::from_kelvin(value).is_err());
        assert!(Temperature::from_celsius(value).is_err());
        assert!(Temperature::from_fahrenheit(value).is_err());
        assert!(Pressure::from_pascals(value).is_err());
        assert!(Pressure::from_bar(value).is_err());
        assert!(Pressure::from_psi(value).is_err());
    }
    let half_bar = Pressure::from_bar(F16::from_f32(0.5)).expect("valid SI fixture");
    // 50000 is a tie between 49984 and 50016. The former has even significand.
    assert_eq!(half_bar.pascals(), F16::from_f32(49984.0));
    // 50656 / 101325 is within half a binary16 spacing of 0.5.
    assert_eq!(
        Pressure::from_pascals(F16::from_f32(50656.0))
            .expect("finite pressure")
            .atmospheres(),
        F16::from_f32(0.5)
    );
    // The exact binary32 input is 1/163840 K above absolute zero.
    assert_eq!(
        Temperature::from_celsius(-273.15_f32)
            .expect("positive kelvin")
            .kelvin(),
        1.0_f32 / 163840.0
    );
    assert!(Pressure::from_bar(F16::from_f32(1.0)).is_err());
    assert!(Pressure::from_bar(F4::from_f32(1.0)).is_err());
    assert!(Temperature::from_celsius(F4::from_f32(0.0)).is_err());
    assert!(Temperature::from_celsius((-273.15_f64).next_down()).is_err());
    assert_eq!(
        Temperature::from_celsius(-273.15_f64)
            .expect("valid SI fixture")
            .kelvin(),
        0.0
    );
    assert_eq!(
        Temperature::from_fahrenheit(32.0_f64)
            .expect("valid SI fixture")
            .kelvin(),
        273.15
    );
    assert!(serde_json::from_str::<Pressure<f32>>(r#"{"pascals":1e100}"#).is_err());
    assert!(Pressure::from_bar(f32::MAX).is_err());
    assert!(Pressure::from_psi(-f64::MAX).is_err());
    assert_eq!(absolute_zero.kelvin(), 0.0);
    assert!(Temperature::from_kelvin(0.0_f64.next_down()).is_err());
    assert_eq!(
        Temperature::from_kelvin(0.0_f64.next_up())
            .expect("valid SI fixture")
            .kelvin(),
        0.0_f64.next_up()
    );
    assert_eq!(atm.atmospheres(), 1.0);
    assert_eq!(bar.pascals(), -100000.0);
    assert_eq!(bar.bar(), -1.0);
    let pascals = 0.45359237 * 9.80665 / (0.0254 * 0.0254);
    assert!(
        (psi.pascals() - pascals).abs() <= 2.0 * f64::EPSILON * pascals,
        "psi.pascals() = {}, expected ~{pascals}",
        psi.pascals()
    );
    assert_eq!(psi.psi(), 1.0);
    assert_eq!(
        Pressure::from_pascals(13595.1_f64 * 9.80665 / 1000.0)
            .expect("valid SI fixture")
            .mmhg(),
        1.0
    );
    assert!(serde_json::from_str::<Temperature<f64>>(r#"{"kelvin":-1}"#).is_err());
    assert_eq!(
        serde_json::from_str::<Pressure<f32>>(r#"{"pascals":-100000}"#).expect("valid SI fixture"),
        bar
    );
    assert_eq!(
        serde_json::to_string(&absolute_zero).expect("valid SI fixture"),
        r#"{"kelvin":0.0}"#
    );
}
