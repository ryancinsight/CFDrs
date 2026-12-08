use super::*;
use crate::physics::cavitation::rayleigh_plesset::RayleighPlesset;
use aequitas::systems::si::quantities::{
    Dimensionless, DynamicViscosity, Frequency, Length, MassDensity, Pressure, SurfaceTension,
};
use aequitas::systems::si::units::{Megahertz, Megapascal};

fn pressure(value: f64) -> Pressure<f64> {
    Pressure::from_base(value)
}

fn frequency(value: f64) -> Frequency<f64> {
    Frequency::from_base(value)
}

fn create_test_bubble() -> RayleighPlesset<f64> {
    RayleighPlesset {
        initial_radius: Length::from_base(1e-6),
        liquid_density: MassDensity::from_base(998.0),
        liquid_viscosity: DynamicViscosity::from_base(1.002e-3),
        surface_tension: SurfaceTension::from_base(0.0728),
        vapor_pressure: Pressure::from_base(2339.0),
        polytropic_index: 1.4,
    }
}

#[test]
fn test_regime_classification_none() {
    let bubble = create_test_bubble();
    let classifier = CavitationRegimeClassifier::new(bubble, pressure(1e5), None, None);

    let regime = classifier.classify_regime();
    assert_eq!(regime, CavitationRegime::None);
}

#[test]
fn test_regime_classification_stable() {
    let bubble = create_test_bubble();
    let classifier = CavitationRegimeClassifier::new(
        bubble,
        pressure(3e4),
        Some(pressure(2e4)),
        Some(frequency(20e3)),
    );

    let regime = classifier.classify_regime();
    assert_eq!(regime, CavitationRegime::Stable);
}

#[test]
fn test_regime_classification_inertial() {
    let bubble = create_test_bubble();
    let classifier = CavitationRegimeClassifier::new(
        bubble,
        pressure(1e5),
        Some(pressure(1e6)),
        Some(frequency(20e3)),
    );

    let regime = classifier.classify_regime();
    assert_eq!(regime, CavitationRegime::Inertial);
}

#[test]
fn mechanical_index_normalizes_pascal_and_hertz() {
    for (pressure_pa, frequency_hz, expected) in [
        (1_000_000.0, 1_000_000.0, 1.0),
        (500_000.0, 4_000_000.0, 0.25),
        (800_000.0, 250_000.0, 1.6),
        (0.0, 1_000_000.0, 0.0),
    ] {
        let classifier = CavitationRegimeClassifier::new(
            create_test_bubble(),
            pressure(100_000.0),
            Some(pressure(pressure_pa)),
            Some(frequency(frequency_hz)),
        );
        let mi: Dimensionless<f64> = classifier
            .mechanical_index()
            .expect("valid acoustic inputs");
        assert!((mi.into_base() - expected).abs() < 1e-12);
        let analysis = classifier.analyze().expect("valid acoustic inputs");
        assert_eq!(analysis.mechanical_index, mi);
    }
}

#[test]
fn mechanical_index_accepts_scaled_aequitas_units_in_f32() {
    let bubble = create_test_bubble();
    let bubble = RayleighPlesset {
        initial_radius: bubble.initial_radius.cast(),
        liquid_density: bubble.liquid_density.cast(),
        liquid_viscosity: bubble.liquid_viscosity.cast(),
        surface_tension: bubble.surface_tension.cast(),
        vapor_pressure: bubble.vapor_pressure.cast(),
        polytropic_index: 1.4_f32,
    };
    let classifier = CavitationRegimeClassifier::new(
        bubble,
        Pressure::from_base(100_000.0),
        Some(Pressure::from_unit::<Megapascal>(0.5)),
        Some(Frequency::from_unit::<Megahertz>(4.0)),
    );
    let mi: Dimensionless<f32> = classifier
        .mechanical_index()
        .expect("valid acoustic inputs");
    assert!((mi.into_base() - 0.25).abs() <= f32::EPSILON);
}

#[test]
fn missing_acoustic_inputs_are_distinct_from_invalid_inputs() {
    let bubble = create_test_bubble();
    let no_acoustics = CavitationRegimeClassifier::new(bubble, pressure(1e5), None, None);
    let analysis = no_acoustics.analyze().expect("valid hydrodynamic inputs");
    assert!(analysis.mechanical_index.into_base().abs() < f64::EPSILON);
    assert!(analysis.inertial_threshold.is_none());
    assert!(
        analysis
            .to_string()
            .contains("Inertial Threshold: unavailable")
    );

    let no_frequency =
        CavitationRegimeClassifier::new(bubble, pressure(1e5), Some(pressure(1e6)), None);
    let analysis = no_frequency.analyze().expect("missing optional frequency");
    assert!(analysis.mechanical_index.into_base().abs() < f64::EPSILON);
    assert!(analysis.inertial_threshold.is_none());
    assert_eq!(analysis.regime, CavitationRegime::Stable);

    for invalid_frequency in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let classifier = CavitationRegimeClassifier::new(
            bubble,
            pressure(1e5),
            Some(pressure(1e6)),
            Some(frequency(invalid_frequency)),
        );
        assert!(classifier.inertial_threshold().is_none());
        assert!(classifier.mechanical_index().is_err());
        assert!(classifier.analyze().is_err());
    }
    for invalid_pressure in [-1.0, f64::NAN, f64::INFINITY] {
        let classifier = CavitationRegimeClassifier::new(
            bubble,
            pressure(1e5),
            Some(pressure(invalid_pressure)),
            Some(frequency(1e6)),
        );
        assert!(classifier.mechanical_index().is_err());
        assert!(classifier.analyze().is_err());
    }
}

#[test]
fn inertial_threshold_matches_water_and_blood_reference_values() {
    // Independently evaluated Apfel–Holland fits in pascals.
    for (frequency_hz, water_pa, blood_pa) in [
        (500_000.0, 188_286.701, 194_612.026),
        (1_000_000.0, 261_919.156, 294_731.909),
        (5_000_000.0, 563_650.792, 772_630.894),
    ] {
        let classifier = CavitationRegimeClassifier::new(
            create_test_bubble(),
            pressure(100_000.0),
            Some(pressure(650_000.0)),
            Some(frequency(frequency_hz)),
        );
        for (medium, expected) in [
            (AcousticCavitationMedium::Water, water_pa),
            (AcousticCavitationMedium::Blood, blood_pa),
        ] {
            let threshold = classifier
                .clone()
                .with_acoustic_medium(medium)
                .inertial_threshold()
                .expect("valid frequency");
            assert!((threshold.into_base() - expected).abs() < 0.001);
        }
    }
}

#[test]
fn frequency_and_medium_control_the_inertial_transition() {
    for (pressure_pa, frequency_hz, medium, expected_regime, expected_risk) in [
        (
            350_000.0,
            1e6,
            AcousticCavitationMedium::Water,
            CavitationRegime::Inertial,
            1.0,
        ),
        (
            350_000.0,
            5e6,
            AcousticCavitationMedium::Water,
            CavitationRegime::Stable,
            0.05,
        ),
        (
            650_000.0,
            5e6,
            AcousticCavitationMedium::Water,
            CavitationRegime::Inertial,
            1.0,
        ),
        (
            650_000.0,
            5e6,
            AcousticCavitationMedium::Blood,
            CavitationRegime::Stable,
            0.05,
        ),
    ] {
        let classifier = CavitationRegimeClassifier::new(
            create_test_bubble(),
            pressure(1e5),
            Some(pressure(pressure_pa)),
            Some(frequency(frequency_hz)),
        )
        .with_acoustic_medium(medium);
        assert_eq!(classifier.classify_regime(), expected_regime);
        assert!((classifier.hemolysis_risk() - expected_risk).abs() < 1e-12);

        let analysis = classifier.analyze().expect("valid acoustic inputs");
        assert_eq!(analysis.regime, expected_regime);
        assert_eq!(analysis.inertial_threshold, classifier.inertial_threshold());
        assert!((analysis.hemolysis_risk - expected_risk).abs() < 1e-12);
    }
}

#[test]
fn legacy_classifier_json_defaults_to_water() {
    let bubble = create_test_bubble();
    let classifier = CavitationRegimeClassifier::new(
        bubble,
        pressure(1e5),
        Some(pressure(1e6)),
        Some(frequency(1e6)),
    );

    let mut legacy_json = serde_json::to_value(&classifier).expect("serializable classifier");
    legacy_json
        .as_object_mut()
        .expect("classifier object")
        .remove("acoustic_medium");
    let restored: CavitationRegimeClassifier<f64> =
        serde_json::from_value(legacy_json).expect("legacy classifier");
    assert_eq!(
        restored.inertial_threshold(),
        classifier.inertial_threshold()
    );
}

#[test]
fn report_displays_micrometers_and_percentages() {
    let classifier = CavitationRegimeClassifier::new(
        create_test_bubble(),
        pressure(1e5),
        Some(pressure(1e6)),
        Some(frequency(1e6)),
    );
    let report = classifier
        .analyze()
        .expect("valid acoustic inputs")
        .to_string();
    let radius_um: f64 = report
        .lines()
        .find_map(|line| line.strip_prefix("Max Bubble Radius: "))
        .and_then(|radius| radius.strip_suffix(" μm"))
        .expect("radius in micrometers")
        .parse()
        .expect("numeric radius");
    assert!((radius_um - 50.0).abs() < 1e-12);
    assert!(report.contains("Mechanical Index: 1\n"));
    assert!(report.contains("Sonoluminescence Probability: 95.0%"));
    assert!(report.contains("Damage Potential: 100.0%"));
    assert!(report.contains("Hemolysis Risk: 100.0%"));
}

#[test]
fn test_blake_threshold_matches_critical_radius_contract() {
    let bubble = create_test_bubble();
    let classifier = CavitationRegimeClassifier::new(
        bubble,
        pressure(1e5),
        Some(pressure(1e6)),
        Some(frequency(1e6)),
    );

    let critical_radius = bubble.blake_critical_radius(1e5);
    let expected = bubble.vapor_pressure.into_base()
        + (4.0 / 3.0) * bubble.surface_tension.into_base() / critical_radius;
    let actual = classifier.blake_threshold();

    assert!(critical_radius > 0.0);
    assert!((actual.into_base() - expected).abs() < 1e-12);
}

#[test]
fn test_damage_potential_ordering() {
    let bubble = create_test_bubble();

    let classifier_none = CavitationRegimeClassifier::new(bubble, pressure(1e5), None, None);
    let classifier_stable = CavitationRegimeClassifier::new(
        bubble,
        pressure(3e4),
        Some(pressure(2e4)),
        Some(frequency(20e3)),
    );
    let classifier_inertial = CavitationRegimeClassifier::new(
        bubble,
        pressure(1e5),
        Some(pressure(1e6)),
        Some(frequency(20e3)),
    );

    let damage_none = classifier_none.damage_potential();
    let damage_stable = classifier_stable.damage_potential();
    let damage_inertial = classifier_inertial.damage_potential();

    assert!(damage_none < damage_stable);
    assert!(damage_stable < damage_inertial);
}

#[test]
fn test_hemolysis_risk_inertial_highest() {
    let bubble = create_test_bubble();

    let classifier_stable = CavitationRegimeClassifier::new(
        bubble,
        pressure(1e5),
        Some(pressure(1e4)),
        Some(frequency(20e3)),
    );
    let classifier_inertial = CavitationRegimeClassifier::new(
        bubble,
        pressure(1e5),
        Some(pressure(1e6)),
        Some(frequency(20e3)),
    );

    let risk_stable = classifier_stable.hemolysis_risk();
    let risk_inertial = classifier_inertial.hemolysis_risk();

    assert!(risk_inertial > risk_stable);
    assert!(risk_inertial > 0.5);
}

#[test]
fn test_full_analysis() {
    let bubble = create_test_bubble();
    let classifier = CavitationRegimeClassifier::new(
        bubble,
        pressure(1e5),
        Some(pressure(5e5)),
        Some(frequency(20e3)),
    );

    let analysis = classifier.analyze().expect("expected value");

    assert_eq!(analysis.regime, CavitationRegime::Inertial);
    assert!(analysis.blake_threshold.into_base() > 0.0);
    assert!(
        analysis
            .inertial_threshold
            .expect("acoustic threshold")
            .into_base()
            > 0.0
    );
    assert!(analysis.max_bubble_radius > bubble.initial_radius);
    assert!(analysis.sonoluminescence_probability > 0.5);
}
