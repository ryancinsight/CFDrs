//! Independent specific-work oracle for the public report boundary.
use super::hydraulics::hydraulic_metrics;
use crate::domain::fixtures::{operating_point, stage0_venturi_candidate};
use aequitas::systems::si::quantities::{Pressure, VolumetricFlowRate};
use cfd_schematics::topology::VenturiPlacementMode;
use tracing::info_span;

use crate::reporting::test_support::trace;

#[test]
fn report_conserves_captured_work_per_processed_volume() {
    let _guard = trace();
    // Sweep powers of two so multiplication by Q introduces no rounding
    // in the normal range. The lowest flow also exercises zero capture.
    let reports = [-20, -18, -16, -14, -12].map(|exponent| {
        let q = 2.0_f64.powi(exponent);
        let candidate = info_span!("arrange", q).in_scope(|| {
            stage0_venturi_candidate(
                "specific-work",
                operating_point(q, 30_000.0, 0.18),
                VenturiPlacementMode::StraightSegment,
            )
        });
        info_span!("act", q).in_scope(|| {
            let report =
                crate::compute_blueprint_report_metrics(&candidate).expect("venturi report");
            tracing::info!(
                report.acoustic_capture_efficiency,
                report.total_pressure_drop_pa,
                report.mean_residence_time_s,
                report.specific_cavitation_energy_j_ml
            );
            (q, report)
        })
    });
    info_span!("assert").in_scope(|| {
        let mut active = 0;
        for (q, report) in reports {
            let efficiency = report.acoustic_capture_efficiency;
            assert!((0.0..=1.0).contains(&efficiency));
            assert!(report.total_pressure_drop_pa > 0.0);
            assert_eq!(report.mechanical_power_w, report.total_pressure_drop_pa * q);
            // In one second, P watts supply P joules to Q * 10^6 mL.
            let expected = efficiency * report.mechanical_power_w / (q * 1_000_000.0);
            assert_eq!(
                report.specific_cavitation_energy_j_ml.to_bits(),
                expected.to_bits()
            );
            active += usize::from(efficiency > 0.0);
        }
        assert!((2..5).contains(&active));
    });
}

#[test]
fn one_tenth_capture_at_one_hundred_kilopascals() {
    use aequitas::systems::si::units::{JoulePerMilliliter, Kilopascal};

    let _guard = trace();
    let drop = info_span!("arrange").in_scope(|| Pressure::from_unit::<Kilopascal>(100.0_f64));
    for q in [1.0e-18, 2.0e-6, 0.5, 1.0, 1.0_f64.next_up()] {
        let (power, specific) = info_span!("act", q)
            .in_scope(|| hydraulic_metrics(drop, VolumetricFlowRate::from_base(q), 0.1));
        info_span!("assert").in_scope(|| {
            assert_eq!(power.into_base(), 100_000.0 * q);
            assert_eq!(specific.into_base(), 10_000.0);
            assert_eq!(specific.in_unit::<JoulePerMilliliter>(), 0.01);
        });
    }
}

#[test]
fn mechanical_power_composes_pressure_and_volumetric_flow() {
    let _guard = trace();
    let (drop, flow) = info_span!("arrange").in_scope(|| {
        (
            Pressure::from_base(12.0_f64),
            VolumetricFlowRate::from_base(0.5),
        )
    });
    let (power, work) = info_span!("act").in_scope(|| hydraulic_metrics(drop, flow, 0.0));
    info_span!("assert").in_scope(|| {
        assert_eq!(power.into_base().to_bits(), 6.0_f64.to_bits());
        assert_eq!(work.into_base().to_bits(), 0.0_f64.to_bits());
    });
}
