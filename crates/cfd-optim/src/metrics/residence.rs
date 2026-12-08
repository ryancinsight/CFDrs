use serde::{Deserialize, Serialize};

use crate::domain::BlueprintCandidate;
use aequitas::systems::si::quantities::{Area, Time, Velocity, Volume, VolumetricFlowRate};

use super::blueprint_graph::BlueprintSolveSummary;

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ResidenceMetrics {
    pub treatment_volume_m3: f64,
    pub treatment_residence_time_s: f64,
    pub treatment_flow_fraction: f64,
    pub mean_treatment_velocity_m_s: f64,
}

#[derive(Debug, Clone, Copy)]
pub(crate) struct TypedResidenceMetrics {
    pub(crate) treatment_volume: Volume,
    pub(crate) treatment_residence_time: Time,
    pub(crate) treatment_flow_fraction: f64,
    pub(crate) mean_treatment_velocity: Velocity,
}

impl TypedResidenceMetrics {
    fn into_serialized(self) -> ResidenceMetrics {
        ResidenceMetrics {
            treatment_volume_m3: self.treatment_volume.into_base(),
            treatment_residence_time_s: self.treatment_residence_time.into_base(),
            treatment_flow_fraction: self.treatment_flow_fraction,
            mean_treatment_velocity_m_s: self.mean_treatment_velocity.into_base(),
        }
    }
}

pub(crate) fn compute_typed_residence_metrics(
    _candidate: &BlueprintCandidate,
    solve: &BlueprintSolveSummary<'_>,
) -> TypedResidenceMetrics {
    let mut treatment_volume = Volume::from_base(0.0);
    let mut velocities = Vec::new();

    for sample in &solve.channel_samples {
        if !sample.is_treatment_channel {
            continue;
        }
        let area_m2 = sample.cross_section.area().into_base().max(1.0e-18);
        let volume = sample.length_m * Area::from_base(area_m2);
        let flow = VolumetricFlowRate::from_base(sample.flow_m3_s.into_base().abs().max(1.0e-18));
        treatment_volume += volume;
        velocities.push(flow / Area::from_base(area_m2));
    }

    // Treatment-zone inlet cut: entry edges are treatment channels whose
    // upstream node is not fed by another treatment channel. Summing only
    // the entries counts each series path once, so τ and the flow fraction
    // no longer depend on how a treatment path is segmented: τ = V_treat /
    // Q_treat and fraction = Q_treat / Q_in.
    let treatment_fed_nodes: std::collections::HashSet<&str> = solve
        .channel_samples
        .iter()
        .filter(|sample| sample.is_treatment_channel)
        .map(|sample| sample.to_node)
        .collect();
    let treatment_inflow_m3_s = solve
        .channel_samples
        .iter()
        .filter(|sample| {
            sample.is_treatment_channel && !treatment_fed_nodes.contains(sample.from_node)
        })
        .map(|sample| sample.flow_m3_s.into_base().abs())
        .sum::<f64>()
        .max(1.0e-18);
    let treatment_residence_time =
        treatment_volume / VolumetricFlowRate::from_base(treatment_inflow_m3_s);
    let treatment_flow_fraction =
        (treatment_inflow_m3_s / solve.inlet_flow_m3_s.into_base().max(1.0e-18)).clamp(0.0, 1.0);

    let mean_treatment_velocity = if velocities.is_empty() {
        Velocity::from_base(0.0)
    } else {
        Velocity::from_base(
            velocities
                .iter()
                .map(|velocity| velocity.into_base())
                .sum::<f64>()
                / velocities.len() as f64,
        )
    };

    TypedResidenceMetrics {
        treatment_volume,
        treatment_residence_time,
        treatment_flow_fraction,
        mean_treatment_velocity,
    }
}

pub fn compute_residence_metrics(
    candidate: &BlueprintCandidate,
    solve: &BlueprintSolveSummary<'_>,
) -> ResidenceMetrics {
    compute_typed_residence_metrics(candidate, solve).into_serialized()
}

#[cfg(test)]
mod tests {
    use super::super::blueprint_graph::{BlueprintSolveSample, BlueprintSolveSummary};
    use super::*;
    use aequitas::systems::si::quantities::{Length, Pressure};
    use cfd_1d::SolvePathStatus;
    use cfd_schematics::domain::model::{ChannelShape, CrossSectionSpec};

    use crate::domain::fixtures::{canonical_option2_candidate, operating_point};

    /// Unit-area rectangular section (1 mm × 1 mm) so a 1 mm segment holds 1 nL.
    fn unit_section() -> CrossSectionSpec {
        CrossSectionSpec::Rectangular {
            width_m: Length::from_base(1.0e-3),
            height_m: Length::from_base(1.0e-3),
        }
    }

    fn sample<'a>(
        id: &'a str,
        from_node: &'a str,
        to_node: &'a str,
        length_m: f64,
        flow_m3_s: f64,
        is_treatment_channel: bool,
    ) -> BlueprintSolveSample<'a> {
        BlueprintSolveSample {
            id,
            from_node,
            to_node,
            length_m: Length::from_base(length_m),
            cross_section: unit_section(),
            channel_shape: ChannelShape::Straight,
            flow_m3_s: VolumetricFlowRate::from_base(flow_m3_s),
            from_pressure_pa: Pressure::from_base(0.0),
            is_treatment_channel,
            is_venturi_channel: false,
            venturi_throat_count: 0,
        }
    }

    fn solve_summary(
        inlet_flow_m3_s: f64,
        channel_samples: Vec<BlueprintSolveSample<'static>>,
    ) -> BlueprintSolveSummary<'static> {
        BlueprintSolveSummary {
            inlet_pressure_pa: Pressure::from_base(30_000.0),
            inlet_flow_m3_s: VolumetricFlowRate::from_base(inlet_flow_m3_s),
            flow_uniformity: 1.0,
            venturi_flow_fraction: 0.0,
            mean_residence_time_s: Time::from_base(0.0),
            solve_path_status: SolvePathStatus::PrimaryConverged,
            remerge_loss_pa: Pressure::from_base(0.0),
            channel_samples,
        }
    }

    fn candidate() -> BlueprintCandidate {
        canonical_option2_candidate("residence-test", operating_point(2.0e-6, 30_000.0, 0.18))
    }

    #[test]
    fn series_segmentation_does_not_change_residence_time() {
        // One treatment path of 3 nL split into three 1 nL series segments
        // (e.g. converging / throat / diverging) at 1 nL/s: τ = 3 s.
        let split = solve_summary(
            1.0e-9,
            vec![
                sample("seg-a", "n0", "n1", 1.0e-3, 1.0e-9, true),
                sample("seg-b", "n1", "n2", 1.0e-3, 1.0e-9, true),
                sample("seg-c", "n2", "n3", 1.0e-3, 1.0e-9, true),
            ],
        );
        // The same geometry as a single 3 nL channel.
        let whole = solve_summary(
            1.0e-9,
            vec![sample("whole", "n0", "n3", 3.0e-3, 1.0e-9, true)],
        );

        let split_metrics = compute_typed_residence_metrics(&candidate(), &split);
        let whole_metrics = compute_typed_residence_metrics(&candidate(), &whole);

        assert!(
            (split_metrics.treatment_residence_time.into_base() - 3.0).abs() < 1e-12,
            "3 series segments must give τ = 3 s, got {}",
            split_metrics.treatment_residence_time.into_base()
        );
        assert!(
            (split_metrics.treatment_residence_time.into_base()
                - whole_metrics.treatment_residence_time.into_base())
            .abs()
                < 1e-12,
            "residence time must not depend on segmentation"
        );
        assert_eq!(split_metrics.treatment_flow_fraction, 1.0);
    }

    #[test]
    fn parallel_paths_with_series_segments() {
        // Two parallel treatment paths of two 1 nL series segments each,
        // 0.5 nL/s per path, 1 nL/s inlet: τ = 4 nL / 1 nL/s = 4 s.
        let solve = solve_summary(
            1.0e-9,
            vec![
                sample("p1-a", "n0", "a1", 1.0e-3, 0.5e-9, true),
                sample("p1-b", "a1", "out", 1.0e-3, 0.5e-9, true),
                sample("p2-a", "n0", "b1", 1.0e-3, 0.5e-9, true),
                sample("p2-b", "b1", "out", 1.0e-3, 0.5e-9, true),
            ],
        );
        let metrics = compute_typed_residence_metrics(&candidate(), &solve);
        assert!(
            (metrics.treatment_residence_time.into_base() - 4.0).abs() < 1e-12,
            "parallel series paths must give τ = 4 s, got {}",
            metrics.treatment_residence_time.into_base()
        );
        assert_eq!(metrics.treatment_flow_fraction, 1.0);
    }

    #[test]
    fn partial_treatment_flow_fraction_uses_inlet_cut() {
        // Two series segments carrying half the inlet flow plus a bypass:
        // the fraction must be 0.5, not saturate at 1.0, and τ = 2 nL / 0.5 nL/s.
        let solve = solve_summary(
            1.0e-9,
            vec![
                sample("treat-a", "n0", "t1", 1.0e-3, 0.5e-9, true),
                sample("treat-b", "t1", "out", 1.0e-3, 0.5e-9, true),
                sample("bypass", "n0", "out", 2.0e-3, 0.5e-9, false),
            ],
        );
        let metrics = compute_typed_residence_metrics(&candidate(), &solve);
        assert!(
            (metrics.treatment_flow_fraction - 0.5).abs() < 1e-12,
            "fraction must be Q_treat / Q_in = 0.5, got {}",
            metrics.treatment_flow_fraction
        );
        assert!(
            (metrics.treatment_residence_time.into_base() - 4.0).abs() < 1e-12,
            "τ must be V_treat / Q_treat = 4 s, got {}",
            metrics.treatment_residence_time.into_base()
        );
    }
}
