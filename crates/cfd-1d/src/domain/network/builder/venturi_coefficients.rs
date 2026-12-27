//! Venturi-specific resistance coefficient computation.
//!
//! Extracts venturi tube coefficients from schematics geometry metadata for
//! use in the network builder pipeline.
//!
//! The coefficient probe must be driven by an infinitesimal flow rate with the
//! explicit velocity left unset. Passing `velocity = Some(0)` forces the venturi
//! model into its zero-flow fallback and suppresses the angle-dependent inertial
//! loss coefficient.

use aequitas::systems::si::quantities::{
    HydraulicResistance, QuadraticHydraulicResistance, VolumetricFlowRate,
};
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use cfd_core::physics::fluid::FluidTrait;
use eunomia::FloatElement;

/// Compute venturi (R, K) pair from schematics geometry metadata.
///
/// Uses the analytical Venturi model with discharge and expansion coefficients
/// derived from the convergent/divergent half-angles.
pub(crate) fn venturi_coefficients<T, F>(
    metadata: &cfd_schematics::geometry::metadata::VenturiGeometryMetadata,
    fluid: &F,
) -> Result<(HydraulicResistance<T>, QuadraticHydraulicResistance<T>)>
where
    T: CfdScalar + Copy,
    F: FluidTrait<T> + Clone,
{
    use crate::physics::resistance::models::{
        ExpansionType, FlowConditions as ModelFlowConditions, ResistanceModel, VenturiGeometry,
        VenturiModel,
    };
    use crate::{discharge_coefficient_from_convergent_half_angle_deg, venturi_taper_length_m};

    let validate_positive = |name: &str, value: f64| -> Result<f64> {
        if value.is_finite() && value > 0.0 {
            Ok(value)
        } else {
            Err(Error::InvalidConfiguration(format!(
                "Venturi {name} must be finite and positive"
            )))
        }
    };

    let validate_angle = |name: &str, value: f64| -> Result<f64> {
        if value.is_finite() && (1.0..=45.0).contains(&value) {
            Ok(value)
        } else {
            Err(Error::InvalidConfiguration(format!(
                "Venturi {name} must lie in [1, 45] degrees"
            )))
        }
    };

    let inlet_width = validate_positive("inlet width", metadata.inlet_width_m.into_base())?;
    let throat_width = validate_positive("throat width", metadata.throat_width_m.into_base())?;
    let throat_height = validate_positive("throat height", metadata.throat_height_m.into_base())?;
    let outlet_width = validate_positive("outlet width", metadata.outlet_width_m.into_base())?;
    let throat_length = validate_positive("throat length", metadata.throat_length_m.into_base())?;
    let convergent_angle = validate_angle(
        "convergent half-angle",
        metadata.convergent_half_angle.into_base().to_degrees(),
    )?;
    let divergent_angle = validate_angle(
        "divergent half-angle",
        metadata.divergent_half_angle.into_base().to_degrees(),
    )?;

    let hydraulic_diameter =
        |width_m: f64, height_m: f64| 2.0 * width_m * height_m / (width_m + height_m);
    let inlet_d = hydraulic_diameter(inlet_width, throat_height);
    let throat_d = hydraulic_diameter(throat_width, throat_height);
    let outlet_d = hydraulic_diameter(outlet_width, throat_height);
    let conv_len = venturi_taper_length_m(inlet_width, throat_width, convergent_angle)?;
    let diff_len = venturi_taper_length_m(outlet_width, throat_width, divergent_angle)?;
    let total_length = throat_length + conv_len + diff_len;

    let inlet_d_t = <T as FloatElement>::from_f64(inlet_d);
    let throat_d_t = <T as FloatElement>::from_f64(throat_d);
    let outlet_d_t = <T as FloatElement>::from_f64(outlet_d);
    let throat_len_t = <T as FloatElement>::from_f64(throat_length);
    let total_len_t = <T as FloatElement>::from_f64(total_length);

    let mut model = VenturiModel::new(inlet_d_t, throat_d_t, outlet_d_t, throat_len_t, total_len_t)
        .with_geometry(VenturiGeometry::Custom {
            discharge_coefficient: discharge_coefficient_from_convergent_half_angle_deg(
                convergent_angle,
            )?,
        })
        .with_expansion(ExpansionType::Gradual {
            half_angle_deg: divergent_angle,
        });
    model.throat_roughness = <T as FloatElement>::from_f64(1e-7);

    let conds = ModelFlowConditions::from_flow_rate(VolumetricFlowRate::from_base(
        <T as FloatElement>::from_f64(1e-12),
    ));
    model.calculate_coefficients(fluid, &conds)
}

#[cfg(test)]
mod tests {
    use super::venturi_coefficients;
    use aequitas::systems::si::quantities::{Angle, Dimensionless, Length};
    use aequitas::systems::si::quantities::{Velocity, VolumetricFlowRate};
    use cfd_core::physics::fluid::database::water_20c;
    use cfd_schematics::geometry::metadata::VenturiGeometryMetadata;
    use eunomia::assert_relative_eq;

    #[test]
    fn venturi_coefficients_matches_manual_model() -> cfd_core::error::Result<()> {
        use crate::physics::resistance::models::{
            ExpansionType, FlowConditions as ModelFlowConditions, ResistanceModel, VenturiGeometry,
            VenturiModel,
        };
        use crate::{discharge_coefficient_from_convergent_half_angle_deg, venturi_taper_length_m};

        let metadata = VenturiGeometryMetadata {
            throat_width_m: Length::from_base(4.0e-4),
            throat_height_m: Length::from_base(2.0e-4),
            throat_length_m: Length::from_base(8.0e-4),
            inlet_width_m: Length::from_base(1.0e-3),
            outlet_width_m: Length::from_base(1.2e-3),
            convergent_half_angle: Angle::from_base(7.0_f64.to_radians()),
            divergent_half_angle: Angle::from_base(5.0_f64.to_radians()),
            throat_position: Dimensionless::from_base(0.5),
        };
        let fluid = water_20c::<f64>()?;

        let (r, k) = venturi_coefficients(&metadata, &fluid)?;
        let (r, k) = (r.into_base(), k.into_base());

        let hydraulic_diameter =
            |width_m: f64, height_m: f64| 2.0 * width_m * height_m / (width_m + height_m);
        let inlet_width = metadata.inlet_width_m.into_base();
        let throat_width = metadata.throat_width_m.into_base();
        let throat_height = metadata.throat_height_m.into_base();
        let outlet_width = metadata.outlet_width_m.into_base();
        let throat_length = metadata.throat_length_m.into_base();
        let convergent_angle = metadata.convergent_half_angle.into_base().to_degrees();
        let divergent_angle = metadata.divergent_half_angle.into_base().to_degrees();
        let inlet_d = hydraulic_diameter(inlet_width, throat_height);
        let throat_d = hydraulic_diameter(throat_width, throat_height);
        let outlet_d = hydraulic_diameter(outlet_width, throat_height);
        let conv_len = venturi_taper_length_m(inlet_width, throat_width, convergent_angle)?;
        let diff_len = venturi_taper_length_m(outlet_width, throat_width, divergent_angle)?;
        let total_length = throat_length + conv_len + diff_len;

        let inlet_d_t = inlet_d;
        let throat_d_t = throat_d;
        let outlet_d_t = outlet_d;
        let throat_len_t = throat_length;
        let total_len_t = total_length;

        let manual =
            VenturiModel::new(inlet_d_t, throat_d_t, outlet_d_t, throat_len_t, total_len_t)
                .with_geometry(VenturiGeometry::Custom {
                    discharge_coefficient: discharge_coefficient_from_convergent_half_angle_deg(
                        convergent_angle,
                    )?,
                })
                .with_expansion(ExpansionType::Gradual {
                    half_angle_deg: divergent_angle,
                });

        let conditions =
            ModelFlowConditions::from_flow_rate(VolumetricFlowRate::from_base(1.0e-12));
        let (manual_r, manual_k) = manual.calculate_coefficients(&fluid, &conditions)?;
        let (manual_r, manual_k) = (manual_r.into_base(), manual_k.into_base());

        assert_relative_eq!(r, manual_r, epsilon = manual_r.abs().max(1.0) * 1e-12);
        assert_relative_eq!(k, manual_k, epsilon = manual_k.abs().max(1.0) * 1e-12);

        Ok(())
    }

    #[test]
    fn venturi_coefficients_avoid_zero_velocity_fallback() -> cfd_core::error::Result<()> {
        use crate::physics::resistance::models::{
            ExpansionType, FlowConditions as ModelFlowConditions, ResistanceModel, VenturiGeometry,
            VenturiModel,
        };
        use crate::{discharge_coefficient_from_convergent_half_angle_deg, venturi_taper_length_m};

        let metadata = VenturiGeometryMetadata {
            throat_width_m: Length::from_base(4.0e-4),
            throat_height_m: Length::from_base(2.0e-4),
            throat_length_m: Length::from_base(8.0e-4),
            inlet_width_m: Length::from_base(1.0e-3),
            outlet_width_m: Length::from_base(1.2e-3),
            convergent_half_angle: Angle::from_base(12.0_f64.to_radians()),
            divergent_half_angle: Angle::from_base(7.0_f64.to_radians()),
            throat_position: Dimensionless::from_base(0.5),
        };
        let fluid = water_20c::<f64>()?;

        let (_, builder_k) = venturi_coefficients(&metadata, &fluid)?;
        let builder_k = builder_k.into_base();

        let hydraulic_diameter =
            |width_m: f64, height_m: f64| 2.0 * width_m * height_m / (width_m + height_m);
        let inlet_width = metadata.inlet_width_m.into_base();
        let throat_width = metadata.throat_width_m.into_base();
        let throat_height = metadata.throat_height_m.into_base();
        let outlet_width = metadata.outlet_width_m.into_base();
        let throat_length = metadata.throat_length_m.into_base();
        let convergent_angle = metadata.convergent_half_angle.into_base().to_degrees();
        let divergent_angle = metadata.divergent_half_angle.into_base().to_degrees();
        let inlet_d = hydraulic_diameter(inlet_width, throat_height);
        let throat_d = hydraulic_diameter(throat_width, throat_height);
        let outlet_d = hydraulic_diameter(outlet_width, throat_height);
        let conv_len = venturi_taper_length_m(inlet_width, throat_width, convergent_angle)?;
        let diff_len = venturi_taper_length_m(outlet_width, throat_width, divergent_angle)?;
        let total_length = throat_length + conv_len + diff_len;

        let manual = VenturiModel::new(inlet_d, throat_d, outlet_d, throat_length, total_length)
            .with_geometry(VenturiGeometry::Custom {
                discharge_coefficient: discharge_coefficient_from_convergent_half_angle_deg(
                    convergent_angle,
                )?,
            })
            .with_expansion(ExpansionType::Gradual {
                half_angle_deg: divergent_angle,
            });

        let flow_probe =
            ModelFlowConditions::from_flow_rate(VolumetricFlowRate::from_base(1.0e-12));
        let (_, flow_probe_k) = manual.calculate_coefficients(&fluid, &flow_probe)?;
        let flow_probe_k = flow_probe_k.into_base();

        let mut zero_velocity = ModelFlowConditions::new(Velocity::from_base(0.0));
        zero_velocity.flow_rate = Some(VolumetricFlowRate::from_base(1.0e-12));
        let (_, zero_velocity_k) = manual.calculate_coefficients(&fluid, &zero_velocity)?;
        let zero_velocity_k = zero_velocity_k.into_base();

        assert_relative_eq!(
            builder_k,
            flow_probe_k,
            epsilon = flow_probe_k.abs().max(1.0) * 1e-12
        );
        assert!(builder_k > 0.0);
        assert_eq!(zero_velocity_k, 0.0);
        assert!(builder_k > zero_velocity_k);

        Ok(())
    }
}
