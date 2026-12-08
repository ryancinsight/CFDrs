use super::*;
use eunomia::assert_relative_eq;

#[test]
fn cell_centres_are_staggered_from_faces() {
    let g = StaggeredGrid2D::<f64>::new(4, 4, 1.0, 1.0);
    // First cell centre at 0.5 * dx = 0.125
    assert_relative_eq!(g.x_center(0), 0.125, epsilon = 1e-12);
    // U-face at i=0 is at x=0.0 (left boundary)
    assert_relative_eq!(g.x_u_face(0), 0.0, epsilon = 1e-12);
    // U-face at i=1 is at x=0.25 (between cells 0 and 1)
    assert_relative_eq!(g.x_u_face(1), 0.25, epsilon = 1e-12);
}

#[test]
fn n_cells_matches_dimensions() {
    let g = StaggeredGrid2D::<f64>::new(8, 6, 2.0, 1.5);
    assert_eq!(g.n_cells(), 48);
}

#[test]
fn uniform_dy_at_matches_dy() {
    let g = StaggeredGrid2D::<f64>::new(4, 4, 1.0, 1.0);
    for j in 0..4 {
        assert_relative_eq!(g.dy_at(j), g.dy, epsilon = 1e-12);
    }
}

#[test]
fn stretched_grid_preserves_domain_height() {
    let yf = vec![0.0, 0.1, 0.3, 0.6, 1.0];
    let g = StaggeredGrid2D::<f64>::new_stretched_y(4, 4, 1.0, yf);
    assert_relative_eq!(g.ly, 1.0, epsilon = 1e-12);
    assert_relative_eq!(g.dy_at(0), 0.1, epsilon = 1e-12);
    assert_relative_eq!(g.dy_at(1), 0.2, epsilon = 1e-12);
    assert_relative_eq!(g.dy_at(2), 0.3, epsilon = 1e-12);
    assert_relative_eq!(g.dy_at(3), 0.4, epsilon = 1e-12);
}

#[test]
fn stretched_y_center_is_midpoint() {
    let yf = vec![0.0, 0.1, 0.3, 0.6, 1.0];
    let g = StaggeredGrid2D::<f64>::new_stretched_y(4, 4, 1.0, yf);
    assert_relative_eq!(g.y_center(0), 0.05, epsilon = 1e-12);
    assert_relative_eq!(g.y_center(1), 0.20, epsilon = 1e-12);
    assert_relative_eq!(g.y_center(2), 0.45, epsilon = 1e-12);
    assert_relative_eq!(g.y_center(3), 0.80, epsilon = 1e-12);
}

#[test]
fn stretched_constructor_rejects_bad_geometry() {
    for faces in [
        vec![0.0, 0.25],
        vec![0.0, 0.75, 0.5],
        vec![0.0, 0.25, 0.25],
        vec![0.0, f64::INFINITY, 1.0],
        vec![0.0, f64::NAN, 1.0],
        vec![2.0, 2.5, 3.0],
    ] {
        assert!(StaggeredGrid2D::try_new_stretched_y(4, 2, 1.0, faces).is_err());
    }
    assert!(StaggeredGrid2D::try_new_stretched_y(4, 1, f64::INFINITY, vec![0.0, 1.0]).is_err());
    assert!(StaggeredGrid2D::try_new_stretched_y(4, usize::MAX, 1.0_f64, vec![]).is_err());
    for nx in [16_777_217, 16_777_218] {
        assert!(StaggeredGrid2D::try_new_stretched_y(nx, 1, 1.0_f32, vec![0.0, 1.0]).is_err());
    }
    let grid = StaggeredGrid2D::new_stretched_y(16_777_216, 1, 1.0_f32, vec![0.0, 1.0]);
    assert_relative_eq!(grid.x_u_face(grid.nx), grid.lx);
}

#[test]
fn dy_face_contract_matches_for_both_grid_forms() {
    for grid in [
        StaggeredGrid2D::new(4, 2, 1.0_f64, 1.0),
        StaggeredGrid2D::new_stretched_y(4, 2, 1.0_f64, vec![0.0, 0.25, 1.0]),
    ] {
        assert_relative_eq!(grid.dy_face(0), 0.5);
        assert!(std::panic::catch_unwind(|| grid.dy_face(1)).is_err());
        assert!(std::panic::catch_unwind(|| grid.dy_face(usize::MAX)).is_err());
    }
    for grid in [
        StaggeredGrid2D::new(4, 1, 1.0_f64, 1.0),
        StaggeredGrid2D::new_stretched_y(4, 1, 1.0_f64, vec![0.0, 1.0]),
    ] {
        assert!(std::panic::catch_unwind(|| grid.dy_face(0)).is_err());
    }
}

#[test]
fn legacy_json_grids_keep_the_wire_shape_and_validate_geometry() {
    let uniform = serde_json::json!({"nx":4,"ny":2,"dx":0.25,"dy":0.5,"lx":1.0,"ly":1.0});
    let decoded: StaggeredGrid2D<f64> =
        serde_json::from_value(uniform.clone()).expect("valid legacy uniform grid");
    assert!(!decoded.is_stretched_y());
    assert_eq!(
        serde_json::to_value(decoded).expect("serialize unchanged fields"),
        uniform
    );
    let mut adjacent_spacing = uniform.clone();
    adjacent_spacing["dx"] = serde_json::json!(0.25_f64.next_up());
    assert!(serde_json::from_value::<StaggeredGrid2D<f64>>(adjacent_spacing).is_ok());
    let mut stretched = uniform;
    stretched["y_faces"] = serde_json::json!([0.0, 0.25, 1.0]);
    let decoded: StaggeredGrid2D<f64> =
        serde_json::from_value(stretched.clone()).expect("valid legacy stretched grid");
    let axis = decoded
        .try_stretched_y_axis()
        .expect("validated faces")
        .expect("stretched axis");
    assert_eq!(axis.locate(0.30), Some(1));
    assert_relative_eq!(axis.cell_width(1).expect("second cell"), 0.75);
    assert_eq!(
        serde_json::to_value(decoded).expect("serialize unchanged fields"),
        stretched
    );
    for bad_faces in [
        serde_json::json!([0.0, 1.5, 1.0]),
        serde_json::json!([0.0, 0.25, 1.5]),
        serde_json::json!([0.0, 1.0]),
    ] {
        stretched["y_faces"] = bad_faces;
        assert!(serde_json::from_value::<StaggeredGrid2D<f64>>(stretched.clone()).is_err());
    }
    stretched["y_faces"] = serde_json::json!([0.0, 0.25, 1.0]);
    stretched["dy"] = serde_json::json!(0.25);
    assert!(serde_json::from_value::<StaggeredGrid2D<f64>>(stretched).is_err());
}

#[test]
fn legacy_json_preserves_adjacent_binary64_faces() {
    let legacy = r#"{"nx":4,"ny":2,"dx":0.25,"dy":0.4659750506906274,"lx":1.0,"ly":0.9319501013812548,"y_faces":[0.0,0.9319501013812547,0.9319501013812548]}"#;
    let grid: StaggeredGrid2D<f64> =
        serde_json::from_str(legacy).expect("valid adjacent legacy faces");
    let encoded = serde_json::to_string(&grid).expect("serialize valid grid");
    let restored: StaggeredGrid2D<f64> =
        serde_json::from_str(&encoded).expect("round trip preserves adjacent faces");
    let upper = 0.931_950_101_381_254_8_f64;
    assert_eq!(restored.y_v_face(1).to_bits(), upper.next_down().to_bits());
    assert_eq!(restored.y_v_face(2).to_bits(), upper.to_bits());
}

#[test]
fn stretched_queries_stay_finite_at_large_coordinates() {
    let interior = 3.0 * 2.0_f64.powi(970);
    let spacing_grid = StaggeredGrid2D::new_stretched_y(1, 2, 1.0, vec![0.0, interior, f64::MAX]);
    assert_eq!(
        spacing_grid.dy_face(0).to_bits(),
        (f64::MAX * 0.5).to_bits()
    );
    let axis = StaggeredGrid2D::new_stretched_y(1, 2, 1.0, vec![0.0, f64::MAX * 0.5, f64::MAX]);
    let center = axis.y_center(1);
    assert!(center.is_finite());
    assert_eq!(
        center.to_bits(),
        axis.try_stretched_y_axis()
            .expect("validated faces")
            .expect("stretched axis")
            .cell_center(1)
            .expect("second cell")
            .to_bits()
    );
}
#[test]
fn typed_stretched_venturi_cells_close_the_domain() {
    let width = Length::from_unit::<aequitas::systems::si::units::Millimeter>(4.0_f64);
    let faces = [0.0, 0.045, 0.18, 0.9, 2.0]
        .map(Length::from_unit::<aequitas::systems::si::units::Millimeter>);
    let grid = StaggeredGrid2D::try_new_stretched_y_typed(7, 4, width, faces.to_vec())
        .expect("valid stretched cross-section");
    let mut total = 0.0;
    for j in 0..grid.ny {
        let width = grid.dy_at(j);
        assert!(width > 0.0);
        assert_relative_eq!(
            grid.y_center(j) - grid.y_v_face(j),
            width * 0.5,
            epsilon = 1e-18
        );
        total += width;
    }
    assert_relative_eq!(total * grid.lx, grid.lx * grid.ly, epsilon = 1e-19);
    assert_eq!(grid.cell_idx(6, 3), 27);
}

#[test]
fn large_f32_indices_use_native_sample_rounding() {
    let grid = StaggeredGrid2D::try_new_typed(
        8_388_610,
        1,
        Length::from_base(3.25_f32),
        Length::from_base(1.0_f32),
    )
    .expect("representable native scalar axis");
    let index = 8_388_609usize;
    let native = (index as f32 + 0.5) * grid.dx;
    assert_eq!(grid.x_center(index).to_bits(), native.to_bits());
}
