//! Shared generic post-processing helpers for 3D FEM flow solutions.
//!
//! Consolidates boundary flow integration, pressure extraction/averaging, and
//! element shear-rate evaluation across bifurcation, trifurcation, and other
//! 3D FEM solvers without precision-suffixed duplication.

use crate::fem::StokesFlowSolution;
use crate::fem::element::FluidElement;
use crate::fem::shape_functions::LagrangeTet10;
use crate::linalg::{Matrix3, matrix3x4_from_columns, symmetric_part, vector3_from_indexed};
use crate::scalar;
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use cfd_mesh::IndexedMesh;
use cfd_mesh::domain::core::Scalar as MeshScalar;
use cfd_mesh::domain::core::index::{FaceId, VertexId};
use cfd_mesh::domain::topology::Cell;
use eunomia::{FloatElement, NumericElement, RealField};
use leto::Vector3;

fn usize_to_scalar<T: FloatElement>(value: usize) -> T {
    let value_u64 = u64::try_from(value).expect("invariant: usize fits into u64");
    <T as FloatElement>::from_f64(<u64 as NumericElement>::to_f64(value_u64))
}

/// Integrate the unsigned volumetric flow rate `|∫_S u · n dA|` over an
/// iterator of triangulated (or polygonal) boundary faces.
///
/// If `reference_normal` is provided, each face normal is flipped when its dot
/// product with `reference_normal` is negative so that all faces contribute
/// with consistent orientation.
pub(crate) fn integrate_boundary_flow_on_faces<T, I>(
    mesh: &IndexedMesh<T>,
    solution: &StokesFlowSolution<T>,
    face_ids: I,
    reference_normal: Option<Vector3<T>>,
) -> T
where
    T: MeshScalar + CfdScalar + RealField + FloatElement + Copy,
    I: IntoIterator<Item = FaceId>,
{
    let zero = scalar::zero::<T>();
    let half = <T as FloatElement>::from_f64(0.5);
    let mut total_q = zero;

    for fid in face_ids {
        let face = mesh.faces.get(fid);
        if face.vertices.len() < 3 {
            continue;
        }
        let v0 = vector3_from_indexed(mesh.vertices.position(face.vertices[0]).coords());
        let v1 = vector3_from_indexed(mesh.vertices.position(face.vertices[1]).coords());
        let v2 = vector3_from_indexed(mesh.vertices.position(face.vertices[2]).coords());

        let n_vec = (v1 - v0).cross(v2 - v0);
        let area = n_vec.norm() * half;
        if area <= zero {
            continue;
        }
        let mut face_normal = n_vec.normalize();
        if let Some(ref_n) = reference_normal
            && face_normal.dot(ref_n) < zero
        {
            face_normal = -face_normal;
        }

        let mut u_avg = Vector3::zeros();
        for &v_id in &face.vertices {
            u_avg += solution.get_velocity(v_id.as_usize());
        }
        u_avg /= usize_to_scalar::<T>(face.vertices.len());
        total_q += u_avg.dot(face_normal) * area;
    }

    <T as NumericElement>::abs(total_q)
}

/// Integrate unsigned volumetric flow rate across all mesh faces carrying `label`.
pub(crate) fn integrate_boundary_flow<T>(
    mesh: &IndexedMesh<T>,
    solution: &StokesFlowSolution<T>,
    label: &str,
) -> T
where
    T: MeshScalar + CfdScalar + RealField + FloatElement + Copy,
{
    let labeled_faces = (0..mesh.face_count())
        .map(FaceId::from_usize)
        .filter(|&f_id| mesh.boundary_label(f_id) == Some(label));
    let total_q = integrate_boundary_flow_on_faces(mesh, solution, labeled_faces, None);
    tracing::debug!(label, "Flow integration complete");
    total_q
}

/// Extract pressure at the closest corner (pressure) node to `point`.
pub(crate) fn extract_point_pressure<T>(
    mesh: &IndexedMesh<T>,
    solution: &StokesFlowSolution<T>,
    point: Vector3<T>,
) -> T
where
    T: MeshScalar + CfdScalar + RealField + FloatElement + Copy,
{
    let mut best: Option<(T, usize)> = None;
    let n_pressure_nodes = solution.n_corner_nodes.min(mesh.vertex_count());

    for i in 0..n_pressure_nodes {
        let pos = vector3_from_indexed(mesh.vertices.position(VertexId::from_usize(i)).coords());
        let dist = (pos - point).norm();
        if best.is_none_or(|(min_dist, _)| dist < min_dist) {
            best = Some((dist, i));
        }
    }

    let best_node = best.map_or(0, |(_, idx)| idx);
    solution.get_pressure(best_node)
}

/// Average nodal pressure across corner nodes on the given boundary faces.
pub(crate) fn average_boundary_pressure_on_faces<T>(
    mesh: &IndexedMesh<T>,
    solution: &StokesFlowSolution<T>,
    face_ids: &[FaceId],
) -> Option<T>
where
    T: MeshScalar + RealField + FloatElement + Copy,
{
    let mut sum = scalar::zero::<T>();
    let mut count: usize = 0;

    for &fid in face_ids {
        let face = mesh.faces.get(fid);
        for &vi in &face.vertices {
            let vi_u = vi.as_usize();
            if vi_u < solution.n_corner_nodes {
                sum += solution.get_pressure(vi_u);
                count += 1;
            }
        }
    }

    (count > 0).then(|| sum / usize_to_scalar::<T>(count))
}

/// Compute scalar shear rate `γ̇ = sqrt(2 ε_ij ε_ij)` from a velocity gradient
/// tensor `L_{ij} = ∂u_i / ∂x_j`.
pub(crate) fn shear_rate_from_velocity_gradient<T>(l: &Matrix3<T>) -> T
where
    T: CfdScalar + RealField + FloatElement + Copy,
{
    let epsilon = symmetric_part(l);
    let mut inner_prod = scalar::zero::<T>();
    for i in 0..3 {
        for j in 0..3 {
            inner_prod += epsilon[(i, j)] * epsilon[(i, j)];
        }
    }
    <T as NumericElement>::sqrt(<T as FloatElement>::from_f64(2.0) * inner_prod)
}

/// Evaluate element scalar shear rate from precomputed nodal shape gradients.
pub(crate) fn element_shear_rate_from_gradients<T>(
    indices: &[usize],
    gradients: &[Vector3<T>],
    solution: &StokesFlowSolution<T>,
) -> T
where
    T: MeshScalar + CfdScalar + RealField + FloatElement + Copy,
{
    let mut l: Matrix3<T> = Matrix3::zeros();
    for (&idx, gradient) in indices.iter().zip(gradients) {
        let u = solution.get_velocity(idx);
        for row in 0..3 {
            for col in 0..3 {
                l[(row, col)] += gradient[col] * u[row];
            }
        }
    }
    shear_rate_from_velocity_gradient(&l)
}

/// Evaluate element scalar shear rate directly from a mesh cell and solution.
///
/// Supports both P1 (Tet4) and P2 (Tet10, evaluated at centroid).
pub(crate) fn calculate_element_shear_rate<T>(
    cell: &Cell,
    mesh: &IndexedMesh<T>,
    solution: &StokesFlowSolution<T>,
) -> Result<T>
where
    T: MeshScalar + CfdScalar + RealField + FloatElement + Copy,
{
    let mut idxs: Vec<usize> = Vec::with_capacity(10);
    for &face_idx in &cell.faces {
        if face_idx < mesh.face_count() {
            let face = mesh.faces.get(FaceId::from_usize(face_idx));
            for &v_id in &face.vertices {
                let v_usize = v_id.as_usize();
                if !idxs.contains(&v_usize) {
                    idxs.push(v_usize);
                }
            }
        }
    }

    if idxs.len() < 4 {
        return Err(Error::Solver("Invalid cell topology".to_string()));
    }

    let mut local_verts = Vec::with_capacity(idxs.len());
    for &idx in &idxs {
        local_verts.push(vector3_from_indexed(
            mesh.vertices.position(VertexId::from_usize(idx)).coords(),
        ));
    }

    let mut l: Matrix3<T> = Matrix3::zeros();

    if idxs.len() == 10 {
        let mut tet4 = FluidElement::<T>::new(idxs[0..4].to_vec());
        let six_v = tet4.calculate_volume(&local_verts);
        if <T as NumericElement>::abs(six_v) < <T as FloatElement>::from_f64(1e-24) {
            return Ok(scalar::zero::<T>());
        }
        tet4.calculate_shape_derivatives(&local_verts[0..4]);
        let p1_grads = matrix3x4_from_columns([
            Vector3::new(
                tet4.shape_derivatives[[0, 0]],
                tet4.shape_derivatives[[1, 0]],
                tet4.shape_derivatives[[2, 0]],
            ),
            Vector3::new(
                tet4.shape_derivatives[[0, 1]],
                tet4.shape_derivatives[[1, 1]],
                tet4.shape_derivatives[[2, 1]],
            ),
            Vector3::new(
                tet4.shape_derivatives[[0, 2]],
                tet4.shape_derivatives[[1, 2]],
                tet4.shape_derivatives[[2, 2]],
            ),
            Vector3::new(
                tet4.shape_derivatives[[0, 3]],
                tet4.shape_derivatives[[1, 3]],
                tet4.shape_derivatives[[2, 3]],
            ),
        ]);

        let tet10 = LagrangeTet10::new(p1_grads);
        let l_centroid = [<T as FloatElement>::from_f64(0.25); 4];
        let p2_grads = tet10.gradients(&l_centroid);

        for (i, &idx) in idxs.iter().enumerate().take(10) {
            let u = solution.get_velocity(idx);
            for row in 0..3 {
                for col in 0..3 {
                    l[(row, col)] += p2_grads[[col, i]] * u[row];
                }
            }
        }
    } else {
        let mut element = FluidElement::<T>::new(idxs.clone());
        element.calculate_shape_derivatives(&local_verts);
        for (i, &idx) in idxs.iter().enumerate().take(4) {
            let u = solution.get_velocity(idx);
            for row in 0..3 {
                for col in 0..3 {
                    l[(row, col)] += element.shape_derivatives[[col, i]] * u[row];
                }
            }
        }
    }

    Ok(shear_rate_from_velocity_gradient(&l))
}
