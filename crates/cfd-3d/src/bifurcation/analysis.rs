//! Post-processing analysis methods for 3D bifurcation solutions.
//!
//! Delegates boundary flow integration, point pressure extraction, and
//! element-level shear-rate computation to the shared generic helpers in
//! [`crate::fem::postprocess`].

use crate::fem::postprocess;
use cfd_core::error::Result;
use eunomia::FloatElement;

use super::solver::BifurcationSolver3D;

impl<T> BifurcationSolver3D<T>
where
    T: cfd_mesh::domain::core::Scalar + eunomia::RealField + FloatElement + Copy,
{
    /// Calculate flow rate through a boundary label using u·n integration.
    ///
    /// # Theorem — Boundary Flow Integration
    ///
    /// The volume flow rate through a surface $S$ is
    /// $Q = \int_S \mathbf{u} \cdot \mathbf{n} \, dA$, approximated by
    /// summing face-averaged fluxes over triangulated boundary faces.
    pub(crate) fn calculate_boundary_flow<S>(
        &self,
        mesh: &cfd_mesh::IndexedMesh<S>,
        solution: &crate::fem::StokesFlowSolution<S>,
        label: &str,
    ) -> Result<S>
    where
        S: cfd_mesh::domain::core::Scalar
            + cfd_core::CfdScalar
            + eunomia::RealField
            + FloatElement
            + Copy,
    {
        Ok(postprocess::integrate_boundary_flow(mesh, solution, label))
    }

    /// Extract pressure at a point in the mesh (closest pressure node).
    pub(crate) fn extract_point_pressure<S>(
        &self,
        mesh: &cfd_mesh::IndexedMesh<S>,
        solution: &crate::fem::StokesFlowSolution<S>,
        point: leto::Vector3<S>,
    ) -> Result<S>
    where
        S: cfd_mesh::domain::core::Scalar
            + cfd_core::CfdScalar
            + eunomia::RealField
            + FloatElement
            + Copy,
    {
        Ok(postprocess::extract_point_pressure(mesh, solution, point))
    }

    /// Calculate element shear rate.
    ///
    /// # Theorem — Strain Rate Tensor
    ///
    /// The rate-of-deformation tensor is $\varepsilon_{ij} = \frac{1}{2}
    /// (\partial u_i / \partial x_j + \partial u_j / \partial x_i)$, and
    /// the scalar shear rate (second invariant) is
    /// $\dot{\gamma} = \sqrt{2 \varepsilon_{ij} \varepsilon_{ij}}$.
    pub(crate) fn calculate_element_shear_rate<S>(
        &self,
        cell: &cfd_mesh::domain::topology::Cell,
        mesh: &cfd_mesh::IndexedMesh<S>,
        solution: &crate::fem::StokesFlowSolution<S>,
    ) -> Result<S>
    where
        S: cfd_mesh::domain::core::Scalar
            + cfd_core::CfdScalar
            + eunomia::RealField
            + FloatElement
            + Copy,
    {
        postprocess::calculate_element_shear_rate(cell, mesh, solution)
    }
}
