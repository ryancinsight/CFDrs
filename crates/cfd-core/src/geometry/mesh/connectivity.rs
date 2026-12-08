//! Mesh connectivity and topological relationships
//!
//! This module provides structures for traversing the mesh topology,
//! such as finding neighbors, edges, and boundary faces.

use super::Mesh;
use crate::error::{Error, Result};
use cfd_mesh::domain::topology::element_incidence::{
    build_element_connectivity, build_element_edges,
};
use eunomia::RealField;

pub use cfd_mesh::domain::topology::element_incidence::{
    BoundaryFacet as Face, ElementConnectivity as Connectivity, ElementEdge as Edge,
    ElementEdges as EdgeConnectivity,
};

impl<T: RealField + Copy> Mesh<T> {
    /// Build connectivity, including original owners of boundary facets.
    ///
    /// # Errors
    /// Returns a configuration error if an element has invalid node IDs.
    pub fn try_build_connectivity(&self) -> Result<Connectivity> {
        build_element_connectivity(
            self.nodes.len(),
            self.elements
                .iter()
                .map(|element| (element.element_type.gaia_layout(), element.nodes.as_slice())),
        )
        .map_err(|error| Error::InvalidInput(error.to_string()))
    }

    /// Build connectivity, including original owners of boundary facets.
    ///
    /// # Panics
    /// Panics if the mesh contains an element with invalid connectivity.
    #[must_use]
    pub fn build_connectivity(&self) -> Connectivity {
        self.try_build_connectivity()
            .expect("valid element connectivity")
    }

    /// Build edge connectivity, including every edge's original element owners.
    ///
    /// # Errors
    /// Returns a configuration error if an element has invalid node IDs.
    pub fn try_build_edge_connectivity(&self) -> Result<EdgeConnectivity> {
        build_element_edges(
            self.nodes.len(),
            self.elements
                .iter()
                .map(|element| (element.element_type.gaia_layout(), element.nodes.as_slice())),
        )
        .map_err(|error| Error::InvalidInput(error.to_string()))
    }

    /// Build edge connectivity, including every edge's original element owners.
    ///
    /// # Panics
    /// Panics if the mesh contains an element with invalid connectivity.
    #[must_use]
    pub fn build_edge_connectivity(&self) -> EdgeConnectivity {
        self.try_build_edge_connectivity()
            .expect("valid edge connectivity")
    }
}

#[cfg(test)]
mod tests {
    use crate::geometry::mesh::{ElementType, Mesh};
    use leto::geometry::Point3;

    #[test]
    fn test_tetrahedron_edges() {
        let mut mesh = Mesh::new("test_tet".to_string(), 3);
        // Add 4 nodes for tetrahedron
        for i in 0..4 {
            mesh.add_node(Point3::new(f64::from(i), 0.0, 0.0));
        }

        mesh.add_element(ElementType::Tetrahedron, vec![0, 1, 2, 3], 0);

        let edge_conn = mesh.build_edge_connectivity();
        assert_eq!(edge_conn.edges.len(), 6);

        // Check edges existence
        let edges: Vec<(usize, usize)> = edge_conn.edges.iter().map(|e| (e.start, e.end)).collect();

        assert!(edges.contains(&(0, 1)));
        assert!(edges.contains(&(1, 2)));
        assert!(edges.contains(&(0, 2)));
        assert!(edges.contains(&(0, 3)));
        assert!(edges.contains(&(1, 3)));
        assert!(edges.contains(&(2, 3)));
    }

    #[test]
    fn test_hexahedron_edges() {
        let mut mesh = Mesh::new("test_hex".to_string(), 3);
        // Add 8 nodes
        for i in 0..8 {
            mesh.add_node(Point3::new(f64::from(i), 0.0, 0.0));
        }

        mesh.add_element(ElementType::Hexahedron, vec![0, 1, 2, 3, 4, 5, 6, 7], 0);

        let edge_conn = mesh.build_edge_connectivity();
        assert_eq!(edge_conn.edges.len(), 12);
    }

    #[test]
    fn test_pyramid_edges() {
        let mut mesh = Mesh::new("test_pyr".to_string(), 3);
        for i in 0..5 {
            mesh.add_node(Point3::new(f64::from(i), 0.0, 0.0));
        }

        mesh.add_element(ElementType::Pyramid, vec![0, 1, 2, 3, 4], 0);

        let edge_conn = mesh.build_edge_connectivity();
        assert_eq!(edge_conn.edges.len(), 8);
    }

    #[test]
    fn test_prism_edges() {
        let mut mesh = Mesh::new("test_prism".to_string(), 3);
        for i in 0..6 {
            mesh.add_node(Point3::new(f64::from(i), 0.0, 0.0));
        }

        mesh.add_element(ElementType::Prism, vec![0, 1, 2, 3, 4, 5], 0);

        let edge_conn = mesh.build_edge_connectivity();
        assert_eq!(edge_conn.edges.len(), 9);
    }

    #[test]
    fn public_connectivity_returns_owners_without_collapsing_coincident_ids() {
        let mut mesh = Mesh::new("triangle_pair".into(), 2);
        for _ in 0..7 {
            mesh.add_node(Point3::new(0.0_f64, 0.0, 0.0));
        }
        mesh.add_element(ElementType::Triangle, vec![0, 1, 2], 17);
        mesh.add_element(ElementType::Triangle, vec![1, 3, 2], 21);
        mesh.add_element(ElementType::Triangle, vec![4, 5, 6], 31);
        mesh.boundary_markers.insert(0, "inlet".into());

        let connectivity = mesh.build_connectivity();
        assert_eq!(connectivity.boundary_faces.len(), 7);
        assert_eq!(connectivity.element_neighbors[&0], [1]);
        let face = &connectivity.boundary_faces[0];
        assert_eq!(
            (face.element, face.local_index, face.nodes.as_slice()),
            (0, 0, &[0, 1][..])
        );
        assert_eq!(mesh.elements[face.element].material_id, 17);
        assert_eq!(mesh.boundary_markers[&face.nodes[0]], "inlet");

        let incidence = mesh.build_edge_connectivity();
        let shared = incidence
            .edges
            .iter()
            .find(|edge| edge.endpoints() == [1, 2])
            .expect("shared edge is retained");
        assert_eq!(shared.elements, [0, 1]);
    }

    #[test]
    fn public_connectivity_validates_bad_node_ids() {
        let mut mesh = Mesh::new("invalid".into(), 2);
        for _ in 0..3 {
            mesh.add_node(Point3::new(0.0_f64, 0.0, 0.0));
        }
        mesh.add_element(ElementType::Triangle, vec![0, 1, 1], 0);
        assert!(mesh.validate().is_err());
        assert!(mesh.try_build_connectivity().is_err());
        assert!(mesh.try_build_edge_connectivity().is_err());
    }
}
