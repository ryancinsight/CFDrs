//! Mesh representation and operations for computational domains
//!
//! This module provides the data structures and traits for managing
//! discretized domains (meshes), including nodes, elements, and connectivity.

use crate::error::{Error, Result};
use cfd_mesh::domain::topology::{
    element_incidence::validate_element_nodes, element_layout::ElementLayout,
};
use eunomia::RealField;
use leto::geometry::Point3;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;

/// Element types supported by the mesh system
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum ElementType {
    // 1D Elements
    /// Line element (2 nodes)
    Line,
    /// Quadratic line element (3 nodes)
    Line3,

    // 2D Elements
    /// Triangle element (3 nodes)
    Triangle,
    /// Quadratic triangle element (6 nodes)
    Triangle6,
    /// Quadrilateral element (4 nodes)
    Quadrilateral,
    /// Quadratic quadrilateral element (9 nodes)
    Quadrilateral9,

    // 3D Elements
    /// Tetrahedral element (4 nodes)
    Tetrahedron,
    /// Quadratic tetrahedral element (10 nodes)
    Tetrahedron10,
    /// Hexahedral element (8 nodes)
    Hexahedron,
    /// Quadratic hexahedral element (20 nodes)
    Hexahedron20,
    /// Pyramid element (5 nodes)
    Pyramid,
    /// Prism/Wedge element (6 nodes)
    Prism,
}

impl ElementType {
    /// Get the number of nodes for this element type.
    #[must_use]
    pub fn num_nodes(&self) -> usize {
        self.gaia_layout().node_count()
    }

    /// Get the dimension of this element type.
    #[must_use]
    pub fn dimension(&self) -> usize {
        self.gaia_layout().dimension()
    }

    const fn gaia_layout(self) -> ElementLayout {
        match self {
            Self::Line => ElementLayout::Line,
            Self::Line3 => ElementLayout::Line3,
            Self::Triangle => ElementLayout::Triangle,
            Self::Triangle6 => ElementLayout::Triangle6,
            Self::Quadrilateral => ElementLayout::Quadrilateral,
            Self::Quadrilateral9 => ElementLayout::Quadrilateral9,
            Self::Tetrahedron => ElementLayout::Tetrahedron,
            Self::Tetrahedron10 => ElementLayout::Tetrahedron10,
            Self::Hexahedron => ElementLayout::Hexahedron,
            Self::Hexahedron20 => ElementLayout::Hexahedron20,
            Self::Pyramid => ElementLayout::Pyramid,
            Self::Prism => ElementLayout::Prism,
        }
    }
}

/// Element definition in the mesh
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Element {
    /// Element type
    pub element_type: ElementType,
    /// Indices of nodes forming this element
    pub nodes: Vec<usize>,
    /// Material or region ID associated with this element
    pub material_id: usize,
}

/// Core mesh data structure
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Mesh<T: RealField + Copy> {
    /// List of nodal coordinates
    pub nodes: Vec<Point3<T>>,
    /// List of elements
    pub elements: Vec<Element>,
    /// Boundary markers mapping node indices to boundary names
    pub boundary_markers: HashMap<usize, String>,
    /// Mesh metadata
    pub metadata: MeshMetadata,
}

/// Metadata for mesh identification and tracking
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct MeshMetadata {
    /// Descriptive name
    pub name: String,
    /// Spatial dimension
    pub dimension: usize,
    /// ISO 8601 creation timestamp
    pub created: String,
    /// Arbitrary key-value properties
    pub properties: HashMap<String, String>,
}

impl<T: RealField + Copy> Mesh<T> {
    /// Create a new empty mesh
    pub fn new(name: String, dimension: usize) -> Self {
        Self {
            nodes: Vec::new(),
            elements: Vec::new(),
            boundary_markers: HashMap::new(),
            metadata: MeshMetadata {
                name,
                dimension,
                created: horae_civil_time::UtcTimestamp::now()
                    .expect("system clock within the supported civil date range")
                    .to_string(),
                properties: HashMap::new(),
            },
        }
    }

    /// Add a node and return its index
    pub fn add_node(&mut self, point: Point3<T>) -> usize {
        self.nodes.push(point);
        self.nodes.len() - 1
    }

    /// Add an element to the mesh
    pub fn add_element(
        &mut self,
        element_type: ElementType,
        nodes: Vec<usize>,
        material_id: usize,
    ) {
        self.elements.push(Element {
            element_type,
            nodes,
            material_id,
        });
    }

    /// Validate mesh topology and consistency
    pub fn validate(&self) -> Result<()> {
        if self.nodes.is_empty() {
            return Err(Error::InvalidInput("Mesh has no nodes".into()));
        }

        for (i, element) in self.elements.iter().enumerate() {
            validate_element_nodes(
                self.nodes.len(),
                i,
                element.element_type.gaia_layout(),
                &element.nodes,
            )
            .map_err(|error| Error::InvalidInput(error.to_string()))?;
        }
        Ok(())
    }
}

/// Trait for mesh generation strategies
pub trait MeshGeneration<T: RealField + Copy>: Send + Sync {
    /// Generate a structured grid
    fn generate_structured(&self, nx: usize, ny: usize, nz: usize) -> Result<Mesh<T>>;

    /// Generate an unstructured mesh with target element size
    fn generate_unstructured(&self, target_size: T) -> Result<Mesh<T>>;
}

pub mod connectivity;
pub mod operations;
pub mod quality;
pub mod refinement;
pub mod service;
pub mod statistics;

pub use connectivity::Connectivity;
pub use operations::MeshOperations;
pub use quality::{
    MeshQuality, MeshQualityService, MetricStatistics, QualityAssessment, QualityLevel,
    QualityReport, QualityStatistics,
};
pub use refinement::{MeshRefinement, RefinementCriteria};
pub use service::MeshOperationsService;
pub use statistics::MeshStatistics;
