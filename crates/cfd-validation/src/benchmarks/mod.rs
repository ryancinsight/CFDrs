//! CFD benchmark suite for validation
//!
//! This module provides standard CFD benchmark problems for validating
//! solver implementations against known solutions.
//!
//! # Benchmarks without a verdict
//!
//! These have no correct solution yet and are not in [`BenchmarkRunner::default_suite`]. They
//! return [`Error::NotImplemented`] with the reason, and a report shows them as
//! [`Verdict::NotValidated`].
//!
//! | benchmark | `run` | `validate` | blocked by |
//! |---|---|---|---|
//! | [`FlowOverCylinder`] | error | compares given coefficients | #661, #707 |
//! | [`BifurcationFlow`], [`TrifurcationFlow`] | error | error | #650 |
//! | [`VenturiFlow`] | error | error | #661 |
//! | [`SerpentineFlow`] | error | error | #700 |
//! | [`BifurcationFlow3D`] | solves the flow | error | no flow in the daughters, see below; #749 |
//! | [`SerpentineFlow3D`] | solves the flow | error | #749 |
//!
//! `BifurcationSolver3D` integrates the flow of the daughters over the faces that its mesh
//! labels `outlet_0` and `outlet_1`. The mesh has no labels, so both flows are zero for every
//! solution. The solver also prescribes the inlet velocity along `x`, while the parent lies
//! along `z`. #749 does not cover this. It is about the pressure, for which the solver reports
//! the configured one.
//!
//! # Benchmarks with a wrong solution
//!
//! These have a verdict, but are not in the suite either:
//!
//! * [`BackwardFacingStep`] is blocked by #661, the convection terms of the SIMPLE solver. The
//!   converged reattachment length is 29% to 35% too short, on 33 to 128 cells. The limit is
//!   30%, so the verdict depends on the grid and on where the iteration stops. With the
//!   default configuration it stops early, at 22%, and passes.
//! * [`VenturiFlow3D`] is not valid, because `VenturiSolver3D` delivers less than the
//!   configured flow rate. It prescribes the mean velocity inside the inlet and none at the
//!   rim, so the outer ring of cells carries too little: 26% of the flow is missing with 6
//!   cells across the tube. No issue covers this. #739 is about the classification of the same
//!   nodes.

use cfd_core::error::{Error, Result};
use eunomia::{FloatElement, RealField};
use serde::{Deserialize, Serialize};

pub mod bifurcation;
pub mod cavity;
pub mod cylinder;
pub mod runner;
pub mod serpentine;
pub mod step;
pub mod threed;
pub mod trifurcation;
pub mod venturi;
pub mod vorticity_stream;
// NOTE: poiseuille_bifurcation module temporarily disabled due to API compatibility.
// Awaiting alignment with updated cfd-1d/cfd-2d solver interfaces.

pub use bifurcation::BifurcationFlow;
pub use cavity::LidDrivenCavity;
pub use cylinder::FlowOverCylinder;
pub use runner::{BenchmarkOutcome, BenchmarkRunner, ValidationReport, Verdict};
pub use serpentine::SerpentineFlow;
pub use step::BackwardFacingStep;
pub use threed::*;
pub use trifurcation::TrifurcationFlow;
pub use venturi::VenturiFlow;
pub use vorticity_stream::{
    VorticityStreamCavityBenchmark, VorticityStreamCavityConfig, VorticityStreamCavityHistory,
    VorticityStreamCavityReport,
};

/// Trait for CFD benchmark problems
pub trait Benchmark<T: RealField + Copy> {
    /// Get the name of the benchmark
    fn name(&self) -> &str;

    /// Get a description of the benchmark problem
    fn description(&self) -> &str;

    /// Run the benchmark and return results
    fn run(&self, config: &BenchmarkConfig<T>) -> Result<BenchmarkResult<T>>;

    /// Get the reference solution (if available)
    fn reference_solution(&self) -> Option<BenchmarkResult<T>>;

    /// Validate results against reference solution
    fn validate(&self, result: &BenchmarkResult<T>) -> Result<bool>;
}

/// Error of a benchmark without a correct solution. `blocker` says why and names the issue.
fn not_implemented(benchmark: &str, blocker: &str) -> Error {
    Error::NotImplemented(format!("{benchmark}: {blocker}"))
}

/// Results from running a benchmark
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BenchmarkResult<T: RealField + Copy> {
    /// Name of the benchmark
    pub name: String,
    /// Computed solution values
    pub values: Vec<T>,
    /// Error metrics
    pub errors: Vec<T>,
    /// Convergence history
    pub convergence: Vec<T>,
    /// Execution time in seconds
    pub execution_time: f64,
    /// Computed metrics (e.g., mass conservation, pressure drop)
    pub metrics: std::collections::HashMap<String, T>,
    /// Additional metadata
    pub metadata: std::collections::HashMap<String, String>,
}

impl<T: RealField + Copy> BenchmarkResult<T> {
    /// Create a new benchmark result
    pub fn new(name: &str) -> Self {
        Self {
            name: name.to_string(),
            values: Vec::new(),
            errors: Vec::new(),
            convergence: Vec::new(),
            execution_time: 0.0,
            metrics: std::collections::HashMap::new(),
            metadata: std::collections::HashMap::new(),
        }
    }
}

/// Configuration for running benchmarks
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BenchmarkConfig<T: RealField + Copy> {
    /// Grid resolution
    pub resolution: usize,
    /// Convergence tolerance
    pub tolerance: T,
    /// Maximum iterations
    pub max_iterations: usize,
    /// Reynolds number
    pub reynolds_number: T,
    /// Time step (for transient problems)
    pub time_step: Option<T>,
    /// Enable parallel execution
    pub parallel: bool,
}

impl<T: RealField + Copy + FloatElement> Default for BenchmarkConfig<T> {
    fn default() -> Self {
        Self {
            resolution: 64,
            tolerance: <T as FloatElement>::from_f64(1e-6),
            max_iterations: 1000,
            reynolds_number: <T as FloatElement>::from_f64(100.0),
            time_step: None,
            parallel: true,
        }
    }
}

/// Benchmark suite for running multiple benchmarks
pub struct BenchmarkSuite<T: RealField + Copy> {
    benchmarks: Vec<Box<dyn Benchmark<T>>>,
}

impl<T: RealField + Copy> BenchmarkSuite<T> {
    /// Create a new benchmark suite
    #[must_use]
    pub fn new() -> Self {
        Self {
            benchmarks: Vec::new(),
        }
    }

    /// Add a benchmark to the suite
    pub fn add_benchmark(&mut self, benchmark: Box<dyn Benchmark<T>>) {
        self.benchmarks.push(benchmark);
    }

    /// Run all benchmarks
    pub fn run_all(&self, config: &BenchmarkConfig<T>) -> Vec<Result<BenchmarkResult<T>>> {
        self.benchmarks.iter().map(|b| b.run(config)).collect()
    }
}

impl<T: RealField + Copy> Default for BenchmarkSuite<T> {
    fn default() -> Self {
        Self::new()
    }
}
