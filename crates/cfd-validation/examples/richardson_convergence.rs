#![allow(missing_docs)]
#![expect(clippy::print_stdout, reason = "test/validation output")]
//! Richardson Extrapolation for Grid Convergence Study
//!
//! Solves the lid-driven cavity at Re = 100 on three grids. The velocity `u` in the middle of
//! the cavity gives the observed order of accuracy, the extrapolated value and the grid
//! convergence index, and Ghia et al. (1982) give the reference.

use cfd_core::error::Result;
use cfd_validation::benchmarks::{Benchmark, BenchmarkConfig, LidDrivenCavity};

/// `u/U` in the middle of the cavity at Re = 100 (Ghia et al. 1982, table I)
const REFERENCE: f64 = -0.20581;

fn main() -> Result<()> {
    println!("CFD Validation: Richardson Extrapolation Grid Convergence");
    println!("===========================================================");

    let reynolds = 100.0_f64;
    let cavity = LidDrivenCavity::new(1.0_f64, 1.0_f64, reynolds);

    // The nodes include those on the walls, so the spacing halves from grid to grid.
    let mut centre = [0.0; 3];
    for (velocity, nodes) in centre.iter_mut().zip([17, 33, 65]) {
        let config = BenchmarkConfig {
            resolution: nodes,
            tolerance: 1e-6_f64,
            reynolds_number: reynolds,
            ..Default::default()
        };
        let result = cavity.run(&config)?;
        // The values start with `u` along the vertical centreline.
        *velocity = result.values[(nodes - 1) / 2];
        println!(
            "{nodes} x {nodes} nodes: u = {velocity:.6} after {} units of time, RMS deviation from Ghia {:.4} (u) and {:.4} (v)",
            result.convergence.len(),
            result.errors[0],
            result.errors[1]
        );
    }

    let [coarse, medium, fine] = centre;
    let ratio = 2.0_f64;
    let order = ((coarse - medium) / (medium - fine)).abs().ln() / ratio.ln();
    let factor = ratio.powf(order) - 1.0;
    let extrapolated = fine + (fine - medium) / factor;
    let index = 1.25 * ((fine - medium) / fine).abs() / factor;

    println!("\nObserved order of accuracy: {order:.3}");
    println!("Extrapolated value: {extrapolated:.6}, Ghia et al.: {REFERENCE:.6}");
    println!(
        "Grid convergence index of the finest grid: {:.3}%",
        index * 100.0
    );

    Ok(())
}
