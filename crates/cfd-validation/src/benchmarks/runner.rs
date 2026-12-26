//! Benchmark runner and validation reporting

use super::{BackwardFacingStep, Benchmark, BenchmarkConfig, BenchmarkResult, LidDrivenCavity};
use cfd_core::CfdScalar;
use cfd_core::error::{Error, Result};
use eunomia::{FloatElement, RealField};
use serde::{Deserialize, Serialize};

/// Benchmark runner for executing validation tests
pub struct BenchmarkRunner;

impl BenchmarkRunner {
    /// The benchmarks that solve their flow and agree with a reference, for a Reynolds number
    /// of 100: the lid-driven cavity against Ghia et al. (1982) and the backward-facing step
    /// against Armaly et al. (1983).
    ///
    /// The [module](super) lists the others, and why they have no verdict.
    #[must_use]
    pub fn default_suite<T: CfdScalar + Copy + FloatElement>() -> Vec<Box<dyn Benchmark<T>>> {
        let value = <T as FloatElement>::from_f64;
        vec![
            Box::new(LidDrivenCavity::new(T::ONE, T::ONE, value(100.0))),
            Box::new(BackwardFacingStep::new(
                T::ONE,
                value(2.0),
                value(3.0),
                value(7.0),
                T::ONE,
            )),
        ]
    }

    /// Run a single benchmark
    pub fn run_benchmark<T: RealField + Copy>(
        benchmark: &dyn Benchmark<T>,
        config: &BenchmarkConfig<T>,
    ) -> Result<BenchmarkResult<T>> {
        benchmark.run(config)
    }

    /// Run multiple benchmarks
    pub fn run_suite<T: RealField + Copy>(
        benchmarks: &[Box<dyn Benchmark<T>>],
        config: &BenchmarkConfig<T>,
    ) -> Vec<Result<BenchmarkResult<T>>> {
        benchmarks.iter().map(|b| b.run(config)).collect()
    }

    /// Run and validate benchmarks. One that fails does not stop the others.
    pub fn validate_suite<T: RealField + Copy>(
        benchmarks: &[Box<dyn Benchmark<T>>],
        config: &BenchmarkConfig<T>,
    ) -> ValidationReport<T> {
        let outcomes: Vec<_> = benchmarks
            .iter()
            .map(|benchmark| BenchmarkOutcome::of(benchmark.as_ref(), config))
            .collect();
        let count = |verdict| {
            outcomes
                .iter()
                .filter(|outcome| outcome.verdict == verdict)
                .count()
        };
        ValidationReport {
            summary: format!(
                "{} of {} benchmarks passed, {} failed, {} not validated",
                count(Verdict::Passed),
                outcomes.len(),
                count(Verdict::Failed),
                count(Verdict::NotValidated)
            ),
            outcomes,
            timestamp: horae_civil_time::UtcTimestamp::now()
                .expect("system clock within the supported civil date range")
                .to_string(),
        }
    }
}

/// What a [`ValidationReport`] says about a benchmark.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
pub enum Verdict {
    /// The result agrees with the reference.
    Passed,
    /// The result does not agree with the reference, or the solver returned an error.
    Failed,
    /// Nothing is known about the solution: the benchmark is not implemented
    /// ([`Error::NotImplemented`]), or [`Benchmark::validate`] could not compare the result
    /// with a reference.
    NotValidated,
}

/// Outcome of one benchmark of a [`ValidationReport`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BenchmarkOutcome<T: RealField + Copy> {
    /// Name of the benchmark
    pub name: String,
    /// Whether the result agrees with the reference
    pub verdict: Verdict,
    /// The result, unless the run failed
    pub result: Option<BenchmarkResult<T>>,
    /// Error of the run or of its validation
    pub error: Option<String>,
}

impl<T: RealField + Copy> BenchmarkOutcome<T> {
    fn of(benchmark: &dyn Benchmark<T>, config: &BenchmarkConfig<T>) -> Self {
        let (verdict, result, error) = match benchmark.run(config) {
            Ok(result) => match benchmark.validate(&result) {
                Ok(true) => (Verdict::Passed, Some(result), None),
                Ok(false) => (Verdict::Failed, Some(result), None),
                Err(error) => (Verdict::NotValidated, Some(result), Some(error)),
            },
            Err(error @ Error::NotImplemented(_)) => (Verdict::NotValidated, None, Some(error)),
            Err(error) => (Verdict::Failed, None, Some(error)),
        };
        Self {
            name: benchmark.name().to_string(),
            verdict,
            result,
            error: error.map(|error| error.to_string()),
        }
    }
}

/// Validation report containing benchmark results
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct ValidationReport<T: RealField + Copy> {
    /// Outcome of each benchmark
    pub outcomes: Vec<BenchmarkOutcome<T>>,
    /// Summary of results
    pub summary: String,
    /// Report generation timestamp
    pub timestamp: String,
}

impl<T: RealField + Copy> ValidationReport<T> {
    /// Whether there are benchmarks and all of them passed. One that is not validated has not
    /// passed.
    #[must_use]
    pub fn all_passed(&self) -> bool {
        !self.outcomes.is_empty()
            && self.with_verdict(Verdict::Passed).count() == self.outcomes.len()
    }

    /// The benchmarks that failed. Those that are not validated are not among them.
    #[must_use]
    pub fn failed_benchmarks(&self) -> Vec<&BenchmarkOutcome<T>> {
        self.with_verdict(Verdict::Failed).collect()
    }

    /// The benchmarks without a verdict
    #[must_use]
    pub fn benchmarks_not_validated(&self) -> Vec<&BenchmarkOutcome<T>> {
        self.with_verdict(Verdict::NotValidated).collect()
    }

    fn with_verdict(&self, verdict: Verdict) -> impl Iterator<Item = &BenchmarkOutcome<T>> {
        self.outcomes
            .iter()
            .filter(move |outcome| outcome.verdict == verdict)
    }

    /// Export report to JSON
    pub fn to_json(&self) -> Result<String>
    where
        T: Serialize,
    {
        serde_json::to_string_pretty(self)
            .map_err(|e| cfd_core::error::Error::InvalidInput(e.to_string()))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::benchmarks::{FlowOverCylinder, VenturiFlow};

    /// The report used to count every benchmark that ran as passed.
    #[test]
    fn report_contains_the_verdict_of_each_benchmark() {
        let benchmarks: Vec<Box<dyn Benchmark<f64>>> = vec![
            // Nine nodes are too coarse.
            Box::new(LidDrivenCavity::new(1.0, 1.0, 100.0)),
            // The configuration is for another Reynolds number.
            Box::new(LidDrivenCavity::new(1.0, 1.0, 400.0)),
            Box::new(FlowOverCylinder::new(0.1, (2.2, 0.41), 1.0)),
        ];
        let config = BenchmarkConfig {
            resolution: 9,
            tolerance: 1e-3,
            ..BenchmarkConfig::default()
        };
        let report = BenchmarkRunner::validate_suite(&benchmarks, &config);
        assert_eq!(
            report.summary,
            "0 of 3 benchmarks passed, 2 failed, 1 not validated"
        );
        assert!(!report.all_passed());
        assert_eq!(report.failed_benchmarks().len(), 2);
        assert_eq!(report.benchmarks_not_validated().len(), 1);
        let [coarse, invalid, missing] = &report.outcomes[..] else {
            panic!("one outcome per benchmark");
        };
        assert_eq!(coarse.verdict, Verdict::Failed);
        assert!(coarse.result.is_some() && coarse.error.is_none());
        assert_eq!(invalid.verdict, Verdict::Failed);
        assert!(invalid.result.is_none() && invalid.error.is_some());
        assert_eq!(missing.verdict, Verdict::NotValidated);
        assert!(missing.result.is_none() && missing.error.is_some());
    }

    /// Only a report in which every benchmark passed is a success.
    #[test]
    fn benchmark_without_a_verdict_has_not_passed() {
        let config = BenchmarkConfig {
            resolution: 33,
            tolerance: 1e-3,
            ..BenchmarkConfig::default()
        };
        let mut benchmarks: Vec<Box<dyn Benchmark<f64>>> =
            vec![Box::new(LidDrivenCavity::new(1.0, 1.0, 100.0))];
        let report = BenchmarkRunner::validate_suite(&benchmarks, &config);
        assert!(report.all_passed(), "{:?}", report.outcomes);
        benchmarks.push(Box::new(VenturiFlow::new(2.0, 1.0)));
        let report = BenchmarkRunner::validate_suite(&benchmarks, &config);
        assert!(!report.all_passed() && report.failed_benchmarks().is_empty());
        assert!(!BenchmarkRunner::validate_suite::<f64>(&[], &config).all_passed());
    }
}
