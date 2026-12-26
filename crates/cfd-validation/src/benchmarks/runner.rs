//! Benchmark runner and validation reporting

use super::{Benchmark, BenchmarkConfig, BenchmarkResult};
use cfd_core::error::Result;
use eunomia::RealField;
use serde::{Deserialize, Serialize};

/// Benchmark runner for executing validation tests
pub struct BenchmarkRunner;

impl BenchmarkRunner {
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
        let passed = outcomes.iter().filter(|outcome| outcome.passed).count();
        ValidationReport {
            summary: format!("{passed} of {} benchmarks passed", outcomes.len()),
            outcomes,
            timestamp: horae_civil_time::UtcTimestamp::now()
                .expect("system clock within the supported civil date range")
                .to_string(),
        }
    }
}

/// Outcome of one benchmark of a [`ValidationReport`].
#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct BenchmarkOutcome<T: RealField + Copy> {
    /// Name of the benchmark
    pub name: String,
    /// Whether [`Benchmark::validate`] accepted the result
    pub passed: bool,
    /// The result, unless the run failed
    pub result: Option<BenchmarkResult<T>>,
    /// Why the run or its validation was not possible
    pub error: Option<String>,
}

impl<T: RealField + Copy> BenchmarkOutcome<T> {
    fn of(benchmark: &dyn Benchmark<T>, config: &BenchmarkConfig<T>) -> Self {
        let result = benchmark.run(config);
        let verdict = match &result {
            Ok(result) => benchmark
                .validate(result)
                .map_err(|error| error.to_string()),
            Err(error) => Err(error.to_string()),
        };
        Self {
            name: benchmark.name().to_string(),
            passed: matches!(verdict, Ok(true)),
            result: result.ok(),
            error: verdict.err(),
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
    /// Whether there are benchmarks and all of them passed
    #[must_use]
    pub fn all_passed(&self) -> bool {
        !self.outcomes.is_empty() && self.outcomes.iter().all(|outcome| outcome.passed)
    }

    /// The benchmarks that did not pass
    #[must_use]
    pub fn failed_benchmarks(&self) -> Vec<&BenchmarkOutcome<T>> {
        self.outcomes
            .iter()
            .filter(|outcome| !outcome.passed)
            .collect()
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
    use crate::benchmarks::LidDrivenCavity;

    /// The report used to count every benchmark that ran as passed.
    #[test]
    fn report_contains_the_verdict_of_each_benchmark() {
        let config = BenchmarkConfig {
            resolution: 9,
            tolerance: 1e-3,
            ..BenchmarkConfig::default()
        };
        // Nine nodes are too coarse, and the second one does not run with this configuration.
        let benchmarks: Vec<Box<dyn Benchmark<f64>>> = vec![
            Box::new(LidDrivenCavity::new(1.0, 1.0, 100.0)),
            Box::new(LidDrivenCavity::new(1.0, 1.0, 400.0)),
        ];
        let report = BenchmarkRunner::validate_suite(&benchmarks, &config);
        assert_eq!(report.summary, "0 of 2 benchmarks passed");
        assert!(!report.all_passed());
        assert_eq!(report.failed_benchmarks().len(), 2);
        let [coarse, invalid] = &report.outcomes[..] else {
            panic!("one outcome per benchmark");
        };
        assert!(coarse.result.is_some() && coarse.error.is_none());
        assert!(invalid.result.is_none() && invalid.error.is_some());

        let config = BenchmarkConfig {
            resolution: 33,
            ..config
        };
        let report = BenchmarkRunner::validate_suite(&benchmarks[..1], &config);
        assert!(report.all_passed(), "{:?}", report.outcomes);
        assert!(!BenchmarkRunner::validate_suite::<f64>(&[], &config).all_passed());
    }
}
