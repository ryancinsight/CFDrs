//! Statistical operations for iterators

use eunomia::{FloatElement, RealField};
use tyche_core::{CheckedMean, CheckedMoments, SampleVariance};

/// Extension trait for statistical operations on iterators
pub trait StatisticsIteratorExt: Iterator {
    /// Compute mean using `tyche_core::CheckedMean` single-pass accumulation
    fn mean<T>(self) -> Option<T>
    where
        Self: Iterator<Item = T> + Sized,
        T: RealField + FloatElement + Copy,
    {
        let mut acc = CheckedMean::new();
        for x in self {
            acc.update(x).ok()?;
        }
        acc.mean().ok()
    }

    /// Compute sample variance using `tyche_core::CheckedMoments` (Welford-backed)
    fn variance<T>(self) -> Option<T>
    where
        Self: Iterator<Item = T> + Sized,
        T: RealField + FloatElement + Copy,
    {
        let mut acc = CheckedMoments::new();
        for x in self {
            acc.update(x).ok()?;
        }
        acc.variance::<SampleVariance>().ok()
    }

    /// Compute sample standard deviation using `tyche_core::CheckedMoments`
    fn std_dev<T>(self) -> Option<T>
    where
        Self: Iterator<Item = T> + Sized,
        T: RealField + FloatElement + Copy,
    {
        let mut acc = CheckedMoments::new();
        for x in self {
            acc.update(x).ok()?;
        }
        acc.standard_deviation::<SampleVariance>().ok()
    }
}

impl<T: Iterator> StatisticsIteratorExt for T {}

#[cfg(test)]
mod tests {
    use super::*;
    use eunomia::assert_relative_eq;

    #[test]
    fn mean_returns_none_for_empty_iterator() {
        let values: Vec<f64> = Vec::new();

        assert_eq!(values.into_iter().mean::<f64>(), None);
    }

    #[test]
    fn mean_computes_arithmetic_average() {
        let values = vec![1.0, 2.0, 4.0, 5.0];

        assert_relative_eq!(
            values.into_iter().mean::<f64>().expect("expected value"),
            3.0,
            epsilon = 1e-15
        );
    }

    #[test]
    fn variance_uses_sample_denominator() {
        let values = vec![1.0, 2.0, 3.0, 4.0];

        assert_relative_eq!(
            values
                .into_iter()
                .variance::<f64>()
                .expect("expected value"),
            5.0 / 3.0,
            epsilon = 1e-15
        );
    }

    #[test]
    fn standard_deviation_is_variance_square_root() {
        let values = vec![1.0, 2.0, 3.0, 4.0];

        assert_relative_eq!(
            values.into_iter().std_dev::<f64>().expect("expected value"),
            (5.0_f64 / 3.0).sqrt(),
            epsilon = 1e-15
        );
    }
}
