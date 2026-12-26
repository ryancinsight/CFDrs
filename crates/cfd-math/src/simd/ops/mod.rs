//! SIMD operations backed by hermes-simd.
//!
//! Delegates all architecture detection and dispatch to hermes, which handles
//! AVX2/SSE4.2/NEON/Scalar fallback internally via its `SimdOps` sealed trait.
//! A local sealed [`SimdScalar`] trait unifies `f32` and `f64` dispatch with
//! zero-cost monomorphization, eliminating duplicated type-suffixed methods.

use crate::error::Result;
use eunomia::NumericElement;
use hermes_simd::dispatch::SimdOps as HermesOps;

mod sealed {
    pub trait Sealed {}
    impl Sealed for f32 {}
    impl Sealed for f64 {}
}

/// Floating-point scalar supported by [`SimdOps`] (sealed to `f32` and `f64`).
pub trait SimdScalar: sealed::Sealed + HermesOps + NumericElement + Copy {}

impl SimdScalar for f32 {}
impl SimdScalar for f64 {}

/// SIMD operations dispatcher backed by hermes-simd.
///
/// Zero-sized type — all methods delegate to hermes' generic runtime-dispatched
/// SIMD kernels. No manual architecture detection or SWAR fallback needed.
pub struct SimdOps;

impl SimdOps {
    /// Create a new SIMD operations handler.
    #[inline]
    pub fn new() -> Self {
        Self
    }

    // ── Generic floating-point operations (f32 / f64) ───────────────────

    /// Element-wise addition: `result[i] = a[i] + b[i]`.
    #[inline]
    pub fn add<T: SimdScalar>(&self, a: &[T], b: &[T], result: &mut [T]) -> Result<()> {
        validate_same_len(a.len(), b.len(), result.len())?;
        T::elementwise_add(a, b, result).map_err(simd_err)
    }

    /// Element-wise subtraction: `result[i] = a[i] - b[i]`.
    #[inline]
    pub fn sub<T: SimdScalar>(&self, a: &[T], b: &[T], result: &mut [T]) -> Result<()> {
        validate_same_len(a.len(), b.len(), result.len())?;
        T::elementwise_sub(a, b, result).map_err(simd_err)
    }

    /// Element-wise multiplication: `result[i] = a[i] * b[i]`.
    #[inline]
    pub fn mul<T: SimdScalar>(&self, a: &[T], b: &[T], result: &mut [T]) -> Result<()> {
        validate_same_len(a.len(), b.len(), result.len())?;
        T::elementwise_mul(a, b, result).map_err(simd_err)
    }

    /// Element-wise division: `result[i] = a[i] / b[i]`.
    #[inline]
    pub fn div<T: SimdScalar>(&self, a: &[T], b: &[T], result: &mut [T]) -> Result<()> {
        validate_same_len(a.len(), b.len(), result.len())?;
        T::elementwise_div(a, b, result).map_err(simd_err)
    }

    /// Fused multiply-add: `result[i] = a[i] * b[i] + c[i]`.
    ///
    /// Delegates to hermes' fused AXPY kernel (`axpy_mul` with unit alpha,
    /// after seeding `result` with `c`): masked FMADD on supporting hardware,
    /// no temporaries, and no memory touched beyond the live tail. The unit
    /// alpha is exact, so single-rounding semantics match `mul_add`.
    #[inline]
    pub fn fma<T: SimdScalar>(&self, a: &[T], b: &[T], c: &[T], result: &mut [T]) -> Result<()> {
        validate_same_len(a.len(), b.len(), c.len())?;
        validate_same_len(a.len(), result.len(), result.len())?;
        result.copy_from_slice(c);
        T::axpy_mul(T::ONE, a, b, result).map_err(simd_err)
    }

    /// Scalar multiplication: `result[i] = input[i] * scalar`.
    ///
    /// Copies `input` into `result`, then applies hermes' in-place scale
    /// kernel (broadcast-splat multiply with masked tail handling).
    #[inline]
    pub fn scale<T: SimdScalar>(&self, input: &[T], scalar: T, result: &mut [T]) -> Result<()> {
        validate_same_len(input.len(), result.len(), result.len())?;
        result.copy_from_slice(input);
        T::scale(result, scalar);
        Ok(())
    }

    /// Dot product: `sum(a[i] * b[i])`.
    #[inline]
    pub fn dot<T: SimdScalar>(&self, a: &[T], b: &[T]) -> Result<T> {
        validate_len_match(a.len(), b.len())?;
        T::dot(a, b).map_err(simd_err)
    }

    /// In-place scalar multiplication: `data[i] *= scalar`.
    ///
    /// Delegates to hermes' in-place scale kernel (broadcast-splat multiply
    /// with masked tail handling), so stencil kernels can rescale a row
    /// buffer in place without a third buffer.
    #[inline]
    pub fn scale_in_place<T: SimdScalar>(&self, data: &mut [T], scalar: T) -> Result<()> {
        T::scale(data, scalar);
        Ok(())
    }

    /// Maximum absolute value of the slice (∞-norm accumulator);
    /// `0.0` for empty input, matching the convergence-monitor contract.
    #[inline]
    pub fn abs_max<T: SimdScalar>(&self, input: &[T]) -> Result<T> {
        Ok(T::abs_max(input))
    }

    // ── Reductions ──────────────────────────────────────────────────────

    /// Sum of all elements.
    #[inline]
    pub fn sum<T: SimdScalar>(&self, input: &[T]) -> Result<T> {
        Ok(<T as HermesOps>::sum(input))
    }

    /// Maximum element.
    #[inline]
    pub fn max<T: SimdScalar>(&self, input: &[T]) -> Result<T> {
        Ok(<T as HermesOps>::max(input))
    }

    // ── Integer operations (scalar fallback) ────────────────────────────

    /// Element-wise u32 addition (scalar — hermes does not seal u32).
    ///
    /// This is the only non-hermes kernel here: hermes' sealed `SimdOps`
    /// covers f32/f64, i8/i16/i32, and the eunomia scalars, but no unsigned
    /// integer. `wrapping_add` preserves the historical overflow contract.
    #[inline]
    pub fn add_u32(&self, a: &[u32], b: &[u32], result: &mut [u32]) -> Result<()> {
        validate_same_len(a.len(), b.len(), result.len())?;
        for ((r, &ai), &bi) in result.iter_mut().zip(a.iter()).zip(b.iter()) {
            *r = ai.wrapping_add(bi);
        }
        Ok(())
    }
}

impl Default for SimdOps {
    fn default() -> Self {
        Self
    }
}

// ── Internal helpers ──────────────────────────────────────────────────────

fn validate_same_len(a: usize, b: usize, c: usize) -> Result<()> {
    if a == b && a == c {
        Ok(())
    } else {
        Err(cfd_core::error::Error::InvalidInput(
            "Dimension mismatch".to_string(),
        ))
    }
}

fn validate_len_match(a: usize, b: usize) -> Result<()> {
    if a == b {
        Ok(())
    } else {
        Err(cfd_core::error::Error::InvalidInput(
            "Dimension mismatch".to_string(),
        ))
    }
}

fn simd_err(e: hermes_simd::SimdError) -> cfd_core::error::Error {
    cfd_core::error::Error::InvalidInput(format!("SIMD error: {e:?}"))
}
