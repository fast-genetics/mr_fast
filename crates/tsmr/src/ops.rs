// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's arithmetic on doubles, element by element, as R 4.3.3 compiled for x86-64 computes it
//! (src/main/arithmetic.c: `real_binary`, `math1`; src/main/summary.c: `do_pmin`). The
//! operations themselves are the processor's; what is written out here is which NaN comes
//! back when an operand is missing (R's NA is a NaN with a payload, and the processor returns
//! its first NaN operand), because a compiler is free to swap the operands of an addition or
//! a multiplication, and the answer key tells NA from NaN.
use mr_base::{is_na, NA_REAL};

pub const WARN_NANS: &str = "NaNs produced";
pub const WARN_NAS: &str = "NAs produced";

#[inline] pub fn add(a: f64, b: f64) -> f64 { if a.is_nan() { a } else if b.is_nan() { b } else { a + b } }
#[inline] pub fn sub(a: f64, b: f64) -> f64 { if a.is_nan() { a } else if b.is_nan() { b } else { a - b } }
#[inline] pub fn mul(a: f64, b: f64) -> f64 { if a.is_nan() { a } else if b.is_nan() { b } else { a * b } }
#[inline] pub fn div(a: f64, b: f64) -> f64 { if a.is_nan() { a } else if b.is_nan() { b } else { a / b } }
/// `x^2`: R_POW computes x * x.
#[inline] pub fn sq(a: f64) -> f64 { if a.is_nan() { a } else { a * a } }
/// `abs(x)`: the sign bit is cleared, a NaN keeps its payload.
#[inline] pub fn abs(a: f64) -> f64 { if a.is_nan() { a } else { a.abs() } }
/// `-x`.
#[inline] pub fn neg(a: f64) -> f64 { if a.is_nan() { a } else { -a } }
/// `sign(x)`: NaN for NaN, otherwise 1, 0 or -1.
#[inline] pub fn sign(a: f64) -> f64 { if a.is_nan() { a } else if a > 0.0 { 1.0 } else if a == 0.0 { 0.0 } else { -1.0 } }
/// `sqrt(x)` of one number; sets `nan` when a NaN is made from a number (R then warns
/// "NaNs produced", once for the whole vector).
#[inline] pub fn sqrt(a: f64, nan: &mut bool) -> f64 {
    if a.is_nan() { return a; }
    let r = a.sqrt();
    if r.is_nan() { *nan = true; }
    r
}
/// `sqrt(x)` of one number, with R's warning.
pub fn sqrt1(a: f64, warnings: &mut Vec<String>) -> f64 {
    let mut nan = false;
    let r = sqrt(a, &mut nan);
    if nan { warnings.push(WARN_NANS.to_string()); }
    r
}
/// `sqrt(x)` of a vector, with R's warning (once).
pub fn sqrt_vec(x: &[f64], warnings: &mut Vec<String>) -> Vec<f64> {
    let mut nan = false;
    let r = x.iter().map(|&v| sqrt(v, &mut nan)).collect();
    if nan { warnings.push(WARN_NANS.to_string()); }
    r
}
/// `log(x)` of one number (R_log): -Inf at 0, NaN below with `nan` set.
#[inline] pub fn log(a: f64, nan: &mut bool) -> f64 {
    if a.is_nan() { return a; }
    if a > 0.0 { a.ln() } else if a == 0.0 { f64::NEG_INFINITY } else { *nan = true; f64::NAN }
}
/// `pmin(a, x)` of two numbers (`na.rm = FALSE`): a missing `x` is returned unless `a` is NA.
#[inline] pub fn pmin(a: f64, x: f64) -> f64 {
    if x.is_nan() { if is_na(a) { a } else { x } } else if x < a { x } else { a }
}
/// `pmax(a, x)` of two numbers.
#[inline] pub fn pmax(a: f64, x: f64) -> f64 {
    if x.is_nan() { if is_na(a) { a } else { x } } else if x > a { x } else { a }
}
/// `is.na(x)`: true for NA and for NaN.
#[inline] pub fn isna(a: f64) -> bool { a.is_nan() }
pub const NA: f64 = NA_REAL;

/// `x[i]` for a 1-based place held as a double, as R subsets with a real index: NA when the
/// index is not finite or beyond the end.
pub fn at(x: &[f64], i: f64) -> f64 {
    if !i.is_finite() || i < 1.0 { return NA_REAL; }
    let k = i as usize;
    if k > x.len() { NA_REAL } else { x[k - 1] }
}
