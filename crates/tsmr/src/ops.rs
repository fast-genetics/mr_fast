// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's arithmetic on doubles, element by element, as R 4.3.3 compiled for x86-64 computes it
//! (src/main/arithmetic.c: `real_binary`, `math1`; src/main/summary.c: `do_pmin`). The
//! operations themselves are the processor's; what is written out here is which NaN comes
//! back when an operand is missing (R's NA is a NaN with a payload, and the processor returns
//! its first NaN operand), because a compiler is free to swap the operands of an addition or
//! a multiplication, and the answer key tells NA from NaN.
use fast_libm::Glibc;
use fast_base::{is_na, NA_REAL};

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
    if a > 0.0 { a.glibc_ln() } else if a == 0.0 { f64::NEG_INFINITY } else { *nan = true; f64::NAN }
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

/// `sum(x)` for positive normal numbers, with the bits of `fast_rstats::stats::sum` (R's
/// accumulation in long double, rounded to double at the end), in integer arithmetic on the
/// 64-bit mantissa. None when an element is not a positive normal number: the caller then
/// takes the general routine. The objective of `mr_two_sample_ml` is summed millions of
/// times for its Hessian, and this path is several times faster.
pub fn sum_positive(x: &[f64]) -> Option<f64> {
    // the running sum is m * 2^(e - 63) with the top bit of m set; m == 0 before the first term
    let (mut m, mut e) = (0u64, 0i32);
    // one more than m, renormalised when the mantissa overflows
    #[inline] fn up(m: u64, e: i32) -> (u64, i32) { let r = m.wrapping_add(1); if r == 0 { (1 << 63, e + 1) } else { (r, e) } }
    for &v in x {
        let bits = v.to_bits();
        let be = (bits >> 52) as i32;                 // sign and exponent: 1..=2046 for a positive normal number
        if !(1..=2046).contains(&be) { return None; }
        let vm = ((bits & 0x000F_FFFF_FFFF_FFFF) | (1 << 52)) << 11;
        let ve = be - 1023;
        if m == 0 { m = vm; e = ve; continue; }
        let (hm, he, lm, le) = if e >= ve { (m, e, vm, ve) } else { (vm, ve, m, e) };
        let d = (he - le) as u32;
        // the smaller term aligned: the bits kept, and whether the bits lost are more than,
        // exactly, or less than half a unit of the last place
        let (kept, more, half) = if d == 0 { (lm, false, false) }
            else if d < 64 { let rem = lm & ((1u64 << d) - 1); let h = 1u64 << (d - 1); (lm >> d, rem > h, rem == h) }
            else if d == 64 { (0, lm > 1 << 63, lm == 1 << 63) }
            else { (0, false, false) };
        let (s, carry) = hm.overflowing_add(kept);
        if !carry {
            (m, e) = if more || (half && s & 1 == 1) { up(s, he) } else { (s, he) };
        } else {
            // 65 bits: one more bit is lost, and it leads the ones lost before
            let r = (1u64 << 63) | (s >> 1);
            let lost_any = d > 0 && (lm << (64 - d.min(64)) != 0 || d > 64);
            let (more2, half2) = if s & 1 == 1 { (lost_any, !lost_any) } else { (false, false) };
            (m, e) = if more2 || (half2 && r & 1 == 1) { up(r, he + 1) } else { (r, he + 1) };
        }
    }
    if m == 0 { return Some(0.0); }
    // a long double above the largest double is Inf for R's sum, also where rounding would not say so
    if e > 1023 || (e == 1023 && m > 0xFFFF_FFFF_FFFF_F800) { return Some(f64::INFINITY); }
    // 64 bits to 53, to nearest even
    let (mut k, rem) = (m >> 11, m & 0x7FF);
    if rem > 0x400 || (rem == 0x400 && k & 1 == 1) { k += 1; }
    if k == 1 << 53 { k >>= 1; e += 1; }
    if e > 1023 { return Some(f64::INFINITY); }
    Some(f64::from_bits((((e + 1023) as u64) << 52) | (k & 0x000F_FFFF_FFFF_FFFF)))
}

/// The accumulator of `sum_positive`, one term at a time, so that a sum can be taken up
/// again after its first terms: `PosSum::default()`, then `add` for every term, then `value`
/// is `sum_positive` of the terms (the arithmetic is the same, and a test holds one against
/// the other). The Hessian of `mr_two_sample_ml` changes one term of a sum at a time.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct PosSum { m: u64, e: i32 }
impl PosSum {
    /// Adds a term; false, and nothing is added, when it is not a positive normal number.
    #[inline]
    pub fn add(&mut self, v: f64) -> bool {
        match PosSum::parts(v) { Some((vm, ve)) => { self.add_parts(vm, ve); true } None => false }
    }
    /// A positive normal number as the accumulator takes it (its 53 bits at the top of 64, and
    /// its exponent); None for any other number.
    #[inline]
    pub fn parts(v: f64) -> Option<(u64, i32)> {
        let bits = v.to_bits();
        let be = (bits >> 52) as i32;
        if !(1..=2046).contains(&be) { return None; }
        Some((((bits & 0x000F_FFFF_FFFF_FFFF) | (1 << 52)) << 11, be - 1023))
    }
    /// Adds a term given by its `parts`.
    #[inline(always)]
    pub fn add_parts(&mut self, vm: u64, ve: i32) {
        // The usual case, a term below the running sum that does not carry it into the next
        // power of two, written without a branch on the rounding (which is as good as
        // random): the bits of the term that fall off the 64 are `lost`, and the sum goes up
        // by one when they are more than half a unit, or half a unit and the sum is odd.
        // It is the general case below for 1 <= e - ve <= 63 and no carry.
        let (m, e) = (self.m, self.e);
        let d = e.wrapping_sub(ve);
        if m != 0 && (1..=63).contains(&d) {
            let (kept, lost) = (vm >> d, vm << (64 - d));
            let (s, carry) = m.overflowing_add(kept);
            if !carry {
                let r = s.wrapping_add(((lost > 1 << 63) | ((lost == 1 << 63) & (s & 1 == 1))) as u64);
                if r != 0 { self.m = r; } else { self.m = 1 << 63; self.e = e + 1; }
                return;
            }
        }
        self.add_general(vm, ve)
    }
    fn add_general(&mut self, vm: u64, ve: i32) {
        #[inline(always)] fn up(m: u64, e: i32) -> (u64, i32) { let r = m.wrapping_add(1); if r == 0 { (1 << 63, e + 1) } else { (r, e) } }
        let (m, e) = (self.m, self.e);
        if m == 0 { self.m = vm; self.e = ve; return; }
        let (hm, he, lm, le) = if e >= ve { (m, e, vm, ve) } else { (vm, ve, m, e) };
        let d = (he - le) as u32;
        let (kept, more, half) = if d == 0 { (lm, false, false) }
            else if d < 64 { let rem = lm & ((1u64 << d) - 1); let h = 1u64 << (d - 1); (lm >> d, rem > h, rem == h) }
            else if d == 64 { (0, lm > 1 << 63, lm == 1 << 63) }
            else { (0, false, false) };
        let (s, carry) = hm.overflowing_add(kept);
        if !carry {
            (self.m, self.e) = if more || (half && s & 1 == 1) { up(s, he) } else { (s, he) };
        } else {
            let r = (1u64 << 63) | (s >> 1);
            let lost_any = d > 0 && (lm << (64 - d.min(64)) != 0 || d > 64);
            let (more2, half2) = if s & 1 == 1 { (lost_any, !lost_any) } else { (false, false) };
            (self.m, self.e) = if more2 || (half2 && r & 1 == 1) { up(r, he + 1) } else { (r, he + 1) };
        }
    }
    /// The sum of the terms added, as a double.
    pub fn value(&self) -> f64 {
        let (m, mut e) = (self.m, self.e);
        if m == 0 { return 0.0; }
        if e > 1023 || (e == 1023 && m > 0xFFFF_FFFF_FFFF_F800) { return f64::INFINITY; }
        let (mut k, rem) = (m >> 11, m & 0x7FF);
        if rem > 0x400 || (rem == 0x400 && k & 1 == 1) { k += 1; }
        if k == 1 << 53 { k >>= 1; e += 1; }
        if e > 1023 { return f64::INFINITY; }
        f64::from_bits((((e + 1023) as u64) << 52) | (k & 0x000F_FFFF_FFFF_FFFF))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    /// The fast sum against the general one, on terms of every relative size.
    #[test]
    fn sum_positive_is_the_long_double_sum() {
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; state };
        for round in 0..200_000 {
            let n = 1 + (next() % 12) as usize;
            let spread = [1u64, 3, 60, 70, 130, 2000][round % 6];
            let x: Vec<f64> = (0..n).map(|_| {
                let exp = 1023 - spread / 2 + next() % spread.max(1);
                let exp = exp.clamp(1, 2046);
                // mantissas with long runs of zeros and ones make the ties
                let man = match next() % 4 { 0 => 0, 1 => (1 << 52) - 1, 2 => 1u64 << (next() % 52), _ => next() } & 0x000F_FFFF_FFFF_FFFF;
                f64::from_bits((exp << 52) | man)
            }).collect();
            let want = fast_rstats::stats::sum(&x, false);
            let got = sum_positive(&x).unwrap();
            assert_eq!(got.to_bits(), want.to_bits(), "{x:?}");
            // the same one term at a time, with the value after every term
            let mut acc = PosSum::default();
            for (k, &v) in x.iter().enumerate() {
                assert!(acc.add(v));
                assert_eq!(acc.value().to_bits(), fast_rstats::stats::sum(&x[..=k], false).to_bits(), "{x:?} at {k}");
            }
        }
        assert_eq!(sum_positive(&[1.0, -1.0]), None);
        assert_eq!(sum_positive(&[1.0, f64::NAN]), None);
        assert_eq!(sum_positive(&[f64::MAX, f64::MAX]), Some(f64::INFINITY));
        assert_eq!(sum_positive(&[]), Some(0.0));
        let mut acc = PosSum::default();
        assert!(acc.add(1.0) && !acc.add(-1.0) && !acc.add(f64::NAN) && !acc.add(0.0) && !acc.add(f64::INFINITY) && !acc.add(f64::MIN_POSITIVE / 2.0));
        assert_eq!(acc.value(), 1.0);
        let mut acc = PosSum::default();
        assert!(acc.add(f64::MAX) && acc.add(f64::MAX));
        assert_eq!(acc.value(), f64::INFINITY);
    }
}
