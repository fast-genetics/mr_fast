// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! How R 4.3.3 turns numbers into text and text into numbers, where `ieugwasr` depends on it:
//! `write.table` and `paste0` of a double (R: src/main/format.c, `scientific` and `formatReal`;
//! src/main/printutils.c, `EncodeReal0` and `EncodeRealDrop0`), and `read.table` of a number
//! (src/main/util.c, `R_strtod5`; the rules of `type.convert` in src/library/utils/src/io.c).
//! R computes the significant digits and reads decimal text in `long double`, so neither
//! direction is a correctly rounded conversion; the 80-bit arithmetic is `mr_base::f80`.
use crate::powl10::{K_MIN, POWL10};
use mr_base::f80::F80;
use mr_base::{is_na, NA_REAL};

const KP_MAX: i32 = 27;

/// The table `tbl` of format.c: 10^k for k from 0 to 27. Its comment calls them the "powers
/// exactly representable with 64 bit mantissa", but the constants are written without the
/// suffix of a long double, so each is the double nearest to 10^k, and from 10^23 on that is
/// not the power itself.
const TBL: [f64; 28] = [1e00, 1e01, 1e02, 1e03, 1e04, 1e05, 1e06, 1e07, 1e08, 1e09,
    1e10, 1e11, 1e12, 1e13, 1e14, 1e15, 1e16, 1e17, 1e18, 1e19,
    1e20, 1e21, 1e22, 1e23, 1e24, 1e25, 1e26, 1e27];
fn tbl(k: i32) -> F80 { F80::from_f64(TBL[k as usize]) }
/// 2^e as an 80-bit number, for any e the table needs.
fn pow2(mut e: i32) -> F80 {
    let mut x = F80::from_f64(1.0);
    while e > 1000 { x = x.mul(F80::from_f64(2f64.powi(1000))); e -= 1000; }
    while e < -1000 { x = x.mul(F80::from_f64(2f64.powi(-1000))); e += 1000; }
    x.mul(F80::from_f64(2f64.powi(e)))
}
/// powl(10, k) of the pinned C library, from its table.
fn powl10(k: i32) -> F80 {
    let (m, e) = POWL10[(k - K_MIN) as usize];
    // m = hi x 2^11 + lo, both exact in a double
    let hi = F80::from_f64((m >> 11) as f64).mul(F80::from_f64(2048.0));
    let lo = F80::from_f64((m & 0x7FF) as f64);
    hi.add(lo).mul(pow2(e - 63))
}
/// The sign of a - b: the difference is exact enough for its sign to survive the rounding.
fn cmp(a: F80, b: F80) -> f64 { a.sub(b).to_f64() }
/// nearbyintl() of a positive number below 2^63: to the nearest integer, a tie to even.
fn nearbyintl(x: F80) -> F80 {
    let big = F80::from_f64(9223372036854775808.0);   // 2^63: the sum has its last bit at 1
    x.add(big).sub(big)
}

/// `scientific()` of format.c for one finite number and `digits` significant digits (1 to 15):
/// (negative, the power of ten, the number of significant digits needed, whether rounding to
/// that many digits makes the number wider in fixed notation).
pub fn scientific(x: f64, digits: i32) -> (bool, i32, i32, bool) {
    if x == 0.0 { return (false, 0, 1, false); }
    let (neg, r) = if x < 0.0 { (true, -x) } else { (false, x) };
    let mut kp = r.log10().floor() as i32 - digits + 1;
    let mut r_prec = F80::from_f64(r);
    if kp.abs() <= KP_MAX {
        if kp > 0 { r_prec = r_prec.div(tbl(kp)); } else if kp < 0 { r_prec = r_prec.mul(tbl(-kp)); }
    } else {
        r_prec = r_prec.div(powl10(kp));
    }
    if cmp(r_prec, tbl(digits - 1)) < 0.0 {
        r_prec = r_prec.mul(F80::from_f64(10.0));
        kp -= 1;
    }
    let mut alpha = nearbyintl(r_prec).to_f64();
    let mut nsig = digits;
    for _ in 1..=digits {
        alpha /= 10.0;
        if alpha == alpha.floor() { nsig -= 1; } else { break; }
    }
    if nsig == 0 && digits > 0 { nsig = 1; kp += 1; }
    let kpower = kp + digits - 1;
    let rgt = (digits - kpower).clamp(0, KP_MAX);
    let fuzz = 0.5 / TBL[rgt as usize];
    let widens = kpower > 0 && kpower <= KP_MAX && cmp(F80::from_f64(r), tbl(kpower).sub(F80::from_f64(fuzz))) < 0.0;
    (neg, kpower, nsig, widens)
}

/// `formatReal()` of one finite number: (width, digits after the point, exponent flag).
fn format_real(x: f64, digits: i32) -> (usize, usize, i32) {
    let (neg, kpower, nsig, widens) = scientific(x, digits);
    let neg = neg as i32;
    let mut left = kpower + 1;
    if widens { left -= 1; }
    let sleft = neg + if left <= 0 { 1 } else { left };
    let right = nsig - left;
    let mut rgt = right;
    let (mxl, mnl, mut mxsl, mxns) = (left, left, sleft, nsig);
    if digits == 0 { rgt = 0; }
    if mxl < 0 { mxsl = 1 + neg; }
    if rgt < 0 { rgt = 0; }
    let wf = mxsl + rgt + (rgt != 0) as i32;
    let mut e = if mxl > 100 || mnl <= -99 { 2 } else { 1 };
    let mut d = mxns - 1;
    let mut w = neg + (d > 0) as i32 + d + 4 + e;
    if wf <= w { e = 0; d = rgt; w = wf; }     // R_print.scipen is 0
    (w as usize, d as usize, e)
}

/// C's "%.{d}e" from Rust's: the exponent gets its sign and at least two digits.
fn c_exp(x: f64, d: usize) -> String {
    let s = format!("{:.*e}", d, x);
    let (m, e) = s.split_once('e').unwrap();
    let (sign, digits) = match e.strip_prefix('-') { Some(rest) => ('-', rest), None => ('+', e) };
    format!("{m}e{sign}{digits:0>2}")
}

/// `EncodeReal0()` after `formatReal()` of the one number: what `write.table` writes for a
/// double with 15 significant digits (it sets `R_print.digits` to DBL_DIG), and what
/// `format(x)` gives for one number with 7. A missing value is "NA".
pub fn encode_real(x: f64, digits: i32) -> String {
    if is_na(x) { return "NA".into(); }
    if x.is_nan() { return "NaN".into(); }
    if x.is_infinite() { return if x > 0.0 { "Inf".into() } else { "-Inf".into() }; }
    let (w, d, e) = format_real(x, digits);
    let x = if x == 0.0 { 0.0 } else { x };      // no negative zero
    let s = if e != 0 { c_exp(x, d) } else { format!("{:.*}", d, x) };
    format!("{s:>w$}")
}

/// `as.character(x)` of one double, as `paste0` applies it: 15 significant digits, and the
/// zeros at the end of the mantissa dropped (`EncodeRealDrop0`).
pub fn as_character(x: f64) -> String {
    if is_na(x) { return "NA".into(); }
    let s = encode_real(x, 15);
    let b = s.as_bytes();
    let Some(p) = b.iter().position(|&c| c == b'.') else { return s };
    let mut q = p + 1;
    let mut replace = p;
    while q < b.len() && b[q].is_ascii_digit() {
        if b[q] != b'0' { replace = q + 1; }
        q += 1;
    }
    format!("{}{}", &s[..replace], &s[q..])
}

fn is_space(c: u8) -> bool { matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') }

/// `R_strtod5(str, &endptr, '.', NA, FALSE)`: the number at the start of `s` and where it
/// ends. When nothing is read the value is NA and the end is 0.
pub fn r_strtod(s: &[u8], na: bool) -> (f64, usize) {
    let at = |k: usize| if k < s.len() { s[k] } else { 0 };
    let starts = |k: usize, w: &[u8], any_case: bool| k + w.len() <= s.len()
        && if any_case { s[k..k + w.len()].eq_ignore_ascii_case(w) } else { &s[k..k + w.len()] == w };
    let mut p = 0;
    while is_space(at(p)) { p += 1; }
    if na && starts(p, b"NA", false) { return (NA_REAL, p + 2); }
    let mut sign = 1.0;
    if at(p) == b'-' { sign = -1.0; p += 1; } else if at(p) == b'+' { p += 1; }
    if starts(p, b"NaN", true) { return (sign * f64::NAN, p + 3); }
    if starts(p, b"infinity", true) { return (sign * f64::INFINITY, p + 8); }
    if starts(p, b"Inf", true) { return (sign * f64::INFINITY, p + 3); }

    let f = F80::from_f64;
    let mut ans = F80::ZERO;
    let mut expn: i32 = 0;
    let digits_to = |p: &mut usize| { let mut n = 0i32; while at(*p).is_ascii_digit() { n = if n < 9999 { n * 10 + (at(*p) - b'0') as i32 } else { n }; *p += 1; } n };
    if s.len() - p > 2 && at(p) == b'0' && (at(p + 1) == b'x' || at(p + 1) == b'X') {
        // hexadecimal
        let mut exph: i32 = -1;
        p += 2;
        loop {
            let c = at(p);
            if c.is_ascii_hexdigit() { ans = f(16.0).mul(ans).add(f((c as char).to_digit(16).unwrap() as f64)); }
            else if c == b'.' { exph = 0; p += 1; continue; }
            else { break; }
            if exph >= 0 { exph += 4; }
            p += 1;
        }
        if at(p) == b'p' || at(p) == b'P' {
            let mut expsign = 1;
            p += 1;
            if at(p) == b'-' { expsign = -1; p += 1; } else if at(p) == b'+' { p += 1; }
            let n = digits_to(&mut p);
            if cmp(ans, F80::ZERO) != 0.0 {
                expn += expsign * n;
                let pow2f = |mut n: i32| { let (mut fac, mut p2) = (f(1.0), f(2.0)); while n != 0 { if n & 1 == 1 { fac = fac.mul(p2); } n >>= 1; p2 = p2.mul(p2); } fac };
                if exph > 0 {
                    if expn - exph < -122 { ans = ans.div(pow2f(exph)); } else { expn -= exph; }
                }
                if expn < 0 { ans = ans.div(pow2f(-expn)); } else { ans = ans.mul(pow2f(expn)); }
            }
        }
        return (sign * ans.to_f64(), p);
    }

    let mut ndigits = 0;
    while at(p).is_ascii_digit() { ans = f(10.0).mul(ans).add(f((at(p) - b'0') as f64)); p += 1; ndigits += 1; }
    if at(p) == b'.' {
        p += 1;
        while at(p).is_ascii_digit() { ans = f(10.0).mul(ans).add(f((at(p) - b'0') as f64)); p += 1; ndigits += 1; expn -= 1; }
    }
    if ndigits == 0 { return (NA_REAL, 0); }
    if at(p) == b'e' || at(p) == b'E' {
        let mut expsign = 1;
        p += 1;
        if at(p) == b'-' { expsign = -1; p += 1; } else if at(p) == b'+' { p += 1; }
        let n = digits_to(&mut p);
        expn += expsign * n;
    }
    // avoid unnecessary underflow for large negative exponents
    if expn + ndigits < -300 {
        for _ in 0..ndigits { ans = ans.div(f(10.0)); }
        expn += ndigits;
    }
    let (mut p10, mut fac) = (f(10.0), f(1.0));
    if expn < -307 {
        let mut n = -expn;
        while n != 0 { if n & 1 == 1 { fac = fac.div(p10); } n >>= 1; p10 = p10.mul(p10); }
        ans = ans.mul(fac);
    } else if expn < 0 {
        let mut n = -expn;
        while n != 0 { if n & 1 == 1 { fac = fac.mul(p10); } n >>= 1; p10 = p10.mul(p10); }
        ans = ans.div(fac);
    } else if cmp(ans, F80::ZERO) != 0.0 {
        let mut n = expn;
        while n != 0 { if n & 1 == 1 { fac = fac.mul(p10); } n >>= 1; p10 = p10.mul(p10); }
        ans = ans.mul(fac);
    }
    if cmp(ans, f(f64::MAX)) > 0.0 { return (sign * f64::INFINITY, p); }
    (sign * ans.to_f64(), p)
}

/// The type `type.convert` gives a column of fields read by `read.table` (none of them quoted).
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum ColType { Logical, Integer, Real, Complex, Character }

/// `Strtoi(s, 10)` of R's scan.c: the whole string must be an integer that fits an int.
pub fn r_strtoi(s: &[u8]) -> Option<i32> {
    let mut p = 0;
    while p < s.len() && is_space(s[p]) { p += 1; }
    let mut neg = false;
    if p < s.len() && (s[p] == b'-' || s[p] == b'+') { neg = s[p] == b'-'; p += 1; }
    let first = p;
    let mut v: i64 = 0;
    while p < s.len() && s[p].is_ascii_digit() { v = (v * 10 + (s[p] - b'0') as i64).min(1 << 40); p += 1; }
    if p == first || p != s.len() { return None; }
    let v = if neg { -v } else { v };
    if v > i32::MAX as i64 || v <= i32::MIN as i64 { return None; }    // INT_MIN is R's NA
    Some(v as i32)
}

fn blank_from(s: &[u8], k: usize) -> bool { s[k..].iter().all(|&c| is_space(c)) }

/// `type.convert()` with its defaults on the fields of one column: the rules of
/// `ruleout_types` (io.c). A field equal to "NA" is missing and decides nothing.
pub fn type_convert(fields: &[&[u8]]) -> ColType {
    let (mut lgl, mut int, mut real, mut cplx) = (true, true, true, true);
    for &s in fields {
        if s == b"NA" || blank_from(s, 0) { continue; }
        if lgl {
            if matches!(s, b"F" | b"T" | b"FALSE" | b"TRUE") { int = false; real = false; cplx = false; continue; }
            lgl = false;
        }
        if int && r_strtoi(s).is_none() { int = false; }
        if real {
            let (_, end) = r_strtod(s, true);
            if !blank_from(s, end) { real = false; }
        }
        if cplx {
            // strtoc(): a real part, then nothing, or "i", or a second number followed by "i"
            let (_, end) = r_strtod(s, true);
            let ok = if blank_from(s, end) { true }
                else if s[end] == b'i' { blank_from(s, end + 1) }
                else { let (_, e2) = r_strtod(&s[end..], true); e2 > 0 && end + e2 < s.len() && s[end + e2] == b'i' && blank_from(s, end + e2 + 1) };
            if !ok { cplx = false; }
        }
    }
    if lgl { ColType::Logical } else if int { ColType::Integer } else if real { ColType::Real } else if cplx { ColType::Complex } else { ColType::Character }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn write_table_numbers() {
        assert_eq!(encode_real(2.80385e-09, 15), "2.80385e-09");
        assert_eq!(encode_real(0.0719599, 15), "0.0719599");
        assert_eq!(encode_real(1e-5, 15), "1e-05");
        assert_eq!(encode_real(1e-300, 15), "1e-300");
        assert_eq!(encode_real(0.0, 15), "0");
        assert_eq!(encode_real(1.0, 15), "1");
        assert_eq!(encode_real(100000.0, 15), "1e+05");
        assert_eq!(encode_real(123456.0, 15), "123456");
        assert_eq!(encode_real(0.1 + 0.2, 15), "0.3");
        assert_eq!(encode_real(1.0 / 3.0, 15), "0.333333333333333");
        assert_eq!(as_character(10000.0), "10000");
        assert_eq!(as_character(0.001), "0.001");
        assert_eq!(as_character(5e-8), "5e-08");
    }
    #[test]
    fn read_table_numbers() {
        assert_eq!(r_strtod(b"0.140805", true).0.to_bits(), 0x3FC205E5F30E7FF6);
        assert!(r_strtod(b"nan", true).0.is_nan());
        assert_eq!(r_strtod(b"-1", true), (-1.0, 2));
        assert_eq!(type_convert(&[b"1", b"0", b"-1"]), ColType::Integer);
        assert_eq!(type_convert(&[b"1", b"nan"]), ColType::Real);
        assert_eq!(type_convert(&[b"rs1", b"1"]), ColType::Character);
        assert_eq!(type_convert(&[b"T", b"F"]), ColType::Logical);
        assert_eq!(type_convert(&[b"007"]), ColType::Integer);
    }
}
