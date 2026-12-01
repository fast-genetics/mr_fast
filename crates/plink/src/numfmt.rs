// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! How PLINK 1.9 reads and writes numbers. Follows plink_common.c (dtoa_g, dtoa_g_wxp3 and the
//! rounding helpers they call) and plink_common.h (scan_double, which is the C library's
//! strtod). PLINK does not use printf for these: its own routines scale the number by powers
//! of ten in double arithmetic and round with a tolerance, so the digits are not always those
//! of a correctly rounded conversion. The operations are kept in PLINK's order.

const DIGIT2: &[u8; 200] = b"0001020304050607080910111213141516171819\
2021222324252627282930313233343536373839\
4041424344454647484950515253545556575859\
6061626364656667686970717273747576777879\
8081828384858687888990919293949596979899";

fn d2(out: &mut Vec<u8>, v: u32) { let i = (v as usize) * 2; out.extend_from_slice(&DIGIT2[i..i + 2]); }
/// `*start++ = '0' + v` of the C code: one byte, also when v is above 9.
fn d1(out: &mut Vec<u8>, v: u32) { out.push(b'0'.wrapping_add(v as u8)); }
/// The end of the "trunc" writers: the last of two digits just written is dropped when it is 0.
fn drop_last_zero(out: &mut Vec<u8>) { if out.last() == Some(&b'0') { out.pop(); } }

const BANKER_ROUND8: [f64; 2] = [0.499999995, 0.500000005];
const BANKER_ROUND11: [f64; 2] = [0.499999999995, 0.500000000005];

/// double_bround(): to the nearest integer, a tie (within the tolerance) to even.
fn double_bround(dxx: f64, br: &[f64; 2]) -> u32 {
    let result = dxx as i32 as u32;
    result.wrapping_add(((dxx - (result as i32 as f64)) + br[(result & 1) as usize]) as i32 as u32)
}
/// double_bround1() to double_bround5(): the same after a multiplication by 10^k; the
/// rounded number is returned split into its part above and below 10^k.
fn double_bround_k(dxx: f64, k: u32, br: &[f64; 2]) -> (u32, u32) {
    let scale: u32 = 10u32.pow(k);
    let r = double_bround(dxx * scale as f64, br);
    (r / scale, r - (r / scale) * scale)
}

fn qrtoa_1p2(out: &mut Vec<u8>, quotient: u32, remainder: u32) {
    d1(out, quotient);
    if remainder == 0 { return; }
    out.push(b'.');
    d2(out, remainder);
    drop_last_zero(out);
}
fn qrtoa_1p5(out: &mut Vec<u8>, quotient: u32, mut remainder: u32) {
    d1(out, quotient);
    if remainder == 0 { return; }
    out.push(b'.');
    let mut q = remainder / 1000;
    d2(out, q);
    remainder -= 1000 * q;
    if remainder != 0 {
        q = remainder / 10;
        d2(out, q);
        remainder -= 10 * q;
        if remainder != 0 { d1(out, remainder); return; }
    }
    drop_last_zero(out);
}
fn uitoa_trunc3(out: &mut Vec<u8>, mut uii: u32) {
    d1(out, uii / 100);
    uii %= 100;
    if uii == 0 { return; }
    d2(out, uii);
    drop_last_zero(out);
}
fn uitoa_trunc6(out: &mut Vec<u8>, mut uii: u32) {
    let mut q = uii / 10000;
    d2(out, q);
    uii -= 10000 * q;
    if uii != 0 {
        q = uii / 100;
        d2(out, q);
        uii -= 100 * q;
        if uii != 0 { d2(out, uii); }
    }
    drop_last_zero(out);
}
/// uitoa_z6(): exactly six digits.
fn uitoa_z6(out: &mut Vec<u8>, uii: u32) {
    let q = uii / 10000;
    d2(out, q);
    let r = uii - 10000 * q;
    d2(out, r / 100);
    d2(out, r % 100);
}

/// dtoa_so3(): three significant digits of a number in [0.995, 999.5).
fn dtoa_so3(out: &mut Vec<u8>, dxx: f64) {
    let remainder;
    if dxx < 99.949999999999 {
        if dxx < 9.9949999999999 {
            let (q, r) = double_bround_k(dxx, 2, &BANKER_ROUND11);
            qrtoa_1p2(out, q, r);
            return;
        }
        let (q, r) = double_bround_k(dxx, 1, &BANKER_ROUND11);
        d2(out, q);
        if r == 0 { return; }
        out.push(b'.');
        remainder = r;
    } else {
        let q = double_bround(dxx, &BANKER_ROUND11);
        d2(out, q / 10);
        remainder = q % 10;
    }
    d1(out, remainder);
}

/// dtoa_so6(): six significant digits of a number in [0.999995, 999999.5).
fn dtoa_so6(out: &mut Vec<u8>, dxx: f64) {
    if dxx < 99.999949999999 {
        if dxx < 9.9999949999999 {
            let (q, r) = double_bround_k(dxx, 5, &BANKER_ROUND8);
            qrtoa_1p5(out, q, r);
            return;
        }
        let (q, mut r) = double_bround_k(dxx, 4, &BANKER_ROUND8);
        d2(out, q);
        if r == 0 { return; }
        out.push(b'.');
        let q = r / 100;
        d2(out, q);
        r -= 100 * q;
        if r != 0 { d2(out, r); }
        drop_last_zero(out);
    } else if dxx < 9999.9949999999 {
        if dxx < 999.99949999999 {
            let (uii, mut r) = double_bround_k(dxx, 3, &BANKER_ROUND8);
            let q = uii / 100;
            d1(out, q);
            d2(out, uii - 100 * q);
            if r == 0 { return; }
            out.push(b'.');
            let q = r / 10;
            d2(out, q);
            r -= q * 10;
            if r == 0 { drop_last_zero(out); return; }
            d1(out, r);
            return;
        }
        let (uii, r) = double_bround_k(dxx, 2, &BANKER_ROUND8);
        let q = uii / 100;
        d2(out, q);
        d2(out, uii - 100 * q);
        if r == 0 { return; }
        out.push(b'.');
        d2(out, r);
        drop_last_zero(out);
    } else if dxx < 99999.949999999 {
        let (mut uii, r) = double_bround_k(dxx, 1, &BANKER_ROUND8);
        let q = uii / 10000;
        d1(out, q);
        uii -= 10000 * q;
        let q = uii / 100;
        d2(out, q);
        d2(out, uii - 100 * q);
        if r == 0 { return; }
        out.push(b'.');
        d1(out, r);
    } else {
        uitoa_z6(out, double_bround(dxx, &BANKER_ROUND8));
    }
}

/// The scaling of dtoa_g and dtoa_g_wxp3 for a small number: multiplications by 1e256, 1e128,
/// ..., 10 until the number is at least `t` (which is just below 1), and the power of ten.
/// `t` is the mantissa of PLINK's thresholds: 9.9999949999999 or 9.9949999999999.
fn scale_up(mut dxx: f64, t: [f64; 9]) -> (f64, u32) {
    // t = thresholds at 1e-256, 1e-128, 1e-64, 1e-32, 1e-16, 1e-8, 1e-4, 1e-2, 1e-1
    let mut xp10 = 0u32;
    if dxx < t[4] {
        if dxx < t[1] {
            if dxx < t[0] { dxx *= 1.0e256; xp10 |= 256; } else { dxx *= 1.0e128; xp10 |= 128; }
        }
        if dxx < t[2] { dxx *= 1.0e64; xp10 |= 64; }
        if dxx < t[3] { dxx *= 1.0e32; xp10 |= 32; }
        if dxx < t[4] { dxx *= 1.0e16; xp10 |= 16; }
    }
    if dxx < t[5] { dxx *= 100000000.0; xp10 |= 8; }
    if dxx < t[6] { dxx *= 10000.0; xp10 |= 4; }
    if dxx < t[7] { dxx *= 100.0; xp10 |= 2; }
    if dxx < t[8] { dxx *= 10.0; xp10 += 1; }
    (dxx, xp10)
}
/// The same for a large number: multiplications by 1e-256, ..., 0.1.
fn scale_down(mut dxx: f64, t: [f64; 9]) -> (f64, u32) {
    // t = thresholds at 1e255, 1e127, 1e63, 1e31, 1e15, 1e7, 1e3, 1e1, 1e0
    let mut xp10 = 0u32;
    if dxx >= t[4] {
        if dxx >= t[1] {
            if dxx >= t[0] { dxx *= 1.0e-256; xp10 |= 256; } else { dxx *= 1.0e-128; xp10 |= 128; }
        }
        if dxx >= t[2] { dxx *= 1.0e-64; xp10 |= 64; }
        if dxx >= t[3] { dxx *= 1.0e-32; xp10 |= 32; }
        if dxx >= t[4] { dxx *= 1.0e-16; xp10 |= 16; }
    }
    if dxx >= t[5] { dxx *= 1.0e-8; xp10 |= 8; }
    if dxx >= t[6] { dxx *= 1.0e-4; xp10 |= 4; }
    if dxx >= t[7] { dxx *= 1.0e-2; xp10 |= 2; }
    if dxx >= t[8] { dxx *= 1.0e-1; xp10 += 1; }
    (dxx, xp10)
}
fn exponent(out: &mut Vec<u8>, mut xp10: u32) {
    if xp10 >= 100 {
        let q = xp10 / 100;
        d1(out, q);
        xp10 -= 100 * q;
    }
    d2(out, xp10);
}

/// dtoa_g(): PLINK's "%g" with six significant digits (the cells of `--r square`).
pub fn dtoa_g(mut dxx: f64, out: &mut Vec<u8>) {
    if dxx.is_nan() { out.extend_from_slice(b"nan"); return; }
    if dxx < 0.0 { out.push(b'-'); dxx = -dxx; }
    if dxx < 9.9999949999999e-5 {
        if dxx == 0.0 { out.push(b'0'); return; }
        let (dxx, xp10) = scale_up(dxx, [9.9999949999999e-256, 9.9999949999999e-128, 9.9999949999999e-64, 9.9999949999999e-32,
            9.9999949999999e-16, 9.9999949999999e-8, 9.9999949999999e-4, 9.9999949999999e-2, 9.9999949999999e-1]);
        let (q, r) = double_bround_k(dxx, 5, &BANKER_ROUND8);
        qrtoa_1p5(out, q, r);
        out.extend_from_slice(b"e-");
        exponent(out, xp10);
    } else if dxx >= 999999.49999999 {
        if dxx == f64::INFINITY { out.extend_from_slice(b"inf"); return; }
        let (dxx, xp10) = scale_down(dxx, [9.9999949999999e255, 9.9999949999999e127, 9.9999949999999e63, 9.9999949999999e31,
            9.9999949999999e15, 9.9999949999999e7, 9.9999949999999e3, 9.9999949999999e1, 9.9999949999999e0]);
        let (q, r) = double_bround_k(dxx, 5, &BANKER_ROUND8);
        qrtoa_1p5(out, q, r);
        out.extend_from_slice(b"e+");
        exponent(out, xp10);
    } else if dxx >= 0.99999949999999 {
        dtoa_so6(out, dxx);
    } else {
        // six significant digits, no less than about 0.0001
        out.extend_from_slice(b"0.");
        if dxx < 9.9999949999999e-3 { dxx *= 100.0; out.extend_from_slice(b"00"); }
        if dxx < 9.9999949999999e-2 { dxx *= 10.0; out.push(b'0'); }
        uitoa_trunc6(out, double_bround(dxx * 1000000.0, &BANKER_ROUND8));
    }
}

/// dtoa_g_wxp3(): three significant digits, right-justified in `min_width` characters (the P
/// column of the `.clumped` file, with a width of 10).
pub fn dtoa_g_wxp3(mut dxx: f64, min_width: usize, out: &mut Vec<u8>) {
    let pad = |out: &mut Vec<u8>, n: usize| out.extend(std::iter::repeat(b' ').take(n));
    let mut wbuf: Vec<u8> = Vec::with_capacity(16);
    if dxx.is_nan() { pad(out, min_width - 4); out.extend_from_slice(b" nan"); return; }
    if dxx < 0.0 { wbuf.push(b'-'); dxx = -dxx; }
    // the mantissa in wbuf, then "e-"/"e+" and the exponent; the width counts all of it
    let finish_exp = |out: &mut Vec<u8>, wbuf: &[u8], xp10: u32, sign: &[u8; 2]| {
        let tail = if xp10 >= 100 { 5 } else { 4 };
        if wbuf.len() < min_width - tail { pad(out, min_width - tail - wbuf.len()); }
        out.extend_from_slice(wbuf);
        out.extend_from_slice(sign);
        exponent(out, xp10);
    };
    if dxx < 9.9949999999999e-5 {
        if dxx == 0.0 { pad(out, min_width - 1); out.push(b'0'); return; }
        let (dxx, xp10) = scale_up(dxx, [9.9949999999999e-256, 9.9949999999999e-128, 9.9949999999999e-64, 9.9949999999999e-32,
            9.9949999999999e-16, 9.9949999999999e-8, 9.9949999999999e-4, 9.9949999999999e-2, 9.9949999999999e-1]);
        let (q, r) = double_bround_k(dxx, 2, &BANKER_ROUND11);
        qrtoa_1p2(&mut wbuf, q, r);
        finish_exp(out, &wbuf, xp10, b"e-");
    } else if dxx >= 999.49999999999 {
        if dxx == f64::INFINITY {
            pad(out, min_width - 4);
            out.extend_from_slice(if wbuf.is_empty() { b" inf" } else { b"-inf" });
            return;
        }
        let (dxx, xp10) = scale_down(dxx, [9.9949999999999e255, 9.9949999999999e127, 9.9949999999999e63, 9.9949999999999e31,
            9.9949999999999e15, 9.9949999999999e7, 9.9949999999999e3, 9.9949999999999e1, 9.9949999999999e0]);
        let (q, r) = double_bround_k(dxx, 2, &BANKER_ROUND11);
        qrtoa_1p2(&mut wbuf, q, r);
        finish_exp(out, &wbuf, xp10, b"e+");
    } else {
        if dxx >= 0.99949999999999 {
            dtoa_so3(&mut wbuf, dxx);
        } else {
            // three significant digits, no less than about 0.001
            wbuf.extend_from_slice(b"0.");
            if dxx < 9.9949999999999e-3 { dxx *= 100.0; wbuf.extend_from_slice(b"00"); }
            if dxx < 9.9949999999999e-2 { dxx *= 10.0; wbuf.push(b'0'); }
            uitoa_trunc3(&mut wbuf, double_bround(dxx * 1000.0, &BANKER_ROUND11));
        }
        if wbuf.len() < min_width { pad(out, min_width - wbuf.len()); }
        out.extend_from_slice(&wbuf);
    }
}

/// A decimal integer right-justified in `width` characters (uint32toa_w4, _w10, width_force
/// after int64toa: all pad on the left with spaces and never cut).
pub fn right(out: &mut Vec<u8>, text: &[u8], width: usize) {
    if text.len() < width { out.extend(std::iter::repeat(b' ').take(width - text.len())); }
    out.extend_from_slice(text);
}

/// m x 2^e (with `sticky` set when digits below m were dropped), rounded to the nearest
/// double, a tie to even: the rounding strtod applies to a hexadecimal number.
fn round_scaled(m: u64, sticky: bool, e: i64) -> f64 {
    if m == 0 { return 0.0; }
    let top = 63 - m.leading_zeros() as i64;      // the position of the leading bit
    let exp = top + e;                            // the value is in [2^exp, 2^(exp+1))
    if exp > 1023 { return f64::INFINITY; }
    // the number of bits kept: 53 for a normal number, fewer for a subnormal one
    let keep = if exp >= -1022 { 53 } else { 53 - (-1022 - exp) };
    if keep < 0 { return 0.0; }
    let drop = top + 1 - keep;
    let (mut kept, rem, half) = if drop <= 0 { (m << (-drop) as u32, 0u64, 1u64) }
        else if drop >= 64 { (0u64, m, 1u64 << 63) }
        else { (m >> drop as u32, m & ((1u64 << drop as u32) - 1), 1u64 << (drop - 1) as u32) };
    if drop > 0 && (rem > half || (rem == half && (sticky || kept & 1 == 1))) { kept += 1; }
    // kept x 2^(exp - keep + 1), exact in a double (a carry out of the kept bits is still exact)
    let scale_exp = exp - keep + 1;
    let mut x = kept as f64;
    let mut s = scale_exp;
    while s > 1000 { x *= 2f64.powi(1000); s -= 1000; }
    while s < -1000 { x *= 2f64.powi(-1000); s += 1000; }
    x * 2f64.powi(s as i32)
}

/// scan_double() of plink_common.h, which is `strtod` and a test that it consumed something:
/// the number at the start of `s`, whatever follows it, or None when `s` does not start with
/// a number. Decimal and hexadecimal numbers, "inf", "infinity" and "nan" in any case, as
/// glibc reads them, rounded to the nearest double.
pub fn scan_double(s: &[u8]) -> Option<f64> { strtod(s).map(|(x, _)| x) }

/// scan_doublex(): the same for a parameter of the command line, where the number must be
/// the whole text.
pub fn scan_doublex(s: &[u8]) -> Option<f64> {
    match strtod(s) { Some((x, end)) if end == s.len() || s[end] <= 32 => Some(x), _ => None }
}

/// glibc's strtod: the value and the number of characters consumed.
fn strtod(s: &[u8]) -> Option<(f64, usize)> {
    let mut i = 0;
    while i < s.len() && matches!(s[i], b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r') { i += 1; }
    let mut neg = false;
    if i < s.len() && (s[i] == b'-' || s[i] == b'+') { neg = s[i] == b'-'; i += 1; }
    let rest = &s[i..];
    let starts = |w: &[u8]| rest.len() >= w.len() && rest[..w.len()].eq_ignore_ascii_case(w);
    let signed = |x: f64| if neg { -x } else { x };
    if starts(b"infinity") { return Some((signed(f64::INFINITY), i + 8)); }
    if starts(b"inf") { return Some((signed(f64::INFINITY), i + 3)); }
    if starts(b"nan") {
        // "nan(" letters, digits and underscores ")" is consumed too
        let mut k = 3;
        if rest.get(3) == Some(&b'(') {
            let mut j = 4;
            while j < rest.len() && (rest[j].is_ascii_alphanumeric() || rest[j] == b'_') { j += 1; }
            if rest.get(j) == Some(&b')') { k = j + 1; }
        }
        return Some((signed(f64::NAN), i + k));
    }
    let digit = |k: usize| k < rest.len() && rest[k].is_ascii_digit();
    if rest.len() >= 2 && rest[0] == b'0' && (rest[1] == b'x' || rest[1] == b'X') {
        // hexadecimal: digits with at most one point, at least one digit, then an optional
        // binary exponent. Without a digit after "0x" the number is the "0".
        let hex = |k: usize| k < rest.len() && rest[k].is_ascii_hexdigit();
        let mut k = 2;
        let (mut m, mut sticky, mut nd, mut e, mut seen_point, mut any) = (0u64, false, 0u32, 0i64, false, false);
        loop {
            if hex(k) {
                any = true;
                let v = (rest[k] as char).to_digit(16).unwrap() as u64;
                if nd < 16 { if m != 0 || v != 0 { m = (m << 4) | v; nd += 1; } if seen_point { e -= 4; } }
                else { if v != 0 { sticky = true; } if !seen_point { e += 4; } }
                k += 1;
            } else if !seen_point && k < rest.len() && rest[k] == b'.' && (any || hex(k + 1)) { seen_point = true; k += 1; }
            else { break; }
        }
        if !any { return Some((signed(0.0), i + 1)); }
        if k < rest.len() && (rest[k] == b'p' || rest[k] == b'P') {
            let mut j = k + 1;
            let mut eneg = false;
            if j < rest.len() && (rest[j] == b'-' || rest[j] == b'+') { eneg = rest[j] == b'-'; j += 1; }
            if digit(j) {
                let mut v = 0i64;
                while digit(j) { v = (v * 10 + (rest[j] - b'0') as i64).min(1_000_000); j += 1; }
                e += if eneg { -v } else { v };
                k = j;
            }
        }
        return Some((signed(round_scaled(m, sticky, e)), i + k));
    }
    // decimal: digits with at most one point, at least one digit, then an optional exponent
    let mut k = 0;
    let mut any = false;
    while digit(k) { k += 1; any = true; }
    if k < rest.len() && rest[k] == b'.' {
        let mut j = k + 1;
        while digit(j) { j += 1; any = true; }
        if any { k = j; }
    }
    if !any { return None; }
    if k < rest.len() && (rest[k] == b'e' || rest[k] == b'E') {
        let mut j = k + 1;
        if j < rest.len() && (rest[j] == b'-' || rest[j] == b'+') { j += 1; }
        if digit(j) { while digit(j) { j += 1; } k = j; }
    }
    let text = std::str::from_utf8(&rest[..k]).ok()?;
    // Rust's parser returns the nearest double, as glibc's strtod does
    text.parse::<f64>().ok().map(|x| (signed(x), i + k))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn g(x: f64) -> String { let mut v = Vec::new(); dtoa_g(x, &mut v); String::from_utf8(v).unwrap() }
    fn p3(x: f64) -> String { let mut v = Vec::new(); dtoa_g_wxp3(x, 10, &mut v); String::from_utf8(v).unwrap() }
    #[test]
    fn six_digits() {
        assert_eq!(g(1.0), "1");
        assert_eq!(g(0.140805), "0.140805");
        assert_eq!(g(-0.00128803), "-0.00128803");
        assert_eq!(g(f64::NAN), "nan");
        assert_eq!(g(0.0), "0");
        assert_eq!(g(1.5e-5), "1.5e-05");
        assert_eq!(g(123456.7), "123457");
        assert_eq!(g(1e-300), "1e-300");
    }
    #[test]
    fn three_digits() {
        assert_eq!(p3(1.88e-30), "  1.88e-30");
        assert_eq!(p3(0.0), "         0");
        assert_eq!(p3(1.0), "         1");
        assert_eq!(p3(0.00920942), "   0.00921");
        assert_eq!(p3(1e-300), "    1e-300");
    }
    #[test]
    fn strtod_prefix() {
        assert_eq!(scan_double(b"1.5"), Some(1.5));
        assert_eq!(scan_double(b"1e"), Some(1.0));
        assert_eq!(scan_double(b"NA"), None);
        assert!(scan_double(b"NaN").unwrap().is_nan());
        assert_eq!(scan_double(b"-Inf"), Some(f64::NEG_INFINITY));
        assert_eq!(scan_double(b"0x1p-1"), Some(0.5));
        assert_eq!(scan_double(b"0x.8"), Some(0.5));
        assert_eq!(scan_double(b"0x"), Some(0.0));
        assert_eq!(scan_double(b".5x"), Some(0.5));
        assert_eq!(scan_double(b"."), None);
        assert_eq!(scan_double(b"TRUE"), None);
        assert_eq!(scan_double(b"0x1.fffffffffffff8p0"), Some(2.0));
        assert_eq!(scan_double(b"0x1p-1074"), Some(5e-324));
    }
}
