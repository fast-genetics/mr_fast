// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The change `clump-tiny-p` of the default mode: the order, among the candidates of a
//! clumping, of the p-values that a double cannot hold. Nothing of the originals is followed
//! here. PLINK (plink_ld.c, `clump_reports`) takes the candidates by increasing p-value and
//! equal p-values by their place in the panel; a table of a large study has p-values such as
//! 3.9E-1243, which every reader of numbers turns into 0, so the strongest signals of the
//! table are all tied and the first in the panel leads. With the change, such rows are put
//! in order before PLINK's rule is applied: by the p-value as it is written in the input,
//! and those written as 0 by the size of effect over standard error.
use crate::numfmt::scan_double;
use crate::panel::Panel;
use crate::rnum::encode_real;
use fast_base::{Frame, Value};
use std::collections::HashMap;

/// A positive decimal number, exactly: 0.d1 d2 d3 ... times ten to the power `exp`, with d1
/// not 0 and no zero at the end. Two keys compare as the numbers do, whatever the exponents.
#[derive(Clone, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct Decimal {
    exp: i64,
    digits: Vec<u8>,
}

fn normal_form(digits: &[u8], point_exp: i64) -> Option<Decimal> {
    // `digits` are the digits of a whole number, to be multiplied by ten to the `point_exp`
    let first = digits.iter().position(|&d| d != 0)?;
    let last = digits.iter().rposition(|&d| d != 0)?;
    let exp = point_exp.checked_add((digits.len() - first) as i64)?;
    Some(Decimal { exp, digits: digits[first..=last].to_vec() })
}

/// The number a text writes, when it is a decimal number that is not negative: digits with at
/// most one point, and an exponent after `e` or `E` if there is one (of any size that a
/// 64-bit number holds). `Some(None)` is zero, `None` anything else (an empty text, "NA",
/// a negative number, "Inf", a hexadecimal number).
pub fn decimal_key(text: &str) -> Option<Option<Decimal>> {
    let t = text.trim().as_bytes();
    let t = t.strip_prefix(b"+").unwrap_or(t);
    let (mantissa, exponent) = match t.iter().position(|&c| c == b'e' || c == b'E') {
        Some(at) => (&t[..at], Some(&t[at + 1..])),
        None => (t, None),
    };
    let mut digits = Vec::with_capacity(mantissa.len());
    let mut after_point: Option<i64> = None;
    for &c in mantissa {
        match c {
            b'0'..=b'9' => { digits.push(c - b'0'); if let Some(n) = after_point.as_mut() { *n += 1; } }
            b'.' if after_point.is_none() => after_point = Some(0),
            _ => return None,
        }
    }
    if digits.is_empty() { return None; }
    let e: i64 = match exponent {
        None => 0,
        Some(e) => {
            let s = std::str::from_utf8(e).ok()?;
            let body = s.strip_prefix(['+', '-']).unwrap_or(s);
            if body.is_empty() || !body.bytes().all(|c| c.is_ascii_digit()) { return None; }
            s.strip_prefix('+').unwrap_or(s).parse().ok()?
        }
    };
    if digits.iter().all(|&d| d == 0) { return Some(None); }
    Some(Some(normal_form(&digits, e.checked_sub(after_point.unwrap_or(0))?)?))
}

/// The value of a positive finite double, exactly.
pub fn double_key(x: f64) -> Option<Decimal> {
    if x.is_nan() || x <= 0.0 || !x.is_finite() { return None; }
    let bits = x.to_bits();
    let (biased, fraction) = ((bits >> 52) & 0x7ff, bits & ((1u64 << 52) - 1));
    // x = m * 2^e
    let (m, e) = if biased == 0 { (fraction, -1074i64) } else { (fraction | 1 << 52, biased as i64 - 1075) };
    // the digits of m, the least significant first, times 2 or 5 as often as |e| says
    let mut d: Vec<u8> = Vec::new();
    let mut rest = m;
    while rest > 0 { d.push((rest % 10) as u8); rest /= 10; }
    let (factor, times, point_exp) = if e < 0 { (5u32, -e, e) } else { (2u32, e, 0) };
    for _ in 0..times {
        let mut carry = 0u32;
        for digit in d.iter_mut() {
            let v = *digit as u32 * factor + carry;
            *digit = (v % 10) as u8;
            carry = v / 10;
        }
        while carry > 0 { d.push((carry % 10) as u8); carry /= 10; }
    }
    d.reverse();
    normal_form(&d, point_exp)
}

/// Where a row with a p-value below the smallest normal double stands among such rows.
#[derive(Clone, Debug, PartialEq, PartialOrd)]
enum Place {
    /// Written as 0 (or without a text, the double being 0), with an effect and a standard
    /// error: the larger |effect / standard error| first. Holds its negative.
    ZeroWithZ(f64),
    /// Written as 0, without them: after those with them, tied.
    Zero,
    /// A positive value: the smaller first.
    Positive(Decimal),
}

/// What the change does for one clumping.
#[derive(Clone, Debug, Default)]
pub(crate) struct Plan {
    /// The rank of a variant of the panel (its number there) that has such a row: the
    /// candidates with a rank come first, by rank, and equal ranks by their place in the panel.
    pub order: HashMap<usize, u32>,
    /// The rows with a p-value below the smallest normal double, and of them: ordered by the
    /// value as written, by effect over standard error, and left to the original's rule.
    pub n: usize,
    pub as_written: usize,
    pub by_z: usize,
    pub left: usize,
    /// Whether one row alone stands first.
    pub top_unique: bool,
    /// Whether the smallest p-value of the rows, as the original sees it, is such a value.
    pub smallest_is_tiny: bool,
    /// Whether the order of the variants is another than PLINK's own (p-value as PLINK reads
    /// it, then place in the panel). When it is not, the clumping is the original's.
    pub reorders: bool,
}

/// A numeric column at a row, as a double.
fn number_at(v: Option<&Value>, i: usize) -> Option<f64> {
    match v? {
        Value::Dbl(x, _) => Some(x[i]),
        Value::Int(x, _) => x[i].map(|k| k as f64),
        _ => None,
    }
}

/// The plan for the rows `members` of `dat` (all rows when None): its columns `rsid` and
/// `pval`, `beta` and `se` when it has them, and the texts of the p-values (`texts[i]` for
/// row i of `dat`) when the caller has them. None when no p-value is below the smallest
/// normal double.
pub(crate) fn plan(dat: &Frame, members: Option<&[usize]>, texts: Option<&[Option<String>]>, panel: &Panel) -> Option<Plan> {
    let n = members.map_or(dat.nrow(), |m| m.len());
    let row = |j: usize| members.map_or(j, |m| m[j]);
    let (pval, rsid) = (dat.get("pval")?, dat.get("rsid")?);
    if !matches!(pval, Value::Dbl(..) | Value::Int(..)) || !matches!(rsid, Value::Str(..) | Value::Int(..)) { return None; }
    let (beta, se) = (dat.get("beta"), dat.get("se"));
    let mut rows: Vec<(usize, Place, f64)> = Vec::new();
    let mut plan = Plan::default();
    let mut smallest = f64::INFINITY;
    for j in 0..n {
        let i = row(j);
        let Some(p) = number_at(Some(pval), i) else { continue };
        if p.is_nan() { continue; }
        if p < smallest { smallest = p; }
        if !(0.0..f64::MIN_POSITIVE).contains(&p) { continue; }
        // the text counts when it writes a number that a double holds as less than the
        // smallest normal one (a text that says something else than the double is left aside)
        let text = texts.and_then(|t| t.get(i)).and_then(|t| t.as_deref())
            .filter(|t| t.trim().parse::<f64>().is_ok_and(|v| (0.0..f64::MIN_POSITIVE).contains(&v)))
            .and_then(decimal_key);
        let place = match text {
            Some(Some(d)) => { plan.as_written += 1; Place::Positive(d) }
            // written as 0, or no text: the double decides
            _ => match double_key(p) {
                Some(d) => { plan.left += 1; Place::Positive(d) }
                None => match (number_at(beta, i), number_at(se, i)) {
                    (Some(b), Some(s)) if b.is_finite() && s.is_finite() && s > 0.0 => { plan.by_z += 1; Place::ZeroWithZ(-(b / s).abs()) }
                    _ => { plan.left += 1; Place::Zero }
                },
            },
        };
        // what PLINK reads for the row: the double as write.table writes it
        let as_plink = scan_double(encode_real(p, 15).as_bytes()).unwrap_or(p);
        rows.push((i, place, as_plink));
    }
    plan.n = rows.len();
    if rows.is_empty() { return None; }
    plan.smallest_is_tiny = smallest < f64::MIN_POSITIVE;
    // dense ranks from 1: equal places share one
    let mut by_place: Vec<usize> = (0..rows.len()).collect();
    by_place.sort_by(|&a, &b| rows[a].1.partial_cmp(&rows[b].1).unwrap_or(std::cmp::Ordering::Equal));
    let mut rank = vec![0u32; rows.len()];
    let mut current = 0u32;
    for (k, &r) in by_place.iter().enumerate() {
        if k == 0 || rows[by_place[k - 1]].1 != rows[r].1 { current += 1; }
        rank[r] = current;
    }
    plan.top_unique = rank.iter().filter(|&&r| r == 1).count() == 1;
    // per variant of the panel: its best rank, and the smallest value PLINK reads for it
    let mut seen: HashMap<usize, (u32, f64)> = HashMap::new();
    for (k, (i, _, as_plink)) in rows.iter().enumerate() {
        let marker = match rsid {
            Value::Str(s, _) => s[*i].as_ref().and_then(|name| panel.find(name.as_bytes())),
            Value::Int(x, _) => x[*i].and_then(|name| panel.find(name.to_string().as_bytes())),
            _ => None,
        };
        let Some(marker) = marker else { continue };
        let e = seen.entry(marker).or_insert((rank[k], *as_plink));
        if rank[k] < e.0 { e.0 = rank[k]; }
        if *as_plink < e.1 { e.1 = *as_plink; }
    }
    let mut markers: Vec<usize> = seen.keys().copied().collect();
    let mut plinks = markers.clone();
    markers.sort_by(|a, b| seen[a].0.cmp(&seen[b].0).then(a.cmp(b)));
    plinks.sort_by(|a, b| seen[a].1.partial_cmp(&seen[b].1).unwrap_or(std::cmp::Ordering::Equal).then(a.cmp(b)));
    plan.reorders = markers != plinks;
    plan.order = seen.into_iter().map(|(m, (r, _))| (m, r)).collect();
    Some(plan)
}

/// The order of the index candidates with the change: those with a rank first, by rank, then
/// by their place in the panel; the others as `original` orders them. `marker` gives the
/// number of a candidate's variant in the panel.
pub(crate) fn sort_candidates(order: &mut [(f64, usize)], marker: &dyn Fn(usize) -> usize, ranks: &HashMap<usize, u32>) {
    use std::cmp::Ordering::{Greater, Less};
    order.sort_by(|a, b| {
        let (ma, mb) = (marker(a.1), marker(b.1));
        match (ranks.get(&ma), ranks.get(&mb)) {
            (Some(x), Some(y)) => x.cmp(y).then(ma.cmp(&mb)),
            (Some(_), None) => Less,
            (None, Some(_)) => Greater,
            // clump_reports: the sign of the difference of two p-values, then the place in the panel
            (None, None) => { let cc = a.0 - b.0; if cc > 0.0 { Greater } else if cc < 0.0 { Less } else { ma.cmp(&mb) } }
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decimals_compare_as_numbers() {
        let k = |t: &str| decimal_key(t).unwrap().unwrap();
        assert!(k("2.2E-328") < k("2.3E-328"));
        assert!(k("3.9E-1243") < k("5.8E-742"));
        assert!(k("9.9e-342") < k("1.0e-341"));
        assert!(k("1E-400") < k("0.2E-399"));
        assert_eq!(k("1.60E-346"), k("16e-347"));
        assert_eq!(k("0.00012"), k("+1.2e-4"));
        assert_eq!(k("1e-999999999999"), k("0.1e-999999999998"));
        assert!(k("1e-999999999999") < k("1e-999999999998"));
        assert_eq!(decimal_key("0"), Some(None));
        assert_eq!(decimal_key("0.000E-5"), Some(None));
        for bad in ["", "NA", "-1e-400", "Inf", "0x1p-3", "1e", "1.2.3", "e5", ".", "1e+-5", "1e99999999999999999999"] { assert_eq!(decimal_key(bad), None, "{bad}"); }
        assert_eq!(decimal_key(".5"), decimal_key("0.5"));
    }

    #[test]
    fn doubles_exactly() {
        let k = |t: &str| decimal_key(t).unwrap().unwrap();
        // the smallest subnormal number is 2^-1074 = 4.94065645841246544...e-324
        let least = double_key(f64::from_bits(1)).unwrap();
        assert!(k("4.940656458412465e-324") < least && least < k("4.940656458412466e-324"));
        assert_eq!(double_key(0.5), Some(k("0.5")));
        assert_eq!(double_key(3.0), Some(k("3")));
        assert_eq!(double_key(1024.0), Some(k("1024")));
        assert_eq!(double_key(0.1), Some(k("0.1000000000000000055511151231257827021181583404541015625")));
        assert_eq!(double_key(0.0), None);
        // the order of doubles is the order of their keys
        let xs = [f64::from_bits(1), f64::from_bits(2), 4.8e-323, 6.1e-323, 2.1e-309, f64::MIN_POSITIVE / 2.0, f64::MIN_POSITIVE, 1e-300];
        for w in xs.windows(2) { assert!(double_key(w[0]).unwrap() < double_key(w[1]).unwrap(), "{:?}", w); }
    }
}
