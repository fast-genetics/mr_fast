// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `sum`, `mean`, `cumsum`, `max`, `min`, `range`, `which.max`, `which.min`, `rowSums`,
//! `colSums`, `rowMeans`, `colMeans`, `weighted.mean`. Follows R: src/main/summary.c (`rsum`,
//! `real_mean`, `rmax`, `rmin`, `do_first_min`), src/main/cum.c (`cumsum`, `handleNaN`),
//! src/main/array.c (`do_colsum`), src/library/base/R/mean.R, range.R,
//! src/library/stats/R/weighted.mean.R. R accumulates in `long double`, which is `F80` here.
use super::Warned;
use crate::linalg::Matrix;
use mr_base::f80::F80;
use mr_base::{is_na, NA_REAL};

/// The end of `rsum`: a long double beyond the range of doubles is an infinity, even where
/// rounding it to double would give DBL_MAX.
fn sum_to_f64(s: F80) -> f64 {
    if s.gt(F80::from_f64(f64::MAX)) { f64::INFINITY }
    else if s.lt(F80::from_f64(-f64::MAX)) { f64::NEG_INFINITY }
    else { s.to_f64() }
}

/// `sum(x)` and `sum(x, na.rm = TRUE)` of doubles.
pub fn sum(x: &[f64], na_rm: bool) -> f64 {
    let mut s = F80::ZERO;
    for &v in x {
        if !na_rm || !v.is_nan() { s = s.add(F80::from_f64(v)); }
    }
    sum_to_f64(s)
}

/// `mean(x)` of doubles (`real_mean`): the sum in long double divided by n, then a second
/// pass that adds the mean of the residuals; when the sum overflows, the terms are divided
/// by n first.
pub fn mean(x: &[f64]) -> f64 {
    let n = x.len();
    let nl = F80::from_f64(n as f64);
    let mut s = F80::ZERO;
    for &v in x { s = s.add(F80::from_f64(v)); }
    let finite_s = s.to_f64().is_finite();
    if finite_s {
        s = s.div(nl);
    } else {
        // infinite s, maybe just overflowed: use smaller terms (the division is in double)
        s = F80::ZERO;
        for &v in x { s = s.add(F80::from_f64(v / n as f64)); }
    }
    if finite_s && s.to_f64().is_finite() {
        let mut t = F80::ZERO;
        for &v in x { t = t.add(F80::from_f64(v).sub(s)); }
        s = s.add(t.div(nl));
    } else if s.to_f64().is_finite() {
        let mut t = F80::ZERO;
        for &v in x { t = t.add(F80::from_f64(v).sub(s).div(nl)); }
        s = s.add(t);
    }
    s.to_f64()
}

/// `mean(x, na.rm = TRUE)`: the mean of the values that are neither NA nor NaN.
pub fn mean_na_rm(x: &[f64]) -> f64 {
    let kept: Vec<f64> = x.iter().copied().filter(|v| !v.is_nan()).collect();
    mean(&kept)
}

/// `cumsum(x)`. From the first NaN on every element is NaN, and from the first NA on (or
/// the first NA after a NaN) every element is NA.
pub fn cumsum(x: &[f64]) -> Vec<f64> {
    let mut s = F80::ZERO;
    let mut out = Vec::with_capacity(x.len());
    for &v in x {
        s = s.add(F80::from_f64(v));
        out.push(s.to_f64());
    }
    if s.is_nan() {
        let (mut has_na, mut has_nan) = (false, false);
        for (i, &v) in x.iter().enumerate() {
            has_nan = has_nan || v.is_nan();
            has_na = has_na || (has_nan && is_na(v));
            if has_na { out[i] = NA_REAL; } else if has_nan { out[i] = f64::NAN; }
        }
    }
    out
}

/// `max(x)` and `max(x, na.rm = TRUE)`. Of an empty set it is -Inf with a warning. Any NA
/// wins over a NaN, and either wins over numbers.
pub fn max(x: &[f64], na_rm: bool) -> Warned<f64> {
    let mut s = 0.0f64;
    let mut updated = false;
    for &v in x {
        if v.is_nan() {
            if !na_rm {
                if !is_na(s) { s = v; }
                updated = true;
            }
        } else if !updated || v > s {
            s = v;
            updated = true;
        }
    }
    if updated { Warned::quiet(s) }
    else { Warned { value: f64::NEG_INFINITY, warnings: vec!["no non-missing arguments to max; returning -Inf".to_string()] } }
}

/// `min(x)` and `min(x, na.rm = TRUE)`. Of an empty set it is Inf with a warning.
pub fn min(x: &[f64], na_rm: bool) -> Warned<f64> {
    let mut s = 0.0f64;
    let mut updated = false;
    for &v in x {
        if v.is_nan() {
            if !na_rm {
                if !is_na(s) { s = v; }
                updated = true;
            }
        } else if !updated || v < s {
            s = v;
            updated = true;
        }
    }
    if updated { Warned::quiet(s) }
    else { Warned { value: f64::INFINITY, warnings: vec!["no non-missing arguments to min; returning Inf".to_string()] } }
}

/// `range(x)` and `range(x, na.rm = TRUE)`: c(min, max), the warning of `min` first.
pub fn range(x: &[f64], na_rm: bool) -> Warned<[f64; 2]> {
    let lo = min(x, na_rm);
    let hi = max(x, na_rm);
    let mut warnings = lo.warnings;
    warnings.extend(hi.warnings);
    Warned { value: [lo.value, hi.value], warnings }
}

/// `which.max(x)`: the index, from 0, of the first largest value that is not NA or NaN;
/// None where R returns `integer(0)`.
pub fn which_max(x: &[f64]) -> Option<usize> {
    let mut s = f64::NEG_INFINITY;
    let mut indx = None;
    for (i, &v) in x.iter().enumerate() {
        if !v.is_nan() && (v > s || indx.is_none()) { s = v; indx = Some(i); }
    }
    indx
}

/// `which.min(x)`: the index, from 0, of the first smallest value that is not NA or NaN.
pub fn which_min(x: &[f64]) -> Option<usize> {
    let mut s = f64::INFINITY;
    let mut indx = None;
    for (i, &v) in x.iter().enumerate() {
        if !v.is_nan() && (v < s || indx.is_none()) { s = v; indx = Some(i); }
    }
    indx
}

fn col_stat(m: &Matrix, na_rm: bool, mean: bool) -> Vec<f64> {
    (0..m.ncol).map(|j| {
        let mut sum = F80::ZERO;
        let mut cnt = m.nrow;
        if !na_rm {
            for &v in m.col(j) { sum = sum.add(F80::from_f64(v)); }
        } else {
            cnt = 0;
            for &v in m.col(j) { if !v.is_nan() { cnt += 1; sum = sum.add(F80::from_f64(v)); } }
        }
        if mean { sum = sum.div(F80::from_f64(cnt as f64)); }
        sum.to_f64()
    }).collect()
}
fn row_stat(m: &Matrix, na_rm: bool, mean: bool) -> Vec<f64> {
    let n = m.nrow;
    let mut rans = vec![F80::ZERO; n];
    let mut cnt = vec![0usize; n];
    for j in 0..m.ncol {
        let col = m.col(j);
        for i in 0..n {
            if !na_rm { rans[i] = rans[i].add(F80::from_f64(col[i])); }
            else if !col[i].is_nan() { rans[i] = rans[i].add(F80::from_f64(col[i])); cnt[i] += 1; }
        }
    }
    (0..n).map(|i| {
        let mut s = rans[i];
        if mean { s = s.div(F80::from_f64(if na_rm { cnt[i] } else { m.ncol } as f64)); }
        s.to_f64()
    }).collect()
}
/// `colSums(x, na.rm)`.
pub fn col_sums(m: &Matrix, na_rm: bool) -> Vec<f64> { col_stat(m, na_rm, false) }
/// `colMeans(x, na.rm)`.
pub fn col_means(m: &Matrix, na_rm: bool) -> Vec<f64> { col_stat(m, na_rm, true) }
/// `rowSums(x, na.rm)`.
pub fn row_sums(m: &Matrix, na_rm: bool) -> Vec<f64> { row_stat(m, na_rm, false) }
/// `rowMeans(x, na.rm)`.
pub fn row_means(m: &Matrix, na_rm: bool) -> Vec<f64> { row_stat(m, na_rm, true) }

/// `weighted.mean(x, w, na.rm)`: sum((x*w)[w != 0]) / sum(w). A weight that is NA selects
/// an NA, as a logical NA index does.
pub fn weighted_mean(x: &[f64], w: &[f64], na_rm: bool) -> Result<f64, String> {
    if w.len() != x.len() { return Err("'x' and 'w' must have the same length".to_string()); }
    let (mut xs, mut ws): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
    for i in 0..x.len() {
        if na_rm && x[i].is_nan() { continue; }
        ws.push(w[i]);
        if w[i].is_nan() { xs.push(NA_REAL); } else if w[i] != 0.0 { xs.push(x[i] * w[i]); }
    }
    Ok(sum(&xs, false) / sum(&ws, false))
}
