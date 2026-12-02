// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `approx(x, y, xout)` with the defaults (linear, rule = 1, ties = mean, na.rm = TRUE).
//! Follows R: src/library/stats/R/approx.R (`approx`, `regularize.values`) and
//! src/library/stats/src/approx.c (`approx1`, `R_approxfun`).
use super::order::order;
use super::summary::mean;
use super::Warned;
use mr_base::NA_REAL;

/// approx1: the value at v of the piecewise linear function through (x, y), x ascending;
/// NA outside the range of x.
pub(crate) fn approx1(v: f64, x: &[f64], y: &[f64]) -> f64 {
    let n = x.len();
    if n == 0 { return f64::NAN; }
    let (mut i, mut j) = (0usize, n - 1);
    // handle out-of-domain points
    if v < x[i] { return NA_REAL; }
    if v > x[j] { return NA_REAL; }
    // find the correct interval by bisection
    while i + 1 < j {
        let ij = (i + j) / 2;
        if v < x[ij] { j = ij; } else { i = ij; }
    }
    if v == x[j] { return y[j]; }
    if v == x[i] { return y[i]; }
    y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]))
}

/// `approx(x, y, xout)$y`: linear interpolation at `xout`. Pairs with an NA are dropped,
/// the points are ordered by x, and points with equal x are replaced by one with the mean
/// of their y (with R's warning). When fewer than two points remain R stops; the message is
/// in `value` and a warning given before it is kept.
pub fn approx(x: &[f64], y: &[f64], xout: &[f64]) -> Warned<Result<Vec<f64>, String>> {
    let mut warnings = Vec::new();
    let value = approx_inner(x, y, xout, &mut warnings);
    Warned { value, warnings }
}

fn approx_inner(x: &[f64], y: &[f64], xout: &[f64], warnings: &mut Vec<String>) -> Result<Vec<f64>, String> {
    if x.len() != y.len() { return Err("'x' and 'y' lengths differ".to_string()); }
    // regularize.values
    let keep: Vec<usize> = (0..x.len()).filter(|&i| !(x[i].is_nan() || y[i].is_nan())).collect();
    let mut xs: Vec<f64> = keep.iter().map(|&i| x[i]).collect();
    let mut ys: Vec<f64> = keep.iter().map(|&i| y[i]).collect();
    let nx = xs.len();
    if xs.windows(2).any(|w| w[0] > w[1]) {
        let o = order(&xs, false);
        xs = o.iter().map(|&i| xs[i]).collect();
        ys = o.iter().map(|&i| ys[i]).collect();
    }
    // unique(x): after ordering, equal values are neighbours (the two zeros are equal)
    let mut ux: Vec<f64> = Vec::with_capacity(nx);
    let mut groups: Vec<(usize, usize)> = Vec::with_capacity(nx);
    let mut i = 0;
    while i < nx {
        let mut j = i + 1;
        while j < nx && xs[j] == xs[i] { j += 1; }
        ux.push(xs[i]);
        groups.push((i, j));
        i = j;
    }
    if ux.len() < nx {
        warnings.push("collapsing to unique 'x' values".to_string());
        ys = groups.iter().map(|&(a, b)| mean(&ys[a..b])).collect();
        xs = ux;
    }
    if xs.len() <= 1 { return Err("need at least two non-NA values to interpolate".to_string()); }
    // C_ApproxTest
    if xs.iter().zip(&ys).any(|(a, b)| a.is_nan() || b.is_nan()) { return Err("approx(): attempted to interpolate NA values".to_string()); }
    Ok(xout.iter().map(|&v| if v.is_nan() { v } else { approx1(v, &xs, &ys) }).collect())
}
