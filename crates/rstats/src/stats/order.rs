// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `order`, `sort`, the partial sort behind `median` and `quantile`, `median`, `mad`,
//! `quantile` (type 7) and `IQR`. Follows R: src/library/base/R/sort.R (`order`,
//! `sort.default`, `sort.int`), src/main/radixsort.c (the default method for numbers: a
//! stable sort in which the two zeros are equal and NA and NaN are equal and last),
//! src/main/sort.c (`rPsort2`, `Psort0`, `rcmp`), src/library/stats/R/median.R, mad.R,
//! quantile.R.
use super::summary::mean;
use mr_base::NA_REAL;
use std::cmp::Ordering;

/// `order(x)` and `order(x, decreasing = TRUE)` with the default `na.last = TRUE`: the
/// permutation, counted from 0, that sorts `x`. Ties keep their order (also when
/// decreasing); NA and NaN come last in their order.
pub fn order(x: &[f64], decreasing: bool) -> Vec<usize> {
    let mut idx: Vec<usize> = (0..x.len()).collect();
    idx.sort_by(|&a, &b| {
        let (xa, xb) = (x[a], x[b]);
        match (xa.is_nan(), xb.is_nan()) {
            (true, true) => Ordering::Equal,
            (true, false) => Ordering::Greater,
            (false, true) => Ordering::Less,
            _ => {
                let o = xa.partial_cmp(&xb).unwrap();
                if decreasing { o.reverse() } else { o }
            }
        }
    });
    idx
}

/// `sort(x)` and `sort(x, decreasing = TRUE)`: NA and NaN are removed (`na.last = NA`).
pub fn sort(x: &[f64], decreasing: bool) -> Vec<f64> {
    order(x, decreasing).into_iter().map(|i| x[i]).filter(|v| !v.is_nan()).collect()
}

/// rcmp of sort.c with nalast = TRUE.
fn rcmp(x: f64, y: f64) -> i32 {
    let (nax, nay) = (x.is_nan(), y.is_nan());
    if nax && nay { return 0; }
    if nax { return 1; }
    if nay { return -1; }
    if x < y { return -1; }
    if x > y { return 1; }
    0
}

/// rPsort2: partial quicksort of x[lo..=hi] so that x[k] is the element a full sort would
/// put there, smaller ones before it and larger ones after it.
fn rpsort2(x: &mut [f64], lo: isize, hi: isize, k: isize) {
    let (mut l, mut r) = (lo, hi);
    while l < r {
        let v = x[k as usize];
        let (mut i, mut j) = (l, r);
        while i <= j {
            while rcmp(x[i as usize], v) < 0 { i += 1; }
            while rcmp(v, x[j as usize]) < 0 { j -= 1; }
            if i <= j { x.swap(i as usize, j as usize); i += 1; j -= 1; }
        }
        if j < k { l = i; }
        if k < i { r = j; }
    }
}

/// Psort0: partial sort for several (sorted, 1-based) indices, the one nearest the middle first.
fn psort0(x: &mut [f64], lo: isize, hi: isize, ind: &[isize]) {
    if ind.is_empty() || hi - lo < 1 { return; }
    if ind.len() <= 1 {
        rpsort2(x, lo, hi, ind[0] - 1);
    } else {
        let mut this = 0;
        let mid = (lo + hi) / 2;
        for (i, &v) in ind.iter().enumerate() { if v - 1 <= mid { this = i; } }
        let z = ind[this] - 1;
        rpsort2(x, lo, hi, z);
        psort0(x, lo, z - 1, &ind[..this]);
        psort0(x, z + 1, hi, &ind[this + 1..]);
    }
}

/// R_qsort (qsort-body.c): Singleton's quicksort (CACM algorithm 347) of a vector without
/// NA, increasing. It is not stable, so the order it leaves the two zeros in is its own.
fn r_qsort(x: &mut [f64]) {
    let n = x.len();
    if n < 2 { return; }
    // 1-based, as the C code after `--v`
    let mut v = Vec::with_capacity(n + 1);
    v.push(0.0);
    v.extend_from_slice(x);
    let (mut il, mut iu) = ([0usize; 40], [0usize; 40]);
    let mut r = 0.375f64;
    let (mut i, mut j) = (1usize, n);
    let ii = i;
    let mut m = 1usize;
    let (mut k, mut l);
    #[derive(PartialEq)]
    enum At { L10, L20, L80, Check, L100 }
    let mut at = At::L10;
    loop {
        match at {
            At::L10 => {
                if i < j {
                    if r < 0.5898437 { r += 0.0390625; } else { r -= 0.21875; }
                    at = At::L20;
                } else {
                    at = At::L80;
                }
            }
            At::L20 => {
                k = i;
                let ij = i + ((j - i) as f64 * r) as usize;
                let mut vt = v[ij];
                if v[i] > vt { v[ij] = v[i]; v[i] = vt; vt = v[ij]; }
                l = j;
                if v[j] < vt {
                    v[ij] = v[j]; v[j] = vt; vt = v[ij];
                    if v[i] > vt { v[ij] = v[i]; v[i] = vt; vt = v[ij]; }
                }
                loop {
                    loop { l -= 1; if !(v[l] > vt) { break; } }
                    let vtt = v[l];
                    loop { k += 1; if !(v[k] < vt) { break; } }
                    if k > l { break; }
                    v[l] = v[k];
                    v[k] = vtt;
                }
                m += 1;
                if l - i <= j - k {
                    il[m] = k; iu[m] = j; j = l;
                } else {
                    il[m] = i; iu[m] = l; i = k;
                }
                at = At::Check;
            }
            At::L80 => {
                if m == 1 { break; }
                i = il[m];
                j = iu[m];
                m -= 1;
                at = At::Check;
            }
            At::Check => {
                // the indices are unsigned in C
                if j.wrapping_sub(i) > 10 { at = At::L20; continue; }
                if i == ii { at = At::L10; continue; }
                i -= 1;
                at = At::L100;
            }
            At::L100 => {
                // insertion sort of a short segment that is not the first one
                let vt;
                loop {
                    i += 1;
                    if i == j { break; }
                    if !(v[i] <= v[i + 1]) { break; }
                }
                if i == j { at = At::L80; continue; }
                vt = v[i + 1];
                k = i;
                loop {
                    v[k + 1] = v[k];
                    k -= 1;
                    if !(vt < v[k]) { break; }
                }
                v[k + 1] = vt;
            }
        }
    }
    x.copy_from_slice(&v[1..]);
}

/// `sort(x, partial = ind)` for a vector without NA: `ind` are 1-based positions. With at
/// most ten positions R sorts partially around them (the one nearest the middle first);
/// with more it sorts completely with its quicksort.
pub fn sort_partial(x: &[f64], ind: &[usize]) -> Vec<f64> {
    let mut y = x.to_vec();
    if ind.len() <= 10 {
        let mut p: Vec<isize> = ind.iter().map(|&i| i as isize).collect();
        p.sort();
        let hi = y.len() as isize - 1;
        psort0(&mut y, 0, hi, &p);
    } else {
        r_qsort(&mut y);
    }
    y
}

/// `median(x)` and `median(x, na.rm = TRUE)`: NA when a value is missing and `na_rm` is
/// false, or when nothing is left.
pub fn median(x: &[f64], na_rm: bool) -> f64 {
    let kept: Vec<f64>;
    let x = if na_rm { kept = x.iter().copied().filter(|v| !v.is_nan()).collect(); &kept[..] }
            else if x.iter().any(|v| v.is_nan()) { return NA_REAL; } else { x };
    let n = x.len();
    if n == 0 { return NA_REAL; }
    let half = (n + 1) / 2;
    if n % 2 == 1 {
        sort_partial(x, &[half])[half - 1]
    } else {
        let y = sort_partial(x, &[half, half + 1]);
        mean(&y[half - 1..=half])
    }
}

/// `mad(x)` and `mad(x, na.rm = TRUE)` with the default centre (the median) and constant
/// 1.4826.
pub fn mad(x: &[f64], na_rm: bool) -> f64 {
    // the default `center = median(x)` is evaluated after NA were removed from x
    let kept: Vec<f64>;
    let x = if na_rm { kept = x.iter().copied().filter(|v| !v.is_nan()).collect(); &kept[..] } else { x };
    let center = median(x, false);
    let dev: Vec<f64> = x.iter().map(|&v| (v - center).abs()).collect();
    1.4826 * median(&dev, false)
}

/// `quantile(x, probs, type = 7, names = FALSE)` with `na.rm`. `probs` must be numbers in
/// [0, 1] (within R's fuzz of 100 eps); an NA among them gives NA.
pub fn quantile7(x: &[f64], probs: &[f64], na_rm: bool) -> Result<Vec<f64>, String> {
    let kept: Vec<f64>;
    let x = if na_rm { kept = x.iter().copied().filter(|v| !v.is_nan()).collect(); &kept[..] }
            else if x.iter().any(|v| v.is_nan()) { return Err("missing values and NaN's not allowed if 'na.rm' is FALSE".to_string()); } else { x };
    let eps = 100.0 * f64::EPSILON;
    if probs.iter().any(|&p| !p.is_nan() && (p < -eps || p > 1.0 + eps)) { return Err("'probs' outside [0,1]".to_string()); }
    let n = x.len();
    // pmax(0, pmin(1, probs)): NA stays NA
    let probs: Vec<f64> = probs.iter().map(|&p| if p.is_nan() { p } else { p.min(1.0).max(0.0) }).collect();
    let index: Vec<f64> = probs.iter().map(|&p| 1.0 + (n.max(1) - 1) as f64 * p).collect();
    let lo: Vec<f64> = index.iter().map(|v| v.floor()).collect();
    let hi: Vec<f64> = index.iter().map(|v| v.ceil()).collect();
    if n == 0 { return Ok(vec![NA_REAL; probs.len()]); }
    // unique(c(lo, hi)[p.ok])
    let mut part: Vec<usize> = Vec::new();
    for v in lo.iter().chain(hi.iter()) {
        if !v.is_nan() { let k = *v as usize; if !part.contains(&k) { part.push(k); } }
    }
    let xs = sort_partial(x, &part);
    Ok((0..probs.len()).map(|i| {
        if probs[i].is_nan() { return NA_REAL; }
        let qs = xs[lo[i] as usize - 1];
        let xh = xs[hi[i] as usize - 1];
        if index[i] > lo[i] && xh != qs {
            let h = index[i] - lo[i];
            (1.0 - h) * qs + h * xh
        } else {
            qs
        }
    }).collect())
}

/// `IQR(x)` (type 7): the difference of the quartiles.
pub fn iqr(x: &[f64], na_rm: bool) -> Result<f64, String> {
    let q = quantile7(x, &[0.25, 0.75], na_rm)?;
    Ok(q[1] - q[0])
}
