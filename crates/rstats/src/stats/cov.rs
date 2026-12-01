// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `var`, `sd`, `cov`, `cor` (Pearson). Follows R: src/library/stats/src/cov.c (`corcov`,
//! `cov_pairwise1/2`, `cov_complete1/2`, `cov_na_1/2`) and src/library/stats/R/cor.R, sd.R.
//! The sums are in `long double` (`F80`); where cov.c stores a mean or a standard deviation
//! as a double in between, so does this file.
use super::Warned;
use crate::linalg::Matrix;
use mr_base::f80::F80;
use mr_base::NA_REAL;

/// The `use` argument of `cov`, `cor` and `var`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Use { AllObs, CompleteObs, PairwiseCompleteObs, Everything, NaOrComplete }

const SD_ZERO: &str = "the standard deviation is zero";
fn ld(x: f64) -> F80 { F80::from_f64(x) }
/// CLAMP of cov.c on a long double.
fn clamp_ld(x: F80) -> F80 {
    if x.ge(ld(1.0)) { ld(1.0) } else if x.le(ld(-1.0)) { ld(-1.0) } else { x }
}
fn clamp(x: f64) -> f64 { if x >= 1.0 { 1.0 } else if x <= -1.0 { -1.0 } else { x } }

/// COV_PAIRWISE_BODY for one pair of columns.
fn pairwise(xx: &[f64], yy: &[f64], cor: bool, sd_0: &mut bool) -> f64 {
    let n = xx.len();
    let ok = |k: usize| !(xx[k].is_nan() || yy[k].is_nan());
    let (mut xmean, mut ymean) = (F80::ZERO, F80::ZERO);
    let mut nobs = 0usize;
    for k in 0..n {
        if ok(k) { nobs += 1; xmean = xmean.add(ld(xx[k])); ymean = ymean.add(ld(yy[k])); }
    }
    if nobs < 2 { return NA_REAL; }
    let (mut xsd, mut ysd, mut sum) = (F80::ZERO, F80::ZERO, F80::ZERO);
    xmean = xmean.div(ld(nobs as f64));
    ymean = ymean.div(ld(nobs as f64));
    let n1 = ld((nobs - 1) as f64);
    for k in 0..n {
        if ok(k) {
            let xm = ld(xx[k]).sub(xmean);
            let ym = ld(yy[k]).sub(ymean);
            sum = sum.add(xm.mul(ym));
            if cor { xsd = xsd.add(xm.mul(xm)); ysd = ysd.add(ym.mul(ym)); }
        }
    }
    if cor {
        if xsd.is_zero() || ysd.is_zero() {
            *sd_0 = true;
            return NA_REAL;
        }
        xsd = xsd.div(n1);
        ysd = ysd.div(n1);
        sum = sum.div(n1);
        sum = sum.div(xsd.sqrt().mul(ysd.sqrt()));
        sum = clamp_ld(sum);
    } else {
        sum = sum.div(n1);
    }
    sum.to_f64()
}

/// MEAN and MEAN_ of cov.c: the mean of the rows marked in `ind` (all rows when None), in
/// two passes, stored as a double.
fn col_mean(xx: &[f64], ind: Option<&[bool]>, nobs: usize) -> f64 {
    let used = |k: usize| ind.map(|i| i[k]).unwrap_or(true);
    let mut sum = F80::ZERO;
    for k in 0..xx.len() { if used(k) { sum = sum.add(ld(xx[k])); } }
    let mut tmp = sum.div(ld(nobs as f64));
    if tmp.to_f64().is_finite() {
        sum = F80::ZERO;
        for k in 0..xx.len() { if used(k) { sum = sum.add(ld(xx[k]).sub(tmp)); } }
        tmp = tmp.add(sum.div(ld(nobs as f64)));
    }
    tmp.to_f64()
}
/// The sum of products of deviations from the (double) means over the used rows.
fn cross(xx: &[f64], xxm: f64, yy: &[f64], yym: f64, ind: Option<&[bool]>) -> F80 {
    let used = |k: usize| ind.map(|i| i[k]).unwrap_or(true);
    let (xxm, yym) = (ld(xxm), ld(yym));
    let mut sum = F80::ZERO;
    for k in 0..xx.len() {
        if used(k) { sum = sum.add(ld(xx[k]).sub(xxm).mul(ld(yy[k]).sub(yym))); }
    }
    sum
}

/// cov_complete1 (ind given) and cov_na_1 (has_na given): one matrix.
fn cov_one(x: &Matrix, ind: Option<&[bool]>, has_na: Option<&[bool]>, cor: bool, sd_0: &mut bool) -> Matrix {
    let (n, ncx) = (x.nrow, x.ncol);
    let mut ans = Matrix::zeros(ncx, ncx);
    let nobs = ind.map(|i| i.iter().filter(|&&b| b).count()).unwrap_or(n);
    if nobs <= 1 {
        for v in ans.data.iter_mut() { *v = NA_REAL; }
        return ans;
    }
    let na = |i: usize| has_na.map(|h| h[i]).unwrap_or(false);
    let mut xm: Vec<f64> = (0..ncx).map(|i| if na(i) { NA_REAL } else { col_mean(x.col(i), ind, nobs) }).collect();
    let n1 = ld((nobs - 1) as f64);
    for i in 0..ncx {
        for j in 0..=i {
            let v = if na(i) || na(j) { NA_REAL } else { cross(x.col(i), xm[i], x.col(j), xm[j], ind).div(n1).to_f64() };
            ans.data[j + i * ncx] = v;
            ans.data[i + j * ncx] = v;
        }
    }
    if cor {
        for i in 0..ncx { if !na(i) { xm[i] = ans.data[i + i * ncx].sqrt(); } }
        for i in 0..ncx {
            if !na(i) {
                for j in 0..i {
                    let v = if xm[i] == 0.0 || xm[j] == 0.0 {
                        *sd_0 = true;
                        NA_REAL
                    } else if na(j) {
                        // NA / (sd * NA) in cov.c
                        NA_REAL
                    } else {
                        clamp(ans.data[i + j * ncx] / (xm[i] * xm[j]))
                    };
                    ans.data[j + i * ncx] = v;
                    ans.data[i + j * ncx] = v;
                }
            }
            ans.data[i + i * ncx] = 1.0;
        }
    }
    ans
}

/// cov_complete2 (ind given) and cov_na_2 (has_na given): two matrices.
fn cov_two(x: &Matrix, y: &Matrix, ind: Option<&[bool]>, has_na: Option<(&[bool], &[bool])>, cor: bool, sd_0: &mut bool) -> Matrix {
    let (n, ncx, ncy) = (x.nrow, x.ncol, y.ncol);
    let mut ans = Matrix::zeros(ncx, ncy);
    let nobs = ind.map(|i| i.iter().filter(|&&b| b).count()).unwrap_or(n);
    if nobs <= 1 {
        for v in ans.data.iter_mut() { *v = NA_REAL; }
        return ans;
    }
    let nax = |i: usize| has_na.map(|h| h.0[i]).unwrap_or(false);
    let nay = |j: usize| has_na.map(|h| h.1[j]).unwrap_or(false);
    let mut xm: Vec<f64> = (0..ncx).map(|i| if nax(i) { NA_REAL } else { col_mean(x.col(i), ind, nobs) }).collect();
    let mut ym: Vec<f64> = (0..ncy).map(|j| if nay(j) { NA_REAL } else { col_mean(y.col(j), ind, nobs) }).collect();
    let n1 = ld((nobs - 1) as f64);
    for i in 0..ncx {
        for j in 0..ncy {
            ans.data[i + j * ncx] = if nax(i) || nay(j) { NA_REAL } else { cross(x.col(i), xm[i], y.col(j), ym[j], ind).div(n1).to_f64() };
        }
    }
    if cor {
        // COV_SDEV: the standard deviations, rounded to double after the long double root
        for i in 0..ncx { if !nax(i) { xm[i] = cross(x.col(i), xm[i], x.col(i), xm[i], ind).div(n1).sqrt().to_f64(); } }
        for j in 0..ncy { if !nay(j) { ym[j] = cross(y.col(j), ym[j], y.col(j), ym[j], ind).div(n1).sqrt().to_f64(); } }
        for i in 0..ncx {
            if nax(i) { continue; }
            for j in 0..ncy {
                if nay(j) { continue; }
                if xm[i] == 0.0 || ym[j] == 0.0 {
                    *sd_0 = true;
                    ans.data[i + j * ncx] = NA_REAL;
                } else {
                    let v = ans.data[i + j * ncx] / (xm[i] * ym[j]);
                    ans.data[i + j * ncx] = clamp(v);
                }
            }
        }
    }
    ans
}

/// `corcov` of cov.c for the Pearson method: `cov(x, y, use)` or `cor(x, y, use)` of the
/// columns of matrices; `y` None is `var(x)`/`cor(x)`. Returns the matrix (ncol(x) x ncol(y))
/// with the warning of a zero standard deviation, or the message R stops with.
fn corcov(x: &Matrix, y: Option<&Matrix>, method: Use, cor: bool) -> Result<Warned<Matrix>, String> {
    let n = x.nrow;
    if let Some(y) = y { if y.nrow != n { return Err("incompatible dimensions".to_string()); } }
    let (na_fail, everything, empty_err, pair) = match method {
        Use::AllObs => (true, false, true, false),
        Use::CompleteObs => {
            if x.data.is_empty() { return Err("no complete element pairs".to_string()); }
            (false, false, true, false)
        }
        Use::PairwiseCompleteObs => (false, false, true, true),
        Use::Everything => (false, true, false, false),
        Use::NaOrComplete => (false, false, false, false),
    };
    if empty_err && x.data.is_empty() { return Err("'x' is empty".to_string()); }
    let mut sd_0 = false;
    let has_na = |m: &Matrix| -> Vec<bool> { (0..m.ncol).map(|j| m.col(j).iter().any(|v| v.is_nan())).collect() };
    let ans = if everything {
        match y {
            None => cov_one(x, None, Some(&has_na(x)), cor, &mut sd_0),
            Some(y) => cov_two(x, y, None, Some((&has_na(x), &has_na(y))), cor, &mut sd_0),
        }
    } else if !pair {
        // complete1/complete2: the rows without NA or NaN
        let mut ind = vec![true; n];
        for m in std::iter::once(x).chain(y) {
            for j in 0..m.ncol {
                for (i, v) in m.col(j).iter().enumerate() {
                    if v.is_nan() {
                        if na_fail { return Err("missing observations in cov/cor".to_string()); }
                        ind[i] = false;
                    }
                }
            }
        }
        let ans = match y {
            None => cov_one(x, Some(&ind), None, cor, &mut sd_0),
            Some(y) => cov_two(x, y, Some(&ind), None, cor, &mut sd_0),
        };
        if empty_err && !ind.iter().any(|&b| b) { return Err("no complete element pairs".to_string()); }
        ans
    } else {
        match y {
            None => {
                let ncx = x.ncol;
                let mut ans = Matrix::zeros(ncx, ncx);
                for i in 0..ncx {
                    for j in 0..=i {
                        let v = pairwise(x.col(i), x.col(j), cor, &mut sd_0);
                        ans.data[i + j * ncx] = v;
                        ans.data[j + i * ncx] = v;
                    }
                }
                ans
            }
            Some(y) => {
                let mut ans = Matrix::zeros(x.ncol, y.ncol);
                for i in 0..x.ncol {
                    for j in 0..y.ncol { ans.data[i + j * x.ncol] = pairwise(x.col(i), y.col(j), cor, &mut sd_0); }
                }
                ans
            }
        }
    };
    Ok(Warned { value: ans, warnings: if sd_0 { vec![SD_ZERO.to_string()] } else { Vec::new() } })
}

/// `cov(x, y, use = ...)` of matrices (`y` None: `cov(x)`, which is also `var(x)`).
pub fn cov_matrix(x: &Matrix, y: Option<&Matrix>, method: Use) -> Result<Matrix, String> {
    corcov(x, y, method, false).map(|w| w.value)
}
/// `cor(x, y, use = ...)` of matrices (`y` None: `cor(x)`), Pearson.
pub fn cor_matrix(x: &Matrix, y: Option<&Matrix>, method: Use) -> Result<Warned<Matrix>, String> {
    corcov(x, y, method, true)
}

/// `var(x)` and `var(x, na.rm = TRUE)` of a vector (NA for fewer than two values).
pub fn var(x: &[f64], na_rm: bool) -> f64 {
    let m = Matrix::col_vector(x);
    let method = if na_rm { Use::NaOrComplete } else { Use::Everything };
    corcov(&m, None, method, false).expect("var: these methods do not stop").value.data[0]
}
/// `sd(x)` and `sd(x, na.rm = TRUE)`.
pub fn sd(x: &[f64], na_rm: bool) -> f64 { var(x, na_rm).sqrt() }
/// `cov(x, y, use = ...)` of two vectors.
pub fn cov(x: &[f64], y: &[f64], method: Use) -> Result<f64, String> {
    if x.len() != y.len() { return Err("incompatible dimensions".to_string()); }
    corcov(&Matrix::col_vector(x), Some(&Matrix::col_vector(y)), method, false).map(|w| w.value.data[0])
}
/// `cor(x, y, use = ...)` of two vectors, with the warning of a zero standard deviation.
pub fn cor(x: &[f64], y: &[f64], method: Use) -> Result<Warned<f64>, String> {
    if x.len() != y.len() { return Err("incompatible dimensions".to_string()); }
    corcov(&Matrix::col_vector(x), Some(&Matrix::col_vector(y)), method, true).map(|w| Warned { value: w.value.data[0], warnings: w.warnings })
}
