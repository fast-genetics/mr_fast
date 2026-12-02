// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `lm` as `lm.fit` and `lm.wfit` compute it, `summary.lm` and `predict.lm`. Follows R:
//! src/appl/dqrdc2.f (LINPACK's Householder QR with R's limited column pivoting), dqrls.f,
//! dqrsl.f, dqrutl.f (`dqrqy`), src/library/stats/src/lm.c (`Cdqrls`),
//! src/library/stats/R/lm.R (`lm`, `lm.fit`, `lm.wfit`, `summary.lm`, `predict.lm`),
//! src/library/stats/R/models.R (what `na.omit` does to the model frame),
//! src/library/base/R/qr.R (`qr.default`, `qr.Q`, `qr.R`, `qr.qy`), and `chol2inv`
//! (`La_chol2inv` in src/modules/lapack/Lapack.c, LAPACK dpotri).
//! Only a vector response is ported. The p-values of the coefficient table are left to
//! the caller (2 * pt(|t|, df, lower = FALSE) with the t value and degrees of freedom
//! returned here).
use super::cov::var;
use super::summary::{mean, sum};
use super::Warned;
use crate::linalg::blas::{daxpy, dnrm2, dscal};
use crate::linalg::lapack::{dpotri_upper, DPOTRI_UNBLOCKED_MAX};
use crate::linalg::{matprod, Matrix};
use mr_base::NA_REAL;

/// dqrdc2: Householder QR of the n x p matrix x (leading dimension ldx), moving a column
/// whose norm has become negligible (below `tol` times its original norm) to the right end.
/// `jpvt` holds the column numbers (from 1) and is permuted with the columns. Returns the
/// rank k.
pub fn dqrdc2(x: &mut [f64], ldx: usize, n: usize, p: usize, tol: f64, qraux: &mut [f64], jpvt: &mut [usize]) -> usize {
    // work(p, 2)
    let mut work1 = vec![0.0f64; p];
    let mut work2 = vec![0.0f64; p];
    // compute the norms of the columns of x
    if n > 0 {
        for j in 0..p {
            qraux[j] = dnrm2(n, &x[j * ldx..]);
            work1[j] = qraux[j];
            work2[j] = qraux[j];
            if work2[j] == 0.0 { work2[j] = 1.0; }
        }
    }
    // perform the Householder reduction of x
    let lup = n.min(p);
    let mut k = p + 1;
    for l in 1..=lup {                      // l, k count from 1 as in the Fortran
        // cycle the columns from l to p left-to-right until one with non-negligible norm is
        // located. A column is considered to have become negligible if its norm has fallen
        // below tol times its original norm.
        while l < k && !(qraux[l - 1] >= work2[l - 1] * tol) {
            for i in 0..n {
                let t = x[i + (l - 1) * ldx];
                for j in l..p { x[i + (j - 1) * ldx] = x[i + j * ldx]; }
                x[i + (p - 1) * ldx] = t;
            }
            let i = jpvt[l - 1];
            let t = qraux[l - 1];
            let tt = work1[l - 1];
            let ttt = work2[l - 1];
            for j in l..p {
                jpvt[j - 1] = jpvt[j];
                qraux[j - 1] = qraux[j];
                work1[j - 1] = work1[j];
                work2[j - 1] = work2[j];
            }
            jpvt[p - 1] = i;
            qraux[p - 1] = t;
            work1[p - 1] = tt;
            work2[p - 1] = ttt;
            k -= 1;
        }
        if l == n { continue; }
        // compute the Householder transformation for column l
        let ll = (l - 1) + (l - 1) * ldx;
        let mut nrmxl = dnrm2(n - l + 1, &x[ll..]);
        if nrmxl == 0.0 { continue; }
        if x[ll] != 0.0 { nrmxl = nrmxl.abs().copysign(x[ll]); }
        dscal(n - l + 1, 1.0 / nrmxl, &mut x[ll..]);
        x[ll] += 1.0;
        // apply the transformation to the remaining columns, updating the norms
        for j in l + 1..=p {
            let lj = (l - 1) + (j - 1) * ldx;
            let (left, right) = x.split_at_mut(lj);
            let v = &left[ll..ll + n - l + 1];
            let col = &mut right[..n - l + 1];
            let mut d = 0.0f64;
            for i in 0..n - l + 1 { d += v[i] * col[i]; }
            let t = -d / v[0];
            daxpy(n - l + 1, t, v, col);
            if qraux[j - 1] == 0.0 { continue; }
            let r = col[0].abs() / qraux[j - 1];
            let mut tt = 1.0 - r * r;
            tt = tt.max(0.0);
            let t = tt;
            // modified 9/99 by doug bates: the norm is recomputed when it has lost six digits
            if t.abs() < 1e-6 {
                qraux[j - 1] = dnrm2(n - l, &col[1..]);
                work1[j - 1] = qraux[j - 1];
            } else {
                qraux[j - 1] *= t.sqrt();
            }
        }
        // save the transformation
        qraux[l - 1] = x[ll];
        x[ll] = -nrmxl;
    }
    (k - 1).min(n)
}

/// One Householder transformation of dqrsl applied to v(j..n): the vector is column j of x
/// from the diagonal down, with qraux(j) in place of the diagonal element.
#[inline]
fn house(x: &[f64], ldx: usize, n: usize, j: usize, qraux_j: f64, v: &mut [f64]) {
    let col = &x[j * ldx..j * ldx + n];
    let mut d = 0.0f64;
    d += qraux_j * v[j];
    for i in j + 1..n { d += col[i] * v[i]; }
    let t = -d / qraux_j;
    if t == 0.0 { return; }                  // daxpy returns at once
    v[j] += t * qraux_j;
    for i in j + 1..n { v[i] += t * col[i]; }
}

/// dqrsl with job 1110, as dqrls calls it: from the QR of dqrdc2 (rank k) and y, the
/// effects Q'y, the coefficients b (k of them) and the residuals. Returns info (the index
/// from 1 of a zero on the diagonal of R, else 0).
#[allow(clippy::too_many_arguments)]
fn dqrsl_1110(x: &[f64], ldx: usize, n: usize, k: usize, qraux: &[f64], y: &[f64], qty: &mut [f64], b: &mut [f64], rsd: &mut [f64]) -> usize {
    let mut info = 0;
    let ju = k.min(n - 1);
    // special action when n = 1
    if ju == 0 {
        qty[0] = y[0];
        if x[0] != 0.0 { b[0] = y[0] / x[0]; } else { info = 1; }
        rsd[0] = 0.0;
        return info;
    }
    // compute trans(q) y
    qty[..n].copy_from_slice(&y[..n]);
    for j in 0..ju {
        if qraux[j] != 0.0 { house(x, ldx, n, j, qraux[j], qty); }
    }
    // set up to compute b and rsd
    b[..k].copy_from_slice(&qty[..k]);
    if k < n { rsd[k..n].copy_from_slice(&qty[k..n]); }
    for v in rsd[..k].iter_mut() { *v = 0.0; }
    // compute b
    for j in (0..k).rev() {
        if x[j + j * ldx] == 0.0 { info = j + 1; break; }
        b[j] /= x[j + j * ldx];
        if j != 0 {
            let t = -b[j];
            daxpy(j, t, &x[j * ldx..], b);
        }
    }
    // compute rsd
    for j in (0..ju).rev() {
        if qraux[j] != 0.0 { house(x, ldx, n, j, qraux[j], rsd); }
    }
    info
}

/// dqrsl with job 10000, as dqrqy calls it: qy = Q y.
fn dqrsl_qy(x: &[f64], ldx: usize, n: usize, k: usize, qraux: &[f64], y: &[f64], qy: &mut [f64]) {
    let ju = k.min(n - 1);
    if ju == 0 { qy[0] = y[0]; return; }
    qy[..n].copy_from_slice(&y[..n]);
    for j in (0..ju).rev() {
        if qraux[j] != 0.0 { house(x, ldx, n, j, qraux[j], qy); }
    }
}

/// The QR decomposition as R keeps it in an `lm` object (class "qr").
#[derive(Clone, Debug, PartialEq)]
pub struct Qr {
    /// R in the upper triangle, the Householder vectors below it; the columns are in the
    /// order of `pivot`.
    pub qr: Matrix,
    pub qraux: Vec<f64>,
    /// The column of the design matrix (counted from 0) at each position.
    pub pivot: Vec<usize>,
    pub tol: f64,
    pub rank: usize,
}

/// `qr(x)` (LINPACK, the default) with tolerance `tol`.
pub fn qr_default(x: &Matrix, tol: f64) -> Qr {
    let (n, p) = (x.nrow, x.ncol);
    let mut qr = x.clone();
    let mut qraux = vec![0.0f64; p];
    let mut jpvt: Vec<usize> = (1..=p).collect();
    let rank = dqrdc2(&mut qr.data, n.max(1), n, p, tol, &mut qraux, &mut jpvt);
    Qr { qr, qraux, pivot: jpvt.iter().map(|&j| j - 1).collect(), tol, rank }
}

/// `qr.Q(qr)` (complete = FALSE): the first min(n, p) columns of Q.
pub fn qr_q(q: &Qr) -> Matrix {
    let n = q.qr.nrow;
    let nc = n.min(q.qr.ncol);
    let mut out = Matrix::zeros(n, nc);
    if n == 0 { return out; }
    let mut e = vec![0.0f64; n];
    for j in 0..nc {
        for v in e.iter_mut() { *v = 0.0; }
        e[j] = 1.0;
        dqrsl_qy(&q.qr.data, n, n, q.rank, &q.qraux, &e, out.col_mut(j));
    }
    out
}

/// What `lm` returns, as far as it is computed from numbers.
#[derive(Clone, Debug, PartialEq)]
pub struct Lm {
    /// One per column of the design matrix, NA for an aliased one.
    pub coefficients: Vec<f64>,
    pub residuals: Vec<f64>,
    pub fitted_values: Vec<f64>,
    /// Q'y (of the weighted problem when there are weights); absent in the degenerate
    /// returns of `lm.fit` and `lm.wfit` (no column, or all weights zero).
    pub effects: Option<Vec<f64>>,
    /// The weights as given (after `na.omit`), zeros included.
    pub weights: Option<Vec<f64>>,
    pub rank: usize,
    pub df_residual: usize,
    pub qr: Option<Qr>,
    /// Whether the model has an intercept (the first column of the design matrix); set by
    /// `lm`, false after `lm_fit` and `lm_wfit`.
    pub intercept: bool,
    /// The rows (counted from 0) that `na.omit` dropped; empty after `lm_fit` and `lm_wfit`.
    pub na_action: Vec<usize>,
}

/// Cdqrls: the checks and dqrls for one response.
struct Dqrls { qr: Matrix, coefficients: Vec<f64>, residuals: Vec<f64>, effects: Vec<f64>, rank: usize, pivot: Vec<usize>, qraux: Vec<f64>, pivoted: bool }
fn cdqrls(x: &Matrix, y: &[f64], tol: f64) -> Result<Dqrls, String> {
    let (n, p) = (x.nrow, x.ncol);
    if x.data.iter().any(|v| !v.is_finite()) { return Err("NA/NaN/Inf in 'x'".to_string()); }
    if y.iter().any(|v| !v.is_finite()) { return Err("NA/NaN/Inf in 'y'".to_string()); }
    let mut qr = x.clone();
    let mut b = vec![0.0f64; p];
    let mut rsd = y.to_vec();
    let mut qty = y.to_vec();
    let mut qraux = vec![0.0f64; p];
    let mut jpvt: Vec<usize> = (1..=p).collect();
    // dqrls: reduce x, then solve the truncated least squares problem
    let k = dqrdc2(&mut qr.data, n, n, p, tol, &mut qraux, &mut jpvt);
    if k > 0 {
        dqrsl_1110(&qr.data, n, n, k, &qraux, y, &mut qty, &mut b, &mut rsd);
    } else {
        rsd.copy_from_slice(y);
    }
    // set the unused components of b to zero
    for v in b[k..].iter_mut() { *v = 0.0; }
    let pivoted = jpvt.iter().enumerate().any(|(i, &j)| j != i + 1);
    Ok(Dqrls { qr, coefficients: b, residuals: rsd, effects: qty, rank: k, pivot: jpvt.iter().map(|&j| j - 1).collect(), qraux, pivoted })
}
/// The coefficients as `lm.fit` returns them: NA beyond the rank, then put back into the
/// order of the columns of x.
fn unpivot(z: &Dqrls) -> Vec<f64> {
    let p = z.coefficients.len();
    let mut coef = z.coefficients.clone();
    for v in coef[z.rank..].iter_mut() { *v = NA_REAL; }
    if z.pivoted {
        let old = coef.clone();
        for i in 0..p { coef[z.pivot[i]] = old[i]; }
    }
    coef
}

/// `lm.fit(x, y)` with the default tolerance 1e-7: least squares of y on the columns of the
/// design matrix x.
pub fn lm_fit(x: &Matrix, y: &[f64]) -> Result<Lm, String> { lm_fit_tol(x, y, 1e-7) }
pub fn lm_fit_tol(x: &Matrix, y: &[f64], tol: f64) -> Result<Lm, String> {
    let (n, p) = (x.nrow, x.ncol);
    if n == 0 { return Err("0 (non-NA) cases".to_string()); }
    if p == 0 {
        // the null model
        return Ok(Lm { coefficients: Vec::new(), residuals: y.to_vec(), fitted_values: y.iter().map(|&v| 0.0 * v).collect(),
                       effects: None, weights: None, rank: 0, df_residual: y.len(), qr: None, intercept: false, na_action: Vec::new() });
    }
    if y.len() != n { return Err("incompatible dimensions".to_string()); }
    let z = cdqrls(x, y, tol)?;
    let coefficients = unpivot(&z);
    let fitted_values: Vec<f64> = (0..n).map(|i| y[i] - z.residuals[i]).collect();
    Ok(Lm { coefficients, residuals: z.residuals, fitted_values, effects: Some(z.effects), weights: None, rank: z.rank, df_residual: n - z.rank,
            qr: Some(Qr { qr: z.qr, qraux: z.qraux, pivot: z.pivot, tol, rank: z.rank }), intercept: false, na_action: Vec::new() })
}

/// `lm.wfit(x, y, w)` with the default tolerance 1e-7: weighted least squares. Rows of
/// weight zero do not enter the fit and get the residual of their prediction.
pub fn lm_wfit(x: &Matrix, y: &[f64], w: &[f64]) -> Result<Lm, String> { lm_wfit_tol(x, y, w, 1e-7) }
pub fn lm_wfit_tol(x: &Matrix, y: &[f64], w: &[f64], tol: f64) -> Result<Lm, String> {
    let n_all = x.nrow;
    if n_all == 0 { return Err("0 (non-NA) cases".to_string()); }
    if y.len() != n_all || w.len() != n_all { return Err("incompatible dimensions".to_string()); }
    if w.iter().any(|&v| v < 0.0 || v.is_nan()) { return Err("missing or negative weights not allowed".to_string()); }
    let p = x.ncol;
    let zero_weights = w.iter().any(|&v| v == 0.0);
    let ok: Vec<usize> = (0..n_all).filter(|&i| w[i] != 0.0).collect();
    let nok: Vec<usize> = (0..n_all).filter(|&i| w[i] == 0.0).collect();
    let rows = |idx: &[usize]| -> Matrix {
        let mut m = Matrix::zeros(idx.len(), p);
        for j in 0..p { for (r, &i) in idx.iter().enumerate() { m.data[r + j * idx.len()] = x.data[i + j * n_all]; } }
        m
    };
    let (xk, yk, wk): (Matrix, Vec<f64>, Vec<f64>) = if zero_weights {
        (rows(&ok), ok.iter().map(|&i| y[i]).collect(), ok.iter().map(|&i| w[i]).collect())
    } else { (x.clone(), y.to_vec(), w.to_vec()) };
    let n = xk.nrow;
    if p == 0 {
        // the null model: what is returned is of the rows of non-zero weight only
        return Ok(Lm { coefficients: Vec::new(), fitted_values: yk.iter().map(|&v| 0.0 * v).collect(), residuals: yk.clone(),
                       effects: None, weights: Some(wk), rank: 0, df_residual: yk.len(), qr: None, intercept: false, na_action: Vec::new() });
    }
    if n == 0 {
        // all cases have weight zero
        return Ok(Lm { coefficients: vec![NA_REAL; p], residuals: yk.clone(), fitted_values: yk.iter().map(|&v| 0.0 * v).collect(),
                       effects: None, weights: Some(wk), rank: 0, df_residual: 0, qr: None, intercept: false, na_action: Vec::new() });
    }
    let wts: Vec<f64> = wk.iter().map(|v| v.sqrt()).collect();
    let mut xw = xk.clone();
    for j in 0..p { for i in 0..n { xw.data[i + j * n] = xk.data[i + j * n] * wts[i]; } }
    let yw: Vec<f64> = (0..n).map(|i| yk[i] * wts[i]).collect();
    let z = cdqrls(&xw, &yw, tol)?;
    let coefficients = unpivot(&z);
    let res_k: Vec<f64> = (0..n).map(|i| z.residuals[i] / wts[i]).collect();
    let fit_k: Vec<f64> = (0..n).map(|i| yk[i] - res_k[i]).collect();
    let (residuals, fitted_values) = if zero_weights {
        let coef0: Vec<f64> = coefficients.iter().map(|&c| if c.is_nan() { 0.0 } else { c }).collect();
        let f0 = matprod(&rows(&nok), &Matrix::col_vector(&coef0)).expect("conformable");
        let mut r = y.to_vec();
        let mut f = y.to_vec();
        for (a, &i) in ok.iter().enumerate() { r[i] = res_k[a]; f[i] = fit_k[a]; }
        for (a, &i) in nok.iter().enumerate() { r[i] = y[i] - f0.data[a]; f[i] = f0.data[a]; }
        (r, f)
    } else { (res_k, fit_k) };
    Ok(Lm { coefficients, residuals, fitted_values, effects: Some(z.effects), weights: Some(w.to_vec()), rank: z.rank, df_residual: n - z.rank,
            qr: Some(Qr { qr: z.qr, qraux: z.qraux, pivot: z.pivot, tol, rank: z.rank }), intercept: false, na_action: Vec::new() })
}

/// `lm(y ~ x)`, `lm(y ~ 0 + x)` and their weighted forms, for regressors given as the
/// columns of a matrix: rows with NA or NaN in the response, a regressor or the weight are
/// dropped (`na.omit`, the default `na.action`), the intercept column is put first, and
/// `lm.fit` or `lm.wfit` is run.
pub fn lm(x: &Matrix, y: &[f64], weights: Option<&[f64]>, intercept: bool) -> Result<Lm, String> {
    let n = y.len();
    // model.frame.default names the variable; the caller knows the names of its variables
    if x.nrow != n { return Err("variable lengths differ (found for 'x')".to_string()); }
    if weights.map(|w| w.len() != n).unwrap_or(false) { return Err("variable lengths differ (found for '(weights)')".to_string()); }
    let keep: Vec<usize> = (0..n).filter(|&i| {
        !y[i].is_nan() && (0..x.ncol).all(|j| !x.data[i + j * n].is_nan()) && weights.map(|w| !w[i].is_nan()).unwrap_or(true)
    }).collect();
    let na_action: Vec<usize> = (0..n).filter(|i| !keep.contains(i)).collect();
    let nk = keep.len();
    let pc = x.ncol + intercept as usize;
    let mut design = Matrix::zeros(nk, pc);
    if intercept { for v in design.col_mut(0).iter_mut() { *v = 1.0; } }
    for j in 0..x.ncol {
        let c = j + intercept as usize;
        for (r, &i) in keep.iter().enumerate() { design.data[r + c * nk] = x.data[i + j * n]; }
    }
    let yk: Vec<f64> = keep.iter().map(|&i| y[i]).collect();
    let mut fit = match weights {
        None => lm_fit(&design, &yk)?,
        Some(w) => { let wk: Vec<f64> = keep.iter().map(|&i| w[i]).collect(); lm_wfit(&design, &yk, &wk)? }
    };
    fit.intercept = intercept;
    fit.na_action = na_action;
    Ok(fit)
}

/// [`lm`] with the same result, bit for bit, for many regressions on many rows: the rows
/// that are dropped are listed in one pass over the rows, where `lm` looks for every row
/// among the rows that are kept. Everything else is the code of `lm`.
pub fn lm_one_pass(x: &Matrix, y: &[f64], weights: Option<&[f64]>, intercept: bool) -> Result<Lm, String> {
    let n = y.len();
    if x.nrow != n { return Err("variable lengths differ (found for 'x')".to_string()); }
    if weights.map(|w| w.len() != n).unwrap_or(false) { return Err("variable lengths differ (found for '(weights)')".to_string()); }
    let complete = |i: usize| !y[i].is_nan() && (0..x.ncol).all(|j| !x.data[i + j * n].is_nan()) && weights.map(|w| !w[i].is_nan()).unwrap_or(true);
    let mut keep: Vec<usize> = Vec::with_capacity(n);
    let mut na_action: Vec<usize> = Vec::new();
    for i in 0..n { if complete(i) { keep.push(i); } else { na_action.push(i); } }
    let nk = keep.len();
    let pc = x.ncol + intercept as usize;
    let mut design = Matrix::zeros(nk, pc);
    if intercept { for v in design.col_mut(0).iter_mut() { *v = 1.0; } }
    for j in 0..x.ncol {
        let c = j + intercept as usize;
        for (r, &i) in keep.iter().enumerate() { design.data[r + c * nk] = x.data[i + j * n]; }
    }
    let yk: Vec<f64> = keep.iter().map(|&i| y[i]).collect();
    let mut fit = match weights {
        None => lm_fit(&design, &yk)?,
        Some(w) => { let wk: Vec<f64> = keep.iter().map(|&i| w[i]).collect(); lm_wfit(&design, &yk, &wk)? }
    };
    fit.intercept = intercept;
    fit.na_action = na_action;
    Ok(fit)
}

/// What `summary.lm` returns, without the p-values.
#[derive(Clone, Debug, PartialEq)]
pub struct SummaryLm {
    /// The residuals, multiplied by the square roots of the weights when there are weights.
    pub residuals: Vec<f64>,
    /// One row per estimated (not aliased) coefficient, in the order of the pivoting: the
    /// columns are Estimate, Std. Error and t value. The fourth column of R, Pr(>|t|), is
    /// 2 * pt(|t value|, df[1], lower.tail = FALSE).
    pub coefficients: Matrix,
    /// The column of the design matrix (counted from 0) of each row of `coefficients`.
    pub coef_index: Vec<usize>,
    pub aliased: Vec<bool>,
    pub sigma: f64,
    /// (rank, residual degrees of freedom, number of columns of the design matrix).
    pub df: [usize; 3],
    pub r_squared: f64,
    pub adj_r_squared: f64,
    /// (value, numdf, dendf); absent when the model has nothing besides the intercept.
    pub fstatistic: Option<[f64; 3]>,
    pub cov_unscaled: Matrix,
    pub weights: Option<Vec<f64>>,
}

/// `summary(lm)`, with its warning of an essentially perfect fit.
pub fn summary_lm(z: &Lm) -> Result<Warned<SummaryLm>, String> {
    let p = z.rank;
    let rdf = z.df_residual as f64;
    let aliased: Vec<bool> = z.coefficients.iter().map(|c| c.is_nan()).collect();
    if p == 0 {
        let n = z.residuals.len();
        let (rss, r) = match &z.weights {
            None => (sum(&z.residuals.iter().map(|&r| r * r).collect::<Vec<_>>(), false), z.residuals.clone()),
            Some(w) => (sum(&(0..n).map(|i| w[i] * (z.residuals[i] * z.residuals[i])).collect::<Vec<_>>(), false),
                        (0..n).map(|i| w[i].sqrt() * z.residuals[i]).collect()),
        };
        let resvar = rss / rdf;
        return Ok(Warned::quiet(SummaryLm {
            residuals: r, coefficients: Matrix::zeros(0, 3), coef_index: Vec::new(), df: [0, n, aliased.len()], aliased,
            sigma: resvar.sqrt(), r_squared: 0.0, adj_r_squared: 0.0, fstatistic: None, cov_unscaled: Matrix::zeros(0, 0), weights: z.weights.clone(),
        }));
    }
    let qr = z.qr.as_ref().expect("an lm of positive rank has its QR");
    let n = qr.qr.nrow;
    let mut warnings = Vec::new();
    let nr = z.residuals.len();
    let f = &z.fitted_values;
    let (mss, rss, r): (f64, f64, Vec<f64>) = match &z.weights {
        None => {
            let mss = if z.intercept {
                let m = mean(f);
                sum(&f.iter().map(|&v| { let d = v - m; d * d }).collect::<Vec<_>>(), false)
            } else {
                sum(&f.iter().map(|&v| v * v).collect::<Vec<_>>(), false)
            };
            (mss, sum(&z.residuals.iter().map(|&r| r * r).collect::<Vec<_>>(), false), z.residuals.clone())
        }
        Some(w) => {
            let mss = if z.intercept {
                let sw = sum(w, false);
                let m = sum(&(0..nr).map(|i| w[i] * f[i] / sw).collect::<Vec<_>>(), false);
                sum(&(0..nr).map(|i| { let d = f[i] - m; w[i] * (d * d) }).collect::<Vec<_>>(), false)
            } else {
                sum(&(0..nr).map(|i| w[i] * (f[i] * f[i])).collect::<Vec<_>>(), false)
            };
            (mss, sum(&(0..nr).map(|i| w[i] * (z.residuals[i] * z.residuals[i])).collect::<Vec<_>>(), false),
             (0..nr).map(|i| w[i].sqrt() * z.residuals[i]).collect())
        }
    };
    let resvar = rss / rdf;
    if resvar.is_finite() {
        let mf = mean(f);
        if resvar < (mf * mf + var(f, false)) * 1e-30 {
            warnings.push("essentially perfect fit: summary may be unreliable".to_string());
        }
    }
    // R <- chol2inv(Qr$qr[p1, p1])
    if p > DPOTRI_UNBLOCKED_MAX {
        return Err(format!("summary.lm with more than {DPOTRI_UNBLOCKED_MAX} estimated coefficients is not ported (LAPACK's blocked dpotri)"));
    }
    let mut rinv = Matrix::zeros(p, p);
    for j in 0..p { for i in 0..=j { rinv.data[i + j * p] = qr.qr.data[i + j * n]; } }
    let info = dpotri_upper(p, &mut rinv.data, p);
    if info != 0 { return Err(format!("element ({info}, {info}) is zero, so the inverse cannot be computed")); }
    for j in 0..p { for i in j + 1..p { rinv.data[i + j * p] = rinv.data[j + i * p]; } }
    let mut coefficients = Matrix::zeros(p, 3);
    let coef_index: Vec<usize> = qr.pivot[..p].to_vec();
    for i in 0..p {
        let se = (rinv.data[i + i * p] * resvar).sqrt();
        let est = z.coefficients[coef_index[i]];
        coefficients.data[i] = est;
        coefficients.data[i + p] = se;
        coefficients.data[i + 2 * p] = est / se;
    }
    let df_int = z.intercept as usize;
    let (r_squared, adj_r_squared, fstatistic) = if p != df_int {
        let r2 = mss / (mss + rss);
        let adj = 1.0 - (1.0 - r2) * ((n - df_int) as f64 / rdf);
        (r2, adj, Some([(mss / (p - df_int) as f64) / resvar, (p - df_int) as f64, rdf]))
    } else { (0.0, 0.0, None) };
    Ok(Warned { value: SummaryLm {
        residuals: r, coefficients, coef_index, aliased, sigma: resvar.sqrt(), df: [p, z.df_residual, qr.qr.ncol],
        r_squared, adj_r_squared, fstatistic, cov_unscaled: rinv, weights: z.weights.clone(),
    }, warnings })
}

/// What `predict(lm, newdata)` returns.
#[derive(Clone, Debug, PartialEq)]
pub struct Predict {
    pub fit: Vec<f64>,
    /// The attribute "non-estim" of a rank-deficient fit: the rows (counted from 0) whose
    /// prediction is doubtful. Empty when R sets no attribute.
    pub non_estim: Vec<usize>,
}

/// `predict(lm, newdata)` with the defaults (`rankdeficient = "warnif"`): `newx` holds the
/// regressors of the new rows, without the intercept column, which is added when the model
/// has one. A rank-deficient fit warns when a row is not estimable.
pub fn predict_lm(z: &Lm, newx: &Matrix) -> Result<Warned<Predict>, String> {
    let nr = newx.nrow;
    let pc = newx.ncol + z.intercept as usize;
    if pc != z.coefficients.len() { return Err("the new data have another number of regressors than the model".to_string()); }
    let mut x = Matrix::zeros(nr, pc);
    if z.intercept { for v in x.col_mut(0).iter_mut() { *v = 1.0; } }
    x.data[(z.intercept as usize) * nr..].copy_from_slice(&newx.data);
    let p = z.rank;
    let mut warnings = Vec::new();
    let mut nonest: Vec<usize> = Vec::new();
    let cols = |idx: &[usize]| -> Matrix {
        let mut m = Matrix::zeros(nr, idx.len());
        for (c, &j) in idx.iter().enumerate() { m.col_mut(c).copy_from_slice(x.col(j)); }
        m
    };
    let norm2 = |v: &[f64]| sum(&v.iter().map(|&a| a * a).collect::<Vec<_>>(), false).sqrt();
    if p < pc {
        let tol = 1e-6;
        let Some(qrx) = z.qr.as_ref() else {
            return Err("lm object does not have a proper 'qr' component.\n Rank zero or should not have used lm(.., qr=FALSE).".to_string());
        };
        // tR <- t(qr.R(qrX)), padded with zero columns to a square of order pp = ncol(X)
        let nq = qrx.qr.nrow;
        let m = nq.min(pc);
        let pp = pc;
        let mut tr = Matrix::zeros(pp, pp);
        for i in 0..m { for j in i..pc { tr.data[j + i * pp] = qrx.qr.data[i + j * nq]; } }
        // pad the diagonal with ones
        for i in p..pp { tr.data[i + i * pp] = 1.0; }
        // the null basis is the last pp - p columns of Q in the QR decomposition of tR
        let q = qr_q(&qr_default(&tr, 1e-7));
        let nbasis = Matrix::new(pp, pp - p, q.data[p * pp..].to_vec());
        // rows are in pivot order; all columns of X are used
        let xb = matprod(&cols(&qrx.pivot), &nbasis)?;
        for i in 0..nr {
            let (xbn, xn) = (norm2(&xb.row(i)), norm2(&x.row(i)));
            if tol * xn <= xbn { nonest.push(i); }
        }
        if !nonest.is_empty() {
            warnings.push("prediction from rank-deficient fit; attr(*, \"non-estim\") has doubtful cases".to_string());
        }
    }
    let piv: Vec<usize> = z.qr.as_ref().map(|q| q.pivot[..p].to_vec()).unwrap_or_default();
    let beta: Vec<f64> = piv.iter().map(|&j| z.coefficients[j]).collect();
    let fit = matprod(&cols(&piv), &Matrix::col_vector(&beta))?.data;
    Ok(Warned { value: Predict { fit, non_estim: nonest }, warnings })
}
