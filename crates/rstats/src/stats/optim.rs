// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `optim` with the method "Nelder-Mead" (the default) and `hessian = TRUE`. Follows R:
//! src/appl/optim.c (`nmmin`), src/library/stats/src/optim.c (`optim`, `fminfn`, `fmingr`
//! with numerical derivatives, `optimhess`), src/library/stats/R/optim.R. The objective is a
//! closure over the parameters; what it computes must itself be computed as R computes it
//! (for example, R's `sum` accumulates in long double: `stats::sum`).
use super::Warned;
use crate::linalg::Matrix;

/// The entries of `control` that the method uses, with R's defaults.
#[derive(Clone, Debug, PartialEq)]
pub struct OptimControl {
    pub fnscale: f64,
    pub parscale: Vec<f64>,
    pub ndeps: Vec<f64>,
    pub maxit: i32,
    pub abstol: f64,
    pub reltol: f64,
    pub alpha: f64,
    pub beta: f64,
    pub gamma: f64,
    pub warn_1d_nelder_mead: bool,
}
impl OptimControl {
    /// The defaults of `optim` for `npar` parameters and the method "Nelder-Mead".
    pub fn new(npar: usize) -> OptimControl {
        OptimControl { fnscale: 1.0, parscale: vec![1.0; npar], ndeps: vec![1e-3; npar], maxit: 500, abstol: f64::NEG_INFINITY,
                       reltol: f64::EPSILON.sqrt(), alpha: 1.0, beta: 0.5, gamma: 2.0, warn_1d_nelder_mead: true }
    }
}

/// What `optim` returns. `counts` is the number of calls of the objective (the count of
/// gradient calls is NA for this method); `convergence` is 0, 1 (maxit reached) or 10
/// (degenerate simplex).
#[derive(Clone, Debug, PartialEq)]
pub struct Optim {
    pub par: Vec<f64>,
    pub value: f64,
    pub counts: i32,
    pub convergence: i32,
    pub hessian: Option<Matrix>,
}

const BIG: f64 = 1.0e+35;       // a very large number

/// fminfn: the objective at the scaled parameters p.
fn fminfn<F: FnMut(&[f64]) -> f64>(p: &[f64], f: &mut F, con: &OptimControl) -> Result<f64, String> {
    let mut x = vec![0.0f64; p.len()];
    for i in 0..p.len() {
        if !p[i].is_finite() { return Err("non-finite value supplied by optim".to_string()); }
        x[i] = p[i] * con.parscale[i];
    }
    Ok(f(&x) / con.fnscale)
}

/// nmmin: the Nelder-Mead simplex minimiser of J. C. Nash as R has it. Returns the best
/// point, its value, the fail code and the number of function evaluations.
fn nmmin<F: FnMut(&[f64]) -> f64>(bvec: &mut [f64], f: &mut F, con: &OptimControl) -> Result<(Vec<f64>, f64, i32, i32), String> {
    let n = bvec.len();
    let (abstol, intol, alpha, bet, gamm, maxit) = (con.abstol, con.reltol, con.alpha, con.beta, con.gamma, con.maxit);
    let mut fail = 0;
    // P[i][j]: the coordinate i of the vertex j; the row n holds the function values and the
    // column n + 1 the centroid
    let mut p = vec![vec![0.0f64; n + 2]; n + 1];
    let mut fv = fminfn(bvec, f, con)?;
    if !fv.is_finite() { return Err("function cannot be evaluated at initial parameters".to_string()); }
    let mut funcount = 1;
    let convtol = intol * (fv.abs() + intol);
    let n1 = n + 1;
    let c = n + 2;
    p[n1 - 1][0] = fv;
    for i in 0..n { p[i][0] = bvec[i]; }
    let mut l = 1usize;
    let mut size = 0.0f64;
    let mut step = 0.0f64;
    for i in 0..n {
        if 0.1 * bvec[i].abs() > step { step = 0.1 * bvec[i].abs(); }
    }
    if step == 0.0 { step = 0.1; }
    for j in 2..=n1 {
        for i in 0..n { p[i][j - 1] = bvec[i]; }
        let mut trystep = step;
        while p[j - 2][j - 1] == bvec[j - 2] {
            p[j - 2][j - 1] = bvec[j - 2] + trystep;
            trystep *= 10.0;
        }
        size += trystep;
    }
    let mut oldsize = size;
    let mut calcvert = true;
    loop {
        if calcvert {
            for j in 0..n1 {
                if j + 1 != l {
                    for i in 0..n { bvec[i] = p[i][j]; }
                    fv = fminfn(bvec, f, con)?;
                    if !fv.is_finite() { fv = BIG; }
                    funcount += 1;
                    p[n1 - 1][j] = fv;
                }
            }
            calcvert = false;
        }
        let mut vl = p[n1 - 1][l - 1];
        let mut vh = vl;
        let mut h = l;
        for j in 1..=n1 {
            if j != l {
                fv = p[n1 - 1][j - 1];
                if fv < vl { l = j; vl = fv; }
                if fv > vh { h = j; vh = fv; }
            }
        }
        if vh <= vl + convtol || vl <= abstol { break; }
        for i in 0..n {
            let mut temp = -p[i][h - 1];
            for j in 0..n1 { temp += p[i][j]; }
            p[i][c - 1] = temp / n as f64;
        }
        for i in 0..n { bvec[i] = (1.0 + alpha) * p[i][c - 1] - alpha * p[i][h - 1]; }
        fv = fminfn(bvec, f, con)?;
        if !fv.is_finite() { fv = BIG; }
        funcount += 1;
        let vr = fv;
        if vr < vl {
            // reflection, then an attempt at extension
            p[n1 - 1][c - 1] = fv;
            for i in 0..n {
                fv = gamm * bvec[i] + (1.0 - gamm) * p[i][c - 1];
                p[i][c - 1] = bvec[i];
                bvec[i] = fv;
            }
            fv = fminfn(bvec, f, con)?;
            if !fv.is_finite() { fv = BIG; }
            funcount += 1;
            if fv < vr {
                for i in 0..n { p[i][h - 1] = bvec[i]; }
                p[n1 - 1][h - 1] = fv;
            } else {
                for i in 0..n { p[i][h - 1] = p[i][c - 1]; }
                p[n1 - 1][h - 1] = vr;
            }
        } else {
            // reduction
            if vr < vh {
                for i in 0..n { p[i][h - 1] = bvec[i]; }
                p[n1 - 1][h - 1] = vr;
            }
            for i in 0..n { bvec[i] = (1.0 - bet) * p[i][h - 1] + bet * p[i][c - 1]; }
            fv = fminfn(bvec, f, con)?;
            if !fv.is_finite() { fv = BIG; }
            funcount += 1;
            if fv < p[n1 - 1][h - 1] {
                for i in 0..n { p[i][h - 1] = bvec[i]; }
                p[n1 - 1][h - 1] = fv;
            } else if vr >= vh {
                // shrink
                calcvert = true;
                size = 0.0;
                for j in 0..n1 {
                    if j + 1 != l {
                        for i in 0..n {
                            p[i][j] = bet * (p[i][j] - p[i][l - 1]) + p[i][l - 1];
                            size += (p[i][j] - p[i][l - 1]).abs();
                        }
                    }
                }
                if size < oldsize {
                    oldsize = size;
                } else {
                    // polytope size measure not decreased in shrink
                    fail = 10;
                    break;
                }
            }
        }
        if funcount > maxit { break; }
    }
    let fmin = p[n1 - 1][l - 1];
    let x: Vec<f64> = (0..n).map(|i| p[i][l - 1]).collect();
    if funcount > maxit { fail = 1; }
    Ok((x, fmin, fail, funcount))
}

/// fmingr with numerical derivatives: central differences of the objective at the scaled
/// parameters p.
fn fmingr<F: FnMut(&[f64]) -> f64>(p: &[f64], f: &mut F, con: &OptimControl) -> Result<Vec<f64>, String> {
    let n = p.len();
    let mut x: Vec<f64> = (0..n).map(|i| p[i] * con.parscale[i]).collect();
    let mut df = vec![0.0f64; n];
    for i in 0..n {
        let eps = con.ndeps[i];
        x[i] = (p[i] + eps) * con.parscale[i];
        let val1 = f(&x) / con.fnscale;
        x[i] = (p[i] - eps) * con.parscale[i];
        let val2 = f(&x) / con.fnscale;
        df[i] = (val1 - val2) / (2.0 * eps);
        if !df[i].is_finite() { return Err(format!("non-finite finite-difference value [{}]", i + 1)); }
        x[i] = p[i] * con.parscale[i];
    }
    Ok(df)
}

/// `optimHess(par, fn)`, which `optim(..., hessian = TRUE)` calls at the optimum: the
/// symmetrised matrix of differences of numerical gradients.
pub fn optimhess<F: FnMut(&[f64]) -> f64>(par: &[f64], mut f: F, con: &OptimControl) -> Result<Matrix, String> {
    let npar = par.len();
    if con.parscale.len() != npar { return Err("'parscale' is of the wrong length".to_string()); }
    if con.ndeps.len() != npar { return Err("'ndeps' is of the wrong length".to_string()); }
    let mut ans = Matrix::zeros(npar, npar);
    let mut dpar: Vec<f64> = (0..npar).map(|i| par[i] / con.parscale[i]).collect();
    for i in 0..npar {
        let eps = con.ndeps[i] / con.parscale[i];
        dpar[i] += eps;
        let df1 = fmingr(&dpar, &mut f, con)?;
        dpar[i] -= 2.0 * eps;
        let df2 = fmingr(&dpar, &mut f, con)?;
        for j in 0..npar {
            ans.data[i * npar + j] = con.fnscale * (df1[j] - df2[j]) / (2.0 * eps * con.parscale[i] * con.parscale[j]);
        }
        dpar[i] += eps;
    }
    // now symmetrize
    for i in 0..npar {
        for j in 0..i {
            let tmp = 0.5 * (ans.data[i * npar + j] + ans.data[j * npar + i]);
            ans.data[i * npar + j] = tmp;
            ans.data[j * npar + i] = tmp;
        }
    }
    Ok(ans)
}

/// `optim(par, fn, control = ..., hessian = ...)` with the method "Nelder-Mead". When R
/// stops, the message is in `value`; the warning of a one-dimensional problem is kept.
pub fn optim_nelder_mead<F: FnMut(&[f64]) -> f64>(par: &[f64], mut f: F, con: &OptimControl, hessian: bool) -> Warned<Result<Optim, String>> {
    let npar = par.len();
    let mut warnings = Vec::new();
    if npar == 1 && con.warn_1d_nelder_mead {
        warnings.push("one-dimensional optimization by Nelder-Mead is unreliable:\nuse \"Brent\" or optimize() directly".to_string());
    }
    let value = (|| {
        if con.parscale.len() != npar { return Err("'parscale' is of the wrong length".to_string()); }
        if con.maxit <= 0 {
            // nmmin evaluates the function and returns without setting the result vector:
            // R then returns memory that was never written
            return Err("optim with maxit <= 0 returns uninitialised memory in R and is not reproduced".to_string());
        }
        let mut dpar: Vec<f64> = (0..npar).map(|i| par[i] / con.parscale[i]).collect();
        let (opar, val, fail, fncount) = nmmin(&mut dpar, &mut f, con)?;
        let best: Vec<f64> = (0..npar).map(|i| opar[i] * con.parscale[i]).collect();
        let h = if hessian { Some(optimhess(&best, &mut f, con)?) } else { None };
        Ok(Optim { par: best, value: val * con.fnscale, counts: fncount, convergence: fail, hessian: h })
    })();
    Warned { value, warnings }
}
