// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mr_two_sample_ml` with the same bits and less work. Follows TwoSampleMR 0.7.14, R/mr.R
//! (`mr_two_sample_ml`), and for the Hessian R 4.3.3, src/library/stats/src/optim.c
//! (`optimhess`, `fmingr` with numerical derivatives), as `fast_rstats::stats::optimhess` does.
//!
//! The plain function (`mr::mr_two_sample_ml`) hands the likelihood to `optim`, which after
//! the simplex search computes the Hessian from 4 (n + 1)^2 values of the likelihood, each two
//! long double sums of n terms. Here the same values are computed in the same arithmetic, but:
//!
//! * a value of the likelihood for the Hessian is taken at a point that differs from the
//!   point of its row in one coordinate. A term of the sums depends on one coordinate (and
//!   on the last parameter, in the second sum), so one term of each sum changes. A sum is an
//!   accumulation in a fixed order: the accumulation up to the changed term is kept from the
//!   point of the row, and only the rest is added again (`ops::PosSum`).
//!   The derivative in a coordinate takes two values of the likelihood, each two sums: the
//!   four accumulations advance side by side, each in its own order.
//! * the rows of the Hessian do not depend on each other and are computed on threads. In
//!   `optimhess` a coordinate is moved up, down and back, which does not always return it to
//!   the bit: the rows after it see what these three steps left, and so they do here.
use crate::mr::{n_complete, Ctx, MethodResult};
use crate::ops::{self, abs, div, mul, sq, PosSum};
use fast_rlib::nmath;
use fast_rstats::linalg::{solve_inverse, Matrix};
use fast_rstats::stats::{self, OptimControl};
use std::sync::atomic::{AtomicUsize, Ordering};

/// From this many variants on, the call is run alone and its Hessian uses the threads.
pub(crate) const HEAVY: usize = 48;
/// From this many parameters on, the centroid of the simplex search is shared out among the
/// threads. Below, waking them costs as much as they save: measured on 4 threads, nothing
/// was gained at 467 parameters and a factor of 1.7 at 836.
const TEAM: usize = 600;

/// sum() in long double, as the plain function takes it.
fn ld_sum(t: &[f64]) -> f64 { ops::sum_positive(t).unwrap_or_else(|| stats::sum(t, false)) }

/// The data of the likelihood.
struct Lik<'a> {
    b_exp: &'a [f64],
    b_out: &'a [f64],
    se_exp2: &'a [f64],
    se_out2: &'a [f64],
}
impl Lik<'_> {
    /// (b_exp - param[i])^2 / se_exp^2, term i
    #[inline]
    fn t1(&self, i: usize, xi: f64) -> f64 { let d = self.b_exp[i] - xi; d * d / self.se_exp2[i] }
    /// (b_out - param[n+1] * param[i])^2 / se_out^2, term i
    #[inline]
    fn t2(&self, i: usize, xi: f64, last: f64) -> f64 { let e = self.b_out[i] - last * xi; e * e / self.se_out2[i] }
}

/// The likelihood at a point, kept so that it can be taken again with one coordinate moved.
struct Base<'a> {
    lik: &'a Lik<'a>,
    x: Vec<f64>,
    t1: Vec<f64>,
    t2: Vec<f64>,
    /// The accumulation of each sum before its term k; None when a term is not a positive
    /// normal number (the plain function then takes the general sum, and so does this one).
    pre1: Option<Vec<PosSum>>,
    pre2: Option<Vec<PosSum>>,
    /// The terms as the accumulator takes them, when all are positive normal numbers.
    parts: Option<(Vec<(u64, i32)>, Vec<(u64, i32)>)>,
    s1: f64,
}
fn prefixes(t: &[f64]) -> Option<Vec<PosSum>> {
    let mut acc = PosSum::default();
    let mut pre = Vec::with_capacity(t.len());
    for &v in t {
        pre.push(acc);
        if !acc.add(v) { return None; }
    }
    Some(pre)
}
/// sum(t) with t[j] replaced by v.
fn sum_changed(t: &[f64], pre: &Option<Vec<PosSum>>, j: usize, v: f64) -> f64 {
    if let Some(pre) = pre {
        let mut acc = pre[j];
        if acc.add(v) {
            for &u in &t[j + 1..] { acc.add(u); }
            return acc.value();
        }
    }
    let mut c = t.to_vec();
    c[j] = v;
    ld_sum(&c)
}
impl<'a> Base<'a> {
    fn new(lik: &'a Lik<'a>, x: Vec<f64>) -> Base<'a> {
        let n = x.len() - 1;
        let last = x[n];
        let t1: Vec<f64> = (0..n).map(|i| lik.t1(i, x[i])).collect();
        let t2: Vec<f64> = (0..n).map(|i| lik.t2(i, x[i], last)).collect();
        let (pre1, pre2) = (prefixes(&t1), prefixes(&t2));
        let s1 = ld_sum(&t1);
        let parts = if pre1.is_some() && pre2.is_some() {
            Some((t1.iter().map(|&v| PosSum::parts(v).expect("a positive normal term")).collect(), t2.iter().map(|&v| PosSum::parts(v).expect("a positive normal term")).collect()))
        } else { None };
        Base { lik, x, t1, t2, pre1, pre2, parts, s1 }
    }
    /// The likelihood with coordinate j (not the last) set to `up`, and with it set to `down`:
    /// `(self.with(j, up), self.with(j, down))`, the four sums taken up side by side from the
    /// accumulations before term j. None when a term is not a positive normal number.
    fn pair(&self, j: usize, up: f64, down: f64) -> Option<(f64, f64)> {
        let n = self.x.len() - 1;
        let (pre1, pre2, (p1, p2)) = (self.pre1.as_ref()?, self.pre2.as_ref()?, self.parts.as_ref()?);
        let last = self.x[n];
        let (a, b) = (PosSum::parts(self.lik.t1(j, up))?, PosSum::parts(self.lik.t2(j, up, last))?);
        let (c, d) = (PosSum::parts(self.lik.t1(j, down))?, PosSum::parts(self.lik.t2(j, down, last))?);
        let (mut s1u, mut s2u, mut s1d, mut s2d) = (pre1[j], pre2[j], pre1[j], pre2[j]);
        s1u.add_parts(a.0, a.1);
        s2u.add_parts(b.0, b.1);
        s1d.add_parts(c.0, c.1);
        s2d.add_parts(d.0, d.1);
        for (&(m1, e1), &(m2, e2)) in p1[j + 1..].iter().zip(&p2[j + 1..]) {
            s1u.add_parts(m1, e1);
            s2u.add_parts(m2, e2);
            s1d.add_parts(m1, e1);
            s2d.add_parts(m2, e2);
        }
        Some((0.5 * s1u.value() + 0.5 * s2u.value(), 0.5 * s1d.value() + 0.5 * s2d.value()))
    }
    /// The likelihood at the point with coordinate j set to v:
    /// 1/2 * sum((b_exp - param[1:n])^2 / se_exp^2) + 1/2 * sum((b_out - param[n+1] * param[1:n])^2 / se_out^2)
    fn with(&self, j: usize, v: f64) -> f64 {
        let n = self.x.len() - 1;
        if j < n {
            let s1 = sum_changed(&self.t1, &self.pre1, j, self.lik.t1(j, v));
            let s2 = sum_changed(&self.t2, &self.pre2, j, self.lik.t2(j, v, self.x[n]));
            0.5 * s1 + 0.5 * s2
        } else {
            // the last parameter is in every term of the second sum, and in none of the first
            let t2: Vec<f64> = (0..n).map(|i| self.lik.t2(i, self.x[i], v)).collect();
            0.5 * self.s1 + 0.5 * ld_sum(&t2)
        }
    }
}

/// fmingr with numerical derivatives at the scaled parameters p.
fn gradient(lik: &Lik, p: &[f64], con: &OptimControl) -> Result<Vec<f64>, String> {
    let n = p.len();
    let base = Base::new(lik, (0..n).map(|i| p[i] * con.parscale[i]).collect());
    let mut df = vec![0.0f64; n];
    for i in 0..n {
        let eps = con.ndeps[i];
        let (up, down) = ((p[i] + eps) * con.parscale[i], (p[i] - eps) * con.parscale[i]);
        let (val1, val2) = match if i + 1 < n { base.pair(i, up, down) } else { None } {
            Some((f1, f2)) => (f1 / con.fnscale, f2 / con.fnscale),
            None => (base.with(i, up) / con.fnscale, base.with(i, down) / con.fnscale),
        };
        df[i] = (val1 - val2) / (2.0 * eps);
        if !df[i].is_finite() { return Err(format!("non-finite finite-difference value [{}]", i + 1)); }
    }
    Ok(df)
}

/// `optimHess(par, fn)` for the likelihood of `mr_two_sample_ml`: what
/// `stats::optimhess(par, loglikelihood, con)` returns, the rows on up to `threads` threads.
fn hessian(lik: &Lik, par: &[f64], con: &OptimControl, threads: usize) -> Result<Matrix, String> {
    let npar = par.len();
    if con.parscale.len() != npar { return Err("'parscale' is of the wrong length".to_string()); }
    if con.ndeps.len() != npar { return Err("'ndeps' is of the wrong length".to_string()); }
    let dpar: Vec<f64> = (0..npar).map(|i| par[i] / con.parscale[i]).collect();
    // what the three steps of its own row leave of a coordinate
    let left: Vec<f64> = (0..npar).map(|i| {
        let eps = con.ndeps[i] / con.parscale[i];
        let mut v = dpar[i];
        v += eps;
        v -= 2.0 * eps;
        v += eps;
        v
    }).collect();
    let row = |i: usize| -> Result<Vec<f64>, String> {
        let mut p: Vec<f64> = (0..npar).map(|k| if k < i { left[k] } else { dpar[k] }).collect();
        let eps = con.ndeps[i] / con.parscale[i];
        p[i] += eps;
        let df1 = gradient(lik, &p, con)?;
        p[i] -= 2.0 * eps;
        let df2 = gradient(lik, &p, con)?;
        Ok((0..npar).map(|j| con.fnscale * (df1[j] - df2[j]) / (2.0 * eps * con.parscale[i] * con.parscale[j])).collect())
    };
    let workers = threads.min(npar);
    let mut rows: Vec<Option<Result<Vec<f64>, String>>> = (0..npar).map(|_| None).collect();
    if workers <= 1 {
        for i in 0..npar {
            let r = row(i);
            let stop = r.is_err();
            rows[i] = Some(r);
            if stop { break; }
        }
    } else {
        let next = AtomicUsize::new(0);
        let parts: Vec<Vec<(usize, Result<Vec<f64>, String>)>> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..workers).map(|_| s.spawn(|| {
                let mut mine = Vec::new();
                loop {
                    let i = next.fetch_add(1, Ordering::Relaxed);
                    if i >= npar { break; }
                    mine.push((i, row(i)));
                }
                mine
            })).collect();
            handles.into_iter().map(|h| h.join().expect("a thread of the Hessian")).collect()
        });
        for (i, r) in parts.into_iter().flatten() { rows[i] = Some(r); }
    }
    let mut ans = Matrix::zeros(npar, npar);
    for (i, r) in rows.into_iter().enumerate() {
        // the error of the first row that has one, as the rows in their order give it
        let r = r.expect("the rows before an error were computed")?;
        ans.data[i * npar..(i + 1) * npar].copy_from_slice(&r);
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

/// `mr_two_sample_ml`, for `mr::mr_two_sample_ml` when shortcuts may be taken.
pub(crate) fn two_sample_ml(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 2 { return Ok(MethodResult::na_q()); }
    let n = b_exp.len();
    let se_exp2: Vec<f64> = se_exp.iter().map(|&s| s * s).collect();
    let se_out2: Vec<f64> = se_out.iter().map(|&s| s * s).collect();
    let lik = Lik { b_exp, b_out, se_exp2: &se_exp2, se_out2: &se_out2 };
    let mut t1 = vec![0.0f64; n];
    let mut t2 = vec![0.0f64; n];
    let loglikelihood = |param: &[f64]| -> f64 {
        let last = param[n];
        for i in 0..n {
            t1[i] = lik.t1(i, param[i]);
            t2[i] = lik.t2(i, param[i], last);
        }
        0.5 * ld_sum(&t1) + 0.5 * ld_sum(&t2)
    };
    let num: Vec<f64> = (0..n).map(|i| div(mul(b_exp[i], b_out[i]), sq(se_out[i]))).collect();
    let den: Vec<f64> = (0..n).map(|i| div(sq(b_exp[i]), sq(se_out[i]))).collect();
    let mut start = b_exp.to_vec();
    start.push(div(stats::sum(&num, false), stats::sum(&den, false)));
    let mut con = OptimControl::new(n + 1);
    con.maxit = 25000;
    // optim(..., hessian = TRUE): the search, then the Hessian at what it found
    let idle = ctx.idle;
    let max = if n >= HEAVY { ctx.threads } else { 1 };
    let now = move || match idle { Some(idle) => (1 + idle.load(Ordering::Relaxed)).min(max), None => max };
    let opt = stats::optim_nelder_mead_wide(&start, loglikelihood, &con, false, Some(&stats::Threads { max, now: &now, from: TEAM }));
    ctx.warnings.extend(opt.warnings);
    // try(optim(...), silent = TRUE): an error gives the list of NA
    let opt = match opt.value { Ok(o) => o, Err(_) => return Ok(MethodResult::na_q()) };
    let threads = if n >= HEAVY { ctx.threads_now() } else { 1 };
    let h = match hessian(&lik, &opt.par, &con, threads) { Ok(h) => h, Err(_) => return Ok(MethodResult::na_q()) };
    let b = opt.par[n];
    // try(sqrt(solve(opt$hessian)[n + 1, n + 1]))
    let inv = match solve_inverse(&h) { Ok(m) => m, Err(_) => return Ok(MethodResult::na_q()) };
    let se = ops::sqrt1(inv.get(n, n), &mut ctx.warnings);
    let pval = mul(2.0, nmath::pnorm(div(abs(b), se), 0.0, 1.0, false, false));
    let q = mul(2.0, opt.value);
    let q_df = (n - 1) as f64;
    let q_pval = nmath::pchisq(q, q_df, false, false);
    Ok(MethodResult { b, se, pval, nsnp: n as f64, q: Some([q, q_df, q_pval]), egger: None, adj: None })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mr::{mr_two_sample_ml, Parameters};
    use crate::plan::Plan;
    use fast_rlib::rng::Rng;

    fn data(rng: &mut Rng, n: usize, odd: usize) -> [Vec<f64>; 4] {
        let mut b_exp: Vec<f64> = (0..n).map(|_| rng.rnorm1(0.1, 0.05)).collect();
        let mut b_out: Vec<f64> = b_exp.iter().map(|&b| 0.3 * b + rng.rnorm1(0.0, 0.01)).collect();
        let mut se_exp: Vec<f64> = (0..n).map(|_| 0.005 + 0.02 * rng.unif_rand()).collect();
        let mut se_out: Vec<f64> = (0..n).map(|_| 0.005 + 0.02 * rng.unif_rand()).collect();
        match odd {
            1 => { b_out[0] = 0.0; b_exp[n - 1] = 0.0; }
            2 => { se_exp[1] = 0.0; }
            3 => { se_out[0] = f64::INFINITY; }
            4 => { b_exp[0] = 1e200; b_out[0] = 1e200; }
            5 => { se_exp[0] = 1e-170; }
            6 => { b_out[1] = crate::ops::NA; }
            _ => {}
        }
        [std::mem::take(&mut b_exp), std::mem::take(&mut b_out), std::mem::take(&mut se_exp), std::mem::take(&mut se_out)]
    }

    /// The Hessian by rows against `optimhess` on the plain likelihood, at points near and
    /// far from the optimum, with terms that are zero, infinite or missing.
    #[test]
    fn hessian_is_optimhess() {
        let mut rng = Rng::set_seed(1);
        for round in 0..120 {
            let n = 2 + round % 9;
            let [b_exp, b_out, se_exp, se_out] = data(&mut rng, n, round % 8);
            let se_exp2: Vec<f64> = se_exp.iter().map(|&s| s * s).collect();
            let se_out2: Vec<f64> = se_out.iter().map(|&s| s * s).collect();
            let lik = Lik { b_exp: &b_exp, b_out: &b_out, se_exp2: &se_exp2, se_out2: &se_out2 };
            let mut par = b_exp.clone();
            par.push(0.3);
            // an exact fit of a term makes it zero, which the fast sum does not take
            if round % 3 == 0 { for v in par.iter_mut() { *v += rng.rnorm1(0.0, 0.01); } }
            let con = OptimControl::new(n + 1);
            let plain = |param: &[f64]| -> f64 {
                let t1: Vec<f64> = (0..n).map(|i| { let d = b_exp[i] - param[i]; d * d / se_exp2[i] }).collect();
                let t2: Vec<f64> = (0..n).map(|i| { let e = b_out[i] - param[n] * param[i]; e * e / se_out2[i] }).collect();
                0.5 * ld_sum(&t1) + 0.5 * ld_sum(&t2)
            };
            let want = stats::optimhess(&par, plain, &con);
            for threads in [1, 3] {
                let got = hessian(&lik, &par, &con, threads);
                match (&want, &got) {
                    (Ok(w), Ok(g)) => assert_eq!(w.data.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), g.data.iter().map(|v| v.to_bits()).collect::<Vec<_>>(), "round {round}"),
                    (Err(w), Err(g)) => assert_eq!(w, g, "round {round}"),
                    _ => panic!("round {round}: {want:?} against {got:?}"),
                }
            }
        }
    }

    /// The whole method with the shortcuts against the plain one.
    #[test]
    fn method_is_the_plain_method() {
        let mut rng = Rng::set_seed(2);
        let par = Parameters::default();
        for round in 0..60 {
            let n = 1 + round % 12 + if round % 20 == 19 { 60 } else { 0 };
            let [b_exp, b_out, se_exp, se_out] = data(&mut rng, n.max(2), round % 8);
            let (mut r1, mut r2) = (Rng::set_seed(3), Rng::set_seed(3));
            let mut plain = Ctx::new(&mut r1);
            let want = mr_two_sample_ml(&b_exp, &b_out, &se_exp, &se_out, &par, &mut plain);
            let mut fast = Ctx::with(&mut r2, Plan::Direct);
            fast.fast = true;
            fast.threads = 3;
            let got = mr_two_sample_ml(&b_exp, &b_out, &se_exp, &se_out, &par, &mut fast);
            assert_eq!(format!("{:?}", want.map(|r| crate::mr::bits(&r))), format!("{:?}", got.map(|r| crate::mr::bits(&r))), "round {round}");
            assert_eq!(plain.warnings, fast.warnings, "round {round}");
        }
    }
}
