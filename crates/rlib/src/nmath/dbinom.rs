// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Binomial and Poisson densities of R 4.3.3: follows src/nmath/dbinom.c and dpois.c.
//! A non-integer x gives 0 (R also prints a warning "non-integer x = ...", not reproduced here).

use super::dpq::{d0, d1, d_exp};
use super::gamma::{bd0, ebd0, lgammafn, stirlerr};
use super::{nan_in, r_forceint, r_nonint, DBL_MIN, M_2PI, M_LN_2PI};

/// dbinom_raw(x, n, p, q, give_log), q = 1 - p.
pub fn dbinom_raw(x: f64, n: f64, p: f64, q: f64, give_log: bool) -> f64 {
    if p == 0. { return if x == 0. { d1(give_log) } else { d0(give_log) }; }
    if q == 0. { return if x == n { d1(give_log) } else { d0(give_log) }; }
    let lc;
    if x == 0. {
        if n == 0. { return d1(give_log); }
        lc = if p < 0.1 { -bd0(n, n * q) - n * p } else { n * q.ln() };
        return d_exp(give_log, lc);
    }
    if x == n {
        lc = if q < 0.1 { -bd0(n, n * p) - n * q } else { n * p.ln() };
        return d_exp(give_log, lc);
    }
    if x < 0. || x > n { return d0(give_log); }
    lc = stirlerr(n) - stirlerr(x) - stirlerr(n - x) - bd0(x, n * p) - bd0(n - x, n * q);
    let lf = M_LN_2PI + x.ln() + (-x / n).ln_1p();
    d_exp(give_log, lc - 0.5 * lf)
}

/// dbinom(x, size, prob, give_log).
pub fn dbinom(x: f64, n: f64, p: f64, give_log: bool) -> f64 {
    if let Some(v) = nan_in(&[x, n, p]) { return v; }
    if p < 0. || p > 1. || n < 0. || r_nonint(n) { return f64::NAN; }
    if r_nonint(x) { return d0(give_log); }
    if x < 0. || !x.is_finite() { return d0(give_log); }
    let n = r_forceint(n);
    let x = r_forceint(x);
    dbinom_raw(x, n, p, 1. - p, give_log)
}

/// dpois_raw(x, lambda, give_log): x >= 0, not necessarily an integer.
pub fn dpois_raw(x: f64, lambda: f64, give_log: bool) -> f64 {
    const M_SQRT_2PI: f64 = 2.50662827463100050241576528481104525301;
    const X_LRG: f64 = 2.86111748575702815380240589208115399625e+307;
    if lambda == 0. { return if x == 0. { d1(give_log) } else { d0(give_log) }; }
    if !lambda.is_finite() { return d0(give_log); }
    if x < 0. { return d0(give_log); }
    if x <= lambda * DBL_MIN { return d_exp(give_log, -lambda); }
    if lambda < x * DBL_MIN {
        if !x.is_finite() { return d0(give_log); }
        return d_exp(give_log, -lambda + x * lambda.ln() - lgammafn(x + 1.));
    }
    let (yh, mut yl) = ebd0(x, lambda);
    yl += stirlerr(x);
    let lrg_x = x >= X_LRG;
    let r = if lrg_x { M_SQRT_2PI * x.sqrt() } else { M_2PI * x };
    if give_log {
        -yl - yh - if lrg_x { r.ln() } else { 0.5 * r.ln() }
    } else {
        (-yl).exp() * (-yh).exp() / if lrg_x { r } else { r.sqrt() }
    }
}

/// dpois(x, lambda, give_log).
pub fn dpois(x: f64, lambda: f64, give_log: bool) -> f64 {
    if let Some(v) = nan_in(&[x, lambda]) { return v; }
    if lambda < 0. { return f64::NAN; }
    if r_nonint(x) { return d0(give_log); }
    if x < 0. || !x.is_finite() { return d0(give_log); }
    let x = r_forceint(x);
    dpois_raw(x, lambda, give_log)
}
