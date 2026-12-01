// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Distribution functions that R 4.3.3 computes through the incomplete beta function: follows
//! src/nmath/pbeta.c, pt.c, pf.c and pbinom.c.

use super::dpq::{d_cval, dt0, dt1};
use super::gamma::lbeta;
use super::pgamma::pchisq;
use super::pnorm::pnorm;
use super::toms708::bratio;
use super::{nan_in, r_forceint, r_nonint, M_LN2};

/// pbeta_raw(x, a, b, lower_tail, log_p): no check of the arguments.
pub fn pbeta_raw(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x >= 1. { return dt1(lower_tail, log_p); }
    if a == 0. || b == 0. || !a.is_finite() || !b.is_finite() {
        // the limit cases; 0 <= x < 1 here
        if a == 0. && b == 0. { return if log_p { -M_LN2 } else { 0.5 }; }
        if a == 0. || a / b == 0. { return dt1(lower_tail, log_p); }
        if b == 0. || b / a == 0. { return dt0(lower_tail, log_p); }
        return if x < 0.5 { dt0(lower_tail, log_p) } else { dt1(lower_tail, log_p) };
    }
    if x <= 0. { return dt0(lower_tail, log_p); }
    let x1 = 0.5 - x + 0.5;
    let (w, wc, _ierr) = bratio(a, b, x, x1, log_p);
    if lower_tail { w } else { wc }
}

/// pbeta(x, a, b, lower_tail, log_p).
pub fn pbeta(x: f64, a: f64, b: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[x, a, b]) { return v; }
    if a < 0. || b < 0. { return f64::NAN; }
    pbeta_raw(x, a, b, lower_tail, log_p)
}

/// pt(x, df, lower_tail, log_p).
pub fn pt(x: f64, n: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[x, n]) { return v; }
    if n <= 0.0 { return f64::NAN; }
    if !x.is_finite() { return if x < 0. { dt0(lower_tail, log_p) } else { dt1(lower_tail, log_p) }; }
    if !n.is_finite() { return pnorm(x, 0.0, 1.0, lower_tail, log_p); }

    let nx = 1. + (x / n) * x;
    let mut val;
    if nx > 1e100 {
        // danger of underflow: Abramowitz & Stegun 26.5.4
        let lval = -0.5 * n * (2. * x.abs().ln() - n.ln()) - lbeta(0.5 * n, 0.5) - (0.5 * n).ln();
        val = if log_p { lval } else { lval.exp() };
    } else {
        val = if n > x * x {
            pbeta(x * x / (n + x * x), 0.5, n / 2., false, log_p)
        } else {
            pbeta(1. / nx, n / 2., 0.5, true, log_p)
        };
    }
    // use "1 - v" if lower_tail and x > 0 (but not both)
    let lower_tail = if x <= 0. { !lower_tail } else { lower_tail };
    if log_p {
        if lower_tail { (-0.5 * val.exp()).ln_1p() } else { val - M_LN2 }
    } else {
        val /= 2.;
        d_cval(lower_tail, val)
    }
}

/// pf(x, df1, df2, lower_tail, log_p).
pub fn pf(x: f64, df1: f64, df2: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[x, df1, df2]) { return v; }
    if df1 <= 0. || df2 <= 0. { return f64::NAN; }
    if x <= 0. { return dt0(lower_tail, log_p); }
    if x >= f64::INFINITY { return dt1(lower_tail, log_p); }

    if df2 == f64::INFINITY {
        if df1 == f64::INFINITY {
            if x < 1. { return dt0(lower_tail, log_p); }
            if x == 1. { return if log_p { -M_LN2 } else { 0.5 }; }
            if x > 1. { return dt1(lower_tail, log_p); }
        }
        return pchisq(x * df1, df1, lower_tail, log_p);
    }
    if df1 == f64::INFINITY { return pchisq(df2 / x, df2, !lower_tail, log_p); }

    // avoid squeezing pbeta's first parameter against 1
    let r = if df1 * x > df2 {
        pbeta(df2 / (df2 + df1 * x), df2 / 2., df1 / 2., !lower_tail, log_p)
    } else {
        pbeta(df1 * x / (df2 + df1 * x), df1 / 2., df2 / 2., lower_tail, log_p)
    };
    if r.is_nan() { f64::NAN } else { r }
}

/// pbinom(x, size, prob, lower_tail, log_p).
pub fn pbinom(x: f64, n: f64, p: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[x, n, p]) { return v; }
    if !n.is_finite() || !p.is_finite() { return f64::NAN; }
    if r_nonint(n) { return f64::NAN; }
    let n = r_forceint(n);
    if n < 0. || p < 0. || p > 1. { return f64::NAN; }
    if x < 0. { return dt0(lower_tail, log_p); }
    let x = (x + 1e-7).floor();
    if n <= x { return dt1(lower_tail, log_p); }
    pbeta(p, x + 1., n - x, !lower_tail, log_p)
}
