// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Quantiles of the gamma and chi-squared distributions of R 4.3.3: follows src/nmath/qgamma.c
//! (qchisq_appr, qgamma) and qchisq.c.

use super::dpq::{d0, dt_clog, dt_log, dt_qiv};
use super::gamma::lgammafn;
use super::pgamma::{dgamma, lgamma1p, pgamma, pgamma_raw};
use super::pnorm::qnorm;
use super::{nan_in, pow, DBL_MIN, M_LN2};

/// qchisq_appr(p, nu, g = lgamma(nu/2), lower_tail, log_p, tol): the starting value.
fn qchisq_appr(p: f64, nu: f64, g: f64, lower_tail: bool, log_p: bool, tol: f64) -> f64 {
    const C7: f64 = 4.67;
    const C8: f64 = 6.66;
    const C9: f64 = 6.73;
    const C10: f64 = 13.32;
    if p.is_nan() || nu.is_nan() { return p + nu; }
    if (log_p && p > 0.) || (!log_p && (p < 0. || p > 1.)) { return f64::NAN; }
    if nu <= 0. { return f64::NAN; }

    let alpha = 0.5 * nu;
    let c = alpha - 1.;
    let mut ch;
    let mut p1 = dt_log(lower_tail, log_p, p);
    if nu < (-1.24) * p1 {
        // for small chi-squared
        let lgam1pa = if alpha < 0.5 { lgamma1p(alpha) } else { alpha.ln() + g };
        ch = ((lgam1pa + p1) / alpha + M_LN2).exp();
    } else if nu > 0.32 {
        // Wilson and Hilferty estimate
        let x = qnorm(p, 0., 1., lower_tail, log_p);
        p1 = 2. / (9. * nu);
        ch = nu * pow(x * p1.sqrt() + 1. - p1, 3.);
        // approximation for p tending to 1
        if ch > 2.2 * nu + 6. { ch = -2. * (dt_clog(lower_tail, log_p, p) - c * (0.5 * ch).ln() + g); }
    } else {
        // nu <= 0.32, small p
        ch = 0.4;
        let a = dt_clog(lower_tail, log_p, p) + g + c * M_LN2;
        loop {
            let q = ch;
            p1 = 1. / (1. + ch * (C7 + ch));
            let p2 = ch * (C9 + ch * (C8 + ch));
            let t = -0.5 + (C7 + 2. * ch) * p1 - (C9 + ch * (C10 + 3. * ch)) / p2;
            ch -= (1. - (a + 0.5 * ch).exp() * p2 * p1) / t;
            if !((q - ch).abs() > tol * ch.abs()) { break; }
        }
    }
    ch
}

/// qgamma(p, shape, scale, lower_tail, log_p).
pub fn qgamma(p: f64, alpha: f64, scale: f64, lower_tail: bool, log_p: bool) -> f64 {
    const EPS1: f64 = 1e-2;
    const EPS2: f64 = 5e-7;
    const EPS_N: f64 = 1e-15;
    const MAXIT: i32 = 1000;
    const P_MIN: f64 = 1e-100;
    const P_MAX: f64 = 1. - 1e-14;
    const I420: f64 = 1. / 420.;
    const I2520: f64 = 1. / 2520.;
    const I5040: f64 = 1. / 5040.;

    if let Some(v) = nan_in(&[p, alpha, scale]) { return v; }
    let (mut p, mut log_p) = (p, log_p);
    // R_Q_P01_boundaries(p, 0, Inf)
    if log_p {
        if p > 0. { return f64::NAN; }
        if p == 0. { return if lower_tail { f64::INFINITY } else { 0. }; }
        if p == f64::NEG_INFINITY { return if lower_tail { 0. } else { f64::INFINITY }; }
    } else {
        if p < 0. || p > 1. { return f64::NAN; }
        if p == 0. { return if lower_tail { 0. } else { f64::INFINITY }; }
        if p == 1. { return if lower_tail { f64::INFINITY } else { 0. }; }
    }
    if alpha < 0. || scale <= 0. { return f64::NAN; }
    if alpha == 0. { return 0.; }

    let mut max_it_newton = 1;
    if alpha < 1e-10 { max_it_newton = 7; }

    let mut p_ = dt_qiv(lower_tail, log_p, p);
    let mut g = lgammafn(alpha);
    let mut ch = qchisq_appr(p, 2. * alpha, g, lower_tail, log_p, EPS1);

    'phase2: {
        if !ch.is_finite() {
            // forget about all iterations
            max_it_newton = 0;
            break 'phase2;
        }
        if ch < EPS2 {
            // the correction below is not good here
            max_it_newton = 20;
            break 'phase2;
        }
        if p_ > P_MAX || p_ < P_MIN {
            // did return ML_POSINF or 0; much better:
            max_it_newton = 20;
            break 'phase2;
        }
        // the seven term Taylor series of AS 239
        let c = alpha - 1.;
        let s6 = (120. + c * (346. + 127. * c)) * I5040;
        let ch0 = ch;
        for _ in 1..=MAXIT {
            let q = ch;
            let p1 = 0.5 * ch;
            let p2 = p_ - pgamma_raw(p1, alpha, true, false);
            if !p2.is_finite() || ch <= 0. {
                ch = ch0;
                max_it_newton = 27;
                break 'phase2;
            }
            let t = p2 * (alpha * M_LN2 + g + p1 - c * ch.ln()).exp();
            let b = t / ch;
            let a = 0.5 * t - b * c;
            let s1 = (210. + a * (140. + a * (105. + a * (84. + a * (70. + 60. * a))))) * I420;
            let s2 = (420. + a * (735. + a * (966. + a * (1141. + 1278. * a)))) * I2520;
            let s3 = (210. + a * (462. + a * (707. + 932. * a))) * I2520;
            let s4 = (252. + a * (672. + 1182. * a) + c * (294. + a * (889. + 1740. * a))) * I5040;
            let s5 = (84. + 2264. * a + c * (1175. + 606. * a)) * I2520;
            ch += t * (1. + 0.5 * t * s1 - b * c * (s1 - b * (s2 - b * (s3 - b * (s4 - b * (s5 - b * s6))))));
            if (q - ch).abs() < EPS2 * ch { break 'phase2; }
            if (q - ch).abs() > 0.1 * ch {
                if ch < q { ch = 0.9 * q; } else { ch = 1.1 * q; }
            }
        }
    }

    // END: a final Newton step, or several, on the log scale
    let mut x = 0.5 * scale * ch;
    if max_it_newton != 0 {
        if !log_p {
            p = p.ln();
            log_p = true;
        }
        if x == 0. {
            let one_p = 1. + 1e-7;
            let one_m = 1. - 1e-7;
            x = DBL_MIN;
            p_ = pgamma(x, alpha, scale, lower_tail, log_p);
            if (lower_tail && p_ > p * one_p) || (!lower_tail && p_ < p * one_m) { return 0.; }
        } else {
            p_ = pgamma(x, alpha, scale, lower_tail, log_p);
        }
        if p_ == f64::NEG_INFINITY { return 0.; }
        for i in 1..=max_it_newton {
            let p1 = p_ - p;
            if p1.abs() < (EPS_N * p).abs() { break; }
            g = dgamma(x, alpha, scale, log_p);
            if g == d0(log_p) { break; }
            let mut t = if log_p { p1 * (p_ - g).exp() } else { p1 / g };
            t = if lower_tail { x - t } else { x + t };
            p_ = pgamma(t, alpha, scale, lower_tail, log_p);
            if (p_ - p).abs() > p1.abs() || (i > 1 && (p_ - p).abs() == p1.abs()) { break; }
            x = t;
        }
    }
    x
}

/// qchisq(p, df, lower_tail, log_p).
pub fn qchisq(p: f64, df: f64, lower_tail: bool, log_p: bool) -> f64 { qgamma(p, 0.5 * df, 2.0, lower_tail, log_p) }
