// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The gamma and chi-squared distribution functions of R 4.3.3: follows src/nmath/pgamma.c
//! (logcf, log1pmx, lgamma1p, logspace_add, logspace_sub, pgamma_raw and its parts, pgamma),
//! pchisq.c and dgamma.c.

use super::dbinom::dpois_raw;
use super::dpq::{d0, d1, d_exp, dt0, dt1, log1_exp};
use super::gamma::lgammafn;
use super::pnorm::{dnorm, pnorm};
use super::{fmax2, nan_in, pow, DBL_EPSILON, DBL_MIN, M_LN2};

/// 2^256
const SCALEFACTOR: f64 = 115792089237316195423570985008687907853269984665640564039457584007913129639936.0;
/// M_LN2 * DBL_MAX_EXP / DBL_EPSILON
const M_CUTOFF: f64 = M_LN2 * 1024. / DBL_EPSILON;

/// Continued fraction for sum_{k=0}^Inf x^k/(i+k*d).
fn logcf(x: f64, i: f64, d: f64, eps: f64) -> f64 {
    let mut c1 = 2. * d;
    let mut c2 = i + d;
    let mut c4 = c2 + d;
    let mut a1 = c2;
    let mut b1 = i * (c2 - i * x);
    let mut b2 = d * d * x;
    let mut a2 = c4 * c2 - b2;
    b2 = c4 * b1 - i * b2;

    while (a2 * b1 - a1 * b2).abs() > (eps * b1 * b2).abs() {
        let mut c3 = c2 * c2 * x;
        c2 += d;
        c4 += d;
        a1 = c4 * a2 - c3 * a1;
        b1 = c4 * b2 - c3 * b1;

        c3 = c1 * c1 * x;
        c1 += d;
        c4 += d;
        a2 = c4 * a1 - c3 * a2;
        b2 = c4 * b1 - c3 * b2;

        if b2.abs() > SCALEFACTOR {
            a1 /= SCALEFACTOR;
            b1 /= SCALEFACTOR;
            a2 /= SCALEFACTOR;
            b2 /= SCALEFACTOR;
        } else if b2.abs() < 1. / SCALEFACTOR {
            a1 *= SCALEFACTOR;
            b1 *= SCALEFACTOR;
            a2 *= SCALEFACTOR;
            b2 *= SCALEFACTOR;
        }
    }
    a2 / b2
}

/// log1pmx(x) = log(1+x) - x, accurate also for small x.
pub fn log1pmx(x: f64) -> f64 {
    const MIN_LOG1_VALUE: f64 = -0.79149064;
    if x > 1. || x < MIN_LOG1_VALUE {
        x.ln_1p() - x
    } else {
        let r = x / (2. + x);
        let y = r * r;
        if x.abs() < 1e-2 {
            const TWO: f64 = 2.;
            r * ((((TWO / 9. * y + TWO / 7.) * y + TWO / 5.) * y + TWO / 3.) * y - x)
        } else {
            const TOL_LOGCF: f64 = 1e-14;
            r * (2. * y * logcf(y, 3., 2., TOL_LOGCF) - x)
        }
    }
}

/// lgamma1p(a) = log(gamma(a+1)), accurate also for small a.
pub fn lgamma1p(a: f64) -> f64 {
    if a.abs() >= 0.5 { return lgammafn(a + 1.); }
    const EULERS_CONST: f64 = 0.5772156649015328606065120900824024;
    const N: usize = 40;
    const COEFFS: [f64; 40] = [
        0.3224670334241132182362075833230126e-0,
        0.6735230105319809513324605383715000e-1,
        0.2058080842778454787900092413529198e-1,
        0.7385551028673985266273097291406834e-2,
        0.2890510330741523285752988298486755e-2,
        0.1192753911703260977113935692828109e-2,
        0.5096695247430424223356548135815582e-3,
        0.2231547584535793797614188036013401e-3,
        0.9945751278180853371459589003190170e-4,
        0.4492623673813314170020750240635786e-4,
        0.2050721277567069155316650397830591e-4,
        0.9439488275268395903987425104415055e-5,
        0.4374866789907487804181793223952411e-5,
        0.2039215753801366236781900709670839e-5,
        0.9551412130407419832857179772951265e-6,
        0.4492469198764566043294290331193655e-6,
        0.2120718480555466586923135901077628e-6,
        0.1004322482396809960872083050053344e-6,
        0.4769810169363980565760193417246730e-7,
        0.2271109460894316491031998116062124e-7,
        0.1083865921489695409107491757968159e-7,
        0.5183475041970046655121248647057669e-8,
        0.2483674543802478317185008663991718e-8,
        0.1192140140586091207442548202774640e-8,
        0.5731367241678862013330194857961011e-9,
        0.2759522885124233145178149692816341e-9,
        0.1330476437424448948149715720858008e-9,
        0.6422964563838100022082448087644648e-10,
        0.3104424774732227276239215783404066e-10,
        0.1502138408075414217093301048780668e-10,
        0.7275974480239079662504549924814047e-11,
        0.3527742476575915083615072228655483e-11,
        0.1711991790559617908601084114443031e-11,
        0.8315385841420284819798357793954418e-12,
        0.4042200525289440065536008957032895e-12,
        0.1966475631096616490411045679010286e-12,
        0.9573630387838555763782200936508615e-13,
        0.4664076026428374224576492565974577e-13,
        0.2273736960065972320633279596737272e-13,
        0.1109139947083452201658320007192334e-13,
    ];
    const C: f64 = 0.2273736845824652515226821577978691e-12;
    const TOL_LOGCF: f64 = 1e-14;
    let mut lgam = C * logcf(-a / 2., N as f64 + 2., 1., TOL_LOGCF);
    for i in (0..N).rev() {
        lgam = COEFFS[i] - a * lgam;
    }
    (a * lgam - EULERS_CONST) * a - log1pmx(a)
}

/// logspace_add(logx, logy) = log(exp(logx) + exp(logy)).
pub fn logspace_add(logx: f64, logy: f64) -> f64 { fmax2(logx, logy) + (-(logx - logy).abs()).exp().ln_1p() }

/// logspace_sub(logx, logy) = log(exp(logx) - exp(logy)).
pub fn logspace_sub(logx: f64, logy: f64) -> f64 { logx + log1_exp(logy - logx) }

/// dpois_wrap(x_plus_1, lambda) = dpois(x_plus_1 - 1, lambda).
fn dpois_wrap(x_plus_1: f64, lambda: f64, give_log: bool) -> f64 {
    if !lambda.is_finite() { return d0(give_log); }
    if x_plus_1 > 1. { return dpois_raw(x_plus_1 - 1., lambda, give_log); }
    if lambda > (x_plus_1 - 1.).abs() * M_CUTOFF {
        d_exp(give_log, -lambda - lgammafn(x_plus_1))
    } else {
        let d = dpois_raw(x_plus_1, lambda, give_log);
        if give_log { d + (x_plus_1 / lambda).ln() } else { d * (x_plus_1 / lambda) }
    }
}

/// Abramowitz and Stegun 6.5.29 [right].
fn pgamma_smallx(x: f64, alph: f64, lower_tail: bool, log_p: bool) -> f64 {
    let (mut sum, mut c, mut n) = (0f64, alph, 0f64);
    let mut term;
    loop {
        n += 1.;
        c *= -x / n;
        term = c / (alph + n);
        sum += term;
        if !(term.abs() > DBL_EPSILON * sum.abs()) { break; }
    }
    if lower_tail {
        let f1 = if log_p { sum.ln_1p() } else { 1. + sum };
        let mut f2;
        if alph > 1. {
            f2 = dpois_raw(alph, x, log_p);
            f2 = if log_p { f2 + x } else { f2 * x.exp() };
        } else if log_p {
            f2 = alph * x.ln() - lgamma1p(alph);
        } else {
            f2 = pow(x, alph) / lgamma1p(alph).exp();
        }
        if log_p { f1 + f2 } else { f1 * f2 }
    } else {
        let lf2 = alph * x.ln() - lgamma1p(alph);
        if log_p {
            log1_exp(sum.ln_1p() + lf2)
        } else {
            let f1m1 = sum;
            let f2m1 = lf2.exp_m1();
            -(f1m1 + f2m1 + f1m1 * f2m1)
        }
    }
}

fn pd_upper_series(x: f64, y: f64, log_p: bool) -> f64 {
    let mut y = y;
    let mut term = x / y;
    let mut sum = term;
    loop {
        y += 1.;
        term *= x / y;
        sum += term;
        if !(term > sum * DBL_EPSILON) { break; }
    }
    if log_p { sum.ln() } else { sum }
}

/// Continued fraction for the scaled upper tail.
fn pd_lower_cf(y: f64, d: f64) -> f64 {
    let mut f = 0.0;
    let (mut of, mut f0);
    let (mut i, mut c2, mut c3, mut c4, mut a1, mut b1, mut a2, mut b2);
    const MAX_IT: f64 = 200000.;

    if y == 0. { return 0.; }
    f0 = y / d;
    if (y - 1.).abs() < d.abs() * DBL_EPSILON { return f0; }
    if f0 > 1. { f0 = 1.; }
    c2 = y;
    c4 = d;
    a1 = 0.; b1 = 1.;
    a2 = y; b2 = d;
    while b2 > SCALEFACTOR {
        a1 /= SCALEFACTOR;
        b1 /= SCALEFACTOR;
        a2 /= SCALEFACTOR;
        b2 /= SCALEFACTOR;
    }
    i = 0.;
    of = -1.;
    while i < MAX_IT {
        i += 1.; c2 -= 1.; c3 = i * c2; c4 += 2.;
        a1 = c4 * a2 + c3 * a1;
        b1 = c4 * b2 + c3 * b1;

        i += 1.; c2 -= 1.; c3 = i * c2; c4 += 2.;
        a2 = c4 * a1 + c3 * a2;
        b2 = c4 * b1 + c3 * b2;

        if b2 > SCALEFACTOR {
            a1 /= SCALEFACTOR;
            b1 /= SCALEFACTOR;
            a2 /= SCALEFACTOR;
            b2 /= SCALEFACTOR;
        }
        if b2 != 0. {
            f = a2 / b2;
            if (f - of).abs() <= DBL_EPSILON * fmax2(f0, f.abs()) { return f; }
            of = f;
        }
    }
    f
}

fn pd_lower_series(lambda: f64, y: f64) -> f64 {
    let mut y = y;
    let (mut term, mut sum) = (1f64, 0f64);
    while y >= 1. && term > sum * DBL_EPSILON {
        term *= y / lambda;
        sum += term;
        y -= 1.;
    }
    if y != y.floor() {
        let f = pd_lower_cf(y, lambda + 1. - y);
        sum += term * f;
    }
    sum
}

/// dnorm(x) / pnorm(x, lower_tail); lp = pnorm(x, 0, 1, lower_tail, TRUE).
fn dpnorm(x: f64, lower_tail: bool, lp: f64) -> f64 {
    let (mut x, mut lower_tail) = (x, lower_tail);
    if x < 0. {
        x = -x;
        lower_tail = !lower_tail;
    }
    if x > 10. && !lower_tail {
        let mut term = 1. / x;
        let mut sum = term;
        let x2 = x * x;
        let mut i = 1.;
        loop {
            term *= -i / x2;
            sum += term;
            i += 2.;
            if !(term.abs() > DBL_EPSILON * sum) { break; }
        }
        1. / sum
    } else {
        let d = dnorm(x, 0., 1., false);
        d / lp.exp()
    }
}

/// Asymptotic expansion of the probability that a Poisson variate is <= x.
fn ppois_asymp(x: f64, lambda: f64, lower_tail: bool, log_p: bool) -> f64 {
    const COEFS_A: [f64; 8] = [-1e99, 2. / 3., -4. / 135., 8. / 2835., 16. / 8505., -8992. / 12629925.,
        -334144. / 492567075., 698752. / 1477701225.];
    const COEFS_B: [f64; 8] = [-1e99, 1. / 12., 1. / 288., -139. / 51840., -571. / 2488320., 163879. / 209018880.,
        5246819. / 75246796800., -534703531. / 902961561600.];

    let dfm = lambda - x;
    let pt_ = -log1pmx(dfm / x);
    let mut s2pt = (2. * x * pt_).sqrt();
    if dfm < 0. { s2pt = -s2pt; }

    let mut res12 = 0.;
    let mut res1_term = x.sqrt();
    let mut res1_ig = res1_term;
    let mut res2_term = s2pt;
    let mut res2_ig = res2_term;
    for i in 1..8 {
        res12 += res1_ig * COEFS_A[i];
        res12 += res2_ig * COEFS_B[i];
        res1_term *= pt_ / i as f64;
        res2_term *= 2. * pt_ / (2 * i + 1) as f64;
        res1_ig = res1_ig / x + res1_term;
        res2_ig = res2_ig / x + res2_term;
    }

    let mut elfb = x;
    let mut elfb_term = 1.;
    for i in 1..8 {
        elfb += elfb_term * COEFS_B[i];
        elfb_term /= x;
    }
    if !lower_tail { elfb = -elfb; }
    let f = res12 / elfb;
    let np = pnorm(s2pt, 0.0, 1.0, !lower_tail, log_p);
    if log_p {
        let n_d_over_p = dpnorm(s2pt, !lower_tail, np);
        np + (f * n_d_over_p).ln_1p()
    } else {
        let nd = dnorm(s2pt, 0., 1., log_p);
        np + f * nd
    }
}

/// pgamma_raw(x, alph, lower_tail, log_p): x and alph are not NaN and alph > 0.
pub(crate) fn pgamma_raw(x: f64, alph: f64, lower_tail: bool, log_p: bool) -> f64 {
    if x <= 0. { return dt0(lower_tail, log_p); }
    if x >= f64::INFINITY { return dt1(lower_tail, log_p); }

    let res;
    if x < 1. {
        res = pgamma_smallx(x, alph, lower_tail, log_p);
    } else if x <= alph - 1. && x < 0.8 * (alph + 50.) {
        // incl. large alph compared to x
        let sum = pd_upper_series(x, alph, log_p);
        let d = dpois_wrap(alph, x, log_p);
        res = if !lower_tail {
            if log_p { log1_exp(d + sum) } else { 1. - d * sum }
        } else if log_p { sum + d } else { sum * d };
    } else if alph - 1. < x && alph < 0.8 * (x + 50.) {
        // incl. large x compared to alph
        let mut sum;
        let d = dpois_wrap(alph, x, log_p);
        if alph < 1. {
            if x * DBL_EPSILON > 1. - alph {
                sum = d1(log_p);
            } else {
                let f = pd_lower_cf(alph, x - (alph - 1.)) * x / alph;
                sum = if log_p { f.ln() } else { f };
            }
        } else {
            sum = pd_lower_series(x, alph - 1.);
            sum = if log_p { sum.ln_1p() } else { 1. + sum };
        }
        res = if !lower_tail {
            if log_p { sum + d } else { sum * d }
        } else if log_p { log1_exp(d + sum) } else { 1. - d * sum };
    } else {
        // x >= 1 and x fairly near alph
        res = ppois_asymp(alph - 1., x, !lower_tail, log_p);
    }
    // near DBL_MIN much accuracy is lost to underflow: redo on the log scale
    if !log_p && res < DBL_MIN / DBL_EPSILON {
        pgamma_raw(x, alph, lower_tail, true).exp()
    } else {
        res
    }
}

/// pgamma(x, shape, scale, lower_tail, log_p).
pub fn pgamma(x: f64, alph: f64, scale: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[x, alph, scale]) { return v; }
    if alph < 0. || scale <= 0. { return f64::NAN; }
    let x = x / scale;
    if x.is_nan() { return x; }
    if alph == 0. { return if x <= 0. { dt0(lower_tail, log_p) } else { dt1(lower_tail, log_p) }; }
    pgamma_raw(x, alph, lower_tail, log_p)
}

/// pchisq(x, df, lower_tail, log_p).
pub fn pchisq(x: f64, df: f64, lower_tail: bool, log_p: bool) -> f64 { pgamma(x, df / 2., 2., lower_tail, log_p) }

/// dgamma(x, shape, scale, give_log).
pub fn dgamma(x: f64, shape: f64, scale: f64, give_log: bool) -> f64 {
    if let Some(v) = nan_in(&[x, shape, scale]) { return v; }
    if shape < 0. || scale <= 0. { return f64::NAN; }
    if x < 0. { return d0(give_log); }
    if shape == 0. { return if x == 0. { f64::INFINITY } else { d0(give_log) }; }
    if x == 0. {
        if shape < 1. { return f64::INFINITY; }
        if shape > 1. { return d0(give_log); }
        return if give_log { -scale.ln() } else { 1. / scale };
    }
    let pr;
    if shape < 1. {
        pr = dpois_raw(shape, x / scale, give_log);
        return if give_log {
            pr + if (shape / x).is_finite() { (shape / x).ln() } else { shape.ln() - x.ln() }
        } else {
            pr * shape / x
        };
    }
    pr = dpois_raw(shape - 1., x / scale, give_log);
    if give_log { pr - scale.ln() } else { pr / scale }
}
