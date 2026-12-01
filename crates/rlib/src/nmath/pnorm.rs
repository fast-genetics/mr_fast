// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The normal distribution of R 4.3.3: follows src/nmath/pnorm.c (pnorm5, pnorm_both),
//! qnorm.c (qnorm5, with the branch for r > 27 that R 4.3.0 introduced) and dnorm.c (dnorm4).

use super::dpq::{d0, d1, dt0, dt1, dt_civ, dt_qiv};
use super::{ldexp, nan_in, r_forceint, DBL_EPSILON, DBL_MAX, M_1_SQRT_2PI, M_2PI, M_LN2, M_LN_SQRT_2PI, M_SQRT2, M_SQRT_32};

/// pnorm(x, mean, sd, lower_tail, log_p).
pub fn pnorm(x: f64, mu: f64, sigma: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[x, mu, sigma]) { return v; }
    if !x.is_finite() && mu == x { return f64::NAN; }
    if sigma <= 0. {
        if sigma < 0. { return f64::NAN; }
        return if x < mu { dt0(lower_tail, log_p) } else { dt1(lower_tail, log_p) };
    }
    let p = (x - mu) / sigma;
    if !p.is_finite() { return if x < mu { dt0(lower_tail, log_p) } else { dt1(lower_tail, log_p) }; }
    let (cum, ccum) = pnorm_both(p, if lower_tail { 0 } else { 1 }, log_p);
    if lower_tail { cum } else { ccum }
}

/// pnorm_both(x, &cum, &ccum, i_tail, log_p): i_tail 0 = lower, 1 = upper, 2 = both. Returns
/// (cum, ccum); the one that was not asked for holds what the C code leaves in it.
pub fn pnorm_both(x: f64, i_tail: i32, log_p: bool) -> (f64, f64) {
    const A: [f64; 5] = [2.2352520354606839287, 161.02823106855587881, 1067.6894854603709582, 18154.981253343561249,
        0.065682337918207449113];
    const B: [f64; 4] = [47.20258190468824187, 976.09855173777669322, 10260.932208618978205, 45507.789335026729956];
    const C: [f64; 9] = [0.39894151208813466764, 8.8831497943883759412, 93.506656132177855979, 597.27027639480026226,
        2494.5375852903726711, 6848.1904505362823326, 11602.651437647350124, 9842.7148383839780218,
        1.0765576773720192317e-8];
    const D: [f64; 8] = [22.266688044328115691, 235.38790178262499861, 1519.377599407554805, 6485.558298266760755,
        18615.571640885098091, 34900.952721145977266, 38912.003286093271411, 19685.429676859990727];
    const P: [f64; 6] = [0.21589853405795699, 0.1274011611602473639, 0.022235277870649807, 0.001421619193227893466,
        2.9112874951168792e-5, 0.02307344176494017303];
    const Q: [f64; 5] = [1.28426009614491121, 0.468238212480865118, 0.0659881378689285515, 0.00378239633202758244,
        7.29751555083966205e-5];

    if x.is_nan() { return (x, x); }
    let (mut cum, mut ccum) = (0f64, 0f64);
    let (mut xden, mut xnum, mut temp, xsq);
    let eps = DBL_EPSILON * 0.5;
    let lower = i_tail != 1;
    let upper = i_tail != 0;

    // do_del of the C code, for X = y or X = x
    let do_del = |xx: f64, temp: f64, cum: &mut f64, ccum: &mut f64| {
        let xsq = ldexp(ldexp(xx, 4).trunc(), -4);
        let del = (xx - xsq) * (xx + xsq);
        if log_p {
            *cum = (-xsq * ldexp(xsq, -1)) - ldexp(del, -1) + temp.ln();
            if (lower && x > 0.) || (upper && x <= 0.) {
                *ccum = (-(-xsq * ldexp(xsq, -1)).exp() * (-ldexp(del, -1)).exp() * temp).ln_1p();
            }
        } else {
            *cum = (-xsq * ldexp(xsq, -1)).exp() * (-ldexp(del, -1)).exp() * temp;
            *ccum = 1.0 - *cum;
        }
    };

    let y = x.abs();
    if y <= 0.67448975 {
        if y > eps {
            xsq = x * x;
            xnum = A[4] * xsq;
            xden = xsq;
            for i in 0..3 {
                xnum = (xnum + A[i]) * xsq;
                xden = (xden + B[i]) * xsq;
            }
        } else {
            xnum = 0.0;
            xden = 0.0;
        }
        temp = x * (xnum + A[3]) / (xden + B[3]);
        if lower { cum = 0.5 + temp; }
        if upper { ccum = 0.5 - temp; }
        if log_p {
            if lower { cum = cum.ln(); }
            if upper { ccum = ccum.ln(); }
        }
    } else if y <= M_SQRT_32 {
        // 0.674.. < |x| <= sqrt(32)
        xnum = C[8] * y;
        xden = y;
        for i in 0..7 {
            xnum = (xnum + C[i]) * y;
            xden = (xden + D[i]) * y;
        }
        temp = (xnum + C[7]) / (xden + D[7]);
        do_del(y, temp, &mut cum, &mut ccum);
        if x > 0. {
            // swap_tail
            temp = cum;
            if lower { cum = ccum; }
            ccum = temp;
        }
    } else if (log_p && y < 1e170) || (lower && -37.5193 < x && x < 8.2924) || (upper && -8.2924 < x && x < 37.5193) {
        // x in (-37.5, -5.657) or (5.657, 37.5), further out on the log scale
        xsq = 1.0 / (x * x);
        xnum = P[5] * xsq;
        xden = xsq;
        for i in 0..4 {
            xnum = (xnum + P[i]) * xsq;
            xden = (xden + Q[i]) * xsq;
        }
        temp = xsq * (xnum + P[4]) / (xden + Q[4]);
        temp = (M_1_SQRT_2PI - temp) / y;
        do_del(x, temp, &mut cum, &mut ccum);
        if x > 0. {
            temp = cum;
            if lower { cum = ccum; }
            ccum = temp;
        }
    } else if x > 0. {
        cum = d1(log_p);
        ccum = d0(log_p);
    } else {
        cum = d0(log_p);
        ccum = d1(log_p);
    }
    (cum, ccum)
}

/// qnorm(p, mean, sd, lower_tail, log_p).
pub fn qnorm(p: f64, mu: f64, sigma: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[p, mu, sigma]) { return v; }
    // R_Q_P01_boundaries(p, -Inf, Inf)
    if log_p {
        if p > 0. { return f64::NAN; }
        if p == 0. { return if lower_tail { f64::INFINITY } else { f64::NEG_INFINITY }; }
        if p == f64::NEG_INFINITY { return if lower_tail { f64::NEG_INFINITY } else { f64::INFINITY }; }
    } else {
        if p < 0. || p > 1. { return f64::NAN; }
        if p == 0. { return if lower_tail { f64::NEG_INFINITY } else { f64::INFINITY }; }
        if p == 1. { return if lower_tail { f64::INFINITY } else { f64::NEG_INFINITY }; }
    }
    if sigma < 0. { return f64::NAN; }
    if sigma == 0. { return mu; }

    let p_ = dt_qiv(lower_tail, log_p, p);
    let q = p_ - 0.5;
    let mut r;
    let mut val;

    if q.abs() <= 0.425 {
        r = 0.180625 - q * q;
        val = q * (((((((r * 2509.0809287301226727 +
                       33430.575583588128105) * r + 67265.770927008700853) * r +
                     45921.953931549871457) * r + 13731.693765509461125) * r +
                   1971.5909503065514427) * r + 133.14166789178437745) * r +
                 3.387132872796366608)
            / (((((((r * 5226.495278852854561 +
                     28729.085735721942674) * r + 39307.89580009271061) * r +
                   21213.794301586595867) * r + 5394.1960214247511077) * r +
                 687.1870074920579083) * r + 42.313330701600911252) * r + 1.);
    } else {
        let lp = if log_p && ((lower_tail && q <= 0.) || (!lower_tail && q > 0.)) {
            p
        } else {
            (if q > 0. { dt_civ(lower_tail, log_p, p) } else { p_ }).ln()
        };
        r = (-lp).sqrt();
        if r <= 5. {
            r += -1.6;
            val = (((((((r * 7.7454501427834140764e-4 +
                       0.0227238449892691845833) * r + 0.24178072517745061177) *
                     r + 1.27045825245236838258) * r +
                    3.64784832476320460504) * r + 5.7694972214606914055) *
                  r + 4.6303378461565452959) * r +
                 1.42343711074968357734)
                / (((((((r *
                         1.05075007164441684324e-9 + 5.475938084995344946e-4) *
                        r + 0.0151986665636164571966) * r +
                       0.14810397642748007459) * r + 0.68976733498510000455) *
                     r + 1.6763848301838038494) * r +
                    2.05319162663775882187) * r + 1.);
        } else if r <= 27. {
            r += -5.;
            val = (((((((r * 2.01033439929228813265e-7 +
                       2.71155556874348757815e-5) * r +
                      0.0012426609473880784386) * r + 0.026532189526576123093) *
                    r + 0.29656057182850489123) * r +
                   1.7848265399172913358) * r + 5.4637849111641143699) *
                 r + 6.6579046435011037772)
                / (((((((r *
                         2.04426310338993978564e-15 + 1.4215117583164458887e-7) *
                        r + 1.8463183175100546818e-5) * r +
                       7.868691311456132591e-4) * r + 0.0148753612908506148525)
                     * r + 0.13692988092273580531) * r +
                    0.59983220655588793769) * r + 1.);
        } else if r >= 6.4e8 {
            // p is so close to 0 or 1 that the zeroth order formula is used
            val = r * M_SQRT2;
        } else {
            let s2 = -ldexp(lp, 1);
            let mut x2 = s2 - (M_2PI * s2).ln();
            if r < 36000. {
                x2 = s2 - (M_2PI * x2).ln() - 2. / (2. + x2);
                if r < 840. {
                    x2 = s2 - (M_2PI * x2).ln() + 2. * (-(1. - 1. / (4. + x2)) / (2. + x2)).ln_1p();
                    if r < 109. {
                        x2 = s2 - (M_2PI * x2).ln() + 2. * (-(1. - (1. - 5. / (6. + x2)) / (4. + x2)) / (2. + x2)).ln_1p();
                        if r < 55. {
                            x2 = s2 - (M_2PI * x2).ln()
                                + 2. * (-(1. - (1. - (5. - 9. / (8. + x2)) / (6. + x2)) / (4. + x2)) / (2. + x2)).ln_1p();
                        }
                    }
                }
            }
            val = x2.sqrt();
        }
        if q < 0.0 { val = -val; }
    }
    mu + sigma * val
}

/// dnorm(x, mean, sd, give_log).
pub fn dnorm(x: f64, mu: f64, sigma: f64, give_log: bool) -> f64 {
    if let Some(v) = nan_in(&[x, mu, sigma]) { return v; }
    if sigma < 0. { return f64::NAN; }
    if !sigma.is_finite() { return d0(give_log); }
    if !x.is_finite() && mu == x { return f64::NAN; }
    if sigma == 0. { return if x == mu { f64::INFINITY } else { d0(give_log) }; }
    let mut x = (x - mu) / sigma;
    if !x.is_finite() { return d0(give_log); }
    x = x.abs();
    if x >= 2. * DBL_MAX.sqrt() { return d0(give_log); }
    if give_log { return -(M_LN_SQRT_2PI + 0.5 * x * x + sigma.ln()); }
    if x < 5. { return M_1_SQRT_2PI * (-0.5 * x * x).exp() / sigma; }
    // sqrt(-2 * M_LN2 * (DBL_MIN_EXP + 1 - DBL_MANT_DIG)): beyond it the density is zero
    if x > (-2. * M_LN2 * (-1021. + 1. - 53.)).sqrt() { return 0.; }
    // x = x1 + x2 with |x2| <= 2^-16, so that x1*x1 is exact
    let x1 = ldexp(r_forceint(ldexp(x, 16)), -16);
    let x2 = x - x1;
    M_1_SQRT_2PI / sigma * ((-0.5 * x1 * x1).exp() * ((-0.5 * x2 - x1) * x2).exp())
}
