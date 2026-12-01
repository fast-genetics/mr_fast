// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Quantiles of the beta and F distributions of R 4.3.3: follows src/nmath/qbeta.c (qbeta,
//! qbeta_raw) and qf.c. The labels of the C code (maybe_swap, L_Newton, L_converged, L_return)
//! are the states of a loop here. The C code warns when the iteration does not reach full
//! precision; this code returns the same value without the warning.

use super::dpq::{d_half, dt0, dt1, dt_civ, dt_clog, dt_log, dt_qiv, log1_exp};
use super::gamma::lbeta;
use super::pbeta::pbeta_raw;
use super::qgamma::qchisq;
use super::{fmax2, fmin2, nan_in, pow, r_pow_di, DBL_MIN, M_LN2};

/// qbeta(p, shape1, shape2, lower_tail, log_p); the C argument names are (alpha, p, q).
pub fn qbeta(alpha: f64, p: f64, q: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[alpha, p, q]) { return v; }
    if p < 0. || q < 0. { return f64::NAN; }
    // swap_01 = MLOGICAL_NA, log_q_cut = USE_LOG_X_CUTOFF = -5, n_N = n_NEWTON_FREE = 4
    qbeta_raw(alpha, p, q, lower_tail, log_p, None, -5., 4).0
}

const DBL_VERY_MIN: f64 = DBL_MIN / 4.;
const DBL_LOG_V_MIN: f64 = M_LN2 * (-1021. - 2.);
const FPU: f64 = 3e-308;
const ACU_MIN: f64 = 1e-300;
const P_LO: f64 = FPU;
const P_HI: f64 = 1. - 2.22e-16;
const CONST1: f64 = 2.30753;
const CONST2: f64 = 0.27061;
const CONST3: f64 = 0.99229;
const CONST4: f64 = 0.04481;
/// M_LN2 * (1 - DBL_MANT_DIG)
const LOG_EPS_C: f64 = M_LN2 * (1. - 53.);

enum State { MaybeSwap, Newton, Converged, Return }

/// qbeta_raw(alpha, p, q, lower_tail, log_p, swap_01, log_q_cut, n_N, qb): returns (qb[0], qb[1]).
/// swap_01 = None stands for MLOGICAL_NA (the function chooses).
pub(crate) fn qbeta_raw(alpha: f64, p: f64, q: f64, lower_tail: bool, log_p: bool, swap_01: Option<bool>,
                        log_q_cut: f64, n_n: i32) -> (f64, f64) {
    let swap_choose = swap_01.is_none();
    let mut swap_tail;
    let give_log_q = log_q_cut == f64::INFINITY;
    let mut use_log_x = give_log_q;
    let mut add_n_step = true;
    let (mut a, mut la, mut pp, mut qq) = (0f64, 0f64, 0f64, 0f64);
    let (mut r, mut t) = (0f64, 0f64);
    let (mut g, mut w): (f64, f64);
    let mut y = -1f64;
    let (mut u, mut xinbta) = (0f64, 0f64);

    let q_0 = if give_log_q { (f64::NEG_INFINITY, 0.) } else { (0., 1.) };
    let q_1 = if give_log_q { (0., f64::NEG_INFINITY) } else { (1., 0.) };
    let q_half = if give_log_q { (-M_LN2, -M_LN2) } else { (0.5, 0.5) };

    if alpha == dt0(lower_tail, log_p) { return q_0; }
    if alpha == dt1(lower_tail, log_p) { return q_1; }
    if (log_p && alpha > 0.) || (!log_p && (alpha < 0. || alpha > 1.)) { return (f64::NAN, f64::NAN); }

    // p == 0, q == 0 or infinite: point masses
    if p == 0. || q == 0. || !p.is_finite() || !q.is_finite() {
        if p == 0. && q == 0. {
            if alpha < d_half(log_p) { return q_0; }
            if alpha > d_half(log_p) { return q_1; }
            return q_half;
        } else if p == 0. || p / q == 0. {
            return q_0;
        } else if q == 0. || q / p == 0. {
            return q_1;
        }
        return q_half;
    }

    let p_ = dt_qiv(lower_tail, log_p, alpha);
    let logbeta = lbeta(p, q);
    swap_tail = match swap_01 { None => p_ > 0.5, Some(s) => s };

    let mut n_maybe_swaps = 0;
    let (mut acu, mut tx) = (0f64, 0f64);
    let (mut u0, mut rp): (f64, f64);
    let mut u_n = 1f64;
    let (mut wprev, mut prev, mut adj): (f64, f64, f64);
    let mut state = State::MaybeSwap;

    loop {
        match state {
            State::MaybeSwap => {
                if swap_tail {
                    a = dt_civ(lower_tail, log_p, alpha);
                    la = dt_clog(lower_tail, log_p, alpha);
                    pp = q; qq = p;
                } else {
                    a = p_;
                    la = dt_log(lower_tail, log_p, alpha);
                    pp = p; qq = q;
                }
                n_maybe_swaps += 1;

                // the accuracy of the Newton iteration
                acu = fmax2(ACU_MIN, pow(10., -13. - 2.5 / (pp * pp) - 0.5 / (a * a)));
                u0 = (la + pp.ln() + logbeta) / pp;
                rp = pp * (1. - qq) / (pp + 1.);
                t = 0.2;
                let u0_maybe = M_LN2 * -1021. < u0 && u0 < -0.01;
                u_n = 1.;
                if u0_maybe && u0 < (t * LOG_EPS_C - (pp * (1. - qq) * (2. - qq) / (2. * (pp + 2.))).abs().ln()) / 2. {
                    // the approximation of u1 is "full precision"
                    rp = rp * u0.exp();
                    if rp > -1. { u = u0 - rp.ln_1p() / pp; } else { u = u0; }
                    xinbta = u.exp();
                    tx = xinbta;
                    use_log_x = true;
                    state = State::Newton;
                    continue;
                }

                // the initial approximation y, AS 109 / AS 64
                r = (-2. * la).sqrt();
                y = r - (CONST1 + CONST2 * r) / (1. + (CONST3 + CONST4 * r) * r);

                if pp > 1. && qq > 1. {
                    r = (y * y - 3.) / 6.;
                    let s = 1. / (pp + pp - 1.);
                    t = 1. / (qq + qq - 1.);
                    let h = 2. / (s + t);
                    w = y * (h + r).sqrt() / h - (t - s) * (r + 5. / 6. - 2. / (3. * h));
                    if w > 300. {
                        // exp(w + w) is huge or overflows
                        t = w + w + qq.ln() - pp.ln();
                        u = if t <= 18. { -t.exp().ln_1p() } else { -t - (-t).exp() };
                        xinbta = u.exp();
                    } else {
                        xinbta = pp / (pp + qq * (w + w).exp());
                        u = -(qq / pp * (w + w).exp()).ln_1p();
                    }
                } else {
                    // one or both of pp, qq <= 1
                    r = qq + qq;
                    t = 1. / (3. * qq.sqrt());
                    t = r * r_pow_di(1. + t * (-t + y), 3);
                    let s = 4. * pp + r - 2.;
                    if t == 0. || (t < 0. && s >= t) {
                        let l1ma = if swap_tail { dt_log(lower_tail, log_p, alpha) } else { dt_clog(lower_tail, log_p, alpha) };
                        let xx = (l1ma + qq.ln() + logbeta) / qq;
                        if xx <= 0. {
                            xinbta = -xx.exp_m1();
                            u = log1_exp(xx);
                        } else {
                            // 1 - exp(xx) would be negative: use the other approximation
                            let r_ = rp * u0.exp();
                            if r_ > -1. { u = u0 - r_.ln_1p() / pp; } else { u = u0; }
                            xinbta = u.exp();
                        }
                    } else {
                        t = s / t;
                        if t <= 1. {
                            u = u0;
                            xinbta = u.exp();
                        } else {
                            xinbta = 1. - 2. / (t + 1.);
                            u = (-2. / (t + 1.)).ln_1p();
                        }
                    }
                }

                // swap the tail after all?
                if swap_choose
                    && ((swap_tail && u >= -log_q_cut.exp())
                        || (!swap_tail && u >= -(4. * log_q_cut).exp() && pp / qq < 1000.))
                {
                    swap_tail = !swap_tail;
                    if swap_tail {
                        a = dt_civ(lower_tail, log_p, alpha);
                        la = dt_clog(lower_tail, log_p, alpha);
                        pp = q; qq = p;
                    } else {
                        a = p_;
                        la = dt_log(lower_tail, log_p, alpha);
                        pp = p; qq = q;
                    }
                    // we could redo computations above, but this should be stable
                    u = log1_exp(u);
                    xinbta = u.exp();
                }

                if !use_log_x { use_log_x = u < log_q_cut; }
                let bad_u = !u.is_finite();
                let bad_init = bad_u || xinbta > P_HI;
                tx = xinbta;

                // is the quantile left of the smallest positive argument?
                if bad_u || u < log_q_cut {
                    w = pbeta_raw(DBL_VERY_MIN, pp, qq, true, log_p);
                    if w > (if log_p { la } else { a }) {
                        if log_p || (w - a).abs() < (0. - a).abs() {
                            tx = DBL_VERY_MIN;
                            u_n = DBL_LOG_V_MIN;
                        } else {
                            tx = 0.;
                            u_n = f64::NEG_INFINITY;
                        }
                        use_log_x = log_p;
                        add_n_step = false;
                        state = State::Return;
                        continue;
                    } else if u < DBL_LOG_V_MIN {
                        u = DBL_LOG_V_MIN;
                        xinbta = DBL_VERY_MIN;
                    }
                }

                // a sane initial value
                if bad_init && !(use_log_x && tx > 0.) {
                    if u == f64::NEG_INFINITY {
                        u = M_LN2 * -1021.;
                        xinbta = DBL_MIN;
                    } else {
                        xinbta = if xinbta > 1.1 { 0.5 } else if xinbta < P_LO { u.exp() } else { P_HI };
                        if bad_u { u = xinbta.ln(); }
                    }
                }
                state = State::Newton;
            }

            State::Newton => {
                // a modified Newton-Raphson iteration
                r = 1. - pp;
                t = 1. - qq;
                wprev = 0.;
                prev = 1.;
                adj = 1.;
                let mut next = None;

                if use_log_x {
                    // on the scale u = log(x)
                    'outer: for i_pb in 0..1000 {
                        y = pbeta_raw(xinbta, pp, qq, true, true);
                        w = if y == f64::NEG_INFINITY {
                            0.
                        } else {
                            (y - la) * (y - u + logbeta + r * u + t * log1_exp(u)).exp()
                        };
                        if !w.is_finite() {
                            if n_maybe_swaps <= 1 {
                                next = Some(State::MaybeSwap);
                                break 'outer;
                            }
                            return (f64::NAN, f64::NAN);
                        }
                        if i_pb >= n_n && w * wprev <= 0. { prev = fmax2(adj.abs(), FPU); }
                        g = 1.;
                        for _ in 0..1000 {
                            adj = g * w;
                            // take full Newton steps at the beginning; only then safe guard
                            if adj.abs() < prev {
                                u_n = u - adj;
                                if u_n <= 0. {
                                    if prev <= acu || w.abs() <= acu {
                                        next = Some(State::Converged);
                                        break 'outer;
                                    }
                                    break;
                                }
                            }
                            g /= 3.;
                        }
                        let d = fmin2(adj.abs(), (u_n - u).abs());
                        if d <= 4e-16 * (u_n + u).abs() {
                            next = Some(State::Converged);
                            break 'outer;
                        }
                        u = u_n;
                        xinbta = u.exp();
                        wprev = w;
                    }
                } else {
                    'outer: for i_pb in 0..1000 {
                        y = pbeta_raw(xinbta, pp, qq, true, log_p);
                        w = if log_p {
                            (y - la) * (y + logbeta + r * xinbta.ln() + t * (-xinbta).ln_1p()).exp()
                        } else {
                            (y - a) * (logbeta + r * xinbta.ln() + t * (-xinbta).ln_1p()).exp()
                        };
                        if !w.is_finite() {
                            if n_maybe_swaps <= 2 {
                                if !log_p && n_maybe_swaps == 2 { use_log_x = true; }
                                if !log_p || n_maybe_swaps <= 1 {
                                    next = Some(State::MaybeSwap);
                                    break 'outer;
                                }
                            }
                            return (f64::NAN, f64::NAN);
                        }
                        if i_pb >= n_n && w * wprev <= 0. { prev = fmax2(adj.abs(), FPU); }
                        g = 1.;
                        for _ in 0..1000 {
                            adj = g * w;
                            if i_pb < n_n || adj.abs() < prev {
                                tx = xinbta - adj;
                                if 0. <= tx && tx <= 1. {
                                    if prev <= acu || w.abs() <= acu {
                                        next = Some(State::Converged);
                                        break 'outer;
                                    }
                                    if tx != 0. && tx != 1. { break; }
                                }
                            }
                            g /= 3.;
                        }
                        if (tx - xinbta).abs() <= 4e-16 * (tx + xinbta) {
                            next = Some(State::Converged);
                            break 'outer;
                        }
                        xinbta = tx;
                        if tx == 0. { break; }
                        wprev = w;
                    }
                }
                state = match next {
                    Some(s) => s,
                    // no convergence (the C code warns here)
                    None => State::Converged,
                };
            }

            State::Converged => {
                let log_ = log_p || use_log_x;
                if (log_ && y == f64::NEG_INFINITY) || (!log_ && y == 0.) {
                    // y = 0 is at the boundary
                    w = pbeta_raw(DBL_VERY_MIN, pp, qq, true, log_);
                    if log_ || (w - a).abs() <= (y - a).abs() {
                        tx = DBL_VERY_MIN;
                        u_n = DBL_LOG_V_MIN;
                    }
                    add_n_step = false;
                }
                // (otherwise the C code may warn that the result is not accurate; the value is the same)
                state = State::Return;
            }

            State::Return => {
                if give_log_q {
                    let rr = log1_exp(u_n);
                    return if swap_tail { (rr, u_n) } else { (u_n, rr) };
                }
                if use_log_x {
                    if add_n_step {
                        // a final Newton step on the x scale
                        if u_n != 1. { xinbta = u_n.exp(); }
                        y = pbeta_raw(xinbta, pp, qq, true, log_p);
                        w = if log_p {
                            (y - la) * (y + logbeta + r * xinbta.ln() + t * (-xinbta).ln_1p()).exp()
                        } else {
                            (y - a) * (logbeta + r * xinbta.ln() + t * (-xinbta).ln_1p()).exp()
                        };
                        tx = if w.is_finite() { xinbta - w } else { xinbta };
                    } else {
                        return if swap_tail { (-u_n.exp_m1(), u_n.exp()) } else { (u_n.exp(), -u_n.exp_m1()) };
                    }
                }
                return if swap_tail { (1. - tx, tx) } else { (tx, 1. - tx) };
            }
        }
    }
}

/// qf(p, df1, df2, lower_tail, log_p).
pub fn qf(p: f64, df1: f64, df2: f64, lower_tail: bool, log_p: bool) -> f64 {
    if let Some(v) = nan_in(&[p, df1, df2]) { return v; }
    if df1 <= 0. || df2 <= 0. { return f64::NAN; }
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
    // the extreme degrees of freedom go through qchisq
    if df1 <= df2 && df2 > 4e5 {
        if !df1.is_finite() { return 1.; }
        return qchisq(p, df1, lower_tail, log_p) / df1;
    } else if df1 > 4e5 {
        return df2 / qchisq(p, df2, !lower_tail, log_p);
    }
    let r = (1. / qbeta(p, df2 / 2., df1 / 2., !lower_tail, log_p) - 1.) * (df2 / df1);
    if r.is_nan() { f64::NAN } else { r }
}
