// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's own maths library (src/nmath of R 4.3.3), the functions the originals of mr_fast reach.
//! Every function follows its C file statement by statement, so that the result has the same
//! bits as R's on a platform with the same C library. The transcendental functions (`exp`, `ln`,
//! `powf`, `ln_1p`, `exp_m1`, `sin`, ...) are the system's, as they are for R.
//!
//! Signatures are those of the C functions (`pnorm(x, mean, sd, lower_tail, log_p)`). A domain
//! error returns NaN, as in C; R's vectorised wrappers then warn once per call with
//! [`WARN_NANS`] when a result is NaN and none of its arguments was. Warnings that the C code
//! prints about precision or convergence (for example from `qbeta`) are not reproduced.
//!
//! Also here: R's `^` (`r_pow`, `r_pow_di` of src/main/arithmetic.c), `fmax2`, `fmin2`.

mod bd0_scale;
mod dbinom;
mod gamma;
mod pbeta;
mod pgamma;
mod pnorm;
mod qbeta;
mod qgamma;
pub mod tests_stat;
mod toms708;

pub use dbinom::{dbinom, dbinom_raw, dpois, dpois_raw};
pub use gamma::{bd0, beta, gammafn, lbeta, lgammacor, lgammafn, stirlerr};
pub use pbeta::{pbeta, pbeta_raw, pbinom, pf, pt};
pub use pgamma::{dgamma, lgamma1p, log1pmx, logspace_add, logspace_sub, pchisq, pgamma};
pub use pnorm::{dnorm, pnorm, pnorm_both, qnorm};
pub use qbeta::{qbeta, qf};
pub use qgamma::{qchisq, qgamma};

/// The warning of R's vectorised d/p/q functions when a NaN is made from arguments without one.
pub const WARN_NANS: &str = "NaNs produced";

pub(crate) const M_LN2: f64 = 0.693147180559945309417232121458;
pub(crate) const M_PI: f64 = 3.141592653589793238462643383280;
pub(crate) const M_2PI: f64 = 6.283185307179586476925286766559;
pub(crate) const M_SQRT2: f64 = 1.414213562373095048801688724210;
pub(crate) const M_SQRT_32: f64 = 5.656854249492380195206754896838;
pub(crate) const M_SQRT_PI: f64 = 1.772453850905516027298167483341;
pub(crate) const M_1_SQRT_2PI: f64 = 0.398942280401432677939946059934;
pub(crate) const M_LN_2PI: f64 = 1.837877066409345483560659472811;
pub(crate) const M_LN_SQRT_2PI: f64 = 0.918938533204672741780329736406;
pub(crate) const M_LN_SQRT_PID2: f64 = 0.225791352644727432363097614947;
pub(crate) const DBL_MIN: f64 = f64::MIN_POSITIVE;
pub(crate) const DBL_MAX: f64 = f64::MAX;
pub(crate) const DBL_EPSILON: f64 = f64::EPSILON;

/// The macros of dpq.h. `lower` is lower_tail, `lg` is log_p (give_log for densities).
pub(crate) mod dpq {
    use super::M_LN2;
    pub fn d0(lg: bool) -> f64 { if lg { f64::NEG_INFINITY } else { 0. } }
    pub fn d1(lg: bool) -> f64 { if lg { 0. } else { 1. } }
    pub fn dt0(lower: bool, lg: bool) -> f64 { if lower { d0(lg) } else { d1(lg) } }
    pub fn dt1(lower: bool, lg: bool) -> f64 { if lower { d1(lg) } else { d0(lg) } }
    pub fn d_half(lg: bool) -> f64 { if lg { -M_LN2 } else { 0.5 } }
    pub fn d_lval(lower: bool, p: f64) -> f64 { if lower { p } else { 0.5 - p + 0.5 } }
    pub fn d_cval(lower: bool, p: f64) -> f64 { if lower { 0.5 - p + 0.5 } else { p } }
    pub fn d_exp(lg: bool, x: f64) -> f64 { if lg { x } else { x.exp() } }
    pub fn d_log(lg: bool, p: f64) -> f64 { if lg { p } else { p.ln() } }
    /// log(1 - exp(x)) for x <= 0.
    pub fn log1_exp(x: f64) -> f64 { if x > -M_LN2 { (-x.exp_m1()).ln() } else { (-x.exp()).ln_1p() } }
    pub fn d_lexp(lg: bool, x: f64) -> f64 { if lg { log1_exp(x) } else { (-x).ln_1p() } }
    pub fn dt_qiv(lower: bool, lg: bool, p: f64) -> f64 {
        if lg { if lower { p.exp() } else { -p.exp_m1() } } else { d_lval(lower, p) }
    }
    pub fn dt_civ(lower: bool, lg: bool, p: f64) -> f64 {
        if lg { if lower { -p.exp_m1() } else { p.exp() } } else { d_cval(lower, p) }
    }
    pub fn dt_log(lower: bool, lg: bool, p: f64) -> f64 { if lower { d_log(lg, p) } else { d_lexp(lg, p) } }
    pub fn dt_clog(lower: bool, lg: bool, p: f64) -> f64 { if lower { d_lexp(lg, p) } else { d_log(lg, p) } }
}

/// What R's vectorised wrappers (math2, math3, math4 of src/main/arithmetic.c) return before the
/// C function is called at all: NA if an argument is NA, otherwise NaN if one is NaN. The C
/// functions return the sum of their arguments in this case, which is the same thing whenever
/// only one argument is missing. The public functions of this module follow the wrappers.
pub(crate) fn nan_in(args: &[f64]) -> Option<f64> {
    if args.iter().any(|&x| mr_base::is_na(x)) { return Some(mr_base::NA_REAL); }
    if args.iter().any(|x| x.is_nan()) { return Some(f64::NAN); }
    None
}

/// x + y when one of them is NaN: the first operand if it is NaN, otherwise the second, which
/// is what the processor gives for an addition in this order. Only the kind of a NaN (NA or
/// not) depends on it. Written out because a compiler is free to swap the operands.
pub(crate) fn nan_sum(x: f64, y: f64) -> f64 { if x.is_nan() { x } else { y } }

/// fmax2 of nmath: NaN if either is NaN. (Of an NA and a NaN the second argument is returned
/// by the compiled R this port reproduces, the first by fmin2; the fixtures hold both.)
pub fn fmax2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() { return nan_sum(y, x); }
    if x < y { y } else { x }
}
/// fmin2 of nmath: NaN if either is NaN.
pub fn fmin2(x: f64, y: f64) -> f64 {
    if x.is_nan() || y.is_nan() { return nan_sum(x, y); }
    if x < y { x } else { y }
}

/// The C library's pow(x, y), called with both arguments hidden from the optimiser: a compiler
/// may replace pow with a constant argument by another function (pow(10, y) by exp10(y), say),
/// which the C compiler that built R did not do.
pub(crate) fn pow(x: f64, y: f64) -> f64 { std::hint::black_box(x).powf(std::hint::black_box(y)) }

/// R_pow of src/main/arithmetic.c: what R's `x ^ y` computes for doubles.
pub fn r_pow(x: f64, y: f64) -> f64 {
    if y == 2.0 { return x * x; }
    if x == 1. || y == 0. { return 1.; }
    if x == 0. {
        if y > 0. { return 0.; }
        else if y < 0. { return f64::INFINITY; }
        else { return y; }
    }
    if x.is_finite() && y.is_finite() { return pow(x, y); }
    // The C code returns x + y here. In the R this port reproduces (R 4.3.3 of Ubuntu 24.04,
    // x86-64) the compiled addition has y as its first operand: NA ^ NaN is NaN and NaN ^ NA
    // is NA, the reverse of NA + NaN and NaN + NA.
    if x.is_nan() || y.is_nan() { return nan_sum(y, x); }
    if !x.is_finite() {
        if x > 0. {
            return if y < 0. { 0. } else { f64::INFINITY };
        } else if y.is_finite() && y == y.floor() {
            // myfmod(y, 2) != 0 for an integer y: y is odd
            return if y < 0. { 0. } else if y % 2. != 0. { x } else { -x };
        }
    }
    if !y.is_finite() && x >= 0. {
        if y > 0. { return if x >= 1. { f64::INFINITY } else { 0. }; }
        else { return if x < 1. { f64::INFINITY } else { 0. }; }
    }
    f64::NAN
}

/// R_pow_di of src/main/arithmetic.c: x to an integer power by repeated squaring.
pub fn r_pow_di(x: f64, n: i32) -> f64 {
    let mut x = x;
    let mut xn = 1.0;
    if x.is_nan() { return x; }
    if n != 0 {
        if !x.is_finite() { return r_pow(x, n as f64); }
        let is_neg = n < 0;
        let mut n = (n as i64).unsigned_abs();
        loop {
            if n & 1 != 0 { xn *= x; }
            n >>= 1;
            if n != 0 { x *= x; } else { break; }
        }
        if is_neg { xn = 1. / xn; }
    }
    xn
}

/// R_forceint: nearbyint in the default rounding mode, ties to even.
pub(crate) fn r_forceint(x: f64) -> f64 { x.round_ties_even() }
/// R_nonint.
pub(crate) fn r_nonint(x: f64) -> bool { (x - r_forceint(x)).abs() > 1e-7 * fmax2(1., x.abs()) }

/// ldexp(x, n) of C: x * 2^n, rounded once. Written out so that it does not depend on a
/// library; the steps are chosen so that only the last multiplication can round.
pub(crate) fn ldexp(x: f64, n: i32) -> f64 {
    let mut y = x;
    let mut n = n;
    let p1023 = f64::from_bits(0x7FE0_0000_0000_0000);          // 2^1023
    let pm969 = f64::from_bits(0x0360_0000_0000_0000);          // 2^-1022 * 2^53
    if n > 1023 {
        y *= p1023;
        n -= 1023;
        if n > 1023 {
            y *= p1023;
            n -= 1023;
            if n > 1023 { n = 1023; }
        }
    } else if n < -1022 {
        y *= pm969;
        n += 1022 - 53;
        if n < -1022 {
            y *= pm969;
            n += 1022 - 53;
            if n < -1022 { n = -1022; }
        }
    }
    y * f64::from_bits(((0x3ff + n) as u64) << 52)
}

/// frexp(x, &e) of C: x = r * 2^e with 0.5 <= |r| < 1.
pub(crate) fn frexp(x: f64) -> (f64, i32) {
    if x == 0. || !x.is_finite() { return (x, 0); }
    let bits = x.to_bits();
    let e = ((bits >> 52) & 0x7ff) as i32;
    if e == 0 {
        let (r, e2) = frexp(x * 18446744073709551616.0);   // 2^64
        return (r, e2 - 64);
    }
    (f64::from_bits((bits & 0x800F_FFFF_FFFF_FFFF) | (0x3FE << 52)), e - 0x3FE)
}

/// sinpi of nmath/cospi.c: sin(pi x), exact at multiples of 1/2.
pub(crate) fn sinpi(x: f64) -> f64 {
    if x.is_nan() { return x; }
    if !x.is_finite() { return f64::NAN; }
    let mut x = x % 2.;
    if x <= -1. { x += 2.; } else if x > 1. { x -= 2.; }
    if x == 0. || x == 1. { return 0.; }
    if x == 0.5 { return 1.; }
    if x == -0.5 { return -1.; }
    (M_PI * x).sin()
}
