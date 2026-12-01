// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The gamma function family of R 4.3.3: follows src/nmath/chebyshev.c, lgammacor.c, gamma.c,
//! lgamma.c, stirlerr.c, bd0.c (bd0 and ebd0), lbeta.c and beta.c.

use super::bd0_scale::BD0_SCALE;
use super::pgamma::log1pmx;
use super::{frexp, ldexp, nan_in, sinpi, DBL_MAX, DBL_MIN, M_LN2, M_LN_SQRT_2PI, M_LN_SQRT_PID2, M_PI};

extern "C" {
    /// The C library's lgamma, which lbeta.c calls for arguments below 1e-306.
    #[link_name = "lgamma"]
    fn c_lgamma(x: f64) -> f64;
}

/// chebyshev_eval(x, a, n): the n-term Chebyshev series a at x.
fn chebyshev_eval(x: f64, a: &[f64], n: usize) -> f64 {
    if n < 1 || n > 1000 { return f64::NAN; }
    if x < -1.1 || x > 1.1 { return f64::NAN; }
    let twox = x * 2.;
    let (mut b0, mut b1, mut b2) = (0., 0., 0.);
    for i in 1..=n {
        b2 = b1;
        b1 = b0;
        b0 = twox * b1 - b2 + a[n - i];
    }
    (b0 - b2) * 0.5
}

/// lgammacor(x): the correction term of Stirling's formula for log gamma, x >= 10.
pub fn lgammacor(x: f64) -> f64 {
    // only the first five coefficients of the C table are used (nalgm = 5)
    const ALGMCS: [f64; 5] = [
        0.1666389480451863247205729650822e+0,
        -0.1384948176067563840732986059135e-4,
        0.9810825646924729426157171547487e-8,
        -0.1809129475572494194263306266719e-10,
        0.6221098041892605227126015543416e-13,
    ];
    const XBIG: f64 = 94906265.62425156;
    const XMAX: f64 = 3.745194030963158e306;
    if x < 10. {
        return f64::NAN;
    } else if x >= XMAX {
        // underflow is allowed below
    } else if x < XBIG {
        let tmp = 10. / x;
        return chebyshev_eval(tmp * tmp * 2. - 1., &ALGMCS, 5) / x;
    }
    1. / (x * 12.)
}

/// gammafn(x): the gamma function.
pub fn gammafn(x: f64) -> f64 {
    // the first 22 coefficients of the C table are used (ngam = 22)
    const GAMCS: [f64; 22] = [
        0.8571195590989331421920062399942e-2,
        0.4415381324841006757191315771652e-2,
        0.5685043681599363378632664588789e-1,
        -0.4219835396418560501012500186624e-2,
        0.1326808181212460220584006796352e-2,
        -0.1893024529798880432523947023886e-3,
        0.3606925327441245256578082217225e-4,
        -0.6056761904460864218485548290365e-5,
        0.1055829546302283344731823509093e-5,
        -0.1811967365542384048291855891166e-6,
        0.3117724964715322277790254593169e-7,
        -0.5354219639019687140874081024347e-8,
        0.9193275519859588946887786825940e-9,
        -0.1577941280288339761767423273953e-9,
        0.2707980622934954543266540433089e-10,
        -0.4646818653825730144081661058933e-11,
        0.7973350192007419656460767175359e-12,
        -0.1368078209830916025799499172309e-12,
        0.2347319486563800657233471771688e-13,
        -0.4027432614949066932766570534699e-14,
        0.6910051747372100912138336975257e-15,
        -0.1185584500221992907052387126192e-15,
    ];
    const NGAM: usize = 22;
    const XMIN: f64 = -170.5674972726612;
    const XMAX: f64 = 171.61447887182298;
    const XSML: f64 = 2.2474362225598545e-308;

    if x.is_nan() { return x; }
    // zero or a negative integer
    if x == 0. || (x < 0. && x == x.round()) { return f64::NAN; }

    let mut y = x.abs();
    let mut value;
    if y <= 10. {
        // gamma(1 + y) for 0 <= y < 1 first
        let mut n = x as i32;
        if x < 0. { n -= 1; }
        y = x - n as f64;
        n -= 1;
        value = chebyshev_eval(y * 2. - 1., &GAMCS, NGAM) + 0.9375;
        if n == 0 { return value; }
        if n < 0 {
            // -10 <= x < 1
            if y < XSML { return if x > 0. { f64::INFINITY } else { f64::NEG_INFINITY }; }
            n = -n;
            for i in 0..n {
                value /= x + i as f64;
            }
            value
        } else {
            // 2 <= x <= 10
            for i in 1..=n {
                value *= y + i as f64;
            }
            value
        }
    } else {
        if x > XMAX { return f64::INFINITY; }
        if x < XMIN { return 0.; }
        if y <= 50. && y == (y as i32) as f64 {
            // (n - 1)!
            value = 1.;
            let mut i = 2;
            while (i as f64) < y {
                value *= i as f64;
                i += 1;
            }
        } else {
            // The C code has (2*y == (int)2*y) ? stirlerr(y) : lgammacor(y), and the cast applies
            // to the 2 only: the test holds for every y, so stirlerr is always taken.
            value = ((y - 0.5) * y.ln() - y + M_LN_SQRT_2PI + stirlerr(y)).exp();
        }
        if x > 0. { return value; }
        let sinpiy = sinpi(y);
        if sinpiy == 0. { return f64::INFINITY; }
        -M_PI / (y * sinpiy * value)
    }
}

/// lgammafn(x): log |gamma(x)|.
pub fn lgammafn(x: f64) -> f64 {
    const XMAX: f64 = 2.5327372760800758e+305;
    if x.is_nan() { return x; }
    if x <= 0. && x == x.trunc() { return f64::INFINITY; }
    let y = x.abs();
    if y < 1e-306 { return -y.ln(); }
    if y <= 10. { return gammafn(x).abs().ln(); }
    if y > XMAX { return f64::INFINITY; }
    if x > 0. {
        return if x > 1e17 {
            x * (x.ln() - 1.)
        } else if x > 4934720. {
            M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x
        } else {
            M_LN_SQRT_2PI + (x - 0.5) * x.ln() - x + lgammacor(x)
        };
    }
    // x < -10
    let sinpiy = sinpi(y).abs();
    if sinpiy == 0. { return f64::NAN; }
    M_LN_SQRT_PID2 + (x - 0.5) * y.ln() - x - sinpiy.ln() - lgammacor(y)
}

/// stirlerr(n) = log(n!) - log(sqrt(2 pi n) (n/e)^n).
pub fn stirlerr(n: f64) -> f64 {
    const S0: f64 = 0.083333333333333333333;
    const S1: f64 = 0.00277777777777777777778;
    const S2: f64 = 0.00079365079365079365079365;
    const S3: f64 = 0.000595238095238095238095238;
    const S4: f64 = 0.0008417508417508417508417508;
    const SFERR_HALVES: [f64; 31] = [
        0.0,
        0.1534264097200273452913848,
        0.0810614667953272582196702,
        0.0548141210519176538961390,
        0.0413406959554092940938221,
        0.03316287351993628748511048,
        0.02767792568499833914878929,
        0.02374616365629749597132920,
        0.02079067210376509311152277,
        0.01848845053267318523077934,
        0.01664469118982119216319487,
        0.01513497322191737887351255,
        0.01387612882307074799874573,
        0.01281046524292022692424986,
        0.01189670994589177009505572,
        0.01110455975820691732662991,
        0.010411265261972096497478567,
        0.009799416126158803298389475,
        0.009255462182712732917728637,
        0.008768700134139385462952823,
        0.008330563433362871256469318,
        0.007934114564314020547248100,
        0.007573675487951840794972024,
        0.007244554301320383179543912,
        0.006942840107209529865664152,
        0.006665247032707682442354394,
        0.006408994188004207068439631,
        0.006171712263039457647532867,
        0.005951370112758847735624416,
        0.005746216513010115682023589,
        0.005554733551962801371038690,
    ];
    let mut nn;
    if n <= 15.0 {
        nn = n + n;
        // The C code reads sferr_halves[(int)nn], outside the table for a negative n; no caller
        // passes one, and NaN is returned here instead.
        if nn == (nn as i32) as f64 {
            if nn < 0. { return f64::NAN; }
            return SFERR_HALVES[nn as i32 as usize];
        }
        return lgammafn(n + 1.) - (n + 0.5) * n.ln() + n - M_LN_SQRT_2PI;
    }
    nn = n * n;
    if n > 500. { return (S0 - S1 / nn) / n; }
    if n > 80. { return (S0 - (S1 - S2 / nn) / nn) / n; }
    if n > 35. { return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n; }
    (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n
}

/// bd0(x, np) = x log(x/np) + np - x, accurately when x is near np.
pub fn bd0(x: f64, np: f64) -> f64 {
    if !x.is_finite() || !np.is_finite() || np == 0.0 { return f64::NAN; }
    if (x - np).abs() < 0.1 * (x + np) {
        let mut v = (x - np) / (x + np);
        let mut s = (x - np) * v;
        if s.abs() < DBL_MIN { return s; }
        let mut ej = 2. * x * v;
        v *= v;
        for j in 1..1000 {
            ej *= v;
            let s_ = s;
            s += ej / ((j << 1) + 1) as f64;
            if s == s_ { return s; }
        }
    }
    x * (x / np).ln() + np - x
}

/// ebd0(x, M): x log(x/M) + (M - x) in two parts (yh, yl).
pub(crate) fn ebd0(x: f64, m: f64) -> (f64, f64) {
    const SB: i32 = 10;
    const S: f64 = 1024.;
    const N: i32 = 128;
    let (mut yh, mut yl) = (0f64, 0f64);
    if x == m { return (yh, yl); }
    if x == 0. { return (m, yl); }
    if m == 0. { return (f64::INFINITY, yl); }
    if m / x == f64::INFINITY { return (m, yl); }

    let (r, e) = frexp(m / x);
    // prevent later overflow
    if M_LN2 * (-e) as f64 > 1. + DBL_MAX / x { return (f64::INFINITY, yl); }
    let i = ((r - 0.5) * (2 * N) as f64 + 0.5).floor() as i32;
    let f = (S / (0.5 + i as f64 / (2.0 * N as f64)) + 0.5).floor();
    let fg = ldexp(f, -(e + SB));
    if fg == f64::INFINITY { return (fg, yl); }

    // ADD1 of the C code: the integer part to yh, the rest to yl
    fn add1(yh: &mut f64, yl: &mut f64, d: f64) {
        let d1 = (d + 0.5).floor();
        let d2 = d - d1;
        *yh += d1;
        *yl += d2;
    }
    add1(&mut yh, &mut yl, -x * log1pmx((m * fg - x) / x));
    if fg == 1. { return (yh, yl); }
    let sc = |i: usize, j: usize| f32::from_bits(BD0_SCALE[i][j]) as f64;
    for j in 0..4 {
        add1(&mut yh, &mut yl, x * sc(i as usize, j));
        add1(&mut yh, &mut yl, -x * sc(0, j) * e as f64);
        if !yh.is_finite() { return (f64::INFINITY, 0.); }
    }
    add1(&mut yh, &mut yl, m);
    add1(&mut yh, &mut yl, -m * fg);
    (yh, yl)
}

/// lbeta(a, b): log of the beta function.
pub fn lbeta(a: f64, b: f64) -> f64 {
    if let Some(v) = nan_in(&[a, b]) { return v; }
    let (mut p, mut q) = (a, a);
    if b < p { p = b; }
    if b > q { q = b; }
    if p < 0. {
        return f64::NAN;
    } else if p == 0. {
        return f64::INFINITY;
    } else if !q.is_finite() {
        return f64::NEG_INFINITY;
    }
    if p >= 10. {
        let corr = lgammacor(p) + lgammacor(q) - lgammacor(p + q);
        q.ln() * -0.5 + M_LN_SQRT_2PI + corr + (p - 0.5) * (p / (p + q)).ln() + q * (-p / (p + q)).ln_1p()
    } else if q >= 10. {
        let corr = lgammacor(q) - lgammacor(p + q);
        lgammafn(p) + corr + p - p * (p + q).ln() + (q - 0.5) * (-p / (p + q)).ln_1p()
    } else if p < 1e-306 {
        // SAFETY: lgamma of the C library takes and returns a double and has no preconditions.
        unsafe { c_lgamma(p) + (c_lgamma(q) - c_lgamma(p + q)) }
    } else {
        (gammafn(p) * (gammafn(q) / gammafn(p + q))).ln()
    }
}

/// beta(a, b): the beta function.
pub fn beta(a: f64, b: f64) -> f64 {
    const XMAX: f64 = 171.61447887182298;
    if let Some(v) = nan_in(&[a, b]) { return v; }
    if a < 0. || b < 0. {
        return f64::NAN;
    } else if a == 0. || b == 0. {
        return f64::INFINITY;
    } else if !a.is_finite() || !b.is_finite() {
        return 0.;
    }
    if a + b < XMAX {
        (1. / gammafn(a + b)) * gammafn(a) * gammafn(b)
    } else {
        lbeta(a, b).exp()
    }
}
