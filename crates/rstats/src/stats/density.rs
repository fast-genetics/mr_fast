// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `density(x, bw, weights)` with the gaussian kernel and the defaults `n = 512`, `cut = 3`,
//! and `bw.nrd0`. Follows R: src/library/stats/R/density.R (`density.default`),
//! src/library/stats/R/bandwidths.R (`bw.nrd0`), src/library/stats/src/massdist.c
//! (`BinDist`), src/main/seq.c (`seq.int(from, to, length.out =)`), src/nmath/dnorm.c (the
//! kernel ordinates; the density of the normal distribution is repeated here because the
//! binned estimate needs it at 2n points and nothing else of nmath), src/main/complex.c
//! (the product of complex numbers, which is C99's), src/main/summary.c (`pmax.int`),
//! src/library/base/R/all.equal.R (the test of the sum of the weights).
use super::approx::{approx, approx1};
use super::cov::{sd, var};
use super::fft::{fft, fft_pairs, Plan4};
use super::order::iqr;
use super::summary::{max, min, sum};
use super::Warned;

/// The `bw` argument: the default rule, or a number.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Bandwidth { Nrd0, Value(f64) }

/// What `density` returns: the n points, the estimate there, the bandwidth used and the
/// number of observations (non-finite ones included).
#[derive(Clone, Debug, PartialEq)]
pub struct Density {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    pub bw: f64,
    pub n: usize,
}

/// `bw.nrd0(x)`: Silverman's rule of thumb, 0.9 min(sd, IQR/1.34) n^(-1/5).
pub fn bw_nrd0(x: &[f64]) -> Result<f64, String> {
    if x.len() < 2 { return Err("need at least 2 data points".to_string()); }
    let hi = sd(x, false);
    let q = iqr(x, false)? / 1.34;
    // min(hi, IQR(x)/1.34): an NA or NaN makes the condition of `if` missing
    let mut lo = min(&[hi, q], false).value;
    if lo.is_nan() { return Err("missing value where TRUE/FALSE needed".to_string()); }
    if lo == 0.0 {
        lo = hi;
        if lo == 0.0 { lo = x[0].abs(); }
        if lo == 0.0 { lo = 1.0; }
    }
    Ok(0.9 * lo * (x.len() as f64).powf(-0.2))
}

/// `seq.int(from, to, length.out = n)` for finite ends.
pub fn seq_len_out(from: f64, to: f64, lout: usize) -> Vec<f64> {
    let mut ans = vec![0.0f64; lout];
    if lout == 0 { return ans; }
    ans[0] = from;
    if lout > 1 { ans[lout - 1] = to; }
    if lout > 2 {
        let nint = (lout - 1) as f64;
        let mut by = to - from;
        if by.is_finite() {
            by /= nint;
            for i in 1..lout - 1 { ans[i] = from + i as f64 * by; }
        } else {
            // overflow in (to - from)
            let by = (to / nint - from / nint) / 4.0;
            let f4 = from / 4.0;
            for i in 1..lout - 1 { ans[i] = (f4 + i as f64 * by) * 4.0; }
        }
    }
    ans
}

/// dnorm(x, 0, sigma) of R 4.3.3 for a finite x and a finite positive sigma.
fn dnorm0(x: f64, sigma: f64) -> f64 {
    const M_1_SQRT_2PI: f64 = 0.398942280401432677939946059934;
    if x.is_nan() || sigma.is_nan() { return x + 0.0 + sigma; }
    if sigma < 0.0 { return f64::NAN; }
    if !sigma.is_finite() { return 0.0; }
    if !x.is_finite() && x == 0.0 { return f64::NAN; }
    if sigma == 0.0 { return if x == 0.0 { f64::INFINITY } else { 0.0 }; }
    let x = (x - 0.0) / sigma;
    if !x.is_finite() { return 0.0; }
    let x = x.abs();
    if x >= 2.0 * f64::MAX.sqrt() { return 0.0; }
    if x < 5.0 { return M_1_SQRT_2PI * (-0.5 * x * x).exp() / sigma; }
    // -x^2/2 underflows anyway beyond sqrt(-2 log(2) (DBL_MIN_EXP + 1 - DBL_MANT_DIG))
    if x > (-2.0 * std::f64::consts::LN_2 * (-1021.0 + 1.0 - 53.0)).sqrt() { return 0.0; }
    // x is split in two parts so that x1^2 is exact
    let x1 = (x * 65536.0).round_ties_even() / 65536.0;
    let x2 = x - x1;
    M_1_SQRT_2PI / sigma * ((-0.5 * x1 * x1).exp() * ((-0.5 * x2 - x1) * x2).exp())
}

/// The product of two complex numbers as C99 defines it (what gcc's __muldc3 computes):
/// when both parts come out NaN, the infinities are recovered.
fn cmul(a: f64, b: f64, c: f64, d: f64) -> (f64, f64) {
    let (ac, bd, ad, bc) = (a * c, b * d, a * d, b * c);
    let (mut x, mut y) = (ac - bd, ad + bc);
    if x.is_nan() && y.is_nan() {
        let (mut a, mut b, mut c, mut d) = (a, b, c, d);
        let boxed = |v: f64| (if v.is_infinite() { 1.0f64 } else { 0.0 }).copysign(v);
        let zero_nan = |v: f64| if v.is_nan() { 0.0f64.copysign(v) } else { v };
        let mut recalc = false;
        if a.is_infinite() || b.is_infinite() {
            // z is infinite: "box" the infinity and change NaNs in the other factor to 0
            a = boxed(a); b = boxed(b); c = zero_nan(c); d = zero_nan(d);
            recalc = true;
        }
        if c.is_infinite() || d.is_infinite() {
            c = boxed(c); d = boxed(d); a = zero_nan(a); b = zero_nan(b);
            recalc = true;
        }
        if !recalc && (ac.is_infinite() || bd.is_infinite() || ad.is_infinite() || bc.is_infinite()) {
            // recover infinities from overflow by changing NaNs to 0
            a = zero_nan(a); b = zero_nan(b); c = zero_nan(c); d = zero_nan(d);
            recalc = true;
        }
        if recalc {
            x = f64::INFINITY * (a * c - b * d);
            y = f64::INFINITY * (a * d + b * c);
        }
    }
    (x, y)
}

/// BinDist: the weights of the finite x spread linearly over the two nearest of n grid
/// points on [lo, up]; the result has 2n elements, the upper half zero.
fn bin_dist(x: &[f64], w: &[f64], xlo: f64, xhi: f64, n: usize) -> Vec<f64> {
    let mut y = vec![0.0f64; 2 * n];
    let ixmin = 0i64;
    let ixmax = n as i64 - 2;
    let xdelta = (xhi - xlo) / (n as f64 - 1.0);
    for i in 0..x.len() {
        if x[i].is_finite() {
            let xpos = (x[i] - xlo) / xdelta;
            // avoid integer overflows for ix (a NaN position matches no bin either)
            if xpos > i32::MAX as f64 || xpos < i32::MIN as f64 || xpos.is_nan() { continue; }
            let ix = xpos.floor() as i64;
            let fx = xpos - ix as f64;
            let wi = w[i];
            if ixmin <= ix && ix <= ixmax {
                y[ix as usize] += (1.0 - fx) * wi;
                y[ix as usize + 1] += fx * wi;
            } else if ix == -1 {
                y[0] += fx * wi;
            } else if ix == ixmax + 1 {
                y[ix as usize] += (1.0 - fx) * wi;
            }
        }
    }
    y
}

/// `density(x, bw = ..., weights = ..., n = n, cut = cut)` with the gaussian kernel. The
/// warnings come in R's order; when R stops, the message is in `value` and the warnings
/// given before it are kept.
pub fn density(x: &[f64], bw: Bandwidth, weights: Option<&[f64]>, n: usize, cut: f64) -> Warned<Result<Density, String>> {
    let mut warnings: Vec<String> = Vec::new();
    let r = density_inner(x, bw, weights, n, cut, &mut warnings);
    Warned { value: r, warnings }
}

fn density_inner(x: &[f64], bw: Bandwidth, weights: Option<&[f64]>, n: usize, cut: f64, warnings: &mut Vec<String>) -> Result<Density, String> {
    let big_n = x.len();
    if let Some(w) = weights { if w.len() != big_n { return Err("'x' and 'weights' have unequal length".to_string()); } }
    if x.iter().any(|v| v.is_nan()) { return Err("'x' contains missing values".to_string()); }
    let finite: Vec<bool> = x.iter().map(|v| v.is_finite()).collect();
    let any_nonfinite = finite.iter().any(|&f| !f);
    let xf: Vec<f64> = x.iter().zip(&finite).filter(|(_, &f)| f).map(|(&v, _)| v).collect();
    let nx = xf.len();
    // handle 'weights'
    let (w, tot_mass): (Vec<f64>, f64) = match weights {
        None => (vec![1.0 / nx as f64; nx], nx as f64 / big_n as f64),
        Some(w) => {
            if !w.iter().all(|v| v.is_finite()) { return Err("'weights' must all be finite".to_string()); }
            if w.iter().any(|&v| v < 0.0) { return Err("'weights' must not be negative".to_string()); }
            let wsum = sum(w, false);
            let (wf, tot_mass) = if any_nonfinite {
                let wf: Vec<f64> = w.iter().zip(&finite).filter(|(_, &f)| f).map(|(&v, _)| v).collect();
                let t = sum(&wf, false) / wsum;
                (wf, t)
            } else { (w.to_vec(), 1.0) };
            // !isTRUE(all.equal(1, wsum)): the relative difference from the target 1
            if !(wsum == 1.0 || (1.0 - wsum).abs() / 1.0 <= f64::EPSILON.sqrt()) {
                warnings.push("sum(weights) != 1  -- will not get true density".to_string());
            }
            (wf, tot_mass)
        }
    };
    let n_user = n;
    let mut n = n.max(512);
    if n > 512 { n = 2f64.powf((n as f64).log2().ceil()) as usize; }      // to be fast with FFT
    let bw = match bw {
        Bandwidth::Value(b) => b,
        Bandwidth::Nrd0 => {
            if nx < 2 { return Err("need at least 2 points to select a bandwidth automatically".to_string()); }
            if weights.is_some() && var(&w, false) > 0.0 {
                warnings.push("Selecting bandwidth *not* using 'weights'".to_string());
            }
            bw_nrd0(&xf)?
        }
    };
    if !bw.is_finite() { return Err("non-finite 'bw'".to_string()); }
    let bw = 1.0 * bw;                                   // adjust = 1
    if bw <= 0.0 { return Err("'bw' is not positive.".to_string()); }
    let lo_x = min(&xf, false);
    warnings.extend(lo_x.warnings);
    let from = lo_x.value - cut * bw;
    let hi_x = max(&xf, false);
    warnings.extend(hi_x.warnings);
    let to = hi_x.value + cut * bw;
    if !from.is_finite() { return Err("non-finite 'from'".to_string()); }
    if !to.is_finite() { return Err("non-finite 'to'".to_string()); }
    let lo = from - 4.0 * bw;
    let up = to + 4.0 * bw;
    // this bins weighted distances
    let mut y = bin_dist(&xf, &w, lo, up, n);
    for v in y.iter_mut() { *v *= tot_mass; }
    // seq.int stops on a non-finite end
    if !(2.0 * (up - lo)).is_finite() { return Err("'to' must be a finite number".to_string()); }
    let mut kords = seq_len_out(0.0, 2.0 * (up - lo), 2 * n);
    for i in (n + 1)..(2 * n) { kords[i] = -kords[2 * n - i]; }
    for v in kords.iter_mut() { *v = dnorm0(*v, bw); }
    let zeros = vec![0.0f64; 2 * n];
    let (yr, yi) = fft(&y, &zeros, false)?;
    let (kr, ki) = fft(&kords, &zeros, false)?;
    // fft(y) * Conj(fft(kords))
    let mut pr = vec![0.0f64; 2 * n];
    let mut pi = vec![0.0f64; 2 * n];
    for i in 0..2 * n {
        let (re, im) = cmul(yr[i], yi[i], kr[i], -ki[i]);
        pr[i] = re;
        pi[i] = im;
    }
    let (br, _) = fft(&pr, &pi, true)?;
    // pmax.int(0, Re(kords)[1:n] / length(y)): a NaN stays
    let len_y = (2 * n) as f64;
    let kords: Vec<f64> = br[..n].iter().map(|&v| { let t = v / len_y; if t.is_nan() || t > 0.0 { t } else { 0.0 } }).collect();
    if !lo.is_finite() { return Err("'from' must be a finite number".to_string()); }
    if !up.is_finite() { return Err("'to' must be a finite number".to_string()); }
    let xords = seq_len_out(lo, up, n);
    let xout = seq_len_out(from, to, n_user);
    let a = approx(&xords, &kords, &xout);
    warnings.extend(a.warnings);
    Ok(Density { x: xout, y: a.value?, bw, n: big_n })
}

/// The buffers of `density_again`, kept from one call to the next, and its result: the
/// points and the estimate there (`x` and `y` of `Density`).
#[derive(Default)]
pub struct DensityWork {
    pub x: Vec<f64>,
    pub y: Vec<f64>,
    zy: Vec<f64>,
    zk: Vec<f64>,
    xords: Vec<f64>,
    kords: Vec<f64>,
    /// The transform of 1024 values, forward and backward, laid out at the first call.
    plans: Option<Option<(Plan4, Plan4)>>,
}

/// `seq.int(from, to, length.out = out.len())` for finite ends, as `seq_len_out`.
fn seq_into(from: f64, to: f64, out: &mut [f64]) {
    let lout = out.len();
    if lout == 0 { return; }
    out[0] = from;
    if lout > 1 { out[lout - 1] = to; }
    if lout > 2 {
        let nint = (lout - 1) as f64;
        let mut by = to - from;
        if by.is_finite() {
            by /= nint;
            for i in 1..lout - 1 { out[i] = from + i as f64 * by; }
        } else {
            let by = (to / nint - from / nint) / 4.0;
            let f4 = from / 4.0;
            for i in 1..lout - 1 { out[i] = (f4 + i as f64 * by) * 4.0; }
        }
    }
}

/// `density(x, Bandwidth::Value(bw), Some(weights), 512, 3.0)` for a caller that takes many
/// estimates: the same bits, warnings and errors, with the points and the estimate left in
/// `work.x` and `work.y`. It does the same arithmetic in the same order as `density`, but
/// keeps its buffers, transforms in place with the butterflies and rotations of the transform
/// laid out once (`fft::Plan4`), computes the kernel ordinates once for the two
/// halves that mirror each other (the ordinate at -v is the ordinate at v), and finds the
/// intervals of the interpolation by walking along the points instead of bisecting. All of
/// this only on input on which `density` neither warns in `approx` nor stops, which is seen
/// before anything is left out; on any other input it calls `density` itself.
pub fn density_again(x: &[f64], bw: f64, weights: &[f64], work: &mut DensityWork) -> Warned<Result<(), String>> {
    let mut warnings: Vec<String> = Vec::new();
    if again(x, bw, weights, work, &mut warnings) { return Warned { value: Ok(()), warnings }; }
    let d = density(x, Bandwidth::Value(bw), Some(weights), 512, 3.0);
    Warned { value: d.value.map(|d| { work.x = d.x; work.y = d.y; }), warnings: d.warnings }
}

/// False when the input is not of the ordinary kind: nothing was done that counts (the
/// warnings are then dropped by the caller, who starts again with `density`).
fn again(x: &[f64], bw: f64, weights: &[f64], work: &mut DensityWork, warnings: &mut Vec<String>) -> bool {
    const N: usize = 512;
    let cut = 3.0;
    if x.is_empty() || weights.len() != x.len() { return false; }
    if !x.iter().all(|v| v.is_finite()) { return false; }
    if !weights.iter().all(|v| v.is_finite()) || weights.iter().any(|&v| v < 0.0) { return false; }
    let wsum = sum(weights, false);
    let tot_mass = 1.0;
    let warn_weights = !(wsum == 1.0 || (1.0 - wsum).abs() / 1.0 <= f64::EPSILON.sqrt());
    if !bw.is_finite() { return false; }
    let bw = 1.0 * bw;
    if bw <= 0.0 { return false; }
    let from = min(x, false).value - cut * bw;
    let to = max(x, false).value + cut * bw;
    if !from.is_finite() || !to.is_finite() { return false; }
    let lo = from - 4.0 * bw;
    let up = to + 4.0 * bw;
    if !(2.0 * (up - lo)).is_finite() || !lo.is_finite() || !up.is_finite() { return false; }
    // the points of the binned estimate must be ascending without ties, or approx() speaks
    work.xords.resize(N, 0.0);
    seq_into(lo, up, &mut work.xords);
    if work.xords.windows(2).any(|w| !(w[0] < w[1])) { return false; }

    // this bins weighted distances (BinDist), into the real parts of the pairs
    let zy = &mut work.zy;
    zy.clear();
    zy.resize(4 * N + 2, 0.0);
    {
        let ixmin = 0i64;
        let ixmax = N as i64 - 2;
        let xdelta = (up - lo) / (N as f64 - 1.0);
        for i in 0..x.len() {
            let xpos = (x[i] - lo) / xdelta;
            if xpos > i32::MAX as f64 || xpos < i32::MIN as f64 || xpos.is_nan() { continue; }
            let ix = xpos.floor() as i64;
            let fx = xpos - ix as f64;
            let wi = weights[i];
            if ixmin <= ix && ix <= ixmax {
                zy[2 * ix as usize] += (1.0 - fx) * wi;
                zy[2 * (ix as usize + 1)] += fx * wi;
            } else if ix == -1 {
                zy[0] += fx * wi;
            } else if ix == ixmax + 1 {
                zy[2 * ix as usize] += (1.0 - fx) * wi;
            }
        }
        for i in 0..2 * N { zy[2 * i] *= tot_mass; }
    }
    // the kernel ordinates at seq.int(0, 2 * (up - lo), length.out = 2 * n), the upper half
    // mirrored: kords[i] = -kords[2 n - i], and dnorm is even
    work.kords.resize(2 * N, 0.0);
    seq_into(0.0, 2.0 * (up - lo), &mut work.kords);
    let zk = &mut work.zk;
    zk.clear();
    zk.resize(4 * N + 2, 0.0);
    for i in 0..=N { zk[2 * i] = dnorm0(work.kords[i], bw); }
    for i in (N + 1)..(2 * N) { zk[2 * i] = zk[2 * (2 * N - i)]; }
    let plans = work.plans.get_or_insert_with(|| Plan4::new(2 * N, false).zip(Plan4::new(2 * N, true)));
    match plans {
        Some((forward, _)) => { forward.run(zy); forward.run(zk); }
        None => if fft_pairs(zy, 2 * N, false).is_err() || fft_pairs(zk, 2 * N, false).is_err() { return false; },
    }
    // fft(y) * Conj(fft(kords))
    for i in 0..2 * N {
        let (re, im) = cmul(zy[2 * i], zy[2 * i + 1], zk[2 * i], -zk[2 * i + 1]);
        zy[2 * i] = re;
        zy[2 * i + 1] = im;
    }
    match plans {
        Some((_, backward)) => backward.run(zy),
        None => if fft_pairs(zy, 2 * N, true).is_err() { return false; },
    }
    // pmax.int(0, Re(kords)[1:n] / length(y)): a NaN stays, and approx() then speaks
    let len_y = (2 * N) as f64;
    let kords = &mut work.kords;
    kords.truncate(N);
    for i in 0..N {
        let t = zy[2 * i] / len_y;
        if t.is_nan() { return false; }
        kords[i] = if t > 0.0 { t } else { 0.0 };
    }
    work.x.resize(N, 0.0);
    seq_into(from, to, &mut work.x);
    // approx(xords, kords, xout)$y: the interval of a point is the one the bisection of
    // approx1 ends in, the last point not above it (the last interval for the last point)
    work.y.resize(N, 0.0);
    let xs = &work.xords;
    let mut at = 0usize;
    for (out, &v) in work.y.iter_mut().zip(work.x.iter()) {
        if v.is_nan() || v < xs[at] || v < xs[0] || v > xs[N - 1] { *out = if v.is_nan() { v } else { approx1(v, xs, kords) }; continue; }
        while at + 1 < N - 1 && xs[at + 1] <= v { at += 1; }
        let (i, j) = (at, at + 1);
        *out = if v == xs[j] { kords[j] } else if v == xs[i] { kords[i] } else { kords[i] + (kords[j] - kords[i]) * ((v - xs[i]) / (xs[j] - xs[i])) };
    }
    if warn_weights { warnings.push("sum(weights) != 1  -- will not get true density".to_string()); }
    true
}
