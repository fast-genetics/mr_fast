// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The bootstrap of the mode estimators without the estimates that are thrown away. Follows
//! TwoSampleMR 0.7.14, R/mr_mode.R (`mr_mode`: `beta`, `boot`), as `mr_mode` does, and R 4.3.3,
//! src/library/stats/R/density.R (`density.default`) and src/library/stats/R/approx.R
//! (`regularize.values`) for the conditions under which a density estimate warns or stops.
//!
//! `mr_mode` computes five estimates for every bootstrap replicate and returns the spread of
//! one of them. The other four are not needed for the value, but each of them can warn or
//! stop, and that is part of the result. So an estimate is left out only when it is certain
//! that its call would do neither; otherwise it is made, in its place among the five. What
//! `beta()` does with its arguments, and when each step is silent:
//!
//! * `density()` stops on a value that is NaN, on weights that are not finite or negative, on
//!   a bandwidth that is not finite or not positive, on ends that are not finite; it warns
//!   when the weights do not sum to 1, and (in `approx`) when two of the points at which the
//!   binned estimate is interpolated coincide, which happens when the range is tiny against
//!   the size of the values. `which.max` is empty when the whole estimate is NaN.
//! * With n finite values of absolute size at most M and a positive finite `phi`: the standard
//!   deviation is at most 2.45 M and the bandwidth h = max(1e-8, 0.9 min(sd, mad) n^-0.2 phi)
//!   lies in [1e-8, max(1e-8, 2.21 M phi)], so it is finite and positive; the ends
//!   lo = min - 7 h and up = max + 7 h are finite and at most A = M (1 + 15.5 phi) + 7e-8 in
//!   size. For A < 1000 the 512 points from lo to up are at least 2.7e-10 apart, and the
//!   rounding of each is below 2.3e-13, so no two coincide. The binned weights, the kernel
//!   ordinates (at most 0.4 / h = 4e7), their transforms and the estimate are finite.
//! * The weights depend on the standard errors alone (ones, se1, se2): they are computed
//!   once, as `beta()` computes them, and tested with the very tests of `density()`.
//! * The penalised estimate takes the weights w_i pmin(1, pchisq(w_i (r_i - m)^2, 1, upper) penk),
//!   m the weighted mode of the replicate, through sqrt(1 / .) and ^-2. They are never
//!   negative or NaN for finite r and m, and w and penk within bounds; their sum is zero
//!   (which stops `density()`) only when all are zero. pchisq(x, 1, upper) is far above the
//!   smallest double for x < 1000 (1e-219; a test holds this), so one variant with
//!   w_i (r_i - m)^2 < 1000 keeps the sum positive. m is a point of the grid of the weighted
//!   estimate, between min - 3 h and max + 3 h, and h is at most max(1e-8, 1.11 R phi) for the
//!   range R of the replicate: for the variant with the smallest weight w this gives the bound
//!   w (R + 3 h)^2, without the weighted estimate. Where that bound is not below 1000 the
//!   weighted estimate is computed and the variants are tested with their own values.
//!
//! The estimates that are made are made as `beta()` makes them, with what does not depend on
//! the replicate (the weights) or is shared by two estimates (the bandwidth) computed once.
use crate::mr::{row_of, Parameters};
use crate::mr_mode::{beta_penalised, Mode};
use crate::ops::{div, mul, sq, sub};
use fast_rlib::nmath::r_pow;
use fast_rstats::stats::{self, DensityWork};

/// The two matrices of `boot()` (nboot rows, one column per variant) and what the five
/// estimators take besides.
pub(crate) struct Boot<'a> {
    pub ratios: &'a [f64],
    pub nome: &'a [f64],
    pub nboot: usize,
    pub n: usize,
    pub ones: &'a [f64],
    pub se1: &'a [f64],
    pub se2: &'a [f64],
    /// 1 / se1^2
    pub weights: &'a [f64],
    pub par: &'a Parameters,
}

/// Below this, pchisq(x, 1, lower.tail = FALSE) is certainly positive (see the test).
const CHISQ_SAFE: f64 = 999.0;

/// weights <- seBetaIV.in^-2 / sum(seBetaIV.in^-2), and whether `density()` takes them
/// without a word.
fn kernel_weights(se: &[f64]) -> (Vec<f64>, bool) {
    let inv: Vec<f64> = se.iter().map(|&v| r_pow(v, -2.0)).collect();
    let total = stats::sum(&inv, false);
    let weights: Vec<f64> = inv.iter().map(|&v| div(v, total)).collect();
    let silent = weights.iter().all(|v| v.is_finite()) && !weights.iter().any(|&v| v < 0.0) && {
        let wsum = stats::sum(&weights, false);
        wsum == 1.0 || (1.0 - wsum).abs() / 1.0 <= f64::EPSILON.sqrt()
    };
    (weights, silent)
}

/// h <- max(0.00000001, s * phi) with s <- 0.9 * (min(sd(BetaIV.in), mad(BetaIV.in))) / length(BetaIV.in)^(1 / 5)
fn bandwidth(ratio: &[f64], phi: f64) -> f64 {
    let lo = stats::min(&[stats::sd(ratio, false), stats::mad(ratio, false)], false).value;
    let s = div(mul(0.9, lo), r_pow(ratio.len() as f64, 1.0 / 5.0));
    stats::max(&[0.00000001, mul(s, phi)], false).value
}

/// The rest of `beta()`: the place of the highest density.
fn mode_of(ratio: &[f64], h: f64, weights: &[f64], work: &mut DensityWork, warnings: &mut Vec<String>) -> Result<f64, String> {
    // density(ratio, bw = h, weights = weights) with the defaults, the buffers kept
    let d = stats::density_again(ratio, h, weights, work);
    warnings.extend(d.warnings);
    d.value?;
    match stats::which_max(&work.y) { Some(i) => Ok(work.x[i]), None => Err("replacement has length zero".to_string()) }
}

/// The smallest and the largest value of every row of a matrix of `boot()`, and whether all
/// its values are finite.
struct Rows { lo: Vec<f64>, hi: Vec<f64>, finite: Vec<bool> }
fn rows_of(mat: &[f64], nboot: usize, n: usize) -> Rows {
    let mut r = Rows { lo: vec![f64::INFINITY; nboot], hi: vec![f64::NEG_INFINITY; nboot], finite: vec![true; nboot] };
    for j in 0..n {
        let col = &mat[j * nboot..(j + 1) * nboot];
        for i in 0..nboot {
            let v = col[i];
            if !v.is_finite() { r.finite[i] = false; continue; }
            if v < r.lo[i] { r.lo[i] = v; }
            if v > r.hi[i] { r.hi[i] = v; }
        }
    }
    r
}
impl Rows {
    /// The estimates on row i with silent weights are silent: see the head of the file.
    fn silent(&self, i: usize, phi: f64) -> bool {
        let m = self.lo[i].abs().max(self.hi[i].abs());
        self.finite[i] && m * (1.0 + 16.0 * phi) < 999.0
    }
}

/// The replicates of the estimator `which` (a column of `beta.boot`), with the warnings of
/// all five estimators in their order, or the error that stops the first of them that stops.
pub(crate) fn column(b: &Boot, which: Mode, warnings: &mut Vec<String>) -> Result<Vec<f64>, String> {
    let (nboot, n, phi, penk) = (b.nboot, b.n, b.par.phi, b.par.penk);
    let k = which as usize;
    let (w_ones, ones_silent) = kernel_weights(b.ones);
    let (w_se1, se1_silent) = kernel_weights(b.se1);
    let (w_se2, se2_silent) = kernel_weights(b.se2);
    // what the reasoning asks of the parameters and the sizes
    let sane = (3..=1_000_000).contains(&n) && phi.is_finite() && (1e-6..=1e6).contains(&phi);
    let pen_sane = sane && penk.is_finite() && (1e-6..=1e6).contains(&penk) && b.weights.iter().all(|w| (1e-30..=1e30).contains(w));
    let w_min = b.weights.iter().copied().fold(f64::INFINITY, f64::min);
    let (ra, rb) = (rows_of(b.ratios, nboot, n), rows_of(b.nome, nboot, n));
    let mut col = Vec::with_capacity(nboot);
    let mut work = DensityWork::default();
    for i in 0..nboot {
        let silent_a = sane && ra.silent(i, phi);
        let silent_b = sane && rb.silent(i, phi);
        // which of the five calls are made: the one that is returned, and those that may speak
        let make_s = k == 0 || !(silent_a && ones_silent);
        let mut make_wm = k == 1 || !(silent_a && se1_silent);
        // the penalised estimate: made, known to be silent, or to be decided with the weighted mode
        let pen_known = k != 2 && silent_a && pen_sane && {
            let range = ra.hi[i] - ra.lo[i];
            let h = (1.2 * range * phi).max(1e-8);
            let d = (range + 3.0 * h) * 1.000001 + 1e-9;
            w_min * d * d < CHISQ_SAFE
        };
        let pen_ask = !pen_known && k != 2 && silent_a && pen_sane;
        let make_p = !pen_known && !pen_ask;
        if pen_ask || make_p { make_wm = true; }
        let make_sn = k == 3 || !(silent_b && ones_silent);
        let make_wn = k == 4 || !(silent_b && se2_silent);

        let mut v = [f64::NAN; 5];
        if make_s || make_wm || make_p || pen_ask {
            let bi = row_of(b.ratios, nboot, n, i);
            let h = if make_s || make_wm { bandwidth(&bi, phi) } else { f64::NAN };
            if make_s { v[0] = mode_of(&bi, h, &w_ones, &mut work, warnings)?; }
            if make_wm { v[1] = mode_of(&bi, h, &w_se1, &mut work, warnings)?; }
            // one variant whose weight stays positive keeps the penalised weights in order
            let p_silent = pen_ask && v[1].is_finite() && (0..n).any(|j| mul(b.weights[j], sq(sub(bi[j], v[1]))) < CHISQ_SAFE);
            if make_p || (pen_ask && !p_silent) { v[2] = beta_penalised(&bi, b.weights, v[1], b.par, warnings)?; }
        }
        if make_sn || make_wn {
            let bn = row_of(b.nome, nboot, n, i);
            let h = bandwidth(&bn, phi);
            if make_sn { v[3] = mode_of(&bn, h, &w_ones, &mut work, warnings)?; }
            if make_wn { v[4] = mode_of(&bn, h, &w_se2, &mut work, warnings)?; }
        }
        col.push(v[k]);
    }
    Ok(col)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mr::{bits, Ctx};
    use crate::mr_mode::{beta, mr_mode};
    use crate::plan::Plan;
    use fast_rlib::nmath;
    use fast_rlib::rng::Rng;

    /// What the reasoning on the penalised weights rests on.
    #[test]
    fn upper_tail_of_chisq_is_positive_below_1000() {
        for x in [0.0, 1e-300, 1.0, 37.0, 500.0, 998.0, 999.0, 1000.0] {
            let p = nmath::pchisq(x, 1.0, false, false);
            assert!(p > 1e-222 && p <= 1.0, "{x}: {p:e}");
        }
    }

    /// `beta()` in two steps is `beta()`.
    #[test]
    fn mode_of_is_beta() {
        let mut rng = Rng::set_seed(5);
        let mut work = DensityWork::default();
        for round in 0..200 {
            let n = 3 + round % 30;
            let x: Vec<f64> = (0..n).map(|_| rng.rnorm1(0.2, 1.0)).collect();
            let se: Vec<f64> = (0..n).map(|_| 0.1 + rng.unif_rand()).collect();
            let phi = [1.0, 0.5, 0.25][round % 3];
            let (mut w1, mut w2) = (Vec::new(), Vec::new());
            let want = beta(&x, &se, phi, &mut w1);
            let got = mode_of(&x, bandwidth(&x, phi), &kernel_weights(&se).0, &mut work, &mut w2);
            assert_eq!(want.map(f64::to_bits), got.map(f64::to_bits));
            assert_eq!(w1, w2);
        }
    }

    /// The five calls of every replicate, as `mr_mode` makes them.
    fn plain_column(b: &Boot, which: Mode, warnings: &mut Vec<String>) -> Result<Vec<f64>, String> {
        let mut col = Vec::new();
        for i in 0..b.nboot {
            let bi = row_of(b.ratios, b.nboot, b.n, i);
            let bn = row_of(b.nome, b.nboot, b.n, i);
            let s = beta(&bi, b.ones, b.par.phi, warnings)?;
            let wm = beta(&bi, b.se1, b.par.phi, warnings)?;
            let p = beta_penalised(&bi, b.weights, wm, b.par, warnings)?;
            let sn = beta(&bn, b.ones, b.par.phi, warnings)?;
            let wn = beta(&bn, b.se2, b.par.phi, warnings)?;
            col.push([s, wm, p, sn, wn][which as usize]);
        }
        Ok(col)
    }

    /// Matrices of replicates in which one row makes an estimate that is not returned warn
    /// or stop: the column with the shortcut against the five calls of every replicate.
    #[test]
    fn column_with_a_row_that_speaks() {
        let mut rng = Rng::set_seed(7);
        let (n, nboot) = (4usize, 12usize);
        let (mut stopped, mut warned, mut quiet) = (0, 0, 0);
        // the rows put in place of row 5 of the first matrix (0 to 7) or of the second (8 to 11)
        let odd: [&[f64]; 12] = [
            &[0.3, 0.31, 0.29, 0.305],                    // nothing
            &[0.0, 0.076, 10.0, 10.076],                  // the mode between two of a pair, 38 standard errors from each
            &[0.0, 0.0755, 10.0, 10.0755],
            &[0.0, 0.001, 10.0, 10.001],                  // far apart, but the mode is on a pair
            &[0.3, f64::NAN, 0.29, 0.305],
            &[0.3, f64::INFINITY, 0.29, 0.305],
            &[3e7, 3e7 + 1e-8, 3e7 + 2e-8, 3e7 - 1e-8],   // the grid collapses
            &[1e160, -1e160, 1e155, 3.0],
            &[0.3, f64::NAN, 0.29, 0.305],
            &[0.3, f64::NEG_INFINITY, 0.29, 0.305],
            &[3e7, 3e7 + 1e-8, 3e7 + 2e-8, 3e7 - 1e-8],
            &[5e3, 5e3 + 1e-9, 5e3 + 2e-9, 5e3],
        ];
        for (kind, row) in odd.iter().enumerate() {
            for se in [[1e-3; 4], [1e-3, 2e-3, 5e-4, 1e-3], [1e-3, 0.0, 1e-3, 1e-3], [1e-3, 1e-20, 1e-3, 1e-3]] {
                let mut ratios: Vec<f64> = (0..n * nboot).map(|_| rng.rnorm1(0.3, 0.01)).collect();
                let mut nome: Vec<f64> = (0..n * nboot).map(|_| rng.rnorm1(0.3, 0.01)).collect();
                let target = if kind < 8 { &mut ratios } else { &mut nome };
                for j in 0..n { target[5 + j * nboot] = row[j]; }
                let ones = vec![1.0; n];
                let weights: Vec<f64> = se.iter().map(|&s| div(1.0, sq(s))).collect();
                let par = Parameters::default();
                let b = Boot { ratios: &ratios, nome: &nome, nboot, n, ones: &ones, se1: &se, se2: &se, weights: &weights, par: &par };
                for which in [Mode::Simple, Mode::Weighted, Mode::Penalised, Mode::SimpleNome, Mode::WeightedNome] {
                    let (mut w1, mut w2) = (Vec::new(), Vec::new());
                    let want = plain_column(&b, which, &mut w1);
                    let got = column(&b, which, &mut w2);
                    if want.is_err() { stopped += 1; } else if !w1.is_empty() { warned += 1; } else { quiet += 1; }
                    assert_eq!(want.map(|c| c.iter().map(|v| v.to_bits()).collect::<Vec<_>>()), got.map(|c| c.iter().map(|v| v.to_bits()).collect::<Vec<_>>()), "kind {kind} {se:?} {which:?}");
                    assert_eq!(w1, w2, "kind {kind} {se:?} {which:?}");
                }
            }
        }
        assert!(stopped >= 40 && warned >= 10 && quiet >= 20, "{stopped} stopped, {warned} warned, {quiet} quiet");
    }

    /// The four methods with the shortcut against the plain ones, on data that is ordinary
    /// and on data where estimates warn or stop: outliers that empty the penalised weights,
    /// huge and tiny values, standard errors of zero, missing and infinite values.
    #[test]
    fn shortcut_is_the_plain_path() {
        let mut rng = Rng::set_seed(11);
        let (mut stopped, mut warned, mut quiet) = (0, 0, 0);
        for round in 0..160 {
            let n = 3 + round % 14;
            let mut b_exp: Vec<f64> = (0..n).map(|_| rng.rnorm1(0.1, 0.03)).collect();
            let mut b_out: Vec<f64> = b_exp.iter().map(|&b| 0.4 * b + rng.rnorm1(0.0, 0.005)).collect();
            let mut se_exp: Vec<f64> = (0..n).map(|_| 0.002 + 0.01 * rng.unif_rand()).collect();
            let mut se_out: Vec<f64> = (0..n).map(|_| 0.002 + 0.01 * rng.unif_rand()).collect();
            match round % 16 {
                1 => { for j in 0..n { se_out[j] = 1e-5; se_exp[j] = 1e-6; b_out[j] = b_exp[j] * (j as f64 - 3.0) * 50.0; } }
                2 => { for j in 0..n { se_out[j] = 1e-7; se_exp[j] = 1e-8; b_out[j] = b_exp[j] * if j % 2 == 0 { 1.0 } else { 400.0 }; } }
                3 => { b_out[0] = 1e6; }
                4 => { for v in b_out.iter_mut() { *v *= 1e9; } for v in se_out.iter_mut() { *v *= 1e9; } }
                5 => { b_exp[1] = 1e-9; }
                6 => { se_exp[0] = 0.0; se_out[0] = 0.0; }
                7 => { for j in 0..n { se_exp[j] = 0.0; se_out[j] = 0.0; } }
                8 => { se_out[2] = f64::INFINITY; }
                9 => { for j in 0..n { b_out[j] = b_exp[j] * 0.4; se_exp[j] = 0.0; se_out[j] = 1e-12; } }
                10 => { for v in b_out.iter_mut() { *v += 1e5 * 0.1; } for j in 0..n { se_out[j] = 1e-9; se_exp[j] = 0.0; b_exp[j] = 0.1; } }
                11 => { se_out[0] = 1e-200; se_exp[0] = 1e-200; }
                // pairs of ratios about 76 standard errors apart: the mode lies between the two
                // of a pair, where the penalty of every variant is at the edge of the smallest
                // double, so that the penalised weights vanish in some replicates only
                0 if round >= 16 => {
                    let d = 0.074 + 0.0005 * (round / 16) as f64;
                    for j in 0..n { b_exp[j] = 0.1; se_exp[j] = 0.0; b_out[j] = 0.1 * ((j / 2) as f64 * 10.0 + (j % 2) as f64 * d); se_out[j] = 1e-4; }
                }
                12 => { se_out[0] = 1e30; }
                // ratios far from zero and close together: the grid of the estimate collapses
                13 | 14 | 15 => {
                    let size = [3e5, 3e6, 1e8][round % 16 - 13] * (1.0 + (round / 16) as f64);
                    for j in 0..n { b_exp[j] = 0.1; se_exp[j] = 0.0; b_out[j] = 0.1 * size; se_out[j] = 1e-9 * (1.0 + j as f64); }
                }
                _ => {}
            }
            let par = Parameters { nboot: 40, phi: [1.0, 0.5, 1.0, 3.0][round % 4], penk: if round % 32 == 13 { 0.0 } else { 20.0 }, ..Parameters::default() };
            for which in [Mode::Simple, Mode::Weighted, Mode::Penalised, Mode::SimpleNome, Mode::WeightedNome] {
                let (mut r1, mut r2) = (Rng::set_seed(round as i32), Rng::set_seed(round as i32));
                let mut plain = Ctx::new(&mut r1);
                let want = mr_mode(&b_exp, &b_out, &se_exp, &se_out, &par, which, &mut plain);
                let mut fast = Ctx::with(&mut r2, Plan::Direct);
                fast.fast = true;
                let got = mr_mode(&b_exp, &b_out, &se_exp, &se_out, &par, which, &mut fast);
                if want.is_err() { stopped += 1; } else if !plain.warnings.is_empty() { warned += 1; } else { quiet += 1; }
                assert_eq!(format!("{:?}", want.map(|r| bits(&r))), format!("{:?}", got.map(|r| bits(&r))), "round {round} {which:?}");
                assert_eq!(plain.warnings, fast.warnings, "round {round} {which:?}");
                drop((plain, fast));
                assert_eq!(r1.unif_rand(), r2.unif_rand(), "round {round} {which:?}: the stream");
            }
        }
        // the test is of no use unless it meets all three
        assert!(stopped > 20 && warned > 20 && quiet > 200, "{stopped} stopped, {warned} warned, {quiet} quiet");
    }
}
