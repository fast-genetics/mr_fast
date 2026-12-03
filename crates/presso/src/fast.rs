// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `MRPRESSO::mr_presso` 1.0 (MR-PRESSO: R/mr_presso.R) as [`crate::presso`] computes it, laid
//! out for speed: the same operations on the same numbers in the same order within every sum,
//! and the same random numbers taken from the stream in the same order. The plain path
//! (`crate::presso::mr_presso`) is the reference: the tests require the same result, the same
//! warnings and the same error from both.
use crate::presso::{corrected_without_distortion, format_results, pvalue_or_below, sampled_population, transform, Data, Results};
use crate::stream::{finish_norm, rnorm_case, RnormCase, Stream};
use fast_base::{is_na, Frame, Outcome, Value, NA_REAL};
use mr_fixes::Fixes;
use fast_rlib::nmath::r_pow;
use fast_rlib::rng::WARN_NAS;
use fast_rstats::linalg::Matrix;
use fast_rstats::stats::{lm_one_pass, predict_lm, sum, Lm};

/// `lm(BetaOutcome ~ -1 + BetaExposure, weights = Weights, data = ...)` on the given rows, as
/// `lm_rows` of the plain path, through the entry of `lm` that lists the dropped rows in one pass.
fn lm_rows(y: &[f64], x: &[f64], w: &[f64], rows: &[usize]) -> Result<Lm, String> {
    let xs: Vec<f64> = rows.iter().map(|&i| x[i]).collect();
    let ys: Vec<f64> = rows.iter().map(|&i| y[i]).collect();
    let ws: Vec<f64> = rows.iter().map(|&i| w[i]).collect();
    lm_one_pass(&Matrix::col_vector(&xs), &ys, Some(&ws), false)
}

/// How many leave-one-out sums are added side by side.
const LANES: usize = 8;

/// The vectors `rss_loo` works with, kept from one replicate to the next.
#[derive(Default)]
struct Scratch {
    yw: Vec<f64>,
    xw: Vec<f64>,
    sq: Vec<f64>,
    prefix: Vec<f64>,
    res2: Vec<f64>,
}

/// `getRSS_LOO` for one exposure: the residual sum of squares, and the leave-one-out
/// estimates in `ce`. The numbers are those of `rss_loo` of the plain path, which says what
/// the original computes; the layout differs in two ways that leave every sum as it is:
///
/// * The sum of the squares without variant i starts with the squares before i, added from
///   0 in their order: that is a running sum, which is kept (`prefix`) instead of being
///   added again for every i. The squares after i are then added to it one by one.
/// * The sums of LANES consecutive variants i are advanced together through the rows j. Each
///   of them still adds its own terms in the order of the rows; they only share the loop, so
///   that the processor works on several sums at a time (a sum alone waits for each of its
///   additions to finish before the next can start).
fn rss_loo(y: &[f64], x: &[f64], sqw: &[f64], s: &mut Scratch, ce: &mut Vec<f64>) -> Result<f64, String> {
    let n = y.len();
    // dataW <- data[, c(BetaOutcome, BetaExposure)] * sqrt(data[, "Weights"])
    s.yw.clear(); s.yw.extend((0..n).map(|i| y[i] * sqw[i]));
    s.xw.clear(); s.xw.extend((0..n).map(|i| x[i] * sqw[i]));
    s.sq.clear(); s.sq.extend(s.xw.iter().map(|&v| v * v));
    // prefix[i] = ((0 + sq[0]) + sq[1]) + ... + sq[i - 1]
    s.prefix.clear();
    let mut run = 0.0f64;
    for &v in &s.sq { s.prefix.push(run); run += v; }
    let (yw, xw, sq) = (&s.yw[..], &s.xw[..], &s.sq[..]);
    ce.clear();
    let mut i0 = 0;
    while i0 < n {
        let lanes = LANES.min(n - i0);
        let end = i0 + lanes;
        // t(X[-i, ]) %*% X[-i, ] for i = i0 + l; the lanes beyond n hold 1 and are not read
        let mut xtx = [1.0f64; LANES];
        for l in 0..lanes {
            let mut v = s.prefix[i0 + l];
            for &q in &sq[i0 + l + 1..end] { v += q; }
            xtx[l] = v;
        }
        for &q in &sq[end..] { for v in xtx.iter_mut() { *v += q; } }
        let mut inv = [0.0f64; LANES];
        for l in 0..lanes {
            // eigen() of the 1 x 1 matrix: the value is the element, the vector is 1
            if !xtx[l].is_finite() { return Err("infinite or missing values in 'x'".to_string()); }
            // vectors %*% (values^n * t(vectors))
            inv[l] = 0.0 + 1.0 * (r_pow(xtx[l], -1.0) * 1.0);
        }
        // ... %*% t(X[-i, ]) %*% Y[-i, ]: the rows before the lanes, the rows of the lanes
        // (each lane without its own row), the rows after them
        let mut acc = [0.0f64; LANES];
        for j in 0..i0 { let (a, b) = (yw[j], xw[j]); for l in 0..LANES { acc[l] += a * (0.0 + b * inv[l]); } }
        for j in i0..end { let (a, b) = (yw[j], xw[j]); for l in 0..lanes { if i0 + l != j { acc[l] += a * (0.0 + b * inv[l]); } } }
        for j in end..n { let (a, b) = (yw[j], xw[j]); for l in 0..LANES { acc[l] += a * (0.0 + b * inv[l]); } }
        ce.extend_from_slice(&acc[..lanes]);
        i0 = end;
    }
    // RSS <- sum((Y - CausalEstimate_LOO * X)^2, na.rm = TRUE)
    s.res2.clear();
    s.res2.extend((0..n).map(|i| { let d = yw[i] - ce[i] * xw[i]; d * d }));
    Ok(sum(&s.res2, true))
}

/// `work` on every item, on up to `threads` threads; the results in the order of the items.
/// An item is a part of the replicates that a thread computes by itself: nothing is shared
/// that is written, so the results do not depend on the number of threads.
fn in_parallel<T: Send, R: Send>(threads: usize, items: Vec<T>, work: &(dyn Fn(T) -> R + Sync)) -> Vec<R> {
    if threads <= 1 || items.len() <= 1 { return items.into_iter().map(work).collect(); }
    std::thread::scope(|scope| {
        let handles: Vec<_> = items.into_iter().map(|item| scope.spawn(move || work(item))).collect();
        handles.into_iter().map(|h| h.join().unwrap_or_else(|e| std::panic::resume_unwind(e))).collect()
    })
}

/// In how many replicates a part has, for `nrep` replicates of `cost` operations each: one
/// part per thread, and a single part when the work is too small to be worth a thread.
fn part_size(threads: usize, nrep: usize, cost: usize) -> usize {
    if threads <= 1 || nrep.saturating_mul(cost) < 2_000_000 { nrep.max(1) } else { nrep.div_ceil(threads).max(1) }
}

/// `mr_presso` with the stream [`Stream`]: the result, the warnings and the error of
/// `crate::presso::mr_presso` on the same arguments and the same state of the stream, and the
/// stream is left in the same state. `threads` is how many threads may be used.
#[allow(clippy::too_many_arguments)]
pub fn mr_presso_fast(data: &Frame, beta_outcome: &str, beta_exposure: &[&str], sd_outcome: &str, sd_exposure: &[&str],
                      outlier_test: bool, distortion_test: bool, signif_threshold: f64, nb_distribution: f64,
                      seed: Option<i32>, stream: &mut Stream, threads: usize) -> Outcome {
    mr_presso_fast_fixes(data, beta_outcome, beta_exposure, sd_outcome, sd_exposure, outlier_test, distortion_test,
                         signif_threshold, nb_distribution, seed, stream, threads, Fixes::none()).0
}

/// [`mr_presso_fast`] with the changes `fixes` of the default mode: the result, the warnings,
/// the error, the messages and the state of the stream of `crate::presso::mr_presso_fixes`.
#[allow(clippy::too_many_arguments)]
pub fn mr_presso_fast_fixes(data: &Frame, beta_outcome: &str, beta_exposure: &[&str], sd_outcome: &str, sd_exposure: &[&str],
                            outlier_test: bool, distortion_test: bool, signif_threshold: f64, nb_distribution: f64,
                            seed: Option<i32>, stream: &mut Stream, threads: usize, fixes: Fixes) -> (Outcome, Vec<String>) {
    let mut warnings = Vec::new();
    let mut notes = Vec::new();
    let value = run(data, beta_outcome, beta_exposure, sd_outcome, sd_exposure, outlier_test, distortion_test,
                    signif_threshold, nb_distribution, seed, stream, threads.max(1), fixes, &mut warnings, &mut notes);
    (Outcome { warnings, value }, notes)
}

#[allow(clippy::too_many_arguments)]
fn run(data: &Frame, beta_outcome: &str, beta_exposure: &[&str], sd_outcome: &str, sd_exposure: &[&str],
       outlier_test: bool, distortion_test: bool, thr: f64, nb: f64,
       seed: Option<i32>, stream: &mut Stream, threads: usize, fixes: Fixes, warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<Value, String> {
    if let Some(s) = seed { *stream = Stream::set_seed(s); }
    let Data { bx_name, rownames, n, by, bx, sy, sx, w, sqw, nrep } = transform(data, beta_outcome, beta_exposure, sd_outcome, sd_exposure, thr, nb)?;
    let mut outlier_test = outlier_test;
    let all: Vec<usize> = (0..n).collect();

    // 1- Computing the observed residual sum of squares (RSS)
    let mut scratch = Scratch::default();
    let mut ce_obs = Vec::new();
    let rss_obs = rss_loo(&by, &bx, &sqw, &mut scratch, &mut ce_obs)?;

    // 2- Computing the distribtion of expected residual sum of squares (RSS)
    // The n regressions without one variant and their predictions, once (as the plain path).
    let mut pred = Vec::with_capacity(n);
    let mut pred_warnings: Vec<Vec<String>> = Vec::with_capacity(n);
    for i in 0..n {
        let rows: Vec<usize> = (0..n).filter(|&j| j != i).collect();
        let fit = lm_rows(&by, &bx, &w, &rows)?;
        let p = predict_lm(&fit, &Matrix::new(1, 1, vec![bx[i]]))?;
        pred.push(p.value.fit[0]);
        pred_warnings.push(p.warnings);
    }
    // The draws of all replicates, in the order of the original: per replicate the n
    // exposure effects, then the n outcome effects. A replicate is the rows r * n .. of
    // `random_bx` and `random_by`. Whether rnorm draws does not depend on the replicate, and
    // a deviate is always made of two numbers of the stream: the numbers are taken from the
    // stream here, one after the other, and each deviate is left as the number norm_rand()
    // gives to qnorm. The rest (qnorm, mean + sd * deviate) is done by the threads.
    let cells = nrep.checked_mul(n).expect("capacity overflow");
    let draws_x: Vec<bool> = (0..n).map(|i| matches!(rnorm_case(bx[i], sx[i]), RnormCase::Draw)).collect();
    let draws_y: Vec<bool> = (0..n).map(|i| matches!(rnorm_case(pred[i], sy[i]), RnormCase::Draw)).collect();
    let mut random_bx = vec![0.0f64; cells];
    let mut random_by = vec![0.0f64; cells];
    for r in 0..nrep {
        for (slot, &d) in random_bx[r * n..(r + 1) * n].iter_mut().zip(&draws_x) { if d { *slot = stream.norm_uniform(); } }
        for (slot, &d) in random_by[r * n..(r + 1) * n].iter_mut().zip(&draws_y) { if d { *slot = stream.norm_uniform(); } }
    }
    // rnorm(nrow(data), data[, BetaExposure], data[, SdExposure]), rnorm(1, predict(...), data[i, SdOutcome])
    // and getRSS_LOO of the replicate: Ok(the replicates with RSSexp > RSSobs), or the first error
    let per = part_size(threads, nrep, n * n);
    let parts: Vec<(&mut [f64], &mut [f64])> = if n == 0 { Vec::new() } else { random_bx.chunks_mut(per * n).zip(random_by.chunks_mut(per * n)).collect() };
    let counts = in_parallel(threads, parts, &|(part_x, part_y): (&mut [f64], &mut [f64])| -> Result<usize, String> {
        let mut scratch = Scratch::default();
        let mut ce = Vec::new();
        let mut exceed: Result<usize, String> = Ok(0);
        for (rx, ry) in part_x.chunks_mut(n).zip(part_y.chunks_mut(n)) {
            for i in 0..n {
                rx[i] = match rnorm_case(bx[i], sx[i]) { RnormCase::Fixed(v) => v, RnormCase::Draw => bx[i] + sx[i] * finish_norm(rx[i]) };
                ry[i] = match rnorm_case(pred[i], sy[i]) { RnormCase::Fixed(v) => v, RnormCase::Draw => pred[i] + sy[i] * finish_norm(ry[i]) };
            }
            // after an error the data of the other replicates are still made (their warnings
            // come before the error), their sums of squares are not
            if let Ok(count) = &mut exceed {
                match rss_loo(ry, rx, &sqw, &mut scratch, &mut ce) {
                    Ok(rss) => if rss > rss_obs { *count += 1; },
                    Err(e) => exceed = Err(e),
                }
            }
        }
        exceed
    });
    // The warnings of the replicates, in their order: of rnorm on the exposure effects, then
    // per variant those of predict and of rnorm.
    let any_pred_warning = pred_warnings.iter().any(|w| !w.is_empty());
    for r in 0..nrep {
        let (rx, ry) = (&random_bx[r * n..(r + 1) * n], &random_by[r * n..(r + 1) * n]);
        if rx.iter().any(|v| v.is_nan()) { warnings.push(WARN_NAS.to_string()); }
        if any_pred_warning || ry.iter().any(|v| v.is_nan()) {
            for i in 0..n {
                warnings.extend(pred_warnings[i].iter().cloned());
                if ry[i].is_nan() { warnings.push(WARN_NAS.to_string()); }
            }
        }
    }
    // the original computes the replicates in their order: the first error is its error
    let mut exceed = 0usize;
    for c in counts { exceed += c?; }
    let global_p = exceed as f64 / nb;

    // 3- Computing the single IV outlier test
    let mut outlier_rss: Vec<f64> = Vec::new();
    let mut outlier_p: Vec<Option<f64>> = Vec::new();
    if global_p < thr && outlier_test {
        for snv in 0..n {
            let dif = by[snv] - bx[snv] * ce_obs[snv];
            let dif2 = dif * dif;
            let mut count = Some(0usize);
            for r in 0..nrep {
                let e = random_by[r * n + snv] - random_bx[r * n + snv] * ce_obs[snv];
                let e2 = e * e;
                if e2.is_nan() || dif2.is_nan() { count = None; break; }
                if e2 > dif2 { count = count.map(|c| c + 1); }
            }
            outlier_rss.push(dif2);
            outlier_p.push(count.map(|c| { let p = c as f64 / nrep as f64 * n as f64; if p < 1.0 { p } else { 1.0 } }));
        }
    } else {
        outlier_test = false;
    }
    drop(random_bx);
    drop(random_by);

    // 4- Computing the test of the distortion of the causal estimate
    let mod_all = lm_rows(&by, &bx, &w, &all)?;
    let mut mod_no_outliers: Option<Lm> = None;
    let mut bias_test: Option<Vec<(String, Value)>> = None;
    if distortion_test && outlier_test {
        let is_outlier: Vec<bool> = outlier_p.iter().map(|p| p.map(|p| p <= thr).unwrap_or(false)).collect();
        let ref_outlier: Vec<usize> = (0..n).filter(|&i| is_outlier[i]).collect();
        let others: Vec<usize> = (0..n).filter(|&i| !is_outlier[i]).collect();
        let k = ref_outlier.len();
        let na = || Value::Lgl(vec![None], None);
        bias_test = Some(if k == 0 {
            vec![("Outliers Indices".to_string(), Value::str(vec!["No significant outliers"])), ("Distortion Coefficient".to_string(), na()), ("Pvalue".to_string(), na())]
        } else if k == n {
            vec![("Outliers Indices".to_string(), Value::str(vec!["All SNPs considered as outliers"])), ("Distortion Coefficient".to_string(), na()), ("Pvalue".to_string(), na())]
        } else {
            // getRandomBias, as the plain path: per replicate n - k permutations of which the
            // first element is kept, and the regression on the first n - k of
            // c(refOutlier, draws). Only those of the draws that the regression uses are stored.
            let population = sampled_population(&others, fixes, notes);
            let m = population.len();
            let used = (n - k).saturating_sub(k);
            let start = stream.clone();
            // all the draws, in their order (on several threads: see Stream::sample_firsts)
            let draws = nrep.checked_mul(n - k).expect("capacity overflow");
            let firsts = stream.sample_firsts(m, draws, threads);
            let mut kept = vec![0usize; nrep * used];
            for r in 0..nrep {
                for d in 0..used { kept[r * used + d] = population[firsts[r * (n - k) + d] as usize]; }
            }
            drop(firsts);
            // the regressions of the replicates: the coefficients, or the first replicate
            // that stops and its error
            let per = part_size(threads, nrep, 200 * (n - k));
            let parts: Vec<(usize, usize)> = (0..nrep).step_by(per).map(|r0| (r0, (r0 + per).min(nrep))).collect();
            let fits = in_parallel(threads, parts, &|(r0, r1): (usize, usize)| -> Result<Vec<f64>, (usize, String)> {
                let mut coefficients = Vec::with_capacity(r1 - r0);
                let mut indices: Vec<usize> = Vec::with_capacity(n);
                for r in r0..r1 {
                    indices.clear();
                    indices.extend_from_slice(&ref_outlier[..k.min(n - k)]);
                    indices.extend_from_slice(&kept[r * used..(r + 1) * used]);
                    coefficients.push(lm_rows(&by, &bx, &w, &indices).map_err(|e| (r, e))?.coefficients[0]);
                }
                Ok(coefficients)
            });
            let mut bias_exp = Vec::with_capacity(nrep);
            for part in fits {
                match part {
                    Ok(c) => bias_exp.extend(c),
                    Err((r, e)) => {
                        // the original stops in this replicate, before the draws of the next
                        *stream = start;
                        stream.sample_firsts(m, (r + 1) * (n - k), 1);
                        return Err(e);
                    }
                }
            }
            let fit = lm_rows(&by, &bx, &w, &others)?;
            let (a, b) = (mod_all.coefficients[0], fit.coefficients[0]);
            mod_no_outliers = Some(fit);
            let bias_obs = (a - b) / b.abs();
            let mut count = Some(0usize);
            for &c in &bias_exp {
                let e = (a - c) / c.abs();
                if e.is_nan() || bias_obs.is_nan() { count = None; break; }
                if e.abs() > bias_obs.abs() { count = count.map(|c| c + 1); }
            }
            let coefficient = if is_na(b) || is_na(a) { NA_REAL } else { 100.0 * bias_obs };
            vec![("Outliers Indices".to_string(), Value::int(ref_outlier.iter().map(|&i| i as i32 + 1).collect())),
                 ("Distortion Coefficient".to_string(), Value::dbl(vec![coefficient])),
                 ("Pvalue".to_string(), pvalue_or_below(count.map(|c| c as f64 / nb), nb))]
        });
    }

    if outlier_test && !distortion_test {
        if let Some(others) = corrected_without_distortion(&outlier_p, thr, fixes, notes) { mod_no_outliers = Some(lm_rows(&by, &bx, &w, &others)?); }
    }

    // 5- Formatting the results
    format_results(Results { bx_name, rownames, n, rss_obs, global_p, outlier: if outlier_test { Some((outlier_rss, outlier_p)) } else { None },
                             bias_test, distortion_test, mod_all, mod_no_outliers }, thr, nb, warnings)
}
