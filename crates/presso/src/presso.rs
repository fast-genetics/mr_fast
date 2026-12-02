// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `MRPRESSO::mr_presso` 1.0 (MR-PRESSO: R/mr_presso.R), for one exposure: the global test,
//! the outlier test, the distortion test, and the list it returns. The steps keep the
//! numbers of the comments of the original (0 to 5).
use fast_base::{is_na, Frame, Outcome, Value, NA_REAL};
use mr_fixes::{Fixes, PRESSO_CORRECTED_ESTIMATE, PRESSO_SAMPLE_ONE};
use mr_plink::rnum::as_character;
use fast_rlib::nmath::{pt, r_pow};
use fast_rlib::rng::{Rng, WARN_NAS};
use fast_rstats::linalg::Matrix;
use fast_rstats::stats::{lm, predict_lm, sum, summary_lm, Lm};

/// The warning of step 5 when no outlier-corrected model was fitted.
pub const WARN_NO_OUTLIER: &str = "No outlier were identified, therefore the results for the outlier-corrected MR are set to NA";

/// A column of `data` as R computes with it: doubles, with integers and logicals converted.
fn numeric_column(data: &Frame, name: &str) -> Result<Vec<f64>, String> {
    match data.get(name) {
        None => Err("undefined columns selected".to_string()),
        Some(Value::Dbl(v, _)) => Ok(v.clone()),
        Some(Value::Int(v, _)) => Ok(v.iter().map(|x| x.map(|i| i as f64).unwrap_or(NA_REAL)).collect()),
        Some(Value::Lgl(v, _)) => Ok(v.iter().map(|x| x.map(|b| b as i32 as f64).unwrap_or(NA_REAL)).collect()),
        // sign() of a character column, and so on
        Some(_) => Err("non-numeric argument to mathematical function".to_string()),
    }
}

/// R's `sign`.
fn sign(x: f64) -> f64 {
    if x.is_nan() { x } else if x > 0.0 { 1.0 } else if x == 0.0 { 0.0 } else { -1.0 }
}

/// `lm(BetaOutcome ~ -1 + BetaExposure, weights = Weights, data = ...)` on the given rows.
fn lm_rows(y: &[f64], x: &[f64], w: &[f64], rows: &[usize]) -> Result<Lm, String> {
    let xs: Vec<f64> = rows.iter().map(|&i| x[i]).collect();
    let ys: Vec<f64> = rows.iter().map(|&i| y[i]).collect();
    let ws: Vec<f64> = rows.iter().map(|&i| w[i]).collect();
    lm(&Matrix::col_vector(&xs), &ys, Some(&ws), false)
}

/// `getRSS_LOO` for one exposure: the leave-one-out causal estimates and the residual sum of
/// squares. `y` and `x` are the two effect columns, `sqw` is sqrt(Weights).
///
/// For each variant i the original computes, on the weighted columns without row i,
/// `(t(X) %*% X) %^% (-1) %*% t(X) %*% Y`, where `%^%` goes through `eigen`. With one
/// exposure every product is a row times a column or a number times a row, which R gives to
/// dgemv (or to its own loop when a NaN or an infinity is there): both add the products in the
/// order of the rows, starting from 0, in double.
fn rss_loo(y: &[f64], x: &[f64], sqw: &[f64]) -> Result<(f64, Vec<f64>), String> {
    let n = y.len();
    // dataW <- data[, c(BetaOutcome, BetaExposure)] * sqrt(data[, "Weights"])
    let yw: Vec<f64> = (0..n).map(|i| y[i] * sqw[i]).collect();
    let xw: Vec<f64> = (0..n).map(|i| x[i] * sqw[i]).collect();
    let sq: Vec<f64> = xw.iter().map(|&v| v * v).collect();
    let mut ce = Vec::with_capacity(n);
    for i in 0..n {
        // t(X[-i, ]) %*% X[-i, ]: a 1 x 1 matrix
        let mut xtx = 0.0f64;
        for j in 0..i { xtx += sq[j]; }
        for j in i + 1..n { xtx += sq[j]; }
        // eigen() of it: the value is the element, the vector is 1
        if !xtx.is_finite() { return Err("infinite or missing values in 'x'".to_string()); }
        // vectors %*% (values^n * t(vectors))
        let inv = 0.0 + 1.0 * (r_pow(xtx, -1.0) * 1.0);
        // ... %*% t(X[-i, ]) %*% Y[-i, ]
        let mut s = 0.0f64;
        for j in 0..i { s += yw[j] * (0.0 + xw[j] * inv); }
        for j in i + 1..n { s += yw[j] * (0.0 + xw[j] * inv); }
        ce.push(s);
    }
    // RSS <- sum((Y - CausalEstimate_LOO * X)^2, na.rm = TRUE)
    let res2: Vec<f64> = (0..n).map(|i| { let d = yw[i] - ce[i] * xw[i]; d * d }).collect();
    Ok((sum(&res2, true), ce))
}

/// `ifelse(p == 0, paste0("<", 1/NbDistribution), p)` of step 5 for one p-value.
pub(crate) fn pvalue_or_below(p: Option<f64>, nb: f64) -> Value {
    match p {
        None => Value::Lgl(vec![None], None),
        Some(p) if p == 0.0 => Value::str(vec![format!("<{}", as_character(1.0 / nb))]),
        Some(p) => Value::dbl(vec![p]),
    }
}

/// The data of one call after step 0 of the original: the rows without a missing value, the
/// effects turned to a positive effect on the exposure, the weights.
pub(crate) struct Data<'a> {
    pub bx_name: &'a str,
    pub rownames: Vec<String>,
    pub n: usize,
    pub by: Vec<f64>,
    pub bx: Vec<f64>,
    pub sy: Vec<f64>,
    pub sx: Vec<f64>,
    pub w: Vec<f64>,
    pub sqw: Vec<f64>,
    pub nrep: usize,
}

/// The checks of the arguments and step 0, which draw no random number.
pub(crate) fn transform<'a>(data: &Frame, beta_outcome: &str, beta_exposure: &[&'a str], sd_outcome: &str, sd_exposure: &[&str], thr: f64, nb: f64) -> Result<Data<'a>, String> {
    if thr.is_nan() || nb.is_nan() { return Err("missing value where TRUE/FALSE needed".to_string()); }
    if thr > 1.0 { return Err("The significance threshold cannot be greater than 1".to_string()); }
    if beta_exposure.len() != sd_exposure.len() { return Err("BetaExposure and SdExposure must have the same number of elements".to_string()); }
    if beta_exposure.len() != 1 {
        return Err(format!("mr_presso with {} exposures is not ported (only one exposure)", beta_exposure.len()));
    }
    let (bx_name, sx_name) = (beta_exposure[0], sd_exposure[0]);

    // 0- Transforming the data + checking number of observations
    let cols = [numeric_column(data, beta_outcome)?, numeric_column(data, bx_name)?, numeric_column(data, sd_outcome)?, numeric_column(data, sx_name)?];
    let keep: Vec<usize> = (0..cols[0].len()).filter(|&i| cols.iter().all(|c| !c[i].is_nan())).collect();
    let rownames: Vec<String> = keep.iter().map(|&i| match &data.rownames { Some(r) => r[i].clone(), None => (i + 1).to_string() }).collect();
    let n = keep.len();
    let sg: Vec<f64> = keep.iter().map(|&i| sign(cols[1][i])).collect();
    let by: Vec<f64> = keep.iter().zip(&sg).map(|(&i, &s)| cols[0][i] * s).collect();
    let bx: Vec<f64> = keep.iter().zip(&sg).map(|(&i, &s)| cols[1][i] * s).collect();
    let sy: Vec<f64> = keep.iter().map(|&i| cols[2][i]).collect();
    let sx: Vec<f64> = keep.iter().map(|&i| cols[3][i]).collect();
    let w: Vec<f64> = sy.iter().map(|&s| 1.0 / (s * s)).collect();
    if n <= beta_exposure.len() + 2 { return Err("Not enough intrumental variables".to_string()); }
    if n as f64 >= nb { return Err("Not enough elements to compute empirical P-values, increase NbDistribution".to_string()); }
    // replicate(NbDistribution, ...) runs as many times as integer(NbDistribution) is long
    let nrep = nb as usize;
    let sqw: Vec<f64> = w.iter().map(|v| v.sqrt()).collect();
    Ok(Data { bx_name, rownames, n, by, bx, sy, sx, w, sqw, nrep })
}

/// `MRPRESSO::mr_presso(BetaOutcome, BetaExposure, SdOutcome, SdExposure, data, OUTLIERtest,
/// DISTORTIONtest, SignifThreshold, NbDistribution, seed)`.
///
/// `data` is the data frame (its row names, or 1 .. n when it has none, name the rows of the
/// outlier test). `rng` is R's global random stream: `seed`, when given, restarts it
/// (`set.seed(seed)`), and the draws are taken from it in the order of the original.
/// More than one exposure is not ported and gives an error of the port.
#[allow(clippy::too_many_arguments)]
pub fn mr_presso(data: &Frame, beta_outcome: &str, beta_exposure: &[&str], sd_outcome: &str, sd_exposure: &[&str],
                 outlier_test: bool, distortion_test: bool, signif_threshold: f64, nb_distribution: f64,
                 seed: Option<i32>, rng: &mut Rng) -> Outcome {
    mr_presso_fixes(data, beta_outcome, beta_exposure, sd_outcome, sd_exposure, outlier_test, distortion_test,
                    signif_threshold, nb_distribution, seed, rng, Fixes::none()).0
}

/// [`mr_presso`] with the changes `fixes` of the default mode (of them `presso-sample-one`
/// and `presso-corrected-estimate` are this function's). Beside the result come the messages `mr_fast: <name>: ...` of the
/// changes that made this call differ from the original; without changes there is none and
/// the result is that of [`mr_presso`].
#[allow(clippy::too_many_arguments)]
pub fn mr_presso_fixes(data: &Frame, beta_outcome: &str, beta_exposure: &[&str], sd_outcome: &str, sd_exposure: &[&str],
                       outlier_test: bool, distortion_test: bool, signif_threshold: f64, nb_distribution: f64,
                       seed: Option<i32>, rng: &mut Rng, fixes: Fixes) -> (Outcome, Vec<String>) {
    let mut warnings = Vec::new();
    let mut notes = Vec::new();
    let value = run(data, beta_outcome, beta_exposure, sd_outcome, sd_exposure, outlier_test, distortion_test,
                    signif_threshold, nb_distribution, seed, rng, fixes, &mut warnings, &mut notes);
    (Outcome { warnings, value }, notes)
}

/// The change `presso-corrected-estimate`: the variants that are not outliers, when the
/// outlier-corrected regression has to be fitted outside the distortion test, and its message.
///
/// The original fits `mod_noOutliers` (`lm` on `data[-refOutlier, ]`) only inside
/// `if(DISTORTIONtest & OUTLIERtest)`, and step 5 takes `exists("mod_noOutliers")` for "outliers
/// were identified". With the outlier test run, outliers found and no distortion test, the row
/// "Outlier-corrected" is therefore NA and the warning says that no outlier was identified.
/// With the change that regression is fitted then too: the same call of `lm` on the same rows
/// as with the distortion test. Nothing else of the original looks at `mod_noOutliers`.
/// When every variant is an outlier there is no row to fit on, and the original's NA and
/// warning stay, as they are with the distortion test.
pub(crate) fn corrected_without_distortion(outlier_p: &[Option<f64>], thr: f64, fixes: Fixes, notes: &mut Vec<String>) -> Option<Vec<usize>> {
    if !fixes.has(PRESSO_CORRECTED_ESTIMATE) { return None; }
    // refOutlier <- which(OutlierTest$Pvalue <= SignifThreshold)
    let others: Vec<usize> = (0..outlier_p.len()).filter(|&i| !outlier_p[i].map(|p| p <= thr).unwrap_or(false)).collect();
    let k = outlier_p.len() - others.len();
    if k == 0 || others.is_empty() { return None; }
    notes.push(format!("mr_fast: {}: {} outliers were found and the distortion test was not asked. The outlier-corrected estimate is the regression without them, where the original gives NA.",
                       PRESSO_CORRECTED_ESTIMATE.name, k));
    Some(others)
}

/// The variants `sample(setdiff(1:nrow(data), refOutlier))` permutes, numbered from 0, and
/// the message of `presso-sample-one` when the change made them other than the original's.
///
/// With one variant left that is not an outlier, `sample()` is given a single number v and
/// permutes 1 .. v (R's `sample(x)` with `x` of length one). With the change that variant is
/// drawn, as `x[sample.int(length(x))]` draws it (the form that R's help of `sample` gives
/// for this case): one number of the stream per draw. The two are the same when v is 1.
pub(crate) fn sampled_population(others: &[usize], fixes: Fixes, notes: &mut Vec<String>) -> Vec<usize> {
    if others.len() != 1 { return others.to_vec(); }
    if !fixes.has(PRESSO_SAMPLE_ONE) { return (0..=others[0]).collect(); }
    if others[0] > 0 {
        notes.push(format!("mr_fast: {}: the one variant that is not an outlier (row {}) was drawn in the distortion test. The result is the original's, the random stream is left in another state.",
                           PRESSO_SAMPLE_ONE.name, others[0] + 1));
    }
    others.to_vec()
}

#[allow(clippy::too_many_arguments)]
fn run(data: &Frame, beta_outcome: &str, beta_exposure: &[&str], sd_outcome: &str, sd_exposure: &[&str],
       outlier_test: bool, distortion_test: bool, thr: f64, nb: f64,
       seed: Option<i32>, rng: &mut Rng, fixes: Fixes, warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<Value, String> {
    if let Some(s) = seed { *rng = Rng::set_seed(s); }
    let Data { bx_name, rownames, n, by, bx, sy, sx, w, sqw, nrep } = transform(data, beta_outcome, beta_exposure, sd_outcome, sd_exposure, thr, nb)?;
    let mut outlier_test = outlier_test;
    let all: Vec<usize> = (0..n).collect();

    // 1- Computing the observed residual sum of squares (RSS)
    let (rss_obs, ce_obs) = rss_loo(&by, &bx, &sqw)?;

    // 2- Computing the distribtion of expected residual sum of squares (RSS)
    // getRandomData fits the same n regressions (each without one variant) in every replicate
    // and predicts the left-out variant: these do not depend on the draws, so they are
    // computed once, and their warnings are repeated for every replicate.
    let mut pred = Vec::with_capacity(n);
    let mut pred_warnings: Vec<Vec<String>> = Vec::with_capacity(n);
    for i in 0..n {
        let rows: Vec<usize> = (0..n).filter(|&j| j != i).collect();
        let fit = lm_rows(&by, &bx, &w, &rows)?;
        let p = predict_lm(&fit, &Matrix::new(1, 1, vec![bx[i]]))?;
        pred.push(p.value.fit[0]);
        pred_warnings.push(p.warnings);
    }
    let mut random_bx: Vec<Vec<f64>> = Vec::with_capacity(nrep);
    let mut random_by: Vec<Vec<f64>> = Vec::with_capacity(nrep);
    for _ in 0..nrep {
        // rnorm(nrow(data), data[, BetaExposure], data[, SdExposure])
        let rx = rng.rnorm(n, &bx, &sx);
        if rx.iter().any(|v| v.is_nan()) { warnings.push(WARN_NAS.to_string()); }
        // sapply(1:nrow(data), function(i) rnorm(1, predict(mod_IVW[[i]], newdata = data[i, ]), data[i, SdOutcome]))
        let mut ry = Vec::with_capacity(n);
        for i in 0..n {
            warnings.extend(pred_warnings[i].iter().cloned());
            let v = rng.rnorm1(pred[i], sy[i]);
            if v.is_nan() { warnings.push(WARN_NAS.to_string()); }
            ry.push(v);
        }
        random_bx.push(rx);
        random_by.push(ry);
    }
    let mut exceed = 0usize;
    for r in 0..nrep {
        let (rss, _) = rss_loo(&random_by[r], &random_bx[r], &sqw)?;
        if rss > rss_obs { exceed += 1; }
    }
    // a sum of squares without its missing terms is never missing, so the count is not either
    let global_p = exceed as f64 / nb;

    // 3- Computing the single IV outlier test
    let mut outlier_rss: Vec<f64> = Vec::new();
    let mut outlier_p: Vec<Option<f64>> = Vec::new();
    if global_p < thr && outlier_test {
        for snv in 0..n {
            let dif = by[snv] - bx[snv] * ce_obs[snv];
            let dif2 = dif * dif;
            // sum(Exp^2 > Dif^2): missing as soon as one comparison is
            let mut count = Some(0usize);
            for r in 0..nrep {
                let e = random_by[r][snv] - random_bx[r][snv] * ce_obs[snv];
                let e2 = e * e;
                if e2.is_nan() || dif2.is_nan() { count = None; break; }
                if e2 > dif2 { count = count.map(|c| c + 1); }
            }
            outlier_rss.push(dif2);
            // Bonferroni correction: apply(cbind(Pvalue * nrow(data), 1), 1, min)
            outlier_p.push(count.map(|c| { let p = c as f64 / nrep as f64 * n as f64; if p < 1.0 { p } else { 1.0 } }));
        }
    } else {
        outlier_test = false;
    }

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
            // getRandomBias: n - k times sample(setdiff(1:nrow(data), refOutlier))[1]. The whole
            // permutation is drawn each time and its first element kept. With a single variant
            // that is not an outlier, sample() permutes 1 .. that variant's number instead
            // (unless the change presso-sample-one is on: see sampled_population).
            // The regression then takes the first n - k of c(refOutlier, draws): the outliers
            // themselves and n - 2k of the draws.
            let population = sampled_population(&others, fixes, notes);
            let m = population.len();
            let mut bias_exp = Vec::with_capacity(nrep);
            let mut indices: Vec<usize> = Vec::with_capacity(n);
            for _ in 0..nrep {
                indices.clear();
                indices.extend_from_slice(&ref_outlier);
                for _ in 0..n - k {
                    let first = population[rng.unif_index(m as f64) as usize];
                    let mut left = m - 1;
                    while left > 0 { rng.unif_index(left as f64); left -= 1; }
                    indices.push(first);
                }
                let fit = lm_rows(&by, &bx, &w, &indices[..n - k])?;
                bias_exp.push(fit.coefficients[0]);
            }
            let fit = lm_rows(&by, &bx, &w, &others)?;
            let (a, b) = (mod_all.coefficients[0], fit.coefficients[0]);
            mod_no_outliers = Some(fit);
            let bias_obs = (a - b) / b.abs();
            // sum(abs(BiasExp) > abs(BiasObs)) / NbDistribution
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

    format_results(Results { bx_name, rownames, n, rss_obs, global_p, outlier: if outlier_test { Some((outlier_rss, outlier_p)) } else { None },
                             bias_test, distortion_test, mod_all, mod_no_outliers }, thr, nb, warnings)
}

/// What steps 1 to 4 leave for step 5. `outlier` is there when the outlier test was run.
pub(crate) struct Results<'a> {
    pub bx_name: &'a str,
    pub rownames: Vec<String>,
    pub n: usize,
    pub rss_obs: f64,
    pub global_p: f64,
    pub outlier: Option<(Vec<f64>, Vec<Option<f64>>)>,
    pub bias_test: Option<Vec<(String, Value)>>,
    pub distortion_test: bool,
    pub mod_all: Lm,
    pub mod_no_outliers: Option<Lm>,
}

/// Step 5 of the original: the list it returns, and its last warnings.
pub(crate) fn format_results(r: Results, thr: f64, nb: f64, warnings: &mut Vec<String>) -> Result<Value, String> {
    let Results { bx_name, rownames, n, rss_obs, global_p, outlier, bias_test, distortion_test, mod_all, mod_no_outliers } = r;
    // 5- Formatting the results
    let mut res: Vec<(String, Value)> = vec![("Global Test".to_string(), Value::List(vec![
        ("RSSobs".to_string(), Value::dbl(vec![rss_obs])), ("Pvalue".to_string(), pvalue_or_below(Some(global_p), nb))]))];
    if let Some((outlier_rss, outlier_p)) = outlier {
        // replace(Pvalue, Pvalue == 0, paste0("<", nrow(data)/NbDistribution)) makes the column character
        let below = format!("<{}", as_character(n as f64 / nb));
        let p: Vec<Option<String>> = outlier_p.iter().map(|p| p.map(|p| if p == 0.0 { below.clone() } else { as_character(p) })).collect();
        let mut f = Frame::new();
        f.push("RSSobs", Value::dbl(outlier_rss));
        f.push("Pvalue", Value::Str(p, None));
        f.rownames = Some(rownames);
        res.push(("Outlier Test".to_string(), Value::Frame(f)));
        if let Some(b) = bias_test.filter(|_| distortion_test) { res.push(("Distortion Test".to_string(), Value::List(b))); }
        if n as f64 / nb > thr {
            warnings.push(format!("Outlier test unstable. The significance threshold of {} for the outlier test is not achievable with only {} to compute the null distribution. The current precision is <{}. Increase NbDistribution.",
                                  as_character(thr), as_character(nb), as_character(n as f64 / nb)));
        }
    }

    // summary(mod)$coefficients: estimate, standard error, t value, and
    // 2 * pt(abs(t), rdf, lower.tail = FALSE)
    let mut coefficients = |m: &Lm| -> Result<[f64; 4], String> {
        let s = summary_lm(m)?;
        warnings.extend(s.warnings);
        let c = &s.value.coefficients;
        // an aliased coefficient has no row, and cbind.data.frame stops
        if c.nrow == 0 { return Err("arguments imply differing number of rows: 1, 0".to_string()); }
        let t = c.data[2 * c.nrow];
        Ok([c.data[0], c.data[c.nrow], t, 2.0 * pt(t.abs(), s.value.df[1] as f64, false, false)])
    };
    let raw = coefficients(&mod_all)?;
    let corrected = match &mod_no_outliers {
        Some(m) => coefficients(m)?,
        None => { warnings.push(WARN_NO_OUTLIER.to_string()); [NA_REAL; 4] }
    };
    let mut mr = Frame::new();
    mr.push("Exposure", Value::str(vec![bx_name, bx_name]));
    mr.push("MR Analysis", Value::str(vec!["Raw", "Outlier-corrected"]));
    for (j, name) in ["Causal Estimate", "Sd", "T-stat", "P-value"].iter().enumerate() {
        mr.push(*name, Value::dbl(vec![raw[j], corrected[j]]));
    }
    Ok(Value::List(vec![("Main MR results".to_string(), Value::Frame(mr)), ("MR-PRESSO results".to_string(), Value::List(res))]))
}
