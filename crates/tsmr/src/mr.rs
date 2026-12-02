// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mr()` and its methods. Follows TwoSampleMR 0.7.14, R/mr.R (`mr`, `mr_method_list`,
//! `default_parameters`, `mr_wald_ratio`, `mr_meta_fixed_simple`, `mr_meta_fixed`,
//! `mr_meta_random`, `mr_two_sample_ml`, `mr_egger_regression`,
//! `mr_egger_regression_bootstrap`, `mr_weighted_median`, `mr_simple_median`,
//! `weighted_median`, `weighted_median_bootstrap`, `mr_penalised_weighted_median`, `mr_ivw`,
//! `mr_uwr`, `mr_ivw_mre`, `mr_ivw_fe`, `mr_raps`, `mr_sign`) and R/mr-grip.R (`mr_grip`).
//! The mode estimators are in `mr_mode`.
//!
//! Every method is a function of the four vectors, the parameters and a context that holds
//! the random stream and collects the warnings in R's order. An `Err` is the message R stops
//! with. The methods draw from the one stream in the order `mr()` calls them.
use crate::frame_ops::{self, not_ported, Key};
use crate::ops::{self, abs, add, div, mul, sq, sub, NA};
use mr_base::{Frame, Outcome, Value};
use mr_fixes::{Fix, Fixes, SIGN_PVALUE_CAP};
use mr_rlib::nmath::{self, r_pow};
use mr_rlib::rng::Rng;
use mr_rstats::linalg::{solve_inverse, Matrix};
use mr_rstats::stats::{self, OptimControl, SummaryLm, Use};

/// `default_parameters()`.
#[derive(Clone, Debug, PartialEq)]
pub struct Parameters {
    pub test_dist: String,
    pub nboot: usize,
    pub cov: f64,
    pub penk: f64,
    pub phi: f64,
    pub alpha: f64,
    pub qthresh: f64,
    pub over_dispersion: bool,
    pub loss_function: String,
    pub shrinkage: bool,
}
impl Default for Parameters {
    fn default() -> Parameters {
        Parameters { test_dist: "z".into(), nboot: 1000, cov: 0.0, penk: 20.0, phi: 1.0, alpha: 0.05, qthresh: 0.05,
                     over_dispersion: true, loss_function: "huber".into(), shrinkage: false }
    }
}
pub fn default_parameters() -> Parameters { Parameters::default() }

/// How a call may be organised. Nothing of it changes one bit of a result, a warning or an
/// error: `plain` is the code that follows the originals line by line on one thread, without
/// any shortcut, and every shortcut is tested against it.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Speed {
    pub plain: bool,
    pub threads: usize,
}
impl Speed {
    pub fn plain() -> Speed { Speed { plain: true, threads: 1 } }
    pub fn new(plain: bool, threads: usize) -> Speed { if plain { Speed::plain() } else { Speed { plain: false, threads: threads.max(1) } } }
}

/// What a function returns in the default mode: the outcome as the answer key holds one,
/// and beside it what the changes did.
#[derive(Clone, Debug, PartialEq)]
pub struct Corrected {
    pub outcome: Outcome,
    /// One line `mr_fast: <name>: <what was done>` for every place where a change altered
    /// what the exact mode would have given, in the order of the work. Empty with
    /// `Fixes::none()`.
    pub notes: Vec<String>,
    /// A line for the user when the layout of the random stream did not check and the
    /// plain path was taken instead (the second value of the `_with` functions).
    pub layout: Option<String>,
}
/// The line a change leaves where it altered a result.
pub(crate) fn note(fix: Fix, what: &str) -> String { format!("mr_fast: {}: {what}", fix.name) }

/// The random stream and the warnings of a call.
pub struct Ctx<'a> {
    pub rng: &'a mut Rng,
    pub warnings: Vec<String>,
    /// The shortcuts that keep the result may be taken, on up to `threads` threads.
    pub(crate) fast: bool,
    pub(crate) threads: usize,
    /// How many of the other threads have no call of their own left (`plan`): a call that
    /// is run beside them and uses threads itself takes those.
    pub(crate) idle: Option<&'a std::sync::atomic::AtomicUsize>,
    /// Some when the call is only laid out (`plan`): the uniform numbers the method takes
    /// from the stream are counted, nothing is drawn and nothing is computed.
    pub(crate) count: Option<u64>,
    /// Set while counting by a method that uses the threads itself and is run alone.
    pub(crate) heavy: bool,
    pub(crate) plan: crate::plan::Plan,
    /// The changes of the default mode that are on (`Fixes::none()`: the original).
    pub(crate) fixes: Fixes,
    /// What a change did where it altered what the original would have given, one line
    /// `mr_fast: <name>: <what was done>` each. Never mixed into the original's warnings.
    pub notes: Vec<String>,
}
impl<'a> Ctx<'a> {
    /// The plain path.
    pub fn new(rng: &'a mut Rng) -> Ctx<'a> { Ctx::with(rng, crate::plan::Plan::Direct) }
    pub(crate) fn with(rng: &'a mut Rng, plan: crate::plan::Plan) -> Ctx<'a> {
        Ctx { rng, warnings: Vec::new(), fast: false, threads: 1, idle: None, count: None, heavy: false, plan, fixes: Fixes::none(), notes: Vec::new() }
    }
    /// The plain path with the changes of the default mode that `fixes` holds.
    pub fn new_fixes(rng: &'a mut Rng, fixes: Fixes) -> Ctx<'a> { let mut c = Ctx::new(rng); c.fixes = fixes; c }
    pub fn warn<S: Into<String>>(&mut self, m: S) { self.warnings.push(m.into()); }
    /// The method is asked what it would draw, not for its result.
    pub(crate) fn counting(&self) -> bool { self.count.is_some() }
    /// The threads the method may use now.
    pub(crate) fn threads_now(&self) -> usize {
        match self.idle { Some(idle) => (1 + idle.load(std::sync::atomic::Ordering::Relaxed)).min(self.threads), None => self.threads }
    }
}

/// The list a method returns. `q` is (Q, Q_df, Q_pval), `egger` is (b_i, se_i, pval_i) and
/// `adj` is (b.adj, se.adj, pval.adj) of `mr_grip`; each is None when the list R returns has
/// no such elements (reading one then stops `vapply`).
#[derive(Clone, Debug, PartialEq)]
pub struct MethodResult {
    pub b: f64,
    pub se: f64,
    pub pval: f64,
    pub nsnp: f64,
    pub q: Option<[f64; 3]>,
    pub egger: Option<[f64; 3]>,
    pub adj: Option<[f64; 3]>,
}
impl MethodResult {
    /// list(b = NA, se = NA, pval = NA, nsnp = NA)
    pub fn na() -> MethodResult { MethodResult { b: NA, se: NA, pval: NA, nsnp: NA, q: None, egger: None, adj: None } }
    pub fn na_q() -> MethodResult { MethodResult { q: Some([NA; 3]), ..MethodResult::na() } }
    fn new(b: f64, se: f64, pval: f64, nsnp: f64) -> MethodResult { MethodResult { b, se, pval, nsnp, q: None, egger: None, adj: None } }
}

/// Every bit of a result, for the tests that hold a shortcut against the plain path.
#[cfg(test)]
pub(crate) fn bits(r: &MethodResult) -> Vec<Option<u64>> {
    let mut v = vec![Some(r.b.to_bits()), Some(r.se.to_bits()), Some(r.pval.to_bits()), Some(r.nsnp.to_bits())];
    for part in [r.q, r.egger, r.adj] {
        match part { Some(x) => v.extend(x.iter().map(|y| Some(y.to_bits()))), None => v.push(None) }
    }
    v
}

pub type Method = fn(&[f64], &[f64], &[f64], &[f64], &Parameters, &mut Ctx) -> Result<MethodResult, String>;

/// One row of `mr_method_list()`.
pub struct MethodInfo {
    pub obj: &'static str,
    pub name: &'static str,
    pub use_by_default: bool,
    pub heterogeneity_test: bool,
}
/// `mr_method_list()`, in its order.
pub const METHOD_LIST: [MethodInfo; 19] = [
    MethodInfo { obj: "mr_wald_ratio", name: "Wald ratio", use_by_default: true, heterogeneity_test: false },
    MethodInfo { obj: "mr_two_sample_ml", name: "Maximum likelihood", use_by_default: false, heterogeneity_test: true },
    MethodInfo { obj: "mr_egger_regression", name: "MR Egger", use_by_default: true, heterogeneity_test: true },
    MethodInfo { obj: "mr_egger_regression_bootstrap", name: "MR Egger (bootstrap)", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_simple_median", name: "Simple median", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_weighted_median", name: "Weighted median", use_by_default: true, heterogeneity_test: false },
    MethodInfo { obj: "mr_penalised_weighted_median", name: "Penalised weighted median", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_ivw", name: "Inverse variance weighted", use_by_default: true, heterogeneity_test: true },
    MethodInfo { obj: "mr_ivw_radial", name: "IVW radial", use_by_default: false, heterogeneity_test: true },
    MethodInfo { obj: "mr_ivw_mre", name: "Inverse variance weighted (multiplicative random effects)", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_ivw_fe", name: "Inverse variance weighted (fixed effects)", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_simple_mode", name: "Simple mode", use_by_default: true, heterogeneity_test: false },
    MethodInfo { obj: "mr_weighted_mode", name: "Weighted mode", use_by_default: true, heterogeneity_test: false },
    MethodInfo { obj: "mr_weighted_mode_nome", name: "Weighted mode (NOME)", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_simple_mode_nome", name: "Simple mode (NOME)", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_raps", name: "Robust adjusted profile score (RAPS)", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_sign", name: "Sign concordance test", use_by_default: false, heterogeneity_test: false },
    MethodInfo { obj: "mr_uwr", name: "Unweighted regression", use_by_default: false, heterogeneity_test: true },
    MethodInfo { obj: "mr_grip", name: "MR GRIP", use_by_default: false, heterogeneity_test: false },
];
/// `subset(mr_method_list(), use_by_default)$obj`.
pub fn default_methods() -> Vec<&'static str> { METHOD_LIST.iter().filter(|m| m.use_by_default).map(|m| m.obj).collect() }
/// `subset(mr_method_list(), heterogeneity_test & use_by_default)$obj`.
pub fn default_heterogeneity_methods() -> Vec<&'static str> {
    METHOD_LIST.iter().filter(|m| m.use_by_default && m.heterogeneity_test).map(|m| m.obj).collect()
}
/// `methl$name[match(obj, methl$obj)]`: None is NA.
pub fn method_name(obj: &str) -> Option<&'static str> { METHOD_LIST.iter().find(|m| m.obj == obj).map(|m| m.name) }

/// What R stops with on the pinned platform when mr.raps is asked for: the package is not
/// installed there, and the method is outside the scope of the port.
pub const RAPS_MESSAGE: &str = "You can install mr.raps with install.packages('mr.raps', repos = c('https://mrcieu.r-universe.dev', 'https://cloud.r-project.org'))";
/// The same for the package meta (`mr_meta_fixed`, `mr_meta_random`).
pub const META_MESSAGE: &str = "Package \"meta\" must be installed to use this function.";

/// `get(name)`: the function of a method that `mr()`, `mr_heterogeneity()`, `mr_singlesnp()`
/// or `mr_leaveoneout()` can be given.
pub fn method_fn(name: &str) -> Result<Method, String> {
    Ok(match name {
        "mr_wald_ratio" => mr_wald_ratio,
        "mr_meta_fixed_simple" => mr_meta_fixed_simple,
        "mr_meta_fixed" => mr_meta_fixed,
        "mr_meta_random" => mr_meta_random,
        "mr_two_sample_ml" => mr_two_sample_ml,
        "mr_egger_regression" => mr_egger_regression,
        "mr_egger_regression_bootstrap" => mr_egger_regression_bootstrap,
        "mr_simple_median" => mr_simple_median,
        "mr_weighted_median" => mr_weighted_median,
        "mr_penalised_weighted_median" => mr_penalised_weighted_median,
        "mr_ivw" => mr_ivw,
        "mr_ivw_mre" => mr_ivw_mre,
        "mr_ivw_fe" => mr_ivw_fe,
        "mr_uwr" => mr_uwr,
        "mr_simple_mode" => crate::mr_mode::mr_simple_mode,
        "mr_weighted_mode" => crate::mr_mode::mr_weighted_mode,
        "mr_weighted_mode_nome" => crate::mr_mode::mr_weighted_mode_nome,
        "mr_simple_mode_nome" => crate::mr_mode::mr_simple_mode_nome,
        "mr_sign" => mr_sign,
        "mr_grip" => mr_grip,
        "mr_raps" => mr_raps,
        "mr_ivw_radial" => mr_ivw_radial,
        _ => return Err(format!("object '{name}' not found")),
    })
}

/// sum(!is.na(b_exp) & !is.na(b_out) & !is.na(se_exp) & !is.na(se_out))
pub(crate) fn n_complete(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64]) -> usize {
    (0..b_exp.len()).filter(|&i| !b_exp[i].is_nan() && !b_out[i].is_nan() && !se_exp[i].is_nan() && !se_out[i].is_nan()).count()
}
/// 2 * pnorm(x, lower.tail = FALSE)
fn two_pnorm_upper(x: f64) -> f64 { mul(2.0, nmath::pnorm(x, 0.0, 1.0, false, false)) }
/// 2 * pt(x, df, lower.tail = FALSE)
pub(crate) fn two_pt_upper(x: f64, df: f64) -> f64 { mul(2.0, nmath::pt(x, df, false, false)) }
fn pchisq_upper(x: f64, df: f64) -> f64 { nmath::pchisq(x, df, false, false) }
/// min(1, x)
fn min1(x: f64) -> f64 { stats::min(&[1.0, x], false).value }

/// `mr_wald_ratio`.
pub fn mr_wald_ratio(b_exp: &[f64], b_out: &[f64], _se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if b_exp.len() > 1 {
        ctx.warn(format!("mr_wald_ratio requires exactly one SNP, but {} were provided. Use a method that supports multiple SNPs (e.g. mr_ivw) or subset your data to a single SNP. Returning NA.", b_exp.len()));
        return Ok(MethodResult::na());
    }
    if b_exp.is_empty() || b_out.is_empty() || se_out.is_empty() {
        return Err("values must be length 1,\n but FUN(X[[1]]) result is length 0".to_string());
    }
    let b = div(b_out[0], b_exp[0]);
    let se = div(se_out[0], abs(b_exp[0]));
    let pval = mul(nmath::pnorm(div(abs(b), se), 0.0, 1.0, false, false), 2.0);
    Ok(MethodResult::new(b, se, pval, 1.0))
}

/// `mr_meta_fixed_simple`.
pub fn mr_meta_fixed_simple(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, _ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 2 { return Ok(MethodResult::na()); }
    let n = b_exp.len();
    let num: Vec<f64> = (0..n).map(|i| div(mul(b_exp[i], b_out[i]), sq(se_out[i]))).collect();
    let den: Vec<f64> = (0..n).map(|i| div(sq(b_exp[i]), sq(se_out[i]))).collect();
    let sden = stats::sum(&den, false);
    let b = div(stats::sum(&num, false), sden);
    let se = div(1.0, sden).sqrt();
    let pval = two_pnorm_upper(div(abs(b), se));
    Ok(MethodResult::new(b, se, pval, n as f64))
}

/// `mr_meta_fixed`: the package meta is outside the scope and absent from the pinned
/// platform; the function stops as it stops there.
pub fn mr_meta_fixed(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, _ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 1 { return Ok(MethodResult::na_q()); }
    Err(META_MESSAGE.to_string())
}
/// `mr_meta_random`: as `mr_meta_fixed`.
pub fn mr_meta_random(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, _ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 2 { return Ok(MethodResult::na_q()); }
    Err(META_MESSAGE.to_string())
}
/// `mr_raps`: the package mr.raps is outside the scope and absent from the pinned platform.
pub fn mr_raps(_b_exp: &[f64], _b_out: &[f64], _se_exp: &[f64], _se_out: &[f64], _par: &Parameters, _ctx: &mut Ctx) -> Result<MethodResult, String> {
    Err(RAPS_MESSAGE.to_string())
}
/// `mr_ivw_radial` calls the package RadialMR, which is outside the scope.
pub fn mr_ivw_radial(_b_exp: &[f64], _b_out: &[f64], _se_exp: &[f64], _se_out: &[f64], _par: &Parameters, _ctx: &mut Ctx) -> Result<MethodResult, String> {
    Err(not_ported("mr_ivw_radial (it calls the package RadialMR)"))
}

/// `mr_two_sample_ml`.
pub fn mr_two_sample_ml(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 2 { return Ok(MethodResult::na_q()); }
    // it draws nothing
    if ctx.counting() { ctx.heavy = b_exp.len() >= crate::mr_ml::HEAVY; return Ok(MethodResult::na_q()); }
    if ctx.fast { return crate::mr_ml::two_sample_ml(b_exp, b_out, se_exp, se_out, ctx); }
    let n = b_exp.len();
    let se_exp2: Vec<f64> = se_exp.iter().map(|&s| s * s).collect();
    let se_out2: Vec<f64> = se_out.iter().map(|&s| s * s).collect();
    let mut t1 = vec![0.0f64; n];
    let mut t2 = vec![0.0f64; n];
    // 1/2 * sum((b_exp - param[1:n])^2 / se_exp^2) + 1/2 * sum((b_out - param[n+1] * param[1:n])^2 / se_out^2)
    let loglikelihood = |param: &[f64]| -> f64 {
        let last = param[n];
        for i in 0..n {
            let d = b_exp[i] - param[i];
            t1[i] = d * d / se_exp2[i];
            let e = b_out[i] - last * param[i];
            t2[i] = e * e / se_out2[i];
        }
        // sum() in long double: the terms are positive numbers but for degenerate input
        let ld_sum = |t: &[f64]| ops::sum_positive(t).unwrap_or_else(|| stats::sum(t, false));
        0.5 * ld_sum(&t1) + 0.5 * ld_sum(&t2)
    };
    let num: Vec<f64> = (0..n).map(|i| div(mul(b_exp[i], b_out[i]), sq(se_out[i]))).collect();
    let den: Vec<f64> = (0..n).map(|i| div(sq(b_exp[i]), sq(se_out[i]))).collect();
    let mut start = b_exp.to_vec();
    start.push(div(stats::sum(&num, false), stats::sum(&den, false)));
    let mut con = OptimControl::new(n + 1);
    con.maxit = 25000;
    let opt = stats::optim_nelder_mead(&start, loglikelihood, &con, true);
    ctx.warnings.extend(opt.warnings);
    // try(optim(...), silent = TRUE): an error gives the list of NA
    let opt = match opt.value { Ok(o) => o, Err(_) => return Ok(MethodResult::na_q()) };
    let b = opt.par[n];
    let h = opt.hessian.expect("optim was asked for the hessian");
    // try(sqrt(solve(opt$hessian)[n + 1, n + 1]))
    let inv = match solve_inverse(&h) { Ok(m) => m, Err(_) => return Ok(MethodResult::na_q()) };
    let se = ops::sqrt1(inv.get(n, n), &mut ctx.warnings);
    let pval = two_pnorm_upper(div(abs(b), se));
    let q = mul(2.0, opt.value);
    let q_df = (n - 1) as f64;
    let q_pval = pchisq_upper(q, q_df);
    Ok(MethodResult { b, se, pval, nsnp: n as f64, q: Some([q, q_df, q_pval]), egger: None, adj: None })
}

/// summary(lm(y ~ x)) or summary(lm(y ~ -1 + x)), weighted when `w` is given.
fn summary_of_lm(x: &[f64], y: &[f64], w: Option<&[f64]>, intercept: bool, ctx: &mut Ctx) -> Result<SummaryLm, String> {
    let fit = stats::lm(&Matrix::col_vector(x), y, w, intercept)?;
    let s = stats::summary_lm(&fit)?;
    ctx.warnings.extend(s.warnings);
    Ok(s.value)
}
/// 1 / se^2
fn inv_sq(se: &[f64]) -> Vec<f64> { se.iter().map(|&s| div(1.0, sq(s))).collect() }

/// `mr_egger_regression`.
pub fn mr_egger_regression(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    let nulllist = MethodResult { q: Some([NA; 3]), egger: Some([NA; 3]), ..MethodResult::na() };
    if n_complete(b_exp, b_out, se_exp, se_out) < 3 { return Ok(nulllist); }
    let n = b_exp.len();
    // sign0: the sign, with 1 for 0
    let sign0 = |x: f64| if x == 0.0 { 1.0 } else { ops::sign(x) };
    let y: Vec<f64> = (0..n).map(|i| mul(b_out[i], sign0(b_exp[i]))).collect();
    let x: Vec<f64> = b_exp.iter().map(|&v| abs(v)).collect();
    let w = inv_sq(se_out);
    let smod = summary_of_lm(&x, &y, Some(&w), true, ctx)?;
    let co = &smod.coefficients;
    if co.nrow <= 1 {
        ctx.warn("Collinearities in MR Egger, try LD pruning the exposure variables.");
        return Ok(nulllist);
    }
    let df = n as f64 - 2.0;
    let b = co.get(1, 0);
    let se = div(co.get(1, 1), min1(smod.sigma));
    let pval = two_pt_upper(abs(div(b, se)), df);
    let b_i = co.get(0, 0);
    let se_i = div(co.get(0, 1), min1(smod.sigma));
    let pval_i = two_pt_upper(abs(div(b_i, se_i)), df);
    let q = mul(sq(smod.sigma), df);
    let q_pval = pchisq_upper(q, df);
    Ok(MethodResult { b, se, pval, nsnp: n as f64, q: Some([q, df, q_pval]), egger: Some([b_i, se_i, pval_i]), adj: None })
}

/// matrix(rnorm(nboot * nsnp, mean = rep(m, each = nboot), sd = rep(s, each = nboot)), nrow = nboot):
/// column j holds the nboot draws of variant j. R warns when a value is NaN.
pub(crate) fn rnorm_matrix(m: &[f64], s: &[f64], nboot: usize, ctx: &mut Ctx) -> Vec<f64> {
    if let Some(count) = ctx.count.as_mut() {
        // the layout: `rnorm` (src/nmath/rnorm.c) takes a normal number, which by inversion
        // is two uniform numbers, unless it returns NaN or the mean itself
        for j in 0..m.len() {
            let no_draw = m[j].is_nan() || !s[j].is_finite() || s[j] < 0. || s[j] == 0. || !m[j].is_finite();
            if !no_draw { *count += 2 * nboot as u64; }
        }
        return Vec::new();
    }
    let mut out = Vec::with_capacity(nboot * m.len());
    let mut nan = false;
    for j in 0..m.len() {
        for _ in 0..nboot {
            let v = ctx.rng.rnorm1(m[j], s[j]);
            nan = nan || v.is_nan();
            out.push(v);
        }
    }
    if nan { ctx.warn(ops::WARN_NAS); }
    out
}
/// Row i of a matrix of nboot rows.
pub(crate) fn row_of(mat: &[f64], nboot: usize, n: usize, i: usize) -> Vec<f64> { (0..n).map(|j| mat[i + j * nboot]).collect() }

/// sum(sign(mean(v, na.rm = TRUE)) * v < 0) / nboot
fn sign_share(v: &[f64], nboot: usize) -> f64 {
    let s = ops::sign(stats::mean_na_rm(v));
    let mut count = 0usize;
    for &x in v {
        let p = mul(s, x);
        if p.is_nan() { return div(NA, nboot as f64); }
        if p < 0.0 { count += 1; }
    }
    count as f64 / nboot as f64
}

/// `mr_egger_regression_bootstrap`.
pub fn mr_egger_regression_bootstrap(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 3 { return Ok(MethodResult { egger: Some([NA; 3]), ..MethodResult::na() }); }
    let nboot = par.nboot;
    let nsnp = b_exp.len();
    let weights = inv_sq(se_out);
    let mut xs_mat = rnorm_matrix(b_exp, se_exp, nboot, ctx);
    let mut ys_mat = rnorm_matrix(b_out, se_out, nboot, ctx);
    if ctx.counting() { return Ok(MethodResult::na()); }
    for k in 0..xs_mat.len() {
        ys_mat[k] = mul(ys_mat[k], ops::sign(xs_mat[k]));
        xs_mat[k] = abs(xs_mat[k]);
    }
    let (mut ahat, mut bhat) = (Vec::with_capacity(nboot), Vec::with_capacity(nboot));
    for i in 0..nboot {
        let xs = row_of(&xs_mat, nboot, nsnp, i);
        let ys = row_of(&ys_mat, nboot, nsnp, i);
        let xw: Vec<f64> = (0..nsnp).map(|j| mul(xs[j], weights[j])).collect();
        let yw: Vec<f64> = (0..nsnp).map(|j| mul(ys[j], weights[j])).collect();
        let b = div(stats::cov(&xw, &yw, Use::PairwiseCompleteObs)?, stats::var(&xw, true));
        let a = sub(stats::mean_na_rm(&ys), mul(stats::mean_na_rm(&xs), b));
        ahat.push(a);
        bhat.push(b);
    }
    Ok(MethodResult {
        b: stats::mean_na_rm(&bhat), se: stats::sd(&bhat, true), pval: sign_share(&bhat, nboot), nsnp: nsnp as f64, q: None,
        egger: Some([stats::mean_na_rm(&ahat), stats::sd(&ahat, true), sign_share(&ahat, nboot)]), adj: None,
    })
}

/// `weighted_median(b_iv, weights)`.
pub fn weighted_median(b_iv: &[f64], weights: &[f64], warnings: &mut Vec<String>) -> f64 {
    let ord = stats::order(b_iv, false);
    let beta: Vec<f64> = ord.iter().map(|&i| b_iv[i]).collect();
    let w: Vec<f64> = ord.iter().map(|&i| weights[i]).collect();
    let cs = stats::cumsum(&w);
    let total = stats::sum(&w, false);
    let wsum: Vec<f64> = (0..w.len()).map(|i| div(sub(cs[i], mul(0.5, w[i])), total)).collect();
    // below <- max(which(weights.sum < 0.5))
    let below = match (0..wsum.len()).rev().find(|&i| wsum[i] < 0.5) {
        Some(i) => (i + 1) as f64,
        None => { warnings.push("no non-missing arguments to max; returning -Inf".to_string()); f64::NEG_INFINITY }
    };
    let (lo, hi) = (ops::at(&beta, below), ops::at(&beta, below + 1.0));
    let (wlo, whi) = (ops::at(&wsum, below), ops::at(&wsum, below + 1.0));
    add(lo, div(mul(sub(hi, lo), sub(0.5, wlo)), sub(whi, wlo)))
}

/// `weighted_median_bootstrap`.
pub fn weighted_median_bootstrap(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], weights: &[f64], nboot: usize, ctx: &mut Ctx) -> f64 {
    let nsnp = b_exp.len();
    let b_exp_mat = rnorm_matrix(b_exp, se_exp, nboot, ctx);
    let b_out_mat = rnorm_matrix(b_out, se_out, nboot, ctx);
    if ctx.counting() { return NA; }
    let ratio: Vec<f64> = (0..b_exp_mat.len()).map(|k| div(b_out_mat[k], b_exp_mat[k])).collect();
    let med: Vec<f64> = (0..nboot).map(|i| weighted_median(&row_of(&ratio, nboot, nsnp, i), weights, &mut ctx.warnings)).collect();
    stats::sd(&med, false)
}

/// ((se_out)^2) / (b_exp)^2 + (b_out^2) * ((se_exp^2)) / (b_exp)^4
fn vbj(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64]) -> Vec<f64> {
    (0..b_exp.len()).map(|i| add(div(sq(se_out[i]), sq(b_exp[i])), div(mul(sq(b_out[i]), sq(se_exp[i])), r_pow(b_exp[i], 4.0)))).collect()
}

/// `mr_weighted_median`.
pub fn mr_weighted_median(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 3 { return Ok(MethodResult::na()); }
    let n = b_exp.len();
    let b_iv: Vec<f64> = (0..n).map(|i| div(b_out[i], b_exp[i])).collect();
    let w: Vec<f64> = vbj(b_exp, b_out, se_exp, se_out).iter().map(|&v| div(1.0, v)).collect();
    let b = weighted_median(&b_iv, &w, &mut ctx.warnings);
    let se = weighted_median_bootstrap(b_exp, b_out, se_exp, se_out, &w, par.nboot, ctx);
    let pval = two_pnorm_upper(abs(div(b, se)));
    Ok(MethodResult { q: Some([NA; 3]), ..MethodResult::new(b, se, pval, n as f64) })
}

/// `mr_simple_median`.
pub fn mr_simple_median(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 3 { return Ok(MethodResult::na()); }
    let n = b_exp.len();
    let b_iv: Vec<f64> = (0..n).map(|i| div(b_out[i], b_exp[i])).collect();
    let w = vec![1.0 / n as f64; n];
    let b = weighted_median(&b_iv, &w, &mut ctx.warnings);
    let se = weighted_median_bootstrap(b_exp, b_out, se_exp, se_out, &w, par.nboot, ctx);
    let pval = two_pnorm_upper(abs(div(b, se)));
    Ok(MethodResult::new(b, se, pval, n as f64))
}

/// weights * pmin(1, pchisq(weights * (ratio - centre)^2, df = 1, lower.tail = FALSE) * penk)
pub(crate) fn penalised_weights(weights: &[f64], ratio: &[f64], centre: f64, penk: f64) -> Vec<f64> {
    (0..weights.len()).map(|i| {
        let penalty = pchisq_upper(mul(weights[i], sq(sub(ratio[i], centre))), 1.0);
        mul(weights[i], ops::pmin(1.0, mul(penalty, penk)))
    }).collect()
}

/// `mr_penalised_weighted_median`.
pub fn mr_penalised_weighted_median(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 3 { return Ok(MethodResult::na()); }
    let n = b_exp.len();
    let b_iv: Vec<f64> = (0..n).map(|i| div(b_out[i], b_exp[i])).collect();
    let w: Vec<f64> = vbj(b_exp, b_out, se_exp, se_out).iter().map(|&v| div(1.0, v)).collect();
    let bwm = mr_weighted_median(b_exp, b_out, se_exp, se_out, par, ctx)?;
    let pen = penalised_weights(&w, &b_iv, bwm.b, par.penk);
    let b = weighted_median(&b_iv, &pen, &mut ctx.warnings);
    let se = weighted_median_bootstrap(b_exp, b_out, se_exp, se_out, &pen, par.nboot, ctx);
    let pval = two_pnorm_upper(abs(div(b, se)));
    Ok(MethodResult::new(b, se, pval, n as f64))
}

/// What the four regressions through the origin share: the estimate and standard error of
/// the row "b_exp" of the coefficient table, and sigma.
fn origin_fit(b_exp: &[f64], b_out: &[f64], w: Option<&[f64]>, ctx: &mut Ctx) -> Result<(f64, f64, f64), String> {
    let s = summary_of_lm(b_exp, b_out, w, false, ctx)?;
    // ivw.res$coef["b_exp", "Estimate"]: the row is absent when the coefficient is aliased
    if s.coefficients.nrow == 0 { return Err("subscript out of bounds".to_string()); }
    Ok((s.coefficients.get(0, 0), s.coefficients.get(0, 1), s.sigma))
}
fn ivw_like(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], weighted: bool, se_of: fn(f64, f64) -> f64, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 2 { return Ok(MethodResult::na()); }
    let w = inv_sq(se_out);
    let (b, se0, sigma) = origin_fit(b_exp, b_out, if weighted { Some(&w) } else { None }, ctx)?;
    let se = se_of(se0, sigma);
    let pval = two_pnorm_upper(abs(div(b, se)));
    let q_df = b_exp.len() as f64 - 1.0;
    let q = mul(sq(sigma), q_df);
    let q_pval = pchisq_upper(q, q_df);
    Ok(MethodResult { q: Some([q, q_df, q_pval]), ..MethodResult::new(b, se, pval, b_exp.len() as f64) })
}
/// `mr_ivw`: the standard error is divided by min(1, sigma).
pub fn mr_ivw(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    ivw_like(b_exp, b_out, se_exp, se_out, true, |se, sigma| div(se, min1(sigma)), ctx)
}
/// `mr_uwr`: the same without weights.
pub fn mr_uwr(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    ivw_like(b_exp, b_out, se_exp, se_out, false, |se, sigma| div(se, min1(sigma)), ctx)
}
/// `mr_ivw_mre`: the standard error of the regression.
pub fn mr_ivw_mre(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    ivw_like(b_exp, b_out, se_exp, se_out, true, |se, _| se, ctx)
}
/// `mr_ivw_fe`: the standard error divided by sigma.
pub fn mr_ivw_fe(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    ivw_like(b_exp, b_out, se_exp, se_out, true, div, ctx)
}

/// `mr_sign`.
///
/// `sign-pvalue-cap`: `binom.test` adds the probabilities of the two tails
/// (`pbinom(x, n, p) + pbinom(n - y, n, p, lower.tail = FALSE)`), and when the tails are the
/// whole distribution the two rounded numbers can add to more than 1. The p-value is then 1.
pub fn mr_sign(b_exp: &[f64], b_out: &[f64], _se_exp: &[f64], _se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    let zero_na = |v: &[f64]| -> Vec<f64> { v.iter().map(|&x| if x == 0.0 { NA } else { x }).collect() };
    let (e, o) = (zero_na(b_exp), zero_na(b_out));
    let n = (0..e.len()).filter(|&i| !e[i].is_nan() && !o[i].is_nan()).count();
    if n < 6 { return Ok(MethodResult::na()); }
    let x = (0..e.len()).filter(|&i| !e[i].is_nan() && !o[i].is_nan() && ops::sign(e[i]) == ops::sign(o[i])).count();
    let out = nmath::tests_stat::binom_test(x as f64, n as f64, 0.5)?;
    let b = (out.estimate - 0.5) * 2.0;
    let (pval, capped) = sign_pvalue(out.p_value, ctx.fixes);
    if capped && !ctx.counting() { ctx.notes.push(note(SIGN_PVALUE_CAP, "the p-value of mr_sign came out above 1 by rounding and is 1")); }
    Ok(MethodResult::new(b, NA, pval, n as f64))
}
/// The p-value of `binom.test` as `mr_sign` returns it, and whether `sign-pvalue-cap` changed it.
fn sign_pvalue(p: f64, fixes: Fixes) -> (f64, bool) {
    if fixes.has(SIGN_PVALUE_CAP) && p > 1.0 { (1.0, true) } else { (p, false) }
}

/// `mr_grip`.
pub fn mr_grip(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], _par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    if n_complete(b_exp, b_out, se_exp, se_out) < 3 {
        return Ok(MethodResult { egger: Some([NA; 3]), adj: Some([NA; 3]), ..MethodResult::na() });
    }
    let n = b_exp.len();
    let idx = 0..n;
    let grip_out: Vec<f64> = idx.clone().map(|i| mul(b_out[i], b_exp[i])).collect();
    let grip_exp: Vec<f64> = b_exp.iter().map(|&v| sq(v)).collect();
    let w0: Vec<f64> = idx.clone().map(|i| div(1.0, mul(sq(b_exp[i]), sq(se_out[i])))).collect();
    let smod = summary_of_lm(&grip_exp, &grip_out, Some(&w0), true, ctx)?;
    let co = &smod.coefficients;
    // coefficients(smod)[2, 1]
    if co.nrow < 2 { return Err("subscript out of bounds".to_string()); }
    let (b, se, b_i, se_i) = (co.get(1, 0), co.get(1, 1), co.get(0, 0), co.get(0, 1));

    // weak instrument adjustment
    let w = inv_sq(se_out);
    let sum = |f: &dyn Fn(usize) -> f64| -> f64 { stats::sum(&(0..n).map(f).collect::<Vec<f64>>(), false) };
    let sw = stats::sum(&w, false);
    // b_exp^2 - 3 * se_exp^2 and b_exp^2 - se_exp^2
    let d3 = |i: usize| sub(sq(b_exp[i]), mul(3.0, sq(se_exp[i])));
    let d1 = |i: usize| sub(sq(b_exp[i]), sq(se_exp[i]));
    let s_wd1 = sum(&|i| mul(w[i], d1(i)));
    let numer = sub(mul(sw, sum(&|i| mul(mul(mul(w[i], b_out[i]), b_exp[i]), d3(i)))),
                    mul(sum(&|i| mul(mul(w[i], b_out[i]), b_exp[i])), s_wd1));
    let denom = sub(mul(sw, sum(&|i| mul(w[i], add(sub(r_pow(b_exp[i], 4.0), mul(mul(6.0, sq(b_exp[i])), sq(se_exp[i]))), mul(3.0, r_pow(se_exp[i], 4.0)))))),
                    sq(s_wd1));
    let b_adj = div(numer, denom);

    // var_out <- mean((b_out - (b * grip_exp + b_i) / b_exp)^2) * b_exp^2
    let dev: Vec<f64> = idx.clone().map(|i| sq(sub(b_out[i], div(add(mul(b, grip_exp[i]), b_i), b_exp[i])))).collect();
    let mdev = stats::mean(&dev);
    let var_out: Vec<f64> = idx.clone().map(|i| mul(mdev, sq(b_exp[i]))).collect();
    let t1 = mul(sq(sw), sum(&|i| mul(mul(sq(w[i]), var_out[i]), sq(d3(i)))));
    let t2 = mul(sum(&|i| mul(sq(w[i]), var_out[i])), sq(s_wd1));
    let t3 = mul(mul(mul(2.0, sw), s_wd1), sum(&|i| mul(mul(sq(w[i]), d1(i)), var_out[i])));
    let numer = sub(add(t1, t2), t3);
    let se_adj = div(ops::sqrt1(numer, &mut ctx.warnings), denom);

    let df = n as f64 - 2.0;
    let pval = two_pt_upper(abs(div(b, se)), df);
    let pval_i = two_pt_upper(abs(div(b_i, se_i)), df);
    let pval_adj = two_pt_upper(abs(div(b_adj, se_adj)), df);
    Ok(MethodResult { b, se, pval, nsnp: n as f64, q: None, egger: Some([b_i, se_i, pval_i]), adj: Some([b_adj, se_adj, pval_adj]) })
}

// ---- the table of pairs -------------------------------------------------------------------

/// A numeric column as R's arithmetic sees it: integers and logicals become doubles.
pub(crate) fn as_double(v: &Value, name: &str) -> Result<Vec<f64>, String> {
    match v {
        Value::Dbl(x, _) => Ok(x.clone()),
        Value::Int(x, _) => Ok(x.iter().map(|i| i.map(|i| i as f64).unwrap_or(NA)).collect()),
        Value::Lgl(x, _) => Ok(x.iter().map(|b| b.map(|b| b as i32 as f64).unwrap_or(NA)).collect()),
        _ => Err(not_ported(&format!("the column {name} is not numeric"))),
    }
}
/// The column `name` as doubles; stops when it is absent.
pub(crate) fn num_col(f: &Frame, name: &str) -> Result<Vec<f64>, String> {
    match f.get(name) { Some(v) => as_double(v, name), None => Err(not_ported(&format!("a table without the column {name}"))) }
}

/// The exposure-outcome pairs of a table in their order of first appearance
/// (`unique(dat[, c("id.exposure", "id.outcome")])`), each with its rows.
pub(crate) struct Pair { pub first: usize, pub rows: Vec<usize>, pub na_id: bool }
pub(crate) fn pairs(dat: &Frame) -> Result<Vec<Pair>, String> {
    let col = |name: &str| dat.get(name).ok_or_else(|| "undefined columns selected".to_string());
    let (e, o) = (frame_ops::own_keys(col("id.exposure")?)?, frame_ops::own_keys(col("id.outcome")?)?);
    let mut seen: std::collections::HashMap<(Key, Key), usize> = std::collections::HashMap::new();
    let mut out: Vec<Pair> = Vec::new();
    for i in 0..e.len() {
        let k = (e[i].clone(), o[i].clone());
        let na = e[i] == Key::Na || o[i] == Key::Na;
        match seen.get(&k) {
            // `==` with a missing id is never true: such a pair has no rows
            Some(&p) => if !na { out[p].rows.push(i) },
            None => { seen.insert(k, out.len()); out.push(Pair { first: i, rows: if na { Vec::new() } else { vec![i] }, na_id: na }); }
        }
    }
    Ok(out)
}
/// The rows of a pair with `mr_keep` TRUE.
pub(crate) fn kept(dat: &Frame, rows: &[usize]) -> Result<Vec<usize>, String> {
    match dat.get("mr_keep") {
        None => Ok(Vec::new()),
        Some(Value::Lgl(k, _)) => Ok(rows.iter().copied().filter(|&i| k[i] == Some(true)).collect()),
        Some(_) => Err(not_ported("a column mr_keep that is not logical")),
    }
}
pub(crate) fn pick(v: &[f64], rows: &[usize]) -> Vec<f64> { rows.iter().map(|&i| v[i]).collect() }
/// A column of `n` copies of element `i` of `v` (`n` missing values when `i` is None).
pub(crate) fn rep_at(v: &Value, i: Option<usize>, n: usize) -> Value {
    match i {
        Some(i) => frame_ops::take(v, &vec![i; n]),
        None => match v {
            Value::Dbl(..) => Value::Dbl(vec![NA; n], None),
            Value::Int(..) => Value::Int(vec![None; n], None),
            Value::Str(..) => Value::Str(vec![None; n], None),
            _ => Value::Lgl(vec![None; n], None),
        },
    }
}
pub(crate) fn text_col<'a>(f: &'a Frame, name: &str) -> Result<&'a Value, String> {
    f.get(name).ok_or_else(|| not_ported(&format!("a table without the column {name}")))
}
/// The four vectors of a table.
#[derive(Clone)]
pub(crate) struct Effects { pub b_exp: Vec<f64>, pub b_out: Vec<f64>, pub se_exp: Vec<f64>, pub se_out: Vec<f64> }
impl Effects {
    pub(crate) fn of(dat: &Frame) -> Result<Effects, String> {
        Ok(Effects { b_exp: num_col(dat, "beta.exposure")?, b_out: num_col(dat, "beta.outcome")?, se_exp: num_col(dat, "se.exposure")?, se_out: num_col(dat, "se.outcome")? })
    }
    pub(crate) fn rows(&self, rows: &[usize]) -> Effects {
        Effects { b_exp: pick(&self.b_exp, rows), b_out: pick(&self.b_out, rows), se_exp: pick(&self.se_exp, rows), se_out: pick(&self.se_out, rows) }
    }
    /// One call of a method. On the plain path it is made here and now. Otherwise the
    /// calls of a function are first listed, then made on threads, then handed out in their
    /// order (`plan`).
    pub(crate) fn call(&self, m: Method, par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
        if let crate::plan::Plan::Direct = ctx.plan { return self.direct(m, par, ctx); }
        crate::plan::call(self, m, par, ctx)
    }
    pub(crate) fn direct(&self, m: Method, par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
        m(&self.b_exp, &self.b_out, &self.se_exp, &self.se_out, par, ctx)
    }
}
/// The result of a function of the port as the answer key holds it.
pub(crate) fn outcome(ctx: Ctx, value: Result<Value, String>) -> Outcome { Outcome { warnings: ctx.warnings, value } }

/// `mr(dat, parameters, method_list)`: every method on every exposure-outcome pair, the
/// pairs in their order of first appearance, on the rows with `mr_keep`. The random stream
/// runs through the pairs and the methods in this order.
pub fn mr(dat: &Frame, parameters: &Parameters, method_list: &[&str], rng: &mut Rng) -> Outcome {
    mr_with(dat, parameters, method_list, rng, &Speed::plain()).0
}
/// The same with the shortcuts and the threads `speed` allows: the same value, warnings,
/// error and state of the stream. The second value is a line for the user when the layout
/// of the random stream did not check and the plain path was taken instead.
pub fn mr_with(dat: &Frame, parameters: &Parameters, method_list: &[&str], rng: &mut Rng, speed: &Speed) -> (Outcome, Option<String>) {
    crate::plan::drive(rng, speed, &|ctx| mr_inner(dat, parameters, method_list, ctx))
}
/// The same with the changes of the default mode that `fixes` holds (here: `sign-pvalue-cap`).
/// With `Fixes::none()` it is `mr_with`.
pub fn mr_fixes(dat: &Frame, parameters: &Parameters, method_list: &[&str], rng: &mut Rng, speed: &Speed, fixes: Fixes) -> Corrected {
    crate::plan::drive_fixes(rng, speed, fixes, &|ctx| mr_inner(dat, parameters, method_list, ctx))
}

fn mr_inner(dat: &Frame, parameters: &Parameters, method_list: &[&str], ctx: &mut Ctx) -> Result<Value, String> {
    let unsupported: Vec<&str> = {
        let mut u: Vec<&str> = Vec::new();
        for m in method_list { if !METHOD_LIST.iter().any(|k| k.obj == *m) && !u.contains(m) { u.push(m); } }
        u
    };
    if !unsupported.is_empty() {
        let mut msg = format!("The following methods are not supported by mr(): {}.\nSupported methods are: {}.", unsupported.join(", "),
            METHOD_LIST.iter().map(|m| m.obj).collect::<Vec<_>>().join(", "));
        if unsupported.iter().any(|m| *m == "mr_presso" || *m == "run_mr_presso") {
            msg.push_str("\nFor MR-PRESSO, please use run_mr_presso() instead of mr().");
        }
        return Err(msg);
    }
    if method_list.contains(&"mr_raps") { return Err(RAPS_MESSAGE.to_string()); }
    if method_list.contains(&"mr_ivw_radial") { return Err(not_ported("mr_ivw_radial (it calls the package RadialMR)")); }
    let methods: Vec<Method> = method_list.iter().map(|m| method_fn(m)).collect::<Result<_, _>>()?;
    let names: Vec<Option<String>> = method_list.iter().map(|m| method_name(m).map(|s| s.to_string())).collect();

    let ps = pairs(dat).map_err(|_| not_ported("a table without id.exposure and id.outcome"))?;
    let mut frames: Vec<Frame> = Vec::new();
    let mut effects: Option<Effects> = None;
    for p in &ps {
        let rows = kept(dat, &p.rows)?;
        if rows.is_empty() { continue; }
        if effects.is_none() { effects = Some(Effects::of(dat)?); }
        let x = effects.as_ref().unwrap().rows(&rows);
        let keep: Vec<bool> = if rows.len() > 1 && method_list.len() > 1 { method_list.iter().map(|m| *m != "mr_wald_ratio").collect() }
                              else { vec![true; method_list.len()] };
        let mut res: Vec<MethodResult> = Vec::new();
        let mut used: Vec<Option<String>> = Vec::new();
        for k in 0..methods.len() {
            if !keep[k] { continue; }
            res.push(x.call(methods[k], parameters, ctx)?);
            used.push(names[k].clone());
        }
        if res.is_empty() { return Err("arguments imply differing number of rows: 1, 0".to_string()); }
        // rows whose b, se and pval are all missing are dropped
        let live: Vec<usize> = (0..res.len()).filter(|&k| !(res[k].b.is_nan() && res[k].se.is_nan() && res[k].pval.is_nan())).collect();
        let m = live.len();
        let mut f = Frame::new();
        f.push("id.exposure", rep_at(text_col(dat, "id.exposure")?, Some(p.first), m));
        f.push("id.outcome", rep_at(text_col(dat, "id.outcome")?, Some(p.first), m));
        f.push("outcome", rep_at(text_col(dat, "outcome")?, Some(rows[0]), m));
        f.push("exposure", rep_at(text_col(dat, "exposure")?, Some(rows[0]), m));
        f.push("method", Value::Str(live.iter().map(|&k| used[k].clone()).collect(), None));
        f.push("nsnp", Value::dbl(live.iter().map(|&k| res[k].nsnp).collect()));
        f.push("b", Value::dbl(live.iter().map(|&k| res[k].b).collect()));
        f.push("se", Value::dbl(live.iter().map(|&k| res[k].se).collect()));
        f.push("pval", Value::dbl(live.iter().map(|&k| res[k].pval).collect()));
        frames.push(f);
    }
    Ok(Value::Frame(frame_ops::rbind(&frames)?))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `sign-pvalue-cap`: a sum of two tail probabilities one step above 1 is 1, and only with
    /// the change. No input of `mr_sign` was found that gives such a sum (tests/fixes.rs), so
    /// the number is given here.
    #[test]
    fn sign_pvalue_cap() {
        let above = 1.0 + f64::EPSILON;
        assert_eq!(sign_pvalue(above, Fixes::none()), (above, false));
        assert_eq!(sign_pvalue(above, Fixes::all()), (1.0, true));
        assert_eq!(sign_pvalue(above, Fixes::all().without(SIGN_PVALUE_CAP)), (above, false));
        for p in [0.0, 0.5, 1.0] { assert_eq!(sign_pvalue(p, Fixes::all()), (p, false)); }
        assert!(sign_pvalue(NA, Fixes::all()).0.is_nan());
    }
}
