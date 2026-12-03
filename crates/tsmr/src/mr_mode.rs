// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The mode-based estimators. Follows TwoSampleMR 0.7.14, R/mr_mode.R (`mr_mode`,
//! `mr_simple_mode`, `mr_weighted_mode`, `mr_weighted_mode_nome`, `mr_simple_mode_nome`).
//!
//! As in the original, every one of the four methods computes all five estimators (simple,
//! weighted, penalised, simple NOME, weighted NOME) and all their bootstrap replicates, and
//! returns one: the draws, the warnings and the errors of the others are part of the result.
use crate::mr::{penalised_weights, rnorm_matrix, row_of, two_pt_upper, Ctx, MethodResult, Parameters};
use crate::ops::{self, abs, add, div, mul, sq, NA};
use fast_rlib::nmath::r_pow;
use fast_rstats::stats::{self, Bandwidth};

/// The five estimators, in the order of the columns of `beta.boot`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Mode { Simple = 0, Weighted = 1, Penalised = 2, SimpleNome = 3, WeightedNome = 4 }

/// `beta(BetaIV.in, seBetaIV.in, phi)` of `mr_mode`: the place of the highest density of
/// the ratios, weighted by 1/se^2, with the bandwidth of the modified Silverman rule.
pub(crate) fn beta(ratio: &[f64], se: &[f64], phi: f64, warnings: &mut Vec<String>) -> Result<f64, String> {
    // s <- 0.9 * (min(sd(BetaIV.in), mad(BetaIV.in))) / length(BetaIV.in)^(1 / 5)
    let lo = stats::min(&[stats::sd(ratio, false), stats::mad(ratio, false)], false).value;
    let s = div(mul(0.9, lo), r_pow(ratio.len() as f64, 1.0 / 5.0));
    // weights <- seBetaIV.in^-2 / sum(seBetaIV.in^-2)
    let inv: Vec<f64> = se.iter().map(|&v| r_pow(v, -2.0)).collect();
    let total = stats::sum(&inv, false);
    let weights: Vec<f64> = inv.iter().map(|&v| div(v, total)).collect();
    // h <- max(0.00000001, s * phi)
    let h = stats::max(&[0.00000001, mul(s, phi)], false).value;
    let d = stats::density(ratio, Bandwidth::Value(h), Some(&weights), 512, 3.0);
    warnings.extend(d.warnings);
    let d = d.value?;
    // result[j] <- densityIV$x[which.max(densityIV$y)]
    match stats::which_max(&d.y) { Some(i) => Ok(d.x[i]), None => Err("replacement has length zero".to_string()) }
}

/// The estimator that penalises each variant against the weighted mode.
pub(crate) fn beta_penalised(ratio: &[f64], weights: &[f64], weighted_mode: f64, par: &Parameters, warnings: &mut Vec<String>) -> Result<f64, String> {
    let pen = penalised_weights(weights, ratio, weighted_mode, par.penk);
    let se = ops::sqrt_vec(&pen.iter().map(|&w| div(1.0, w)).collect::<Vec<f64>>(), warnings);
    beta(ratio, &se, par.phi, warnings)
}

/// `mr_mode(dat, parameters, mode_method)` for one of the methods: (b, se, pval, nsnp).
pub fn mr_mode(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, which: Mode, ctx: &mut Ctx) -> Result<MethodResult, String> {
    // variants with beta.exposure of 0 have an infinite ratio and are removed
    let zero = b_exp.iter().filter(|&&v| v == 0.0).count();
    let rows: Vec<usize> = (0..b_exp.len()).filter(|&i| !(b_exp[i] == 0.0)).collect();
    if zero > 0 { ctx.warn(format!("Removing {zero} SNP(s) with beta.exposure of 0 from the mode based estimates")); }
    if rows.len() < 3 {
        ctx.warn("Need at least 3 SNPs");
        return Ok(MethodResult::na());
    }
    let take = |v: &[f64]| -> Vec<f64> { rows.iter().map(|&i| v[i]).collect() };
    let (b_exp, b_out, se_exp, se_out) = (take(b_exp), take(b_out), take(se_exp), take(se_out));
    let n = b_exp.len();
    let (phi, nboot) = (par.phi, par.nboot);

    let ratio: Vec<f64> = (0..n).map(|i| div(b_out[i], b_exp[i])).collect();
    // the standard errors of the ratios, not assuming and assuming NOME
    let se1 = ops::sqrt_vec(&(0..n).map(|i| add(div(sq(se_out[i]), sq(b_exp[i])), div(mul(sq(b_out[i]), sq(se_exp[i])), r_pow(b_exp[i], 4.0)))).collect::<Vec<f64>>(), &mut ctx.warnings);
    let se2: Vec<f64> = (0..n).map(|i| div(se_out[i], abs(b_exp[i]))).collect();
    let ones = vec![1.0f64; n];
    let weights: Vec<f64> = se1.iter().map(|&s| div(1.0, sq(s))).collect();

    if ctx.counting() {
        // the layout: what the two matrices of boot() take from the stream. The estimates
        // before them draw nothing, and an error of theirs stops everything after it.
        rnorm_matrix(&ratio, &se1, nboot, ctx);
        rnorm_matrix(&ratio, &se2, nboot, ctx);
        return Ok(MethodResult::na());
    }
    let w = &mut ctx.warnings;
    let simple = beta(&ratio, &ones, phi, w)?;
    let weighted = beta(&ratio, &se1, phi, w)?;
    let penalised = beta_penalised(&ratio, &weights, weighted, par, w)?;
    let weighted_nome = beta(&ratio, &se2, phi, w)?;
    let beta_mode = [simple, weighted, penalised, simple, weighted_nome];

    // boot(): the replicates of the ratios, then of the NOME ratios
    let boot_mat = rnorm_matrix(&ratio, &se1, nboot, ctx);
    let boot_nome_mat = rnorm_matrix(&ratio, &se2, nboot, ctx);
    if ctx.fast {
        // the replicates of the one estimator that is returned
        let k = which as usize;
        let col = crate::mode_fast::column(&crate::mode_fast::Boot { ratios: &boot_mat, nome: &boot_nome_mat, nboot, n, ones: &ones, se1: &se1, se2: &se2, weights: &weights, par }, which, &mut ctx.warnings)?;
        let se = if nboot == 0 { NA } else { stats::mad(&col, false) };
        let b = beta_mode[k];
        let pval = two_pt_upper(abs(div(b, se)), n as f64 - 1.0);
        return Ok(MethodResult { b, se, pval, nsnp: n as f64, q: None, egger: None, adj: None });
    }
    let mut cols: [Vec<f64>; 5] = Default::default();
    for i in 0..nboot {
        let bi = row_of(&boot_mat, nboot, n, i);
        let bn = row_of(&boot_nome_mat, nboot, n, i);
        let w = &mut ctx.warnings;
        let s = beta(&bi, &ones, phi, w)?;
        let wm = beta(&bi, &se1, phi, w)?;
        let p = beta_penalised(&bi, &weights, wm, par, w)?;
        let sn = beta(&bn, &ones, phi, w)?;
        let wn = beta(&bn, &se2, phi, w)?;
        for (c, v) in cols.iter_mut().zip([s, wm, p, sn, wn]) { c.push(v); }
    }
    let k = which as usize;
    // se_Mode <- apply(beta_Mode.boot, 2, stats::mad)
    let se = if nboot == 0 { NA } else { stats::mad(&cols[k], false) };
    let b = beta_mode[k];
    let pval = two_pt_upper(abs(div(b, se)), n as f64 - 1.0);
    Ok(MethodResult { b, se, pval, nsnp: n as f64, q: None, egger: None, adj: None })
}

/// What the four wrappers share: fewer than three complete variants give the list of NA,
/// otherwise `mr_mode` runs on the complete ones.
fn wrapper(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, which: Mode, ctx: &mut Ctx) -> Result<MethodResult, String> {
    let index: Vec<usize> = (0..b_exp.len()).filter(|&i| !b_exp[i].is_nan() && !b_out[i].is_nan() && !se_exp[i].is_nan() && !se_out[i].is_nan()).collect();
    if index.len() < 3 { return Ok(MethodResult::na()); }
    let take = |v: &[f64]| -> Vec<f64> { index.iter().map(|&i| v[i]).collect() };
    mr_mode(&take(b_exp), &take(b_out), &take(se_exp), &take(se_out), par, which, ctx)
}
/// `mr_weighted_mode`.
pub fn mr_weighted_mode(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    wrapper(b_exp, b_out, se_exp, se_out, par, Mode::Weighted, ctx)
}
/// `mr_simple_mode`.
pub fn mr_simple_mode(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    wrapper(b_exp, b_out, se_exp, se_out, par, Mode::Simple, ctx)
}
/// `mr_weighted_mode_nome`.
pub fn mr_weighted_mode_nome(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    wrapper(b_exp, b_out, se_exp, se_out, par, Mode::WeightedNome, ctx)
}
/// `mr_simple_mode_nome`.
pub fn mr_simple_mode_nome(b_exp: &[f64], b_out: &[f64], se_exp: &[f64], se_out: &[f64], par: &Parameters, ctx: &mut Ctx) -> Result<MethodResult, String> {
    wrapper(b_exp, b_out, se_exp, se_out, par, Mode::SimpleNome, ctx)
}
