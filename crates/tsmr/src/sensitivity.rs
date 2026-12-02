// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The sensitivity analyses on a table of pairs. Follows TwoSampleMR 0.7.14,
//! R/heterogeneity.R (`mr_heterogeneity`, `mr_pleiotropy_test`), R/singlesnp.R
//! (`mr_singlesnp`) and R/leaveoneout.R (`mr_leaveoneout`).
use crate::frame_ops::{self, not_ported};
use crate::mr::{self, kept, method_fn, method_name, outcome, pairs, rep_at, text_col, Corrected, Ctx, Effects, MethodResult, Parameters, Speed};
use mr_fixes::Fixes;
use fast_base::{Frame, Outcome, Value};
use fast_rlib::rng::Rng;

/// The error of `vapply(res, function(x) x$Q, numeric(1))` when the list of method `k`
/// (counted from 0) has no such element.
fn vapply_null(k: usize) -> String { format!("values must be length 1,\n but FUN(X[[{}]]) result is length 0", k + 1) }

/// The rows of a pair for the functions that work on the data frame itself: a missing id
/// would select rows of NA there.
fn frame_pairs(dat: &Frame) -> Result<Vec<mr::Pair>, String> {
    let ps = pairs(dat)?;
    if ps.iter().any(|p| p.na_id) { return Err(not_ported("a missing id.exposure or id.outcome")); }
    Ok(ps)
}
/// `subset(x1, mr_keep)`.
fn subset_kept(dat: &Frame, rows: &[usize]) -> Result<Vec<usize>, String> {
    match dat.get("mr_keep") {
        None => Err("object 'mr_keep' not found".to_string()),
        Some(Value::Lgl(k, _)) => Ok(rows.iter().copied().filter(|&i| k[i] == Some(true)).collect()),
        Some(_) => Err("'subset' must be logical".to_string()),
    }
}

/// `mr_heterogeneity(dat, parameters, method_list)`.
pub fn mr_heterogeneity(dat: &Frame, parameters: &Parameters, method_list: &[&str], rng: &mut Rng) -> Outcome {
    mr_heterogeneity_with(dat, parameters, method_list, rng, &Speed::plain()).0
}
/// The same with the shortcuts and the threads `speed` allows (see `mr::mr_with`).
pub fn mr_heterogeneity_with(dat: &Frame, parameters: &Parameters, method_list: &[&str], rng: &mut Rng, speed: &Speed) -> (Outcome, Option<String>) {
    crate::plan::drive(rng, speed, &|ctx| heterogeneity_inner(dat, parameters, method_list, ctx))
}
/// The same with the changes of the default mode that `fixes` holds. No change reaches the
/// methods now, so the outcome is that of `mr_heterogeneity_with` and there are no notes; the
/// function is what the command line calls, and where a later change would come in.
pub fn mr_heterogeneity_fixes(dat: &Frame, parameters: &Parameters, method_list: &[&str], rng: &mut Rng, speed: &Speed, fixes: Fixes) -> Corrected {
    crate::plan::drive_fixes(rng, speed, fixes, &|ctx| heterogeneity_inner(dat, parameters, method_list, ctx))
}
fn heterogeneity_inner(dat: &Frame, parameters: &Parameters, method_list: &[&str], ctx: &mut Ctx) -> Result<Value, String> {
    let ps = frame_pairs(dat)?;
    let mut frames: Vec<Frame> = Vec::new();
    let mut effects: Option<Effects> = None;
    for p in &ps {
        let rows = subset_kept(dat, &p.rows)?;
        if rows.len() < 2 { continue; }
        if effects.is_none() { effects = Some(Effects::of(dat)?); }
        let x = effects.as_ref().unwrap().rows(&rows);
        let mut res: Vec<MethodResult> = Vec::new();
        for m in method_list { res.push(x.call(method_fn(m)?, parameters, ctx)?); }
        if res.is_empty() { return Err("arguments imply differing number of rows: 1, 0".to_string()); }
        let mut q: Vec<[f64; 3]> = Vec::new();
        for (k, r) in res.iter().enumerate() { q.push(r.q.ok_or_else(|| vapply_null(k))?); }
        let live: Vec<usize> = (0..q.len()).filter(|&k| !(q[k][0].is_nan() && q[k][1].is_nan() && q[k][2].is_nan())).collect();
        let m = live.len();
        let mut f = Frame::new();
        f.push("id.exposure", rep_at(text_col(dat, "id.exposure")?, Some(p.first), m));
        f.push("id.outcome", rep_at(text_col(dat, "id.outcome")?, Some(p.first), m));
        f.push("outcome", rep_at(text_col(dat, "outcome")?, Some(rows[0]), m));
        f.push("exposure", rep_at(text_col(dat, "exposure")?, Some(rows[0]), m));
        f.push("method", Value::Str(live.iter().map(|&k| method_name(method_list[k]).map(|s| s.to_string())).collect(), None));
        f.push("Q", Value::dbl(live.iter().map(|&k| q[k][0]).collect()));
        f.push("Q_df", Value::dbl(live.iter().map(|&k| q[k][1]).collect()));
        f.push("Q_pval", Value::dbl(live.iter().map(|&k| q[k][2]).collect()));
        frames.push(f);
    }
    Ok(Value::Frame(frame_ops::rbind(&frames)?))
}

/// `mr_pleiotropy_test(dat)`: the intercept of MR-Egger for every pair with two or more
/// variants.
pub fn mr_pleiotropy_test(dat: &Frame) -> Outcome {
    // mr_egger_regression draws nothing; the context needs a stream all the same
    let mut rng = Rng::set_seed(0);
    let mut ctx = Ctx::new(&mut rng);
    let value = pleiotropy_inner(dat, &mut ctx);
    outcome(ctx, value)
}
fn pleiotropy_inner(dat: &Frame, ctx: &mut Ctx) -> Result<Value, String> {
    let ps = frame_pairs(dat)?;
    let par = Parameters::default();
    let mut frames: Vec<Frame> = Vec::new();
    let mut effects: Option<Effects> = None;
    for p in &ps {
        let rows = subset_kept(dat, &p.rows)?;
        if rows.len() < 2 { continue; }
        if effects.is_none() { effects = Some(Effects::of(dat)?); }
        let res = effects.as_ref().unwrap().rows(&rows).call(mr::mr_egger_regression, &par, ctx)?;
        let e = res.egger.expect("mr_egger_regression returns the intercept");
        let mut f = Frame::new();
        f.push("id.exposure", rep_at(text_col(dat, "id.exposure")?, Some(p.first), 1));
        f.push("id.outcome", rep_at(text_col(dat, "id.outcome")?, Some(p.first), 1));
        f.push("outcome", rep_at(text_col(dat, "outcome")?, Some(rows[0]), 1));
        f.push("exposure", rep_at(text_col(dat, "exposure")?, Some(rows[0]), 1));
        f.push("egger_intercept", Value::dbl(vec![e[0]]));
        f.push("se", Value::dbl(vec![e[1]]));
        f.push("pval", Value::dbl(vec![e[2]]));
        frames.push(f);
    }
    Ok(Value::Frame(frame_ops::rbind(&frames)?))
}

/// The checks at the head of `mr_singlesnp` and `mr_leaveoneout`.
fn need_columns(dat: &Frame) -> Result<(), String> {
    for c in ["outcome", "exposure", "beta.exposure", "beta.outcome", "se.exposure", "se.outcome"] {
        if dat.get(c).is_none() { return Err(format!("\"{c}\" %in% names(dat) is not TRUE")); }
    }
    Ok(())
}
fn na_lgl(n: usize) -> Value { Value::Lgl(vec![None; n], None) }

/// The data frame of a pair without a variant to analyse.
fn empty_pair(dat: &Frame, p: &mr::Pair, label: &str) -> Result<Frame, String> {
    let first = p.rows.first().copied();
    let mut f = Frame::new();
    f.push("id.exposure", rep_at(text_col(dat, "id.exposure")?, Some(p.first), 1));
    f.push("id.outcome", rep_at(text_col(dat, "id.outcome")?, Some(p.first), 1));
    f.push("SNP", Value::str(vec![label]));
    for c in ["b", "se", "p", "samplesize"] { f.push(c, na_lgl(1)); }
    f.push("outcome", rep_at(text_col(dat, "outcome")?, first, 1));
    f.push("exposure", rep_at(text_col(dat, "exposure")?, first, 1));
    Ok(f)
}
/// The data frame of a pair: one row per result of `l`, labelled by `snp`.
fn pair_frame(dat: &Frame, p: &mr::Pair, rows: &[usize], snp: Vec<Option<String>>, l: &[MethodResult]) -> Result<Frame, String> {
    let m = l.len();
    let mut f = Frame::new();
    f.push("id.exposure", rep_at(text_col(dat, "id.exposure")?, Some(p.first), m));
    f.push("id.outcome", rep_at(text_col(dat, "id.outcome")?, Some(p.first), m));
    f.push("SNP", Value::Str(snp, None));
    f.push("b", Value::dbl(l.iter().map(|r| r.b).collect()));
    f.push("se", Value::dbl(l.iter().map(|r| r.se).collect()));
    f.push("p", Value::dbl(l.iter().map(|r| r.pval).collect()));
    // samplesize.outcome of the first row, or NA where the table has no such column
    f.push("samplesize", match dat.get("samplesize.outcome") { Some(v) => rep_at(v, Some(rows[0]), m), None => na_lgl(m) });
    f.push("outcome", rep_at(text_col(dat, "outcome")?, Some(rows[0]), m));
    f.push("exposure", rep_at(text_col(dat, "exposure")?, Some(rows[0]), m));
    Ok(f)
}
/// as.character(x$SNP)
fn snp_names(dat: &Frame, rows: &[usize]) -> Result<Vec<Option<String>>, String> {
    let v = dat.get("SNP").ok_or_else(|| not_ported("a table without the column SNP"))?;
    frame_ops::as_character(&frame_ops::take(v, rows))
}
/// rbindlist, then subset(res, select = c(exposure, outcome, id.exposure, id.outcome, samplesize, SNP, b, se, p)).
fn bind_selected(frames: &[Frame]) -> Result<Value, String> {
    let all = frame_ops::rbind(frames)?;
    let mut out = Frame::new();
    for c in ["exposure", "outcome", "id.exposure", "id.outcome", "samplesize", "SNP", "b", "se", "p"] {
        match all.get(c) { Some(v) => out.push(c, v.clone()), None => return Err(format!("object '{c}' not found")) }
    }
    Ok(Value::Frame(out))
}

/// `mr_singlesnp(dat, parameters, single_method, all_method)`.
pub fn mr_singlesnp(dat: &Frame, parameters: &Parameters, single_method: &str, all_method: &[&str], rng: &mut Rng) -> Outcome {
    mr_singlesnp_with(dat, parameters, single_method, all_method, rng, &Speed::plain()).0
}
/// The same with the shortcuts and the threads `speed` allows (see `mr::mr_with`).
pub fn mr_singlesnp_with(dat: &Frame, parameters: &Parameters, single_method: &str, all_method: &[&str], rng: &mut Rng, speed: &Speed) -> (Outcome, Option<String>) {
    crate::plan::drive(rng, speed, &|ctx| singlesnp_inner(dat, parameters, single_method, all_method, ctx))
}
/// The same with the changes of the default mode that `fixes` holds. No change reaches the
/// methods now, so the outcome is that of `mr_singlesnp_with` and there are no notes; the
/// function is what the command line calls, and where a later change would come in.
pub fn mr_singlesnp_fixes(dat: &Frame, parameters: &Parameters, single_method: &str, all_method: &[&str], rng: &mut Rng, speed: &Speed, fixes: Fixes) -> Corrected {
    crate::plan::drive_fixes(rng, speed, fixes, &|ctx| singlesnp_inner(dat, parameters, single_method, all_method, ctx))
}
fn singlesnp_inner(dat: &Frame, parameters: &Parameters, single_method: &str, all_method: &[&str], ctx: &mut Ctx) -> Result<Value, String> {
    need_columns(dat)?;
    let ps = pairs(dat).map_err(|_| not_ported("a table without id.exposure and id.outcome"))?;
    let method_names: Vec<Option<String>> = all_method.iter().map(|m| Some(format!("All - {}", method_name(m).unwrap_or("")))).collect();
    let effects = Effects::of(dat)?;
    let mut frames: Vec<Frame> = Vec::new();
    for p in &ps {
        let rows = kept(dat, &p.rows)?;
        if rows.is_empty() { frames.push(empty_pair(dat, p, "No available data")?); continue; }
        let mut l: Vec<MethodResult> = Vec::new();
        let single = method_fn(single_method)?;
        for &j in &rows { l.push(effects.rows(&[j]).call(single, parameters, ctx)?); }
        let x = effects.rows(&rows);
        for m in all_method { l.push(x.call(method_fn(m)?, parameters, ctx)?); }
        let mut snp = snp_names(dat, &rows)?;
        snp.extend(method_names.iter().cloned());
        frames.push(pair_frame(dat, p, &rows, snp, &l)?);
    }
    bind_selected(&frames)
}

/// `mr_leaveoneout(dat, parameters, method)`, with the method given by its name.
pub fn mr_leaveoneout(dat: &Frame, parameters: &Parameters, method: &str, rng: &mut Rng) -> Outcome {
    mr_leaveoneout_with(dat, parameters, method, rng, &Speed::plain()).0
}
/// The same with the shortcuts and the threads `speed` allows (see `mr::mr_with`).
pub fn mr_leaveoneout_with(dat: &Frame, parameters: &Parameters, method: &str, rng: &mut Rng, speed: &Speed) -> (Outcome, Option<String>) {
    crate::plan::drive(rng, speed, &|ctx| leaveoneout_inner(dat, parameters, method, ctx))
}
/// The same with the changes of the default mode that `fixes` holds. No change reaches the
/// methods now, so the outcome is that of `mr_leaveoneout_with` and there are no notes; the
/// function is what the command line calls, and where a later change would come in.
pub fn mr_leaveoneout_fixes(dat: &Frame, parameters: &Parameters, method: &str, rng: &mut Rng, speed: &Speed, fixes: Fixes) -> Corrected {
    crate::plan::drive_fixes(rng, speed, fixes, &|ctx| leaveoneout_inner(dat, parameters, method, ctx))
}
fn leaveoneout_inner(dat: &Frame, parameters: &Parameters, method: &str, ctx: &mut Ctx) -> Result<Value, String> {
    need_columns(dat)?;
    let ps = pairs(dat).map_err(|_| not_ported("a table without id.exposure and id.outcome"))?;
    let method = method_fn(method)?;
    let effects = Effects::of(dat)?;
    let mut frames: Vec<Frame> = Vec::new();
    for p in &ps {
        let rows = kept(dat, &p.rows)?;
        let nsnp = rows.len();
        if nsnp == 0 { frames.push(empty_pair(dat, p, "All")?); continue; }
        let x = effects.rows(&rows);
        if nsnp > 2 {
            let mut l: Vec<MethodResult> = Vec::new();
            for i in 0..nsnp {
                let others: Vec<usize> = rows.iter().enumerate().filter(|(k, _)| *k != i).map(|(_, &r)| r).collect();
                l.push(effects.rows(&others).call(method, parameters, ctx)?);
            }
            l.push(x.call(method, parameters, ctx)?);
            let mut snp = snp_names(dat, &rows)?;
            snp.push(Some("All".to_string()));
            frames.push(pair_frame(dat, p, &rows, snp, &l)?);
        } else {
            let a = x.call(method, parameters, ctx)?;
            frames.push(pair_frame(dat, p, &rows, vec![Some("All".to_string())], &[a])?);
        }
    }
    bind_selected(&frames)
}
