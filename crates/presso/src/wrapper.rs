// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `TwoSampleMR::run_mr_presso` (TwoSampleMR: R/other_formats.R): `mr_presso` with the outlier
//! and the distortion test on every exposure-outcome pair of a harmonised table.
use crate::fast::mr_presso_fast_fixes;
use crate::presso::mr_presso_fixes;
use crate::stream::Stream;
use fast_base::{Frame, Outcome, Value};
use mr_fixes::Fixes;
use mr_plink::rnum::as_character;
use fast_rlib::rng::Rng;

/// A column as the values `==` and `duplicated` compare: text, None for a missing value.
fn keys(dat: &Frame, name: &str) -> Result<Vec<Option<String>>, String> {
    match dat.get(name) {
        None => Err(format!("object '{name}' not found")),
        Some(Value::Str(v, _)) => Ok(v.clone()),
        Some(Value::Int(v, _)) => Ok(v.iter().map(|x| x.map(|i| i.to_string())).collect()),
        Some(Value::Lgl(v, _)) => Ok(v.iter().map(|x| x.map(|b| if b { "TRUE".to_string() } else { "FALSE".to_string() })).collect()),
        Some(Value::Dbl(v, _)) => Ok(v.iter().map(|&x| if x.is_nan() { None } else { Some(as_character(x)) }).collect()),
        Some(_) => Err(format!("column '{name}' is not a vector")),
    }
}

/// `run_mr_presso(dat, NbDistribution, SignifThreshold)`: a list with one result of
/// `mr_presso` per pair, in the order in which the pairs first appear. The attributes of the
/// list (the ids and names of the pairs) are not part of the value returned here.
///
/// As in the original: the rows with `mr_keep` are used; the pairs are the distinct
/// (`id.exposure`, `id.outcome`), but the rows of a pair are selected by the columns
/// `exposure` and `outcome`; no seed is set, so the draws continue the stream `rng`; the
/// first pair that stops with an error stops the call.
pub fn run_mr_presso(dat: &Frame, nb_distribution: f64, signif_threshold: f64, rng: &mut Rng) -> Outcome {
    run_mr_presso_fixes(dat, nb_distribution, signif_threshold, rng, Fixes::none()).0
}

/// [`run_mr_presso`] with the changes `fixes` of the default mode in every call of
/// `mr_presso`. Beside the result come the messages of the changes that made a pair differ
/// from the original, each with the place of its pair in the list.
pub fn run_mr_presso_fixes(dat: &Frame, nb_distribution: f64, signif_threshold: f64, rng: &mut Rng, fixes: Fixes) -> (Outcome, Vec<String>) {
    let mut warnings = Vec::new();
    let mut notes = Vec::new();
    let value = run(dat, &mut |x| mr_presso_fixes(x, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], true, true, signif_threshold, nb_distribution, None, rng, fixes), &mut warnings, &mut notes);
    (Outcome { warnings, value }, notes)
}

/// [`run_mr_presso`] with [`crate::mr_presso_fast`] in the place of `mr_presso`: the same result,
/// warnings and error, and the stream is left in the same state. The pairs are computed one
/// after the other, because a pair starts from the state of the stream the pair before it
/// ends with, and that is known only when its outlier test is done; `threads` are used
/// within a pair.
pub fn run_mr_presso_fast(dat: &Frame, nb_distribution: f64, signif_threshold: f64, stream: &mut Stream, threads: usize) -> Outcome {
    run_mr_presso_fast_fixes(dat, nb_distribution, signif_threshold, stream, threads, Fixes::none()).0
}

/// [`run_mr_presso_fast`] with the changes `fixes`: what [`run_mr_presso_fixes`] gives.
pub fn run_mr_presso_fast_fixes(dat: &Frame, nb_distribution: f64, signif_threshold: f64, stream: &mut Stream, threads: usize, fixes: Fixes) -> (Outcome, Vec<String>) {
    let mut warnings = Vec::new();
    let mut notes = Vec::new();
    let value = run(dat, &mut |x| mr_presso_fast_fixes(x, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], true, true, signif_threshold, nb_distribution, None, stream, threads, fixes), &mut warnings, &mut notes);
    (Outcome { warnings, value }, notes)
}

/// `one` is the call of `mr_presso` on the rows of a pair.
fn run(dat: &Frame, one: &mut dyn FnMut(&Frame) -> (Outcome, Vec<String>), warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<Value, String> {
    // dat <- subset(dat, mr_keep)
    let kept: Vec<usize> = match dat.get("mr_keep") {
        None => return Err("object 'mr_keep' not found".to_string()),
        Some(Value::Lgl(v, _)) => (0..v.len()).filter(|&i| v[i] == Some(true)).collect(),
        Some(_) => return Err("'subset' must be logical".to_string()),
    };
    let (id_e, id_o, exposure, outcome) = (keys(dat, "id.exposure")?, keys(dat, "id.outcome")?, keys(dat, "exposure")?, keys(dat, "outcome")?);
    // d <- subset(dat, !duplicated(data.frame(id.exposure, id.outcome)), select = c(exposure, outcome, ...))
    let mut seen: Vec<(&Option<String>, &Option<String>)> = Vec::new();
    let mut first: Vec<usize> = Vec::new();
    for &i in &kept {
        let key = (&id_e[i], &id_o[i]);
        if !seen.contains(&key) { seen.push(key); first.push(i); }
    }
    let mut res = Vec::with_capacity(first.len());
    for (j, &f) in first.iter().enumerate() {
        // x <- subset(dat, exposure == d$exposure[j] & outcome == d$outcome[j]): a missing name selects nothing
        let rows: Vec<usize> = kept.iter().copied().filter(|&i| exposure[f].is_some() && outcome[f].is_some() && exposure[i] == exposure[f] && outcome[i] == outcome[f]).collect();
        let mut x = Frame::new();
        for name in ["beta.outcome", "beta.exposure", "se.outcome", "se.exposure"] {
            let col = match dat.get(name) {
                None => return Err("undefined columns selected".to_string()),
                Some(Value::Dbl(v, _)) => Value::dbl(rows.iter().map(|&i| v[i]).collect()),
                Some(Value::Int(v, _)) => Value::Int(rows.iter().map(|&i| v[i]).collect(), None),
                Some(Value::Lgl(v, _)) => Value::Lgl(rows.iter().map(|&i| v[i]).collect(), None),
                Some(Value::Str(v, _)) => Value::Str(rows.iter().map(|&i| v[i].clone()).collect(), None),
                Some(_) => return Err(format!("column '{name}' is not a vector")),
            };
            x.push(name, col);
        }
        // subset() keeps the row names of dat
        x.rownames = Some(rows.iter().map(|&i| match &dat.rownames { Some(r) => r[i].clone(), None => (i + 1).to_string() }).collect());
        let (o, said) = one(&x);
        // "mr_fast: <name>: <what>" of the pair becomes "mr_fast: <name>: pair j: <what>"
        notes.extend(said.into_iter().map(|m| match m.match_indices(": ").nth(1) {
            Some((at, _)) => format!("{}: pair {} of the list: {}", &m[..at], j + 1, &m[at + 2..]),
            None => m,
        }));
        warnings.extend(o.warnings);
        res.push(((j + 1).to_string(), o.value?));
    }
    Ok(Value::List(res))
}
