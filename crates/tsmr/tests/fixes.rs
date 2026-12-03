// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The changes of the default mode in TwoSampleMR's univariable functions (`mr_fixes`):
//! `steiger-outcome-r`, `steiger-r-from-beta`, `steiger-kept-variants`, `steiger-p-zero`, `steiger-alignment`,
//! `harmonise-column-names`, `harmonise-text-alleles`.
//!
//! For each change: a small synthetic case where the exact mode shows the error and the
//! change gives the right value, the right value being what the exact mode gives on an input
//! where the error does not arise; and the count of the calls of the answer key that it
//! alters, each change on alone (the bundled key always, the keys made from public data
//! when MR_FAST_MR_KEYS and MR_FAST_HARMONISE_KEYS name them: see `common`).
mod common;
use fast_base::golden::{self, Call, Case};
use fast_base::{Frame, Outcome, Table, Value, NA_REAL};
use mr_fixes::{Fix, Fixes, HARMONISE_COLUMN_NAMES, HARMONISE_TEXT_ALLELES, STEIGER_ALIGNMENT, STEIGER_KEPT_VARIANTS, STEIGER_OUTCOME_R, STEIGER_P_ZERO, STEIGER_R_FROM_BETA};
use fast_rlib::rng::Rng;
use mr_tsmr::harmonise::{harmonise_data_fixes, harmonise_data_typed};
use mr_tsmr::mr::{default_heterogeneity_methods, default_methods, mr_fixes, mr_sign, Corrected, Ctx, Parameters, Speed};
use mr_tsmr::sensitivity::{mr_heterogeneity_fixes, mr_leaveoneout_fixes, mr_singlesnp_fixes};
use mr_tsmr::steiger::{directionality_test, directionality_test_fixes};
use std::collections::HashSet;
use std::path::{Path, PathBuf};

const MINE: [Fix; 7] = [STEIGER_OUTCOME_R, STEIGER_P_ZERO, STEIGER_ALIGNMENT, STEIGER_R_FROM_BETA, STEIGER_KEPT_VARIANTS, HARMONISE_COLUMN_NAMES, HARMONISE_TEXT_ALLELES];
fn only(fix: Fix) -> Fixes { Fixes::none().with(fix) }

// ---- how two outcomes differ ---------------------------------------------------------------

/// A double from the text of the answer key (C99 hexadecimal, NA, NaN, Inf).
fn number(s: &str) -> Option<f64> {
    match s { "NA" | "NaN" => return None, "Inf" => return Some(f64::INFINITY), "-Inf" => return Some(f64::NEG_INFINITY), _ => {} }
    let (neg, t) = match s.strip_prefix('-') { Some(r) => (true, r), None => (false, s) };
    let (man, exp) = t.strip_prefix("0x")?.split_once('p')?;
    let (int, frac) = man.split_once('.').unwrap_or((man, ""));
    let mut m = u64::from_str_radix(int, 16).ok()? as f64;
    for (k, c) in frac.chars().enumerate() { m += c.to_digit(16)? as f64 / 16f64.powi(k as i32 + 1); }
    let v = m * 2f64.powi(exp.parse().ok()?);
    Some(if neg { -v } else { v })
}

/// What differs between the lines of the exact mode and those with a change.
#[derive(Default)]
struct Diff {
    /// The largest relative difference of a number that is a number in both.
    largest: f64,
    /// Everything else: a line present or absent, an error, a warning, NA against a number,
    /// a text or logical value.
    discrete: Vec<String>,
}
fn diff(exact: &[String], changed: &[String]) -> Option<Diff> {
    if exact == changed { return None; }
    let mut d = Diff::default();
    let special = |l: &String| l.contains(" WARNING ") || l.contains(" ERROR ");
    let (ev, cv): (Vec<&String>, Vec<&String>) = (exact.iter().filter(|l| !special(l)).collect(), changed.iter().filter(|l| !special(l)).collect());
    let (es, cs): (Vec<&String>, Vec<&String>) = (exact.iter().filter(|l| special(l)).collect(), changed.iter().filter(|l| special(l)).collect());
    for l in &es { if !cs.contains(l) { d.discrete.push(format!("gone: {l}")); } }
    for l in &cs { if !es.contains(l) { d.discrete.push(format!("new: {l}")); } }
    if es.len() != cs.len() && d.discrete.is_empty() { d.discrete.push(format!("{} warnings against {}", cs.len(), es.len())); }
    if ev.len() != cv.len() {
        d.discrete.push(format!("{} lines of values against {}", cv.len(), ev.len()));
        return Some(d);
    }
    for (e, c) in ev.iter().zip(&cv) {
        if e == c { continue; }
        let (ef, cf): (Vec<&str>, Vec<&str>) = (e.split(' ').collect(), c.split(' ').collect());
        if ef.len() != cf.len() || ef[0] != cf[0] { d.discrete.push(format!("{} values against {} in {}", cf.len() - 1, ef.len() - 1, ef[0])); continue; }
        for k in 1..ef.len() {
            if ef[k] == cf[k] { continue; }
            match (number(ef[k]), number(cf[k])) {
                (Some(a), Some(b)) if a.is_finite() && b.is_finite() && a != 0.0 => d.largest = d.largest.max(((b - a) / a).abs()),
                _ => d.discrete.push(format!("{}: {} was {}", ef[0], cf[k], ef[k])),
            }
        }
    }
    Some(d)
}

/// The count of one change over one set of calls.
#[derive(Default)]
struct Count { calls: usize, altered: usize, largest: f64, discrete: Vec<String>, notes: usize, names: Vec<String> }
impl Count {
    fn add(&mut self, name: &str, exact: &[String], changed: &Corrected, tag: &str) {
        self.calls += 1;
        self.notes += changed.notes.len();
        match diff(exact, &changed.outcome.lines(tag)) {
            None => assert!(changed.notes.is_empty(), "{name}: a note without a difference: {:?}", changed.notes),
            Some(d) => {
                assert!(!changed.notes.is_empty(), "{name}: a difference without a note");
                self.altered += 1;
                self.names.push(format!("{name} ({:e})", d.largest));
                self.largest = self.largest.max(d.largest);
                self.discrete.extend(d.discrete.into_iter().map(|x| format!("{name}: {x}")));
            }
        }
    }
    fn say(&self, what: &str, fix: Fix) {
        eprintln!("{} on {what}: {} of {} calls altered, largest relative difference {:e}, {} discrete differences, {} notes", fix.name, self.altered, self.calls, self.largest, self.discrete.len(), self.notes);
        let show = std::env::var("MR_FAST_SHOW_DIFFERENCES").is_ok();
        if show { eprintln!("    altered: {}", self.names.join(", ")); }
        for d in self.discrete.iter().take(if show { usize::MAX } else { 12 }) { eprintln!("    {d}"); }
    }
}

// ---- the bundled key ------------------------------------------------------------------------

fn strs(v: &[String]) -> Vec<&str> { v.iter().map(|s| s.as_str()).collect() }
fn list(call: &Call, name: &str, default: Vec<&'static str>) -> Vec<String> {
    match call.arg(name) { Some(a) => a.split(',').map(|s| s.to_string()).collect(), None => default.iter().map(|s| s.to_string()).collect() }
}

/// A call of the bundled key through the functions that take the set; None for a function
/// no change of this part reaches.
fn port_fixes(case: &Case, call: &Call, fixes: Fixes, speed: &Speed) -> Option<Corrected> {
    let par = common::parameters(call);
    let rng = || Rng::set_seed(common::seed(case, call));
    Some(match call.function.as_str() {
        "mr" => mr_fixes(&case.frame("dat.tsv"), &par, &strs(&list(call, "method_list", default_methods())), &mut rng(), speed, fixes),
        "mr_heterogeneity" => mr_heterogeneity_fixes(&case.frame("dat.tsv"), &par, &strs(&list(call, "method_list", default_heterogeneity_methods())), &mut rng(), speed, fixes),
        "mr_singlesnp" => mr_singlesnp_fixes(&case.frame("dat.tsv"), &par, call.arg("single_method").unwrap_or("mr_wald_ratio"), &strs(&list(call, "all_method", vec!["mr_ivw", "mr_egger_regression"])), &mut rng(), speed, fixes),
        "mr_leaveoneout" => mr_leaveoneout_fixes(&case.frame("dat.tsv"), &par, call.arg("method").unwrap_or("mr_ivw"), &mut rng(), speed, fixes),
        "directionality_test" => directionality_test_fixes(&case.frame("dat.tsv"), fixes),
        "harmonise_data" => {
            let action: Vec<i32> = call.arg("action")?.split(',').map(|a| a.parse().expect("action")).collect();
            let action = if call.arg("action_type") == Some("double") { Value::dbl(action.iter().map(|&a| a as f64).collect()) } else { Value::int(action) };
            harmonise_data_fixes(&case.frame("exposure.tsv"), &case.frame("outcome.tsv"), &action, fixes)
        }
        _ => return None,
    })
}
/// The functions a change can reach.
fn reaches(fix: Fix, function: &str) -> bool {
    match function {
        // mr() and the sensitivity analyses take the set, and no change reaches them
        "mr" | "mr_heterogeneity" | "mr_singlesnp" | "mr_leaveoneout" => false,
        "directionality_test" => [STEIGER_OUTCOME_R, STEIGER_P_ZERO, STEIGER_ALIGNMENT, STEIGER_R_FROM_BETA, STEIGER_KEPT_VARIANTS].contains(&fix),
        "harmonise_data" => [HARMONISE_COLUMN_NAMES, HARMONISE_TEXT_ALLELES].contains(&fix),
        _ => false,
    }
}

fn bundled(fix: Fix) -> Count {
    let mut count = Count::default();
    // the other calls of these cases (mr_pleiotropy_test, steiger_filtering) take no set
    for prefix in ["mr_", "sens_", "harmonise_"] {
        for case in golden::cases(prefix) {
            for call in case.calls() {
                if !reaches(fix, &call.function) { continue; }
                let Some(got) = port_fixes(&case, &call, only(fix), &Speed::plain()) else { continue };
                count.add(&format!("{}/{}", case.name, call.name), &case.expected(&call.name), &got, &call.name);
            }
        }
    }
    count.say("the bundled key", fix);
    count
}

/// With no change every function that takes the set gives the answer key, bit for bit, on
/// the plain path and with the shortcuts on one thread and on four (`mr()` itself, which is
/// slow without optimisation, on the cases with four variants; all of it is run through the
/// entry points without the set by `golden_mr`).
#[test]
fn none_is_the_exact_mode() {
    let mut calls = 0;
    for prefix in ["mr_", "sens_", "harmonise_"] {
        for case in golden::cases(prefix) {
            if prefix == "mr_" && !case.name.ends_with("_n04") { continue; }
            for call in case.calls() {
                for speed in [Speed::plain(), Speed::new(false, 1), Speed::new(false, 4)] {
                    let Some(got) = port_fixes(&case, &call, Fixes::none(), &speed) else { continue };
                    assert_eq!(got.outcome.lines(&call.name), case.expected(&call.name), "{}/{}", case.name, call.name);
                    assert!(got.notes.is_empty());
                    calls += 1;
                }
            }
        }
    }
    eprintln!("{calls} calls with no change: the answer key");
    assert!(calls > 600);
}

/// The shortcuts of step 6 with every set of the changes of this part: the plain path, one
/// thread and four threads give the same outcome, the same notes and leave the same stream.
#[test]
#[ignore = "full tier (a release, and every change to a result path): cargo test --release --workspace -- --include-ignored"]
fn shortcuts_are_the_plain_path_with_any_set() {
    let mut sets = vec![Fixes::all(), Fixes::none()];
    sets.extend(MINE.iter().map(|f| only(*f)));
    sets.extend(MINE.iter().map(|f| Fixes::all().without(*f)));
    let mut compared = 0;
    for prefix in ["mr_", "sens_"] {
        for case in golden::cases(prefix) {
            if prefix == "mr_" && !case.name.ends_with("_n04") { continue; }
            for call in case.calls() {
                let par = common::parameters(&call);
                let dat = case.frame("dat.tsv");
                let methods = list(&call, "method_list", default_methods());
                for &set in &sets {
                    let run = |speed: Speed| -> Option<(Corrected, Vec<u64>)> {
                        let mut rng = Rng::set_seed(common::seed(&case, &call));
                        let c = match call.function.as_str() {
                            "mr" => mr_fixes(&dat, &par, &strs(&methods), &mut rng, &speed, set),
                            // the sign test as a method of the sensitivity analyses, which the key does not hold
                            "mr_singlesnp" => mr_singlesnp_fixes(&dat, &par, "mr_wald_ratio", &["mr_sign", "mr_weighted_median"], &mut rng, &speed, set),
                            "mr_leaveoneout" => mr_leaveoneout_fixes(&dat, &par, "mr_sign", &mut rng, &speed, set),
                            _ => return None,
                        };
                        Some((c, (0..4).map(|_| rng.unif_rand().to_bits()).collect()))
                    };
                    let Some(plain) = run(Speed::plain()) else { continue };
                    for threads in [1, 4] {
                        let fast = run(Speed::new(false, threads)).unwrap();
                        assert_eq!(fast.0.outcome.lines("x"), plain.0.outcome.lines("x"), "{}/{} with {threads} threads", case.name, call.name);
                        assert_eq!(fast.0.notes, plain.0.notes);
                        assert_eq!(fast.0.layout, None);
                        assert_eq!(fast.1, plain.1, "{}/{}: the stream", case.name, call.name);
                        compared += 1;
                    }
                }
            }
        }
    }
    eprintln!("{compared} comparisons of a shortcut with the plain path");
    assert!(compared > 1000);
}

// ---- mr_sign: looked at, not changed -----------------------------------------------------

/// `binom.test` adds two tail probabilities that can be the whole distribution, and nothing
/// in it holds the sum at 1. No input was found on which the sum is above 1 (see
/// docs/notes/tsmr.md): none among all splits of 6 to 400 variants. `mr_sign` is therefore
/// the original's in both modes.
#[test]
fn mr_sign_pvalue_is_never_above_one() {
    let par = Parameters::default();
    let mut calls = 0;
    for n in 6..=400usize {
        for x in 0..=n {
            let b_exp = vec![1.0; n];
            let b_out: Vec<f64> = (0..n).map(|i| if i < x { 1.0 } else { -1.0 }).collect();
            let run = |fixes: Fixes| { let mut rng = Rng::set_seed(1); let mut ctx = Ctx::new_fixes(&mut rng, fixes); (mr_sign(&b_exp, &b_out, &[], &[], &par, &mut ctx).unwrap(), ctx.notes.len()) };
            let (exact, all) = (run(Fixes::none()), run(Fixes::all()));
            assert!(exact.0.pval <= 1.0 && exact.0.pval >= 0.0, "n {n} x {x}: {}", exact.0.pval);
            assert_eq!(exact.0.pval.to_bits(), all.0.pval.to_bits());
            assert_eq!(all.1, 0);
            calls += 1;
        }
    }
    eprintln!("mr_sign on {calls} splits: no p-value above 1");
}

// ---- the Steiger test ------------------------------------------------------------------------

/// A harmonised table of one pair with the columns `directionality_test` reads.
fn steiger_table(p_exp: &[f64], p_out: &[f64], n_exp: &[f64], n_out: &[f64], r: Option<(&[f64], &[f64])>) -> Frame {
    let n = p_exp.len();
    let mut f = Frame::new();
    f.push("SNP", Value::str((0..n).map(|i| format!("rs{}", i + 1)).collect::<Vec<_>>()));
    for c in ["id.exposure", "exposure"] { f.push(c, Value::str(vec!["e1"; n])); }
    for c in ["id.outcome", "outcome"] { f.push(c, Value::str(vec!["o1"; n])); }
    f.push("pval.exposure", Value::dbl(p_exp.to_vec()));
    f.push("pval.outcome", Value::dbl(p_out.to_vec()));
    f.push("samplesize.exposure", Value::dbl(n_exp.to_vec()));
    f.push("samplesize.outcome", Value::dbl(n_out.to_vec()));
    if let Some((re, ro)) = r { f.push("r.exposure", Value::dbl(re.to_vec())); f.push("r.outcome", Value::dbl(ro.to_vec())); }
    f
}
fn without(v: &[f64], i: usize) -> Vec<f64> { (0..v.len()).filter(|&k| k != i).map(|k| v[k]).collect() }
/// The four numbers of the one row `directionality_test` returns, as the key writes them.
fn row(o: &Outcome) -> Vec<String> {
    let Ok(Value::Frame(f)) = &o.value else { panic!("no table: {:?}", o.value) };
    ["snp_r2.exposure", "snp_r2.outcome", "correct_causal_direction", "steiger_pval"].iter().map(|c| format!("{:?}", f.get(c).unwrap())).collect()
}

const P_EXP: [f64; 4] = [1e-12, 3e-9, 2e-10, 5e-8];
const P_OUT: [f64; 4] = [0.03, 1e-4, 0.2, 0.01];
const N_EXP: [f64; 4] = [30000.0; 4];
const N_OUT: [f64; 4] = [50000.0; 4];

/// `steiger-outcome-r`: a variant without an r for the exposure (its p-value is 0) is left
/// out of the exposure's sum by the original, and counted in the outcome's. With the change
/// the result is the one the original gives for the table without that variant.
#[test]
fn steiger_outcome_r() {
    let mut p_exp = P_EXP;
    p_exp[1] = 0.0;
    let dat = steiger_table(&p_exp, &P_OUT, &N_EXP, &N_OUT, None);
    let right = directionality_test(&steiger_table(&without(&p_exp, 1), &without(&P_OUT, 1), &N_EXP[..3], &N_OUT[..3], None));
    assert!(right.warnings.is_empty());
    let exact = directionality_test(&dat);
    let changed = directionality_test_fixes(&dat, only(STEIGER_OUTCOME_R));
    // the original: the exposure's r2 is right, the outcome's holds the variant too
    assert_eq!(row(&exact)[0], row(&right)[0]);
    assert_ne!(row(&exact)[1], row(&right)[1]);
    assert_eq!(row(&changed.outcome), row(&right));
    assert_eq!(changed.outcome.warnings, exact.warnings);
    assert_eq!(changed.outcome.warnings, ["P-value of 0 cannot be converted to R value"]);
    assert_eq!(changed.notes, ["mr_fast: steiger-outcome-r: 1 variant(s) without an r for the exposure are left out of the outcome's sum as they are of the exposure's; the original counts them for the outcome only (id.exposure e1, id.outcome o1)"]);
    // nothing to do where every variant has an r
    let whole = steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, None);
    let c = directionality_test_fixes(&whole, only(STEIGER_OUTCOME_R));
    assert_eq!(c.outcome, directionality_test(&whole));
    assert!(c.notes.is_empty());
}

/// `steiger-p-zero`: a p-value of 0 at the outcome stops the original, where one at the
/// exposure gives a warning and a result. With the change the variant is left out, and the
/// result is the one the original gives for the table without it.
#[test]
fn steiger_p_zero() {
    let mut p_out = P_OUT;
    p_out[2] = 0.0;
    let dat = steiger_table(&P_EXP, &p_out, &N_EXP, &N_OUT, None);
    let right = directionality_test(&steiger_table(&without(&P_EXP, 2), &without(&p_out, 2), &N_EXP[..3], &N_OUT[..3], None));
    let exact = directionality_test(&dat);
    assert_eq!(exact.value, Err("missing value where TRUE/FALSE needed".to_string()));
    assert_eq!(exact.warnings, ["P-value of 0 cannot be converted to R value"]);
    for set in [only(STEIGER_P_ZERO), Fixes::all()] {
        let changed = directionality_test_fixes(&dat, set);
        assert_eq!(row(&changed.outcome), row(&right));
        assert_eq!(changed.outcome.warnings, exact.warnings);
        assert_eq!(changed.notes, ["mr_fast: steiger-p-zero: 1 variant(s) without an r for the outcome (a p-value of 0, or no p-value or sample size) are left out of both sums; the original stops here (missing value where TRUE/FALSE needed) (id.exposure e1, id.outcome o1)"]);
    }
    // a p-value of 0 at both, in two variants: with both changes each is left out of both sums
    let mut p_exp = P_EXP;
    p_exp[0] = 0.0;
    let dat = steiger_table(&p_exp, &p_out, &N_EXP, &N_OUT, None);
    let keep = |v: &[f64]| vec![v[1], v[3]];
    let right = directionality_test(&steiger_table(&keep(&p_exp), &keep(&p_out), &N_EXP[..2], &N_OUT[..2], None));
    let changed = directionality_test_fixes(&dat, Fixes::all());
    assert_eq!(row(&changed.outcome), row(&right));
    assert_eq!(changed.notes.len(), 2);
    // and in the same variant: the original stops, the variant is left out
    let mut p_exp = P_EXP;
    p_exp[2] = 0.0;
    let dat = steiger_table(&p_exp, &p_out, &N_EXP, &N_OUT, None);
    assert!(directionality_test(&dat).value.is_err());
    let right = directionality_test(&steiger_table(&without(&P_EXP, 2), &without(&p_out, 2), &N_EXP[..3], &N_OUT[..3], None));
    assert_eq!(row(&directionality_test_fixes(&dat, only(STEIGER_P_ZERO)).outcome), row(&right));
}

/// `steiger-alignment`: of two variants without `r.exposure` one has no p-value. The
/// original gives it the r computed for the other, without a warning. With the change it has
/// no r and is left out of the exposure's sum, as the original leaves out a variant without
/// r: the exposure's r2 is the one of the table without that variant.
#[test]
fn steiger_alignment() {
    let r_exp = [0.05, NA_REAL, NA_REAL, 0.03];
    let r_out = [0.01, 0.02, 0.005, 0.012];
    let mut p_exp = P_EXP;
    p_exp[2] = NA_REAL;
    let dat = steiger_table(&p_exp, &P_OUT, &N_EXP, &N_OUT, Some((&r_exp, &r_out)));
    let exact = directionality_test(&dat);
    assert!(exact.warnings.is_empty() && exact.value.is_ok());
    // what the original computes: the third variant with the r of the second
    let r2 = mr_tsmr::steiger::get_r_from_pn(&[p_exp[1]], &[N_EXP[1]], &mut Vec::new()).unwrap()[0];
    let copied = directionality_test(&steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, Some((&[0.05, r2, r2, 0.03], &r_out))));
    assert_eq!(row(&exact), row(&copied));
    // right: the table without the third variant (all sample sizes are equal, so their mean stays)
    let right = directionality_test(&steiger_table(&without(&p_exp, 2), &without(&P_OUT, 2), &N_EXP[..3], &N_OUT[..3], Some((&without(&r_exp, 2), &without(&r_out, 2)))));
    assert_ne!(row(&exact)[0], row(&right)[0]);
    let changed = directionality_test_fixes(&dat, only(STEIGER_ALIGNMENT));
    assert_eq!(row(&changed.outcome)[0], row(&right)[0]);
    // alone, the outcome's sum still holds the variant (that is steiger-outcome-r)
    assert_eq!(row(&changed.outcome)[1], row(&exact)[1]);
    assert_eq!(changed.notes, ["mr_fast: steiger-alignment: 1 variant(s) without r have no p-value or no sample size and keep no r, and the r computed from p and n stay with their own variants; the original gives another result (id.exposure e1, id.outcome o1)"]);
    let all = directionality_test_fixes(&dat, Fixes::all());
    assert_eq!(row(&all.outcome), row(&right));
    assert_eq!(all.notes.len(), 2);

    // the same at the outcome, with a warning in the original: three values into four places
    let mut n_out = N_OUT;
    n_out[1] = NA_REAL;
    let dat = steiger_table(&P_EXP, &P_OUT, &N_EXP, &n_out, None);
    let exact = directionality_test(&dat);
    assert_eq!(exact.warnings, ["number of items to replace is not a multiple of replacement length"]);
    let all = directionality_test_fixes(&dat, Fixes::all());
    assert!(all.outcome.warnings.is_empty());
    let right = directionality_test(&steiger_table(&without(&P_EXP, 1), &without(&P_OUT, 1), &N_EXP[..3], &N_OUT[..3], None));
    // the mean of the sample sizes is missing, as in the original, and so is the p-value
    assert_eq!(row(&all.outcome)[..3], row(&right)[..3]);
    assert_eq!(row(&all.outcome)[3], row(&exact)[3]);
    // no variant with a p-value and a sample size: the original stops
    let dat = steiger_table(&[NA_REAL; 4], &P_OUT, &N_EXP, &N_OUT, Some((&[0.05, NA_REAL, 0.02, 0.03], &r_out)));
    assert_eq!(directionality_test(&dat).value, Err("replacement has length zero".to_string()));
    let right = directionality_test(&steiger_table(&[NA_REAL; 3], &without(&P_OUT, 1), &N_EXP[..3], &N_OUT[..3], Some((&[0.05, 0.02, 0.03], &without(&r_out, 1)))));
    assert_eq!(row(&directionality_test_fixes(&dat, Fixes::all()).outcome), row(&right));
}

/// The row as the answer key writes it.
fn hexes(o: &Outcome) -> String {
    let Ok(Value::Frame(f)) = &o.value else { panic!("no table: {:?}", o.value) };
    let num = |c: &str| match f.get(c) { Some(Value::Dbl(v, _)) => if v[0].is_nan() { "NA".to_string() } else { fast_base::hex(v[0]) }, other => panic!("{c}: {other:?}") };
    let dir = match f.get("correct_causal_direction") { Some(Value::Lgl(v, _)) => if v[0] == Some(true) { "TRUE" } else { "FALSE" }, other => panic!("{other:?}") };
    format!("{} {} {dir} {}", num("snp_r2.exposure"), num("snp_r2.outcome"), num("steiger_pval"))
}

/// The three changes together against TwoSampleMR 0.7.14 with the source of `mr_steiger`
/// edited as the changes edit it (`tests/fixes_reference.R`, which printed these values): the
/// values to their own variants, and both sums over the variants that have both r.
#[test]
fn edited_source() {
    let three = Fixes::none().with(STEIGER_OUTCOME_R).with(STEIGER_P_ZERO).with(STEIGER_ALIGNMENT);
    let changed = |d: &Frame| hexes(&directionality_test_fixes(d, three).outcome);
    let exact = |d: &Frame| hexes(&directionality_test(d));
    let mut pe = P_EXP;
    pe[1] = 0.0;
    let d = steiger_table(&pe, &P_OUT, &N_EXP, &N_OUT, None);
    assert_eq!(exact(&d), "0x1.083996b6427f8p-8 0x1.26e09945de86bp-11 TRUE 0x1.9d90c98fdaf94p-25");
    assert_eq!(changed(&d), "0x1.083996b6427f8p-8 0x1.1058de1f9c73ap-12 TRUE 0x1.639565cf0922ap-34");
    let mut po = P_OUT;
    po[2] = 0.0;
    assert_eq!(changed(&steiger_table(&P_EXP, &po, &N_EXP, &N_OUT, None)), "0x1.f9656b5b8fbbap-9 0x1.15a7bc45e98dfp-11 TRUE 0x1.61dbbbaca70bap-24");
    let mut pe = P_EXP;
    pe[0] = 0.0;
    assert_eq!(changed(&steiger_table(&pe, &po, &N_EXP, &N_OUT, None)), "0x1.1b6ca889cb885p-9 0x1.c88c93c368bdap-12 TRUE 0x1.ce707cd69e3dbp-12");
    // one variant, and it is left out: the sums are empty. The original gives the same 0 to
    // an exposure whose one variant has a p-value of 0.
    assert_eq!(exact(&steiger_table(&[0.0], &[0.01], &[30000.0], &[50000.0], None)), "0x0p+0 0x1.16487eae9047bp-13 FALSE 0x1.d5ddcb4d10b32p-4");
    let d = steiger_table(&[1e-9], &[0.0], &[30000.0], &[50000.0], None);
    assert!(directionality_test(&d).value.is_err());
    let c = directionality_test_fixes(&d, three);
    assert_eq!(hexes(&c.outcome), "0x0p+0 0x0p+0 FALSE 0x1p+0");
    assert!(c.notes[0].contains("; no variant is left, and both snp_r2 are 0 (id.exposure e1"), "{}", c.notes[0]);
    let (r_exp, r_out) = ([0.05, NA_REAL, NA_REAL, 0.03], [0.01, 0.02, 0.005, 0.012]);
    let mut pe = P_EXP;
    pe[2] = NA_REAL;
    let d = steiger_table(&pe, &P_OUT, &N_EXP, &N_OUT, Some((&r_exp, &r_out)));
    assert_eq!(exact(&d), "0x1.7877387c8eda8p-8 0x1.5ebfa8f7db6e5p-11 TRUE 0x1.f47fbf6223211p-38");
    assert_eq!(changed(&d), "0x1.2ba4e0a57f8abp-8 0x1.51a437824d4cdp-11 TRUE 0x1.cf4989f2f1dbfp-28");
    let mut no = N_OUT;
    no[1] = NA_REAL;
    let d = steiger_table(&P_EXP, &P_OUT, &N_EXP, &no, None);
    assert_eq!(exact(&d), "0x1.550bee8d51cf4p-8 0x1.731bc2e806d1cp-12 TRUE NA");
    assert_eq!(changed(&d), "0x1.083996b6427f8p-8 0x1.1058de1f9c73ap-12 TRUE NA");
}

/// `steiger_table` with the effects and their standard errors.
fn with_effects(mut f: Frame, b_exp: &[f64], se_exp: &[f64], b_out: &[f64], se_out: &[f64]) -> Frame {
    f.push("beta.exposure", Value::dbl(b_exp.to_vec()));
    f.push("se.exposure", Value::dbl(se_exp.to_vec()));
    f.push("beta.outcome", Value::dbl(b_out.to_vec()));
    f.push("se.outcome", Value::dbl(se_out.to_vec()));
    f
}
const B_EXP: [f64; 4] = [0.07, 0.2, 0.06, 0.05];
const SE_EXP: [f64; 4] = [0.01, 0.004, 0.01, 0.01];
const B_OUT: [f64; 4] = [0.011, 0.02, 0.006, 0.013];
const SE_OUT: [f64; 4] = [0.005; 4];

/// `get_r_from_bsen` for the variants of one trait; a missing value where it cannot be done.
fn r_of(b: &[f64], se: &[f64], n: &[f64]) -> Vec<f64> {
    (0..b.len()).map(|i| if b[i].is_finite() && se[i].is_finite() && se[i] > 0.0 && n[i].is_finite() { mr_tsmr::steiger::get_r_from_bsen(&[b[i]], &[se[i]], &[n[i]], &mut Vec::new())[0] } else { NA_REAL }).collect()
}

/// `steiger-r-from-beta`: every variant whose r is not given gets it from beta, se and n. The
/// reference is the original's own path for an r that is given: the exact mode on the same
/// table with `r.exposure` and `r.outcome` holding the values of `get_r_from_bsen`.
#[test]
fn steiger_r_from_beta() {
    let fix = only(STEIGER_R_FROM_BETA);
    let effects = |f: Frame, b_exp: &[f64], se_exp: &[f64], b_out: &[f64], se_out: &[f64]| with_effects(f, b_exp, se_exp, b_out, se_out);
    let (r_exp, r_out) = (r_of(&B_EXP, &SE_EXP, &N_EXP), r_of(&B_OUT, &SE_OUT, &N_OUT));
    let right = directionality_test(&effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, Some((&r_exp, &r_out))), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT));
    assert!(right.warnings.is_empty());
    let note = "mr_fast: steiger-r-from-beta: 4 variant(s) at the exposure and 4 at the outcome get their r from beta, se and sample size, where the original takes it from the p-value; 0 and 0 without usable beta, se and sample size keep the p-value's way (id.exposure e1, id.outcome o1)";
    // whatever the p-values are: ordinary, 0 at the exposure (the original warns), 0 at the
    // outcome (the original stops), too small for qf (the original goes through optim)
    let (mut zero_exp, mut zero_out, mut tiny) = (P_EXP, P_OUT, P_EXP);
    (zero_exp[1], zero_out[2], tiny[1]) = (0.0, 0.0, 1e-320);
    for (p_exp, p_out) in [(P_EXP, P_OUT), (zero_exp, P_OUT), (P_EXP, zero_out), (tiny, P_OUT), (zero_exp, zero_out)] {
        let dat = effects(steiger_table(&p_exp, &p_out, &N_EXP, &N_OUT, None), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT);
        let exact = directionality_test(&dat);
        assert_ne!(exact.lines("x"), right.lines("x"));
        for set in [fix, Fixes::all()] {
            let changed = directionality_test_fixes(&dat, set);
            assert_eq!(changed.outcome.lines("x"), right.lines("x"));
            // with an r for every variant no other change has anything to do
            assert_eq!(changed.notes, [note]);
        }
    }
    // the sign of the effect reaches nothing: mr_steiger takes abs() of every r
    let neg: Vec<f64> = B_EXP.iter().map(|b| -b).collect();
    let dat = effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, None), &neg, &SE_EXP, &B_OUT, &SE_OUT);
    assert_eq!(directionality_test_fixes(&dat, fix).outcome.lines("x"), right.lines("x"));

    // an r that is given stays: where every r is given the change has nothing to do
    let given = effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, Some((&[0.05, 0.04, 0.03, 0.02], &[0.01, 0.02, 0.005, 0.012]))), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT);
    let c = directionality_test_fixes(&given, Fixes::all());
    assert_eq!(c.outcome.lines("x"), directionality_test(&given).lines("x"));
    assert!(c.notes.is_empty());
    // and where some are given, the others come from beta
    let some = [0.05, NA_REAL, NA_REAL, 0.02];
    let dat = effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, Some((&some, &[NA_REAL; 4]))), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT);
    let right = directionality_test(&effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, Some((&[0.05, r_exp[1], r_exp[2], 0.02], &r_out))), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT));
    let c = directionality_test_fixes(&dat, fix);
    assert_eq!(c.outcome.lines("x"), right.lines("x"));
    assert!(c.notes[0].contains("2 variant(s) at the exposure and 4 at the outcome"));

    // per variant: one for which it cannot be done keeps the original's way (its r from p),
    // the others get theirs from beta. No effects at all: the exact mode.
    for (b1, s1) in [(0.2, 0.0), (NA_REAL, 0.004), (0.2, -0.004), (f64::INFINITY, 0.004), (0.2, NA_REAL)] {
        let (mut be, mut se) = (B_EXP, SE_EXP);
        (be[1], se[1]) = (b1, s1);
        let dat = effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, None), &be, &se, &B_OUT, &SE_OUT);
        let mut r = r_exp.clone();
        r[1] = NA_REAL;
        let right = directionality_test(&effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, Some((&r, &r_out))), &be, &se, &B_OUT, &SE_OUT));
        let c = directionality_test_fixes(&dat, fix);
        assert_eq!(c.outcome.lines("x"), right.lines("x"), "{b1} {s1}");
        assert!(c.notes[0].contains("3 variant(s) at the exposure and 4 at the outcome") && c.notes[0].contains("; 1 and 0 without usable"), "{}", c.notes[0]);
    }
    let none = steiger_table(&zero_exp, &P_OUT, &N_EXP, &N_OUT, None);
    let c = directionality_test_fixes(&none, fix);
    assert_eq!(c.outcome.lines("x"), directionality_test(&none).lines("x"));
    assert!(c.notes.is_empty());
    // such a variant with a p-value of 0 at the outcome: the original's way is to have no r,
    // and the other changes leave it out
    let (mut bo, mut po) = (B_OUT, P_OUT);
    (bo[0], po[0]) = (NA_REAL, 0.0);
    let dat = effects(steiger_table(&P_EXP, &po, &N_EXP, &N_OUT, None), &B_EXP, &SE_EXP, &bo, &SE_OUT);
    assert!(directionality_test_fixes(&dat, fix).outcome.value.is_err());
    let all = directionality_test_fixes(&dat, Fixes::all());
    assert_eq!(all.outcome.warnings, ["P-value of 0 cannot be converted to R value"]);
    assert_eq!(all.notes.len(), 2);
    assert_eq!(hexes(&all.outcome), "0x1.436aaabded3p-4 0x1.fb6758f547a5p-12 TRUE 0x1.0da047c77f97dp-968");
}

/// The default mode against TwoSampleMR 0.7.14 itself (`tests/fixes_reference.R`, which
/// printed these values): `directionality_test` of the original on the table with
/// `r.exposure` and `r.outcome` computed in R by `TwoSampleMR:::get_r_from_bsen`.
#[test]
fn r_from_beta_against_the_original() {
    let hx = |v: &[f64]| v.iter().map(|&x| fast_base::hex(x)).collect::<Vec<_>>().join(" ");
    assert_eq!(hx(&r_of(&B_EXP, &SE_EXP, &N_EXP)), "0x1.4ad11340db25dp-5 0x1.1c03e6bcec76dp-2 0x1.1b9e5827f1d6ap-5 0x1.d8c8bd7c578d1p-6");
    assert_eq!(hx(&r_of(&B_OUT, &SE_OUT, &N_OUT)), "0x1.4262a56a29a9cp-7 0x1.250b7d28e162cp-6 0x1.5fb47e47d9a78p-8 0x1.7cfe587c187c5p-7");
    let dat = with_effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, None), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT);
    for set in [only(STEIGER_R_FROM_BETA), Fixes::all()] {
        assert_eq!(hexes(&directionality_test_fixes(&dat, set).outcome), "0x1.4a18a97f7bc96p-4 0x1.3073363ee7f1ap-11 TRUE 0x1.7e23ba4e5bc65p-976");
    }
    // rs3 without an effect at the exposure: its r is the original's, from its p-value
    let mut be = B_EXP;
    be[2] = NA_REAL;
    let dat = with_effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, None), &be, &SE_EXP, &B_OUT, &SE_OUT);
    assert_eq!(hexes(&directionality_test_fixes(&dat, Fixes::all()).outcome), "0x1.4ab55f2a0f66fp-4 0x1.3073363ee7f1ap-11 TRUE 0x1.6a9ed1dc9195bp-978");
}

/// The rows of a table with `mr_keep` TRUE: what `dat[dat$mr_keep, ]` is.
fn kept_rows(dat: &Frame) -> Frame {
    let Some(Value::Lgl(k, _)) = dat.get("mr_keep") else { panic!("no logical mr_keep") };
    mr_tsmr::frame_ops::take_rows(dat, &(0..k.len()).filter(|&i| k[i] == Some(true)).collect::<Vec<_>>())
}

/// `steiger-kept-variants`: each pair runs on the rows `mr()` uses. The reference is the
/// original's own path: the same call on the table with the rows of `mr_keep` FALSE removed.
#[test]
fn steiger_kept_variants() {
    let fix = only(STEIGER_KEPT_VARIANTS);
    let others = Fixes::all().without(STEIGER_KEPT_VARIANTS);
    let table = |keep: Vec<Option<bool>>| { let mut d = with_effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, None), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT); d.push("mr_keep", Value::Lgl(keep, None)); d };
    // a missing mr_keep is not TRUE, as in `x1[x1$mr_keep]`
    for keep in [vec![Some(true), Some(false), Some(true), Some(true)], vec![Some(false), Some(true), None, Some(true)]] {
        let dat = table(keep);
        let left_out = 4 - kept_rows(&dat).nrow();
        let note = format!("mr_fast: steiger-kept-variants: {left_out} of 4 rows of the pair are not used by mr() and are left out (id.exposure e1, id.outcome o1)");
        // alone: the exact mode on the kept rows
        let right = directionality_test(&kept_rows(&dat));
        let changed = directionality_test_fixes(&dat, fix);
        assert_ne!(directionality_test(&dat).lines("x"), right.lines("x"));
        assert_eq!(changed.outcome.lines("x"), right.lines("x"));
        assert_eq!(changed.notes, [note.clone()]);
        // with every change: every other change on the kept rows
        let right = directionality_test_fixes(&kept_rows(&dat), others);
        let all = directionality_test_fixes(&dat, Fixes::all());
        assert_eq!(all.outcome.lines("x"), right.outcome.lines("x"));
        assert_eq!(all.notes[0], note);
        assert_eq!(all.notes[1..], right.notes[..]);
    }
    // TwoSampleMR 0.7.14, directionality_test(dat[dat$mr_keep, ]) (tests/fixes_reference.R)
    let dat = table(vec![Some(true), Some(false), Some(true), Some(true)]);
    assert_eq!(hexes(&directionality_test(&dat)), "0x1.550bee8d51cf4p-8 0x1.26e09945de86bp-11 TRUE 0x1.075e03a61ef7dp-35");
    assert_eq!(hexes(&directionality_test_fixes(&dat, fix).outcome), "0x1.083996b6427f8p-8 0x1.1058de1f9c73ap-12 TRUE 0x1.639565cf0922ap-34");

    // every row kept, no column mr_keep, a column mr_keep that is not logical: the original
    let mut plain = with_effects(steiger_table(&P_EXP, &P_OUT, &N_EXP, &N_OUT, None), &B_EXP, &SE_EXP, &B_OUT, &SE_OUT);
    let mut texted = plain.clone();
    texted.push("mr_keep", Value::str(vec!["TRUE", "FALSE", "TRUE", "TRUE"]));
    for dat in [table(vec![Some(true); 4]), plain.clone(), texted] {
        let c = directionality_test_fixes(&dat, fix);
        assert_eq!(c.outcome.lines("x"), directionality_test(&dat).lines("x"));
        assert!(c.notes.is_empty());
    }

    // two pairs. The first row of the first pair is not kept: the pairs keep their order
    // (that of `mr()`), where the table without that row has them the other way round.
    let n = 6;
    let mut two = Frame::new();
    two.push("SNP", Value::str((0..n).map(|i| format!("rs{}", i + 1)).collect::<Vec<_>>()));
    for c in ["id.exposure", "exposure"] { two.push(c, Value::str(vec!["e1", "e2", "e1", "e2", "e1", "e2"])); }
    for c in ["id.outcome", "outcome"] { two.push(c, Value::str(vec!["o1"; n])); }
    two.push("pval.exposure", Value::dbl(vec![1e-12, 3e-9, 2e-10, 5e-8, 1e-9, 4e-11]));
    two.push("pval.outcome", Value::dbl(vec![0.03, 1e-4, 0.2, 0.01, 0.4, 0.6]));
    two.push("samplesize.exposure", Value::dbl(vec![30000.0; n]));
    two.push("samplesize.outcome", Value::dbl(vec![50000.0; n]));
    let mut dat = two.clone();
    dat.push("mr_keep", Value::lgl(vec![false, true, true, true, true, true]));
    let changed = directionality_test_fixes(&dat, fix);
    let right = directionality_test(&kept_rows(&dat));
    let ids = |o: &Outcome| column(o, "id.exposure");
    assert_eq!(ids(&changed.outcome), text(&["e1", "e2"]));
    assert_eq!(ids(&right), text(&["e2", "e1"]));
    let sorted = |o: &Outcome| { let mut l: Vec<String> = Vec::new(); for pair in ["e1", "e2"] { let mut x = kept_rows(&dat); let k: Vec<usize> = match x.get("id.exposure") { Some(Value::Str(v, _)) => (0..v.len()).filter(|&i| v[i].as_deref() == Some(pair)).collect(), _ => panic!() }; x = mr_tsmr::frame_ops::take_rows(&x, &k); l.extend(directionality_test(&x).lines(pair)); } let _ = o; l };
    let mut by_pair: Vec<String> = Vec::new();
    for pair in ["e1", "e2"] {
        let k: Vec<usize> = match dat.get("id.exposure") { Some(Value::Str(v, _)) => (0..v.len()).filter(|&i| v[i].as_deref() == Some(pair)).collect(), _ => panic!() };
        by_pair.extend(directionality_test_fixes(&mr_tsmr::frame_ops::take_rows(&dat, &k), fix).outcome.lines(pair));
    }
    assert_eq!(by_pair, sorted(&right));
    assert_eq!(changed.notes.len(), 1);

    // a pair without a kept row has no row in the result, as in `mr()`; none kept at all: the
    // empty table the original returns for a table without rows
    let mut dat = two.clone();
    dat.push("mr_keep", Value::lgl(vec![true, false, true, false, true, false]));
    for set in [fix, Fixes::all()] {
        let changed = directionality_test_fixes(&dat, set);
        assert_eq!(changed.outcome.lines("x"), directionality_test_fixes(&kept_rows(&dat), set.without(STEIGER_KEPT_VARIANTS)).outcome.lines("x"));
        assert_eq!(ids(&changed.outcome), text(&["e1"]));
        assert_eq!(changed.notes, ["mr_fast: steiger-kept-variants: 3 of 3 rows of the pair are not used by mr() and are left out; the pair has no row in the result (id.exposure e2, id.outcome o1)"]);
    }
    let mut dat = two.clone();
    dat.push("mr_keep", Value::lgl(vec![false; n]));
    let changed = directionality_test_fixes(&dat, fix);
    assert_eq!(changed.outcome.lines("x"), directionality_test(&kept_rows(&dat)).lines("x"));
    assert_eq!(changed.outcome.value, Ok(Value::Frame(Frame::new())));
    assert_eq!(changed.notes.len(), 2);
    // a row that stops the original and is not kept stops nothing
    let mut dat = table(vec![Some(true), Some(true), Some(false), Some(true)]);
    match dat.cols.iter_mut().find(|(n, _)| n == "pval.outcome") { Some((_, Value::Dbl(v, _))) => v[2] = 0.0, _ => panic!() }
    assert!(directionality_test(&dat).value.is_err());
    let changed = directionality_test_fixes(&dat, fix);
    assert_eq!(changed.outcome.lines("x"), directionality_test(&kept_rows(&dat)).lines("x"));
    assert!(changed.outcome.value.is_ok() && changed.outcome.warnings.is_empty());
    plain.push("mr_keep", Value::lgl(vec![true; 4]));
}

#[test]
fn steiger_changes_on_the_bundled_key() {
    let counts: Vec<(usize, usize)> = [STEIGER_OUTCOME_R, STEIGER_P_ZERO, STEIGER_ALIGNMENT].into_iter().map(|fix| { let c = bundled(fix); (c.calls, c.altered) }).collect();
    assert_eq!(counts, [(19, BUNDLED_OUTCOME_R), (19, BUNDLED_P_ZERO), (19, BUNDLED_ALIGNMENT)]);
    let c = bundled(STEIGER_KEPT_VARIANTS);
    assert_eq!((c.calls, c.altered), (19, BUNDLED_KEPT_VARIANTS));
    let c = bundled(STEIGER_R_FROM_BETA);
    assert_eq!((c.calls, c.altered), (19, BUNDLED_R_FROM_BETA));
    let mut four = Count::default();
    let mut acting: std::collections::BTreeMap<String, usize> = Default::default();
    for case in golden::cases("sens_") {
        for call in case.calls().into_iter().filter(|c| c.function == "directionality_test") {
            let got = port_fixes(&case, &call, Fixes::all(), &Speed::plain()).unwrap();
            for n in &got.notes {
                *acting.entry(n.split(": ").nth(1).unwrap().to_string()).or_default() += 1;
                if n.contains("r-from-beta") && !n.contains("; 0 and 0 without") { eprintln!("    {}: {n}", case.name); }
            }
            four.add(&format!("{}/{}", case.name, call.name), &case.expected(&call.name), &got, &call.name);
        }
    }
    four.say("the bundled key, with every change", STEIGER_R_FROM_BETA);
    eprintln!("    pairs in which a change left a note: {acting:?}");
    assert_eq!((four.calls, four.altered), (19, BUNDLED_ALL));
    // the three together: the case with a variant without a sample size gives a result
    let three = Fixes::none().with(STEIGER_OUTCOME_R).with(STEIGER_P_ZERO).with(STEIGER_ALIGNMENT);
    let mut together = Count::default();
    for case in golden::cases("sens_") {
        for call in case.calls().into_iter().filter(|c| c.function == "directionality_test") {
            together.add(&format!("{}/{}", case.name, call.name), &case.expected(&call.name), &port_fixes(&case, &call, three, &Speed::plain()).unwrap(), &call.name);
        }
    }
    together.say("the bundled key, with the two other Steiger changes", STEIGER_OUTCOME_R);
    assert_eq!((together.calls, together.altered), (19, 2));
    let case = golden::cases("sens_steiger_extreme_p").remove(0);
    let call = case.calls().into_iter().find(|c| c.function == "directionality_test").unwrap();
    let got = port_fixes(&case, &call, three, &Speed::plain()).unwrap();
    assert_eq!(got.outcome.warnings, ["P-value of 0 cannot be converted to R value"]);
    assert_eq!(got.notes.len(), 3);
    assert!(got.outcome.value.is_ok());
}
const BUNDLED_OUTCOME_R: usize = 2;
const BUNDLED_P_ZERO: usize = 0;
const BUNDLED_ALIGNMENT: usize = 1;
const BUNDLED_R_FROM_BETA: usize = 17;
const BUNDLED_ALL: usize = 17;
const BUNDLED_KEPT_VARIANTS: usize = 2;

// ---- harmonise_data ---------------------------------------------------------------------------

fn text(v: &[&str]) -> Value { Value::str(v.to_vec()) }
/// Four variants: the second with alleles that do not fit, the third a palindrome with
/// frequencies near one half, the fourth a palindrome with clear frequencies.
fn harmonise_tables() -> (Frame, Frame) {
    let snp = ["rs1", "rs2", "rs3", "rs4"];
    let mut e = Frame::new();
    e.push("SNP", text(&snp));
    e.push("beta.exposure", Value::dbl(vec![0.1, 0.2, -0.1, 0.3]));
    e.push("se.exposure", Value::dbl(vec![0.01; 4]));
    e.push("effect_allele.exposure", text(&["A", "A", "A", "C"]));
    e.push("other_allele.exposure", text(&["G", "G", "T", "G"]));
    e.push("eaf.exposure", Value::dbl(vec![0.3, 0.2, 0.48, 0.1]));
    e.push("exposure", text(&["e1"; 4]));
    e.push("id.exposure", text(&["e1"; 4]));
    let mut o = Frame::new();
    o.push("SNP", text(&snp));
    o.push("beta.outcome", Value::dbl(vec![0.01, 0.02, 0.03, 0.04]));
    o.push("se.outcome", Value::dbl(vec![0.005; 4]));
    o.push("effect_allele.outcome", text(&["A", "A", "A", "C"]));
    o.push("other_allele.outcome", text(&["G", "C", "T", "G"]));
    o.push("eaf.outcome", Value::dbl(vec![0.31, 0.2, 0.52, 0.12]));
    o.push("outcome", text(&["o1"; 4]));
    o.push("id.outcome", text(&["o1"; 4]));
    (e, o)
}
fn column(o: &Outcome, name: &str) -> Value {
    let Ok(Value::Frame(f)) = &o.value else { panic!("no table: {:?}", o.value) };
    f.get(name).unwrap_or_else(|| panic!("no column {name}")).clone()
}

/// `harmonise-column-names`: with an input column named `remove`, `palindromic` or
/// `ambiguous` the original keeps every variant (or stops, with action 3). With the change
/// `mr_keep` is what the original gives without that column, and nothing else moves.
#[test]
fn harmonise_column_names() {
    let (e, o) = harmonise_tables();
    for action in [1, 2, 3] {
        let action = Value::dbl(vec![action as f64]);
        let right = harmonise_data_typed(&e, &o, &action);
        let keep = column(&right, "mr_keep");
        for (name, where_) in [("remove", 0), ("palindromic", 0), ("ambiguous", 1), ("remove", 1)] {
            let (mut e2, mut o2) = (e.clone(), o.clone());
            if where_ == 0 { e2.push(name, text(&["x"; 4])); } else { o2.push(name, Value::lgl(vec![false; 4])); }
            let exact = harmonise_data_typed(&e2, &o2, &action);
            let changed = harmonise_data_fixes(&e2, &o2, &action, only(HARMONISE_COLUMN_NAMES));
            assert_eq!(column(&changed.outcome, "mr_keep"), keep, "{name} with action {action:?}");
            let reads = match (name, &action) { ("remove", _) => true, ("ambiguous", a) => *a != Value::dbl(vec![1.0]), (_, a) => *a == Value::dbl(vec![3.0]) };
            match &exact.value {
                // the original keeps the variants the column should have left out
                Ok(_) if reads => {
                    assert_eq!(column(&exact, "mr_keep"), Value::lgl(vec![true; 4]));
                    assert_ne!(keep, Value::lgl(vec![true; 4]));
                    assert_eq!(changed.notes.len(), 1);
                    assert!(changed.notes[0].starts_with(&format!("mr_fast: harmonise-column-names: the input has a column named {name}; ")) && changed.notes[0].ends_with("(id.exposure e1, id.outcome o1)"), "{}", changed.notes[0]);
                }
                Ok(_) => { assert_eq!(changed.outcome, exact); assert!(changed.notes.is_empty()); }
                Err(m) => { assert_eq!((name, m.as_str()), ("palindromic", "invalid argument type")); assert_eq!(changed.notes.len(), 1); }
            }
            // every other column is the original's, the two columns of that name included
            if let (Ok(Value::Frame(a)), Ok(Value::Frame(b))) = (&exact.value, &changed.outcome.value) {
                assert_eq!(a.cols.iter().filter(|(n, _)| n != "mr_keep").collect::<Vec<_>>(), b.cols.iter().filter(|(n, _)| n != "mr_keep").collect::<Vec<_>>());
                assert!(b.get(&format!("{name}.x")).is_some() && b.get(&format!("{name}.y")).is_some());
            }
            assert_eq!(changed.outcome.warnings, exact.warnings);
        }
        // a column of that name in both tables does not collide with the function's own
        let (mut e2, mut o2) = (e.clone(), o.clone());
        e2.push("remove", text(&["x"; 4]));
        o2.push("remove", text(&["y"; 4]));
        let changed = harmonise_data_fixes(&e2, &o2, &action, only(HARMONISE_COLUMN_NAMES));
        assert_eq!(changed.outcome, harmonise_data_typed(&e2, &o2, &action));
        assert_eq!(column(&changed.outcome, "mr_keep"), keep);
        assert!(changed.notes.is_empty());
    }
}

/// `harmonise-text-alleles`: an allele column in which every allele is T is read as logical
/// by R's readers. The original then harmonises the word TRUE. With the change the result is
/// the one the original gives when the column is text.
#[test]
fn harmonise_text_alleles() {
    let snp = ["rs1", "rs2", "rs3"];
    let tables = |logical: bool| {
        let mut e = Frame::new();
        e.push("SNP", text(&snp));
        e.push("beta.exposure", Value::dbl(vec![0.1, 0.2, -0.1]));
        e.push("se.exposure", Value::dbl(vec![0.01; 3]));
        e.push("effect_allele.exposure", if logical { Value::lgl(vec![true; 3]) } else { text(&["T"; 3]) });
        e.push("other_allele.exposure", text(&["C", "G", "C"]));
        e.push("eaf.exposure", Value::dbl(vec![0.3, 0.2, 0.4]));
        e.push("exposure", text(&["e1"; 3]));
        e.push("id.exposure", text(&["e1"; 3]));
        let mut o = Frame::new();
        o.push("SNP", text(&snp));
        o.push("beta.outcome", Value::dbl(vec![0.01, 0.02, 0.03]));
        o.push("se.outcome", Value::dbl(vec![0.005; 3]));
        // the second variant is given for the other allele, the third on the other strand
        o.push("effect_allele.outcome", text(&["T", "G", "A"]));
        o.push("other_allele.outcome", text(&["C", "T", "G"]));
        o.push("eaf.outcome", Value::dbl(vec![0.31, 0.8, 0.4]));
        o.push("outcome", text(&["o1"; 3]));
        o.push("id.outcome", text(&["o1"; 3]));
        (e, o)
    };
    let action = Value::dbl(vec![2.0]);
    let (e, o) = tables(false);
    let right = harmonise_data_typed(&e, &o, &action);
    assert_eq!(column(&right, "mr_keep"), Value::lgl(vec![true; 3]));
    assert_eq!(column(&right, "beta.outcome"), Value::dbl(vec![0.01, -0.02, 0.03]));
    let (e, o) = tables(true);
    let exact = harmonise_data_typed(&e, &o, &action);
    // the original: TRUE is no allele of the outcome, the strand is "flipped" and nothing is kept
    assert_eq!(column(&exact, "effect_allele.exposure"), text(&["TRUE"; 3]));
    assert_eq!(column(&exact, "mr_keep"), Value::lgl(vec![false; 3]));
    assert_eq!(column(&exact, "effect_allele.outcome"), text(&["A", "C", "T"]));
    let changed = harmonise_data_fixes(&e, &o, &action, only(HARMONISE_TEXT_ALLELES));
    assert_eq!(changed.outcome, right);
    assert_eq!(changed.notes, ["mr_fast: harmonise-text-alleles: the column effect_allele.exposure was read as logical values and is taken as the alleles T and F; the original harmonises the words TRUE and FALSE"]);
    // a column of missing values only is logical too, and is left alone
    let (mut e, o) = tables(false);
    e.cols.iter_mut().find(|(n, _)| n == "other_allele.exposure").unwrap().1 = Value::Lgl(vec![None; 3], None);
    let changed = harmonise_data_fixes(&e, &o, &action, only(HARMONISE_TEXT_ALLELES));
    assert_eq!(changed.outcome, harmonise_data_typed(&e, &o, &action));
    assert!(changed.notes.is_empty());
}

#[test]
fn harmonise_changes_on_the_bundled_key() {
    let counts: Vec<(usize, usize)> = [HARMONISE_COLUMN_NAMES, HARMONISE_TEXT_ALLELES].into_iter().map(|fix| { let c = bundled(fix); (c.calls, c.altered) }).collect();
    assert_eq!(counts, [(44, BUNDLED_COLUMN_NAMES), (44, BUNDLED_TEXT_ALLELES)]);
}
const BUNDLED_COLUMN_NAMES: usize = 0;
const BUNDLED_TEXT_ALLELES: usize = 0;

// ---- the keys made from public data ---------------------------------------------------------

fn names(dir: &Path, suffix: &str) -> Vec<String> {
    let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
        .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(suffix).map(|s| s.to_string())).collect();
    names.sort();
    names
}
fn dirs(variable: &str) -> Vec<PathBuf> {
    let Ok(dirs) = std::env::var(variable) else { eprintln!("{variable} is not set: skipped"); return Vec::new(); };
    dirs.split(':').filter(|d| !d.is_empty()).map(PathBuf::from).filter(|d| d.join("expected").is_dir()).collect()
}

/// Each change alone against the exact mode on the keys made from public data: the Steiger
/// test of every file of pairs against the lines `steiger` of its key, `harmonise_data`
/// against its key. The counts are
/// printed (and written up in docs/notes/tsmr.md); what is required is that a note is given
/// exactly where a result differs.
#[test]
fn public_keys_with_each_change() {
    for dir in dirs("MR_FAST_MR_KEYS") {
        let files = names(&dir, ".sensitivity.txt");
        let mut counts: Vec<(Fix, Count)> = [STEIGER_OUTCOME_R, STEIGER_P_ZERO, STEIGER_ALIGNMENT].into_iter().map(|f| (f, Count::default())).collect();
        let mut all = Count::default();
        let (mut pairs_stopped, mut pairs_result) = (0, 0);
        for name in &files {
            let dat = common::read_pairs(&dir.join("pairs").join(format!("{name}.tsv")));
            let want: Vec<String> = std::fs::read_to_string(dir.join("expected").join(format!("{name}.sensitivity.txt"))).unwrap().lines().filter(|l| l.starts_with("steiger")).map(|s| s.to_string()).collect();
            assert_eq!(directionality_test(&dat).lines("steiger"), want, "{name}");
            for (fix, count) in counts.iter_mut() {
                count.add(name, &want, &directionality_test_fixes(&dat, only(*fix)), "steiger");
            }
            let three = Fixes::none().with(STEIGER_OUTCOME_R).with(STEIGER_P_ZERO).with(STEIGER_ALIGNMENT);
            let got = directionality_test_fixes(&dat, three);
            all.add(name, &want, &got, "steiger");
            if want.iter().any(|l| l.contains(" ERROR ")) { pairs_stopped += 1; if got.outcome.value.is_ok() { pairs_result += 1; } }
        }
        for (fix, count) in &counts { count.say(&dir.display().to_string(), *fix); }
        eprintln!("the three Steiger changes together on {}: {} of {} calls altered, largest relative difference {:e}; of {} calls the original stops, {} give a result", dir.display(), all.altered, all.calls, all.largest, pairs_stopped, pairs_result);
    }
    let doubles: HashSet<String> = ["beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome"].iter().map(|s| s.to_string()).collect();
    for dir in dirs("MR_FAST_HARMONISE_KEYS") {
        let mut counts: Vec<(Fix, Count)> = [HARMONISE_COLUMN_NAMES, HARMONISE_TEXT_ALLELES].into_iter().map(|f| (f, Count::default())).collect();
        for name in names(&dir, ".harmonise.txt") {
            let read = |kind: &str| Table::read(&dir.join("pairs").join(format!("{name}.{kind}.tsv"))).unwrap_or_else(|e| panic!("{e}")).typed(&doubles);
            let (e, o) = (read("exposure"), read("outcome"));
            let want: Vec<String> = std::fs::read_to_string(dir.join("expected").join(format!("{name}.harmonise.txt"))).unwrap().lines().map(|s| s.to_string()).collect();
            for (fix, count) in counts.iter_mut() { count.add(&name, &want, &harmonise_data_fixes(&e, &o, &Value::dbl(vec![2.0]), only(*fix)), "harmonise"); }
        }
        for (fix, count) in &counts { count.say(&dir.display().to_string(), *fix); }
    }
}

// ---- steiger-r-from-beta on the public pairs ------------------------------------------------

fn dbl(f: &Frame, name: &str) -> Vec<f64> { match f.get(name) { Some(Value::Dbl(v, _)) => v.clone(), other => panic!("{name}: {:?}", other.map(|v| v.len())) } }
/// The files of harmonised pairs of a work directory.
fn pair_files(dir: &Path) -> Vec<PathBuf> {
    let mut files: Vec<PathBuf> = names(dir, ".sensitivity.txt").into_iter().map(|n| dir.join("pairs").join(format!("{n}.tsv"))).collect();
    files.sort();
    files
}

/// How close the two routes to r are where both exist: for every variant of the public pairs
/// with a p-value above 0, `get_r_from_pn(p, n)` against `get_r_from_bsen(beta, se, n)`, for
/// exposure and outcome. Printed, by the size of the p-value; nothing tighter is required
/// than what was measured (see docs/notes/tsmr.md for the numbers and the reasons).
#[test]
fn the_two_routes_to_r() {
    for dir in dirs("MR_FAST_MR_KEYS") {
        // p-value at least 1e-300 (qf inverts it), below (optim), and of those above 1e-300 the weak ones
        let mut classes: Vec<(&str, usize, f64, Vec<f64>)> = vec![("1e-300 <= p <= 1e-8", 0, 0.0, Vec::new()), ("1e-8 < p", 0, 0.0, Vec::new()), ("0 < p < 1e-300", 0, 0.0, Vec::new())];
        let mut seen: HashSet<(u64, u64, u64, u64)> = HashSet::new();
        let mut above = [0usize; 3];
        for file in pair_files(&dir) {
            let dat = common::read_pairs(&file);
            for what in ["exposure", "outcome"] {
                let c = |stem: &str| dbl(&dat, &format!("{stem}.{what}"));
                let (p, n, b, se) = (c("pval"), c("samplesize"), c("beta"), c("se"));
                for i in 0..p.len() {
                    if !(p[i] > 0.0 && n[i].is_finite() && b[i].is_finite() && se[i] > 0.0) { continue; }
                    // a variant of a trait is in many files
                    if !seen.insert((p[i].to_bits(), n[i].to_bits(), b[i].to_bits(), se[i].to_bits())) { continue; }
                    let from_p = mr_tsmr::steiger::get_r_from_pn(&[p[i]], &[n[i]], &mut Vec::new()).unwrap()[0];
                    let from_b = mr_tsmr::steiger::get_r_from_bsen(&[b[i]], &[se[i]], &[n[i]], &mut Vec::new())[0];
                    if !(from_p.is_finite() && from_b.is_finite()) || from_b == 0.0 { continue; }
                    let rel = ((from_p * from_p - from_b * from_b) / (from_b * from_b)).abs();
                    let k = if p[i] < 1e-300 { 2 } else if p[i] <= 1e-8 { 0 } else { 1 };
                    classes[k].1 += 1;
                    classes[k].2 = classes[k].2.max(rel);
                    classes[k].3.push(rel);
                    if from_p > from_b { above[k] += 1; }
                    if std::env::var("MR_FAST_SHOW_DIFFERENCES").is_ok() && k == 0 && rel > 0.3 { eprintln!("    {what} p {:e} beta {} se {} n {}: F from p {:.2}, (beta/se)^2 {:.2}", p[i], b[i], se[i], n[i], fast_rlib::nmath::qf(p[i], 1.0, n[i] - 1.0, false, false), (b[i] / se[i]) * (b[i] / se[i])); }
                }
            }
        }
        for (k, (name, count, largest, all)) in classes.iter_mut().enumerate() {
            all.sort_by(|a, b| a.partial_cmp(b).unwrap());
            let q = |f: f64| if all.is_empty() { f64::NAN } else { all[((all.len() - 1) as f64 * f) as usize] };
            eprintln!("r squared from p against from beta and se, {}, {name}: {count} variants, relative difference median {:.3e}, 99 % below {:.3e}, largest {:.3e}; from p the larger in {}", dir.display(), q(0.5), q(0.99), largest, above[k]);
            // no closeness is required: the two routes differ by what the tables hold (see the notes)
            assert!(largest.is_finite());
        }
    }
}

/// One pair of a file of pairs, as `directionality_test` gives it with a set of changes.
struct PairRow { r2_exp: f64, r2_out: f64, direction: Option<bool>, pval: f64, stopped: bool, from_beta: (usize, usize), from_p: (usize, usize), notes: Vec<String> }
fn pair_row(dat: &Frame, set: Fixes) -> PairRow {
    let c = directionality_test_fixes(dat, set);
    let (mut from_beta, mut from_p) = ((0, 0), (0, 0));
    for n in &c.notes {
        if let Some(rest) = n.strip_prefix("mr_fast: steiger-r-from-beta: ") {
            let w: Vec<&str> = rest.split(' ').collect();
            from_beta = (w[0].parse().unwrap(), w[6].parse().unwrap());
            let tail: Vec<&str> = rest.split("; ").nth(1).unwrap().split(' ').collect();
            from_p = (tail[0].parse().unwrap(), tail[2].parse().unwrap());
        }
    }
    let notes = c.notes.iter().map(|n| n.split(": ").nth(1).unwrap().to_string()).collect();
    match &c.outcome.value {
        Ok(Value::Frame(f)) if f.nrow() == 0 => PairRow { r2_exp: f64::NAN, r2_out: f64::NAN, direction: None, pval: f64::NAN, stopped: false, from_beta, from_p, notes },
        Ok(Value::Frame(f)) => {
            let num = |name: &str| dbl(f, name)[0];
            let direction = match f.get("correct_causal_direction") { Some(Value::Lgl(v, _)) => v[0], _ => None };
            PairRow { r2_exp: num("snp_r2.exposure"), r2_out: num("snp_r2.outcome"), direction, pval: num("steiger_pval"), stopped: false, from_beta, from_p, notes }
        }
        _ => PairRow { r2_exp: f64::NAN, r2_out: f64::NAN, direction: None, pval: f64::NAN, stopped: true, from_beta, from_p, notes },
    }
}
/// Median, 5 % and 95 % points and extremes of the ratios.
fn spread(v: &mut Vec<f64>) -> String {
    if v.is_empty() { return "none".to_string(); }
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let q = |f: f64| v[((v.len() - 1) as f64 * f).round() as usize];
    format!("median {:.4}, 5 % {:.4}, 95 % {:.4}, least {:.4}, most {:.4} ({} pairs)", q(0.5), q(0.05), q(0.95), v[0], v[v.len() - 1], v.len())
}

/// `steiger-r-from-beta` on the public pairs, pair by pair (a file of the campaign with gene
/// expression holds some hundred pairs): alone, and with the three other Steiger changes,
/// each against the exact mode. Printed; the numbers are in docs/notes/tsmr.md.
#[test]
fn r_from_beta_on_the_public_pairs() {
    let four = Fixes::none().with(STEIGER_OUTCOME_R).with(STEIGER_P_ZERO).with(STEIGER_ALIGNMENT).with(STEIGER_R_FROM_BETA);
    for dir in dirs("MR_FAST_MR_KEYS") {
        for (label, with) in [("alone", only(STEIGER_R_FROM_BETA)), ("with the three other Steiger changes", four)] {
            let (mut pairs, mut altered, mut rescued, mut still, mut nan_before, mut nan_after) = (0, 0, 0, 0, 0, 0);
            let (mut beta_exp, mut beta_out, mut p_exp, mut p_out) = (0, 0, 0, 0);
            let (mut ratio_exp, mut ratio_out): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
            let (mut to_significant, mut to_not, mut pval_bits, mut weak_before, mut false_before) = (0, 0, 0, 0, 0);
            let mut flips: Vec<String> = Vec::new();
            let mut acting: std::collections::BTreeMap<String, usize> = Default::default();
            let mut why: std::collections::BTreeMap<&str, usize> = Default::default();
            for file in pair_files(&dir) {
                let dat = common::read_pairs(&file);
                let ids = mr_tsmr::frame_ops::as_character(dat.get("id.exposure").unwrap()).unwrap();
                let mut uniq: Vec<&Option<String>> = Vec::new();
                let mut seen: HashSet<&Option<String>> = HashSet::new();
                for i in &ids { if seen.insert(i) { uniq.push(i); } }
                let mut rows_of: std::collections::HashMap<&Option<String>, Vec<usize>> = Default::default();
                for (i, id) in ids.iter().enumerate() { rows_of.entry(id).or_default().push(i); }
                for u in uniq {
                    let x = mr_tsmr::frame_ops::take_rows(&dat, &rows_of[u]);
                    pairs += 1;
                    let (a, b) = (pair_row(&x, Fixes::none()), pair_row(&x, with));
                    for n in &b.notes { *acting.entry(n.clone()).or_default() += 1; }
                    beta_exp += b.from_beta.0; beta_out += b.from_beta.1; p_exp += b.from_p.0; p_out += b.from_p.1;
                    // why a variant keeps the p-value's way
                    for what in ["exposure", "outcome"] {
                        let c = |stem: &str| dbl(&x, &format!("{stem}.{what}"));
                        let (be, se, n) = (c("beta"), c("se"), c("samplesize"));
                        for i in 0..be.len() {
                            let reason = if !be[i].is_finite() { "beta missing" } else if !se[i].is_finite() { "se missing" } else if se[i] <= 0.0 { "se not above 0" } else if !n[i].is_finite() { "sample size missing" } else { continue };
                            *why.entry(reason).or_default() += 1;
                        }
                    }
                    if b.notes.is_empty() { continue; }
                    altered += 1;
                    if a.stopped { if b.stopped { still += 1; } else { rescued += 1; } continue; }
                    ratio_exp.push(b.r2_exp / a.r2_exp);
                    ratio_out.push(b.r2_out / a.r2_out);
                    if a.direction != b.direction {
                        flips.push(format!("{} {}: exact snp_r2 {:.6e} and {:.6e}, {:?}, steiger_pval {:.3e}; changed {:.6e} and {:.6e}, {:?}, {:.3e}", file.file_name().unwrap().to_string_lossy(), u.clone().unwrap_or_default(),
                            a.r2_exp, a.r2_out, a.direction, a.pval, b.r2_exp, b.r2_out, b.direction, b.pval));
                    }
                    if a.pval.to_bits() != b.pval.to_bits() { pval_bits += 1; }
                    if a.pval.is_nan() { nan_before += 1; }
                    if b.pval.is_nan() { nan_after += 1; }
                    if a.pval >= 0.05 { weak_before += 1; }
                    if a.direction == Some(false) { false_before += 1; }
                    if a.pval >= 0.05 && b.pval < 0.05 { to_significant += 1; }
                    if a.pval < 0.05 && b.pval >= 0.05 { to_not += 1; }
                }
            }
            eprintln!("steiger-r-from-beta {label}, against the exact mode, on {}: {altered} of {pairs} pairs altered; {rescued} that stopped give a result, {still} still stop", dir.display());
            eprintln!("    variants with r from beta: {beta_exp} at the exposure, {beta_out} at the outcome; by the p-value's way: {p_exp} and {p_out}; rows without usable beta, se, n: {why:?}");
            eprintln!("    snp_r2.exposure, changed over exact: {}", spread(&mut ratio_exp));
            eprintln!("    snp_r2.outcome, changed over exact: {}", spread(&mut ratio_out));
            eprintln!("    direction changed in {}; steiger_pval: other bits in {pval_bits}, from 0.05 or more to below in {to_significant}, from below to 0.05 or more in {to_not}, missing in {nan_before} before and {nan_after} after; in the exact mode {weak_before} pairs have steiger_pval of 0.05 or more and {false_before} the direction FALSE", flips.len());
            for f in flips.iter().take(40) { eprintln!("    direction: {f}"); }
            eprintln!("    pairs in which a change left a note: {acting:?}");
        }
    }
}

/// `steiger-kept-variants` on the public pairs, pair by pair: alone against the exact mode,
/// and every Steiger change against all without this one. Printed; the numbers are in
/// docs/notes/tsmr.md.
#[test]
fn kept_variants_on_the_public_pairs() {
    let five = Fixes::none().with(STEIGER_OUTCOME_R).with(STEIGER_P_ZERO).with(STEIGER_ALIGNMENT).with(STEIGER_R_FROM_BETA).with(STEIGER_KEPT_VARIANTS);
    for dir in dirs("MR_FAST_MR_KEYS") {
        for (label, base, with) in [("alone against the exact mode", Fixes::none(), only(STEIGER_KEPT_VARIANTS)), ("with the four other Steiger changes against those four", five.without(STEIGER_KEPT_VARIANTS), five)] {
            let (mut pairs, mut with_false, mut altered, mut rows_all, mut rows_out) = (0, 0, 0, 0, 0);
            let (mut stop_to_result, mut stop_to_absent, mut still_stop, mut result_to_absent, mut result_to_stop) = (0, 0, 0, 0, 0);
            let (mut ratio_exp, mut ratio_out): (Vec<f64>, Vec<f64>) = (Vec::new(), Vec::new());
            let (mut to_significant, mut to_not, mut pval_bits, mut nan_before, mut nan_after) = (0, 0, 0, 0, 0);
            let mut flips: Vec<String> = Vec::new();
            let mut kinds: std::collections::BTreeMap<&str, usize> = Default::default();
            for file in pair_files(&dir) {
                let dat = common::read_pairs(&file);
                let ids = mr_tsmr::frame_ops::as_character(dat.get("id.exposure").unwrap()).unwrap();
                let flag = |name: &str| -> Vec<bool> { match dat.get(name) { Some(Value::Lgl(v, _)) => v.iter().map(|x| *x == Some(true)).collect(), _ => vec![false; ids.len()] } };
                let (keep, remove, palindromic, ambiguous) = (flag("mr_keep"), flag("remove"), flag("palindromic"), flag("ambiguous"));
                let incomplete: Vec<bool> = { let c: Vec<Vec<f64>> = ["beta.exposure", "beta.outcome", "se.exposure", "se.outcome"].iter().map(|n| dbl(&dat, n)).collect(); (0..ids.len()).map(|i| c.iter().any(|v| v[i].is_nan())).collect() };
                let mut uniq: Vec<&Option<String>> = Vec::new();
                let mut seen: HashSet<&Option<String>> = HashSet::new();
                for i in &ids { if seen.insert(i) { uniq.push(i); } }
                let mut rows_of: std::collections::HashMap<&Option<String>, Vec<usize>> = Default::default();
                for (i, id) in ids.iter().enumerate() { rows_of.entry(id).or_default().push(i); }
                for u in uniq {
                    let rows = &rows_of[u];
                    pairs += 1;
                    rows_all += rows.len();
                    let out: Vec<usize> = rows.iter().copied().filter(|&i| !keep[i]).collect();
                    if out.is_empty() { continue; }
                    with_false += 1;
                    rows_out += out.len();
                    for &i in &out {
                        let kind = if remove[i] { "alleles do not fit (remove)" } else if ambiguous[i] { "palindromic with frequencies near one half (ambiguous)" } else if palindromic[i] { "palindromic, not ambiguous" } else if incomplete[i] { "a missing effect or standard error" } else { "other" };
                        *kinds.entry(kind).or_default() += 1;
                    }
                    let x = mr_tsmr::frame_ops::take_rows(&dat, rows);
                    let (a, b) = (pair_row(&x, base), pair_row(&x, with));
                    if !b.notes.iter().any(|n| n == "steiger-kept-variants") { continue; }
                    altered += 1;
                    let absent = |r: &PairRow| !r.stopped && r.direction.is_none();
                    match (a.stopped, b.stopped, absent(&b)) {
                        (true, true, _) => { still_stop += 1; continue; }
                        (true, false, true) => { stop_to_absent += 1; continue; }
                        (true, false, false) => { stop_to_result += 1; continue; }
                        (false, true, _) => { result_to_stop += 1; continue; }
                        (false, false, true) => { result_to_absent += 1; continue; }
                        _ => {}
                    }
                    ratio_exp.push(b.r2_exp / a.r2_exp);
                    ratio_out.push(b.r2_out / a.r2_out);
                    if a.direction != b.direction {
                        flips.push(format!("{} {}: before snp_r2 {:.6e} and {:.6e}, {:?}, steiger_pval {:.3e}; after {:.6e} and {:.6e}, {:?}, {:.3e}", file.file_name().unwrap().to_string_lossy(), u.clone().unwrap_or_default(),
                            a.r2_exp, a.r2_out, a.direction, a.pval, b.r2_exp, b.r2_out, b.direction, b.pval));
                    }
                    if a.pval.to_bits() != b.pval.to_bits() { pval_bits += 1; }
                    if a.pval.is_nan() { nan_before += 1; }
                    if b.pval.is_nan() { nan_after += 1; }
                    if a.pval >= 0.05 && b.pval < 0.05 { to_significant += 1; }
                    if a.pval < 0.05 && b.pval >= 0.05 { to_not += 1; }
                }
            }
            eprintln!("steiger-kept-variants {label}, on {}: {pairs} pairs, {with_false} with a row that is not kept ({rows_out} of {rows_all} rows), {altered} altered", dir.display());
            eprintln!("    rows left out: {kinds:?}");
            eprintln!("    stopped before: {stop_to_result} give a result, {stop_to_absent} have no row, {still_stop} still stop; gave a result before: {result_to_absent} have no row, {result_to_stop} stop");
            eprintln!("    snp_r2.exposure, after over before: {}", spread(&mut ratio_exp));
            eprintln!("    snp_r2.outcome, after over before: {}", spread(&mut ratio_out));
            eprintln!("    direction changed in {}; steiger_pval: other bits in {pval_bits}, from 0.05 or more to below in {to_significant}, from below to 0.05 or more in {to_not}, missing in {nan_before} before and {nan_after} after", flips.len());
            for f in flips.iter().take(40) { eprintln!("    direction: {f}"); }
        }
    }
}
