// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! What the tests of the default mode share: the inputs of the bundled answer key and of the
//! differential fixtures as `MvDat`, with the arguments of their calls, and the comparison of
//! two results of one call.
#![allow(dead_code)]
use fast_base::golden::{self, Case};
use fast_base::{Frame, Outcome, Value, NA_REAL};
use mr_mv::{Corrected, MvDat, Switches};
use fast_rstats::linalg::Matrix;
use std::path::Path;

/// One call of one of the four functions.
#[derive(Clone, Debug)]
pub struct MvCall { pub function: String, pub intercept: bool, pub instrument_specific: bool, pub pval_threshold: f64, pub label: String }

impl MvCall {
    pub fn run(&self, d: &MvDat, sw: Switches) -> Corrected {
        match self.function.as_str() {
            "mv_multiple" => mr_mv::mv_multiple_switches(d, self.intercept, self.instrument_specific, self.pval_threshold, sw),
            "mv_residual" => mr_mv::mv_residual_switches(d, self.intercept, self.instrument_specific, self.pval_threshold, sw),
            "mv_ivw" => mr_mv::mv_ivw_switches(d, self.pval_threshold, sw),
            "mv_basic" => mr_mv::mv_basic_switches(d, self.pval_threshold, sw),
            other => panic!("function {other}"),
        }
    }
    /// The entry point of the exact mode.
    pub fn run_exact(&self, d: &MvDat) -> Outcome {
        match self.function.as_str() {
            "mv_multiple" => mr_mv::mv_multiple(d, self.intercept, self.instrument_specific, self.pval_threshold),
            "mv_residual" => mr_mv::mv_residual(d, self.intercept, self.instrument_specific, self.pval_threshold),
            "mv_ivw" => mr_mv::mv_ivw(d, self.pval_threshold),
            "mv_basic" => mr_mv::mv_basic(d, self.pval_threshold),
            other => panic!("function {other}"),
        }
    }
}

/// A list `mvdat` from plain numbers: `beta` holds one vector per exposure.
pub fn mvdat(ids: &[&str], beta: &[Vec<f64>], pval: &[Vec<f64>], outcome_beta: &[f64], outcome_se: &[f64]) -> MvDat {
    let (n, k) = (outcome_beta.len(), ids.len());
    let flat = |m: &[Vec<f64>]| Matrix::new(n, k, m.iter().flatten().copied().collect());
    let mut expname = Frame::new();
    expname.push("id.exposure", Value::str(ids.to_vec()));
    expname.push("exposure", Value::str(ids.iter().map(|s| format!("trait {s}")).collect::<Vec<_>>()));
    let mut outname = Frame::new();
    outname.push("id.outcome", Value::str(vec!["y"]));
    outname.push("outcome", Value::str(vec!["trait y"]));
    MvDat {
        exposure_beta: flat(beta), exposure_pval: flat(pval), exposure_se: Matrix::new(n, k, vec![0.01; n * k]),
        snp: Some((1..=n).map(|i| format!("rs{i}")).collect()), id_exposure: ids.iter().map(|s| s.to_string()).collect(),
        outcome_beta: outcome_beta.to_vec(), outcome_pval: vec![0.5; n], outcome_se: outcome_se.to_vec(), expname, outname,
    }
}

/// The variants `keep` of a list, and the exposures `cols`.
pub fn subset(d: &MvDat, keep: &[usize], cols: &[usize]) -> MvDat {
    let m = |x: &Matrix| Matrix::new(keep.len(), cols.len(), cols.iter().flat_map(|&j| keep.iter().map(move |&r| x.get(r, j))).collect());
    let v = |x: &[f64]| keep.iter().map(|&r| x[r]).collect::<Vec<f64>>();
    let ids: Vec<String> = cols.iter().map(|&j| d.id_exposure[j].clone()).collect();
    let mut expname = Frame::new();
    expname.push("id.exposure", Value::str(ids.clone()));
    expname.push("exposure", Value::str(ids.iter().map(|s| format!("trait {s}")).collect::<Vec<_>>()));
    MvDat {
        exposure_beta: m(&d.exposure_beta), exposure_pval: m(&d.exposure_pval), exposure_se: m(&d.exposure_se),
        snp: d.snp.as_ref().map(|s| keep.iter().map(|&r| s[r].clone()).collect()), id_exposure: ids,
        outcome_beta: v(&d.outcome_beta), outcome_pval: v(&d.outcome_pval), outcome_se: v(&d.outcome_se), expname, outname: d.outname.clone(),
    }
}

/// The column `name` of the table `result`, with the ids of its rows.
pub fn result_column(o: &Outcome, name: &str) -> Vec<(String, f64)> {
    let Ok(Value::List(l)) = &o.value else { panic!("no result: {:?}", o.value) };
    let Value::Frame(f) = &l.iter().find(|(n, _)| n == "result").expect("result").1 else { panic!("result is not a table") };
    let ids = match f.get("id.exposure") { Some(Value::Str(v, _)) => v.iter().map(|s| s.clone().unwrap()).collect::<Vec<_>>(), _ => panic!("id.exposure") };
    let col: Vec<f64> = match f.get(name) {
        Some(Value::Dbl(v, _)) => v.clone(),
        Some(Value::Int(v, _)) => v.iter().map(|x| x.map(|i| i as f64).unwrap_or(NA_REAL)).collect(),
        _ => panic!("{name}"),
    };
    ids.into_iter().zip(col).collect()
}
/// One value of the table `result`.
pub fn result_of(o: &Outcome, id: &str, name: &str) -> f64 {
    result_column(o, name).into_iter().find(|(i, _)| i == id).unwrap_or_else(|| panic!("no row {id}")).1
}
/// The matrix `marginal_outcome`, column by column.
pub fn marginal(o: &Outcome) -> Vec<f64> {
    let Ok(Value::List(l)) = &o.value else { panic!("no result: {:?}", o.value) };
    match &l.iter().find(|(n, _)| n == "marginal_outcome").expect("marginal_outcome").1 { Value::Dbl(v, _) => v.clone(), _ => panic!("marginal_outcome") }
}

// ---- the inputs of the bundled answer key ----

fn strings(f: &Frame, name: &str) -> Vec<String> {
    match f.get(name) { Some(Value::Str(v, _)) => v.iter().map(|s| s.clone().expect(name)).collect(), _ => panic!("{name}: not text") }
}
fn doubles(f: &Frame, name: &str) -> Vec<f64> {
    match f.get(name) { Some(Value::Dbl(v, _)) => v.clone(), _ => panic!("{name}: not numbers") }
}
/// `mvdat` of a case `mv_*`, as validation/golden/make_golden.R builds it.
fn key_mvdat(case: &Case) -> MvDat {
    let (e, o) = (case.frame("exposures.tsv"), case.frame("outcome.tsv"));
    let (eid, ename) = (strings(&e, "id.exposure"), strings(&e, "exposure"));
    let (mut ids, mut names): (Vec<String>, Vec<String>) = (Vec::new(), Vec::new());
    for (id, name) in eid.iter().zip(&ename) { if !ids.contains(id) { ids.push(id.clone()); names.push(name.clone()); } }
    let snp = strings(&o, "SNP");
    let wide = |col: &str| {
        let v = doubles(&e, col);
        let mut data = Vec::new();
        for id in &ids { data.extend((0..v.len()).filter(|&r| &eid[r] == id).map(|r| v[r])); }
        Matrix::new(snp.len(), ids.len(), data)
    };
    let mut expname = Frame::new();
    expname.push("id.exposure", Value::str(ids.clone()));
    expname.push("exposure", Value::str(names));
    let mut outname = Frame::new();
    outname.push("id.outcome", Value::str(vec![strings(&o, "id.outcome")[0].clone()]));
    outname.push("outcome", Value::str(vec![strings(&o, "outcome")[0].clone()]));
    MvDat {
        exposure_beta: wide("beta.exposure"), exposure_pval: wide("pval.exposure"), exposure_se: wide("se.exposure"),
        snp: Some(snp), id_exposure: ids,
        outcome_beta: doubles(&o, "beta.outcome"), outcome_pval: doubles(&o, "pval.outcome"), outcome_se: doubles(&o, "se.outcome"),
        expname, outname,
    }
}

/// Every call of the four functions in the bundled key: the cases `mv_*`, and of the cases
/// `mvh_*` the calls that run a function on what `mv_harmonise_data` returns (those whose
/// harmonisation stops are left out: no function runs). The second value is the lines the
/// original gave, without the warnings of `mv_harmonise_data`.
pub fn bundled() -> Vec<(MvDat, MvCall, Vec<String>)> {
    let mut out = Vec::new();
    let flag = |call: &golden::Call, name: &str| call.arg(name).map(|v| v == "TRUE").unwrap_or(false);
    let of = |case: &Case, call: &golden::Call| MvCall {
        function: call.function.clone(), intercept: flag(call, "intercept"), instrument_specific: flag(call, "instrument_specific"),
        pval_threshold: call.arg("pval_threshold").expect("pval_threshold").parse().expect("pval_threshold"), label: format!("{} {}", case.name, call.name),
    };
    for case in golden::cases("mv_") {
        let d = key_mvdat(&case);
        for call in case.calls() { out.push((d.clone(), of(&case, &call), case.expected(&call.name))); }
    }
    for case in golden::cases("mvh_") {
        let (e, o) = (case.frame("exposures.tsv"), case.frame("outcome.tsv"));
        for call in case.calls() {
            if call.function == "mv_harmonise_data" { continue; }
            let strictness: i32 = call.arg("harmonise_strictness").expect("harmonise_strictness").parse().expect("harmonise_strictness");
            let (warnings, d) = mr_mv::mv_harmonise_data(&e, &o, strictness);
            let Ok(d) = d else { continue };
            let expected = case.expected(&call.name);
            out.push((d, of(&case, &call), expected[warnings.len()..].to_vec()));
        }
    }
    out
}

// ---- the inputs of the differential fixtures (tests/fixtures/make_differential.R) ----

/// A double as `sprintf("%a")` wrote it.
pub fn unhex(s: &str) -> f64 {
    match s { "NA" => return NA_REAL, "NaN" => return f64::NAN, "Inf" => return f64::INFINITY, "-Inf" => return f64::NEG_INFINITY, _ => {} }
    let (neg, rest) = match s.strip_prefix('-') { Some(r) => (true, r), None => (false, s) };
    let rest = rest.strip_prefix("0x").unwrap_or_else(|| panic!("not a hexadecimal number: {s}"));
    let (mant, exp) = rest.split_once('p').expect("exponent");
    let (int, frac) = mant.split_once('.').unwrap_or((mant, ""));
    let m = u64::from_str_radix(&format!("{int}{frac}"), 16).expect("mantissa");
    let e: i32 = exp.parse::<i32>().expect("exponent") - 4 * frac.len() as i32;
    let pow2 = |e: i32| f64::from_bits(((e + 1023) as u64) << 52);
    let (e1, e2) = (e / 2, e - e / 2);
    let v = m as f64 * pow2(e1) * pow2(e2);
    if neg { -v } else { v }
}
fn column(fields: &[&str]) -> Value {
    let v = &fields[1..];
    match fields[0] {
        "chr" => Value::Str(v.iter().map(|s| if *s == "<NA>" { None } else { Some(s.to_string()) }).collect(), None),
        "int" => Value::Int(v.iter().map(|s| s.parse().ok()).collect(), None),
        "lgl" => Value::Lgl(v.iter().map(|s| if *s == "NA" { None } else { Some(*s == "TRUE") }).collect(), None),
        "dbl" => Value::dbl(v.iter().map(|s| unhex(s)).collect()),
        other => panic!("type {other}"),
    }
}
/// Every call of a differential file, with the lines the original gave.
pub fn differential(path: &Path) -> Vec<(MvDat, MvCall, Vec<String>)> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let lines: Vec<&str> = text.lines().collect();
    let numbers = |line: &str, tag: &str| -> Vec<f64> { line.strip_prefix(tag).unwrap_or_else(|| panic!("expected {tag}")).split(' ').filter(|s| !s.is_empty()).map(unhex).collect() };
    let typed = |line: &str, tag: &str| -> Value { let f: Vec<&str> = line.split('\t').collect(); assert_eq!(f[0], tag); column(&f[1..]) };
    let file = path.file_name().unwrap().to_string_lossy().to_string();
    let mut out = Vec::new();
    let (mut at, mut dat, mut case) = (0, None, String::new());
    while at < lines.len() {
        let line = lines[at];
        if let Some(name) = line.strip_prefix("CASE ") {
            case = name.to_string();
            let dim: Vec<usize> = lines[at + 1].strip_prefix("DIM ").expect("DIM").split(' ').map(|s| s.parse().unwrap()).collect();
            let (n, k) = (dim[0], dim[1]);
            let snp = if lines[at + 2] == "NOSNP" { None } else { Some(lines[at + 2].split('\t').skip(1).map(|s| s.to_string()).collect::<Vec<_>>()) };
            let ids: Vec<String> = lines[at + 3].split('\t').skip(1).map(|s| s.to_string()).collect();
            let mut expname = Frame::new();
            expname.push("id.exposure", typed(lines[at + 4], "EXPNAME_ID"));
            expname.push("exposure", typed(lines[at + 5], "EXPNAME_NAME"));
            let mut outname = Frame::new();
            outname.push("id.outcome", typed(lines[at + 6], "OUTNAME_ID"));
            outname.push("outcome", typed(lines[at + 7], "OUTNAME_NAME"));
            dat = Some(MvDat {
                exposure_beta: Matrix::new(n, k, numbers(lines[at + 8], "BETA")), exposure_pval: Matrix::new(n, k, numbers(lines[at + 9], "PVAL")),
                exposure_se: Matrix::new(n, k, numbers(lines[at + 10], "SE")), snp, id_exposure: ids,
                outcome_beta: numbers(lines[at + 11], "OBETA"), outcome_pval: numbers(lines[at + 12], "OPVAL"), outcome_se: numbers(lines[at + 13], "OSE"),
                expname, outname,
            });
            at += 14;
        } else if let Some(rest) = line.strip_prefix("CALL ") {
            let f: Vec<&str> = rest.split(' ').collect();
            let count = f[4].parse::<usize>().unwrap();
            let call = MvCall { function: f[0].to_string(), intercept: f[1] == "TRUE", instrument_specific: f[2] == "TRUE", pval_threshold: unhex(f[3]), label: format!("{file} case {case} {rest}") };
            out.push((dat.clone().expect("a case before its calls"), call, lines[at + 1..at + 1 + count].iter().map(|s| s.to_string()).collect()));
            at += 1 + count;
        } else { panic!("{}: line {}: unexpected", path.display(), at + 1); }
    }
    out
}

// ---- two results of one call ----

/// How the result of a call with changes differs from the exact mode's.
#[derive(Default, Debug, Clone, PartialEq)]
pub struct Tally {
    pub calls: usize,
    /// Calls whose output differs in any line.
    pub changed: usize,
    /// The original stops, the default mode returns a result.
    pub error_gone: usize,
    /// The original stops, the default mode stops with another message.
    pub other_error: usize,
    /// The original returns a result without an error, and the default mode another one.
    pub other_result: usize,
    /// Of those: the original reported the estimate of another exposure (`mv-aliased`).
    pub wrong_exposure: usize,
    /// The original returns a result, the default mode stops (must stay 0).
    pub new_error: usize,
    /// Numbers of `result` and `marginal_outcome` that are a number on one side only.
    pub na_against_number: usize,
    /// The largest relative difference of two numbers at the same place.
    pub max_relative: f64,
    /// Calls with a message whose output is the same (must stay 0), and calls that changed
    /// without a message (must stay 0).
    pub message_without_change: usize,
    pub change_without_message: usize,
}

fn numbers(v: &Value, out: &mut Vec<f64>) {
    match v {
        Value::Dbl(x, _) => out.extend(x),
        Value::List(l) => for (name, x) in l { if name != "plots" { numbers(x, out); } },
        Value::Frame(f) => for (_, x) in &f.cols { numbers(x, out); },
        _ => {}
    }
}

impl Tally {
    pub fn add(&mut self, exact: &Outcome, fixed: &Corrected) {
        self.calls += 1;
        let same = exact.lines("r") == fixed.outcome.lines("r");
        if same { if !fixed.changes.is_empty() { self.message_without_change += 1; } return; }
        self.changed += 1;
        if fixed.changes.is_empty() { self.change_without_message += 1; }
        match (&exact.value, &fixed.outcome.value) {
            (Err(_), Ok(_)) => self.error_gone += 1,
            (Err(_), Err(_)) => self.other_error += 1,
            (Ok(_), Err(_)) => self.new_error += 1,
            (Ok(a), Ok(b)) => {
                self.other_result += 1;
                if fixed.changes.iter().any(|m| m.contains("in its place")) { self.wrong_exposure += 1; }
                let (mut x, mut y) = (Vec::new(), Vec::new());
                numbers(a, &mut x); numbers(b, &mut y);
                assert_eq!(x.len(), y.len(), "the two results differ in shape");
                for (p, q) in x.iter().zip(&y) {
                    if p.is_nan() != q.is_nan() { self.na_against_number += 1; }
                    else if !p.is_nan() && p != q { self.max_relative = self.max_relative.max(((p - q) / p.abs().max(q.abs())).abs()); }
                }
            }
        }
    }
}
