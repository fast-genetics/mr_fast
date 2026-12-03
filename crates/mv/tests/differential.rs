// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The multivariable functions against TwoSampleMR on random inputs: the bundled fixture
//! `tests/fixtures/differential.txt`, and the files named in MR_FAST_MV_DIFFERENTIAL (separated
//! by `:`), all made by `tests/fixtures/make_differential.R`. Every line of what the original
//! returned is compared as text, which holds every bit of every number.
use fast_base::{Frame, Value, NA_REAL};
use mr_mv::{mv_basic, mv_ivw, mv_multiple, mv_residual, MvDat};
use fast_rstats::linalg::Matrix;
use std::path::Path;

/// A double as `sprintf("%a")` wrote it.
fn unhex(s: &str) -> f64 {
    match s { "NA" => return NA_REAL, "NaN" => return f64::NAN, "Inf" => return f64::INFINITY, "-Inf" => return f64::NEG_INFINITY, _ => {} }
    let (neg, rest) = match s.strip_prefix('-') { Some(r) => (true, r), None => (false, s) };
    let rest = rest.strip_prefix("0x").unwrap_or_else(|| panic!("not a hexadecimal number: {s}"));
    let (mant, exp) = rest.split_once('p').expect("exponent");
    let (int, frac) = mant.split_once('.').unwrap_or((mant, ""));
    let m = u64::from_str_radix(&format!("{int}{frac}"), 16).expect("mantissa");
    let e: i32 = exp.parse::<i32>().expect("exponent") - 4 * frac.len() as i32;
    // m * 2^e in two exact steps (2^e itself can be below the smallest double)
    let pow2 = |e: i32| f64::from_bits(((e + 1023) as u64) << 52);
    let (e1, e2) = (e / 2, e - e / 2);
    let v = m as f64 * pow2(e1) * pow2(e2);
    if neg { -v } else { v }
}
fn column(fields: &[&str]) -> Value {
    let v = &fields[1..];
    let na = |s: &&str| **s == *"NA";
    match fields[0] {
        "chr" => Value::Str(v.iter().map(|s| if *s == "<NA>" { None } else { Some(s.to_string()) }).collect(), None),
        "int" => Value::Int(v.iter().map(|s| s.parse().ok()).collect(), None),
        "lgl" => Value::Lgl(v.iter().map(|s| if na(s) { None } else { Some(*s == "TRUE") }).collect(), None),
        "dbl" => Value::dbl(v.iter().map(|s| unhex(s)).collect()),
        other => panic!("type {other}"),
    }
}

fn run_file(path: &Path) -> (usize, usize, usize, Vec<String>) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let lines: Vec<&str> = text.lines().collect();
    let numbers = |line: &str, tag: &str| -> Vec<f64> {
        let rest = line.strip_prefix(tag).unwrap_or_else(|| panic!("expected {tag}"));
        rest.split(' ').filter(|s| !s.is_empty()).map(unhex).collect()
    };
    let typed = |line: &str, tag: &str| -> Value {
        let f: Vec<&str> = line.split('\t').collect();
        assert_eq!(f[0], tag);
        column(&f[1..])
    };
    let (mut cases, mut identical, mut calls, mut different) = (0, 0, 0, Vec::new());
    let mut at = 0;
    let mut dat: Option<MvDat> = None;
    let mut case = String::new();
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
            cases += 1;
            at += 14;
        } else if let Some(rest) = line.strip_prefix("CALL ") {
            let f: Vec<&str> = rest.split(' ').collect();
            let (ic, is, pt, count) = (f[1] == "TRUE", f[2] == "TRUE", unhex(f[3]), f[4].parse::<usize>().unwrap());
            let want = &lines[at + 1..at + 1 + count];
            let d = dat.as_ref().expect("a case before its calls");
            let got = match f[0] {
                "mv_multiple" => mv_multiple(d, ic, is, pt),
                "mv_residual" => mv_residual(d, ic, is, pt),
                "mv_ivw" => mv_ivw(d, pt),
                "mv_basic" => mv_basic(d, pt),
                other => panic!("function {other}"),
            }.lines("r");
            calls += 1;
            if got.iter().map(|s| s.as_str()).eq(want.iter().copied()) { identical += 1; } else {
                let i = (0..got.len().max(want.len())).find(|&i| got.get(i).map(|s| s.as_str()) != want.get(i).copied()).unwrap();
                let cut = |s: Option<&str>| s.map(|s| s.chars().take(200).collect::<String>()).unwrap_or_else(|| "<no line>".into());
                let field = match (got.get(i), want.get(i)) {
                    (Some(g), Some(w)) => g.split(' ').zip(w.split(' ')).position(|(a, b)| a != b).map(|p| format!(" field {p}: {} (original {})", g.split(' ').nth(p).unwrap(), w.split(' ').nth(p).unwrap())).unwrap_or_default(),
                    _ => String::new(),
                };
                different.push(format!("case {case} {rest}: {} lines, expected {}; line {}{field}\n      port     {}\n      original {}", got.len(), want.len(), i + 1, cut(got.get(i).map(|s| s.as_str())), cut(want.get(i).copied())));
            }
            at += 1 + count;
        } else { panic!("{}: line {}: unexpected: {}", path.display(), at + 1, line.chars().take(80).collect::<String>()); }
    }
    (cases, calls, identical, different)
}

#[test]
fn unhex_reads_all_bits() {
    for (s, v) in [("0x1.8p+1", 3.0), ("0x1p+0", 1.0), ("0x0p+0", 0.0), ("0x1.999999999999ap-4", 0.1), ("-0x1.999999999999ap-4", -0.1),
                   ("0x0.0000000000001p-1022", 5e-324), ("0x1.fffffffffffffp+1023", f64::MAX), ("0x1p-1022", f64::MIN_POSITIVE)] {
        assert_eq!(unhex(s).to_bits(), v.to_bits(), "{s}");
        assert_eq!(fast_base::hex(unhex(s)), s.trim_start_matches('+'));
    }
    assert!(unhex("-0x0p+0").is_sign_negative());
}

#[test]
fn against_the_original_on_random_inputs() {
    let bundled = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/differential.txt").to_string();
    let mut files = vec![bundled];
    if let Ok(more) = std::env::var("MR_FAST_MV_DIFFERENTIAL") { files.extend(more.split(':').filter(|s| !s.is_empty()).map(|s| s.to_string())); }
    let mut failed = 0;
    let (mut all_cases, mut all_calls) = (0, 0);
    for f in &files {
        let (cases, calls, identical, different) = run_file(Path::new(f));
        eprintln!("differential {}: {cases} inputs, {calls} calls: {identical} identical, {} different", Path::new(f).file_name().unwrap().to_string_lossy(), different.len());
        for d in different.iter().take(if std::env::var("MR_FAST_MV_ALL").is_ok() { usize::MAX } else { 15 }) { eprintln!("  DIFFERENT {d}"); }
        failed += different.len();
        all_cases += cases; all_calls += calls;
    }
    eprintln!("differential, all files: {all_cases} inputs, {all_calls} calls, {failed} different");
    assert_eq!(failed, 0);
}
