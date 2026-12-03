// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mv_harmonise_data` against TwoSampleMR on random exposure and outcome tables: the bundled
//! fixture `tests/fixtures/differential_harmonise.txt`, and the files named in
//! MR_FAST_MVH_DIFFERENTIAL (separated by `:`), all made by
//! `tests/fixtures/make_differential_harmonise.R`. Every line of what the original returned is
//! compared as text, which holds every bit of every number.
use fast_base::{Frame, Outcome, Value, NA_REAL};
use mr_mv::{mv_harmonise_data, mvdat_value};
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
/// One column of a table of the fixture: its name, its type, its values.
fn column(line: &str) -> (String, Value) {
    let f: Vec<&str> = line.split('\t').collect();
    let v = &f[2..];
    let na = |s: &&str| **s == *"NA";
    (f[0].to_string(), match f[1] {
        "chr" => Value::Str(v.iter().map(|s| if *s == "<NA>" { None } else { Some(s.to_string()) }).collect(), None),
        "int" => Value::Int(v.iter().map(|s| s.parse().ok()).collect(), None),
        "lgl" => Value::Lgl(v.iter().map(|s| if na(s) { None } else { Some(*s == "TRUE") }).collect(), None),
        "dbl" => Value::dbl(v.iter().map(|s| unhex(s)).collect()),
        other => panic!("type {other}"),
    })
}
/// A table: the line `<tag> <columns> <rows> <0 or 1: character row names>`, the columns, the
/// row names. Returns the table and the number of lines read.
fn table(lines: &[&str], tag: &str) -> (Frame, usize) {
    let head: Vec<&str> = lines[0].split(' ').collect();
    assert_eq!(head[0], tag, "expected a table {tag}");
    let (ncol, nrow, named): (usize, usize, bool) = (head[1].parse().unwrap(), head[2].parse().unwrap(), head[3] == "1");
    let cols: Vec<(String, Value)> = lines[1..1 + ncol].iter().map(|l| column(l)).collect();
    for (name, v) in &cols { assert_eq!(v.len(), nrow, "column {name}"); }
    let rownames = if named { Some(lines[1 + ncol].split('\t').skip(1).map(|s| s.to_string()).collect()) } else { None };
    (Frame { cols, rownames }, 1 + ncol + named as usize)
}

fn run_file(path: &Path) -> (usize, usize, usize, Vec<String>) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let lines: Vec<&str> = text.lines().collect();
    let (mut cases, mut identical, mut calls, mut different) = (0, 0, 0, Vec::new());
    let mut at = 0;
    let mut tables: Option<(Frame, Frame)> = None;
    let mut case = String::new();
    while at < lines.len() {
        let line = lines[at];
        if let Some(name) = line.strip_prefix("CASE ") {
            case = name.to_string();
            let (e, used_e) = table(&lines[at + 1..], "E");
            let (o, used_o) = table(&lines[at + 1 + used_e..], "O");
            tables = Some((e, o));
            cases += 1;
            at += 1 + used_e + used_o;
        } else if let Some(rest) = line.strip_prefix("CALL ") {
            let f: Vec<&str> = rest.split(' ').collect();
            let (strictness, count) = (f[0].parse::<i32>().unwrap(), f[1].parse::<usize>().unwrap());
            let want = &lines[at + 1..at + 1 + count];
            let (e, o) = tables.as_ref().expect("a case before its calls");
            let (warnings, mvdat) = mv_harmonise_data(e, o, strictness);
            let got = Outcome { warnings, value: mvdat.map(|d| mvdat_value(&d)) }.lines("r");
            calls += 1;
            if got.iter().map(|s| s.as_str()).eq(want.iter().copied()) { identical += 1; } else {
                let i = (0..got.len().max(want.len())).find(|&i| got.get(i).map(|s| s.as_str()) != want.get(i).copied()).unwrap();
                let cut = |s: Option<&str>| s.map(|s| s.chars().take(200).collect::<String>()).unwrap_or_else(|| "<no line>".into());
                let field = match (got.get(i), want.get(i)) {
                    (Some(g), Some(w)) => g.split(' ').zip(w.split(' ')).position(|(a, b)| a != b).map(|p| format!(" field {p}: {} (original {})", g.split(' ').nth(p).unwrap(), w.split(' ').nth(p).unwrap())).unwrap_or_default(),
                    _ => String::new(),
                };
                different.push(format!("case {case} strictness {strictness}: {} lines, expected {}; line {}{field}\n      port     {}\n      original {}", got.len(), want.len(), i + 1, cut(got.get(i).map(|s| s.as_str())), cut(want.get(i).copied())));
            }
            at += 1 + count;
        } else { panic!("{}: line {}: unexpected: {}", path.display(), at + 1, line.chars().take(80).collect::<String>()); }
    }
    (cases, calls, identical, different)
}

#[test]
fn against_the_original_on_random_inputs() {
    let bundled = concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/differential_harmonise.txt").to_string();
    let mut files = vec![bundled];
    if let Ok(more) = std::env::var("MR_FAST_MVH_DIFFERENTIAL") { files.extend(more.split(':').filter(|s| !s.is_empty()).map(|s| s.to_string())); }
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
