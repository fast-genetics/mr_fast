// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Further cases, in the format of the bundled answer key and made by
//! tests/fixtures/make_fixtures.R with the pinned originals: `ieugwasr::ld_clump` over several
//! ids (one PLINK run per id, ids with a single row, warnings, an error in one id, a missing
//! pval or rsid column), and `ld_clump_local` and `ld_matrix_local` on a panel of 40 variants
//! whose names `read.table` converts ("007", "T", "NA", "1e3", ...). Every call is made on the
//! plain path and on the fast path with one and with four threads.
use fast_base::golden::{self, Case};
use fast_base::{Frame, Outcome, Value};
use mr_plink::{ld_clump_local_run, ld_clump_run, ld_matrix_local_run, Panel, Run};

const RUNS: [Run; 3] = [Run::PLAIN, Run { threads: 1, plain: false }, Run { threads: 4, plain: false }];
use std::path::PathBuf;

fn fixtures() -> PathBuf { PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures")) }
fn cases(prefix: &str) -> Vec<Case> {
    let mut v: Vec<Case> = std::fs::read_dir(fixtures()).unwrap().filter_map(|e| e.ok())
        .filter(|e| e.path().join("calls.tsv").exists())
        .map(|e| Case { name: e.file_name().to_string_lossy().into_owned(), dir: e.path() })
        .filter(|c| c.name.starts_with(prefix)).collect();
    v.sort_by(|a, b| a.name.cmp(&b.name));
    v
}
fn panel(which: &str, run: Run) -> Panel {
    let prefix = if which == "odd" { fixtures().join("odd_panel").join("panel") } else { golden::root().join("clump_panel").join("panel") };
    Panel::open_with(prefix.to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s))
}
/// The table of a case with its names as text, whatever they look like, and the check that
/// its numbers are those the original ran on.
fn frame_with_text_names(case: &Case) -> Frame {
    let mut f = case.frame("in.tsv");
    let t = case.table("in.tsv");
    for (name, v) in f.cols.iter_mut() {
        if name == "rsid" || name == "id" { *v = Value::Str(t.col(name).unwrap().iter().map(|s| Some(s.clone())).collect(), None); }
    }
    let want = std::fs::read_to_string(case.dir.join("expected").join("input.in.tsv.txt")).unwrap();
    let got = Outcome::ok(Value::Frame(Frame { cols: f.cols.iter().filter(|(_, v)| matches!(v, Value::Dbl(..))).cloned().collect(), rownames: None })).lines("input");
    assert_eq!(got, want.lines().map(|s| s.to_string()).collect::<Vec<_>>(), "{}: the numbers of in.tsv", case.name);
    f
}
fn compare(case: &Case, call: &golden::Call, got: Vec<String>, different: &mut Vec<String>) {
    let want = case.expected(&call.name);
    if got != want {
        let first = got.iter().zip(&want).position(|(a, b)| a != b).unwrap_or(got.len().min(want.len()));
        different.push(format!("{}/{}: line {}\n  port     {}\n  original {}", case.name, call.name, first + 1,
            got.get(first).map(|s| s.as_str()).unwrap_or("<no line>"), want.get(first).map(|s| s.as_str()).unwrap_or("<no line>")));
    }
}

#[test]
fn ld_clump_fixtures() { for run in RUNS { ld_clump_fixtures_on(run); } }
fn ld_clump_fixtures_on(run: Run) {
    let big = panel("big", run);
    let (mut n, mut different) = (0, Vec::new());
    for case in cases("ld_clump_") {
        let dat = case.frame("in.tsv");
        for call in case.calls() {
            let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
            let out = ld_clump_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), &big, run);
            compare(&case, &call, out.lines(&call.name), &mut different);
            n += 1;
        }
    }
    for d in &different { eprintln!("DIFFERENT {d}"); }
    assert!(different.is_empty(), "{run:?}: {} of {n} calls differ", different.len());
    assert_eq!(n, 13);
}

#[test]
fn odd_names_fixtures() { for run in RUNS { odd_names_fixtures_on(run); } }
fn odd_names_fixtures_on(run: Run) {
    let odd = panel("odd", run);
    let (mut n, mut different, mut refused) = (0, Vec::new(), Vec::new());
    for case in cases("odd_names_") {
        let dat = frame_with_text_names(&case);
        for call in case.calls() {
            let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
            let out = ld_clump_local_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&odd), run).0;
            n += 1;
            if matches!(&out.value, Err(e) if e.starts_with("mr_fast: not ported")) { refused.push(case.name.clone()); continue; }
            compare(&case, &call, out.lines(&call.name), &mut different);
        }
    }
    for case in cases("odd_matrix_") {
        let table = case.table("in.tsv");
        let variants: Vec<&str> = table.col("variant").unwrap().iter().map(|s| s.as_str()).collect();
        for call in case.calls() {
            let res = ld_matrix_local_run(&variants, call.arg("with_alleles") == Some("TRUE"), Ok(&odd), run);
            let value = res.outcome.value.clone().map(|m| Value::List(vec![("r".into(), m), ("names".into(), Value::str(res.names.clone())), ("same".into(), Value::lgl(vec![true]))]));
            compare(&case, &call, Outcome { warnings: res.outcome.warnings.clone(), value }.lines(&call.name), &mut different);
            n += 1;
        }
    }
    for d in &different { eprintln!("DIFFERENT {d}"); }
    assert!(different.is_empty(), "{run:?}: {} of {n} calls differ", different.len());
    // names that all read as complex numbers are the one case of these that is refused
    assert_eq!(refused, vec!["odd_names_complex".to_string()]);
    assert_eq!(n, 16);
}
