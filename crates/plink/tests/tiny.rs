// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The change `clump-tiny-p` of the default mode (`mr_plink::tiny`): the order of p-values
//! below the smallest normal double among the candidates of a clumping. What it gives is
//! compared with the exact mode on a table in which those p-values are replaced by normal
//! doubles in the order meant, and, when their files are there, with the original PLINK run
//! on the public traits with such replacements.
use fast_base::golden;
use fast_base::{Frame, Outcome, Value};
use mr_fixes::{Fixes, CLUMP_TINY_P};
use mr_plink::{ld_clump_fixes, ld_clump_fixes_texts, ld_clump_local_fixes, ld_clump_local_fixes_texts, ld_clump_local_run, ld_clump_run, Panel, Run};
use std::collections::HashSet;
use std::path::{Path, PathBuf};

const RUNS: [Run; 3] = [Run::PLAIN, Run { threads: 1, plain: false }, Run { threads: 4, plain: false }];
fn only() -> Fixes { Fixes::none().with(CLUMP_TINY_P) }
fn big(run: Run) -> Panel {
    Panel::open_with(golden::root().join("clump_panel").join("panel").to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s))
}
fn bim_names() -> Vec<String> {
    std::fs::read_to_string(golden::root().join("clump_panel").join("panel.bim")).unwrap().lines().map(|l| l.split_whitespace().nth(1).unwrap().to_string()).collect()
}
fn rsids(o: &Outcome) -> Vec<String> {
    match &o.value { Ok(Value::Frame(f)) => match f.get("rsid") { Some(Value::Str(s, _)) => s.iter().map(|x| x.clone().unwrap()).collect(), _ => panic!("rsid") }, other => panic!("{other:?}") }
}

/// A row of a synthetic table: the place of its variant in the panel, its p-value as it is
/// written (None: no text; the double is then `double`), effect and standard error, and the
/// p-value that stands for it in the reference: a normal double. The reference values are
/// written by hand in the order the change is to give (rank times 1e-300, the same value for
/// rows that are to stay tied), below every other p-value of the table.
struct Row { at: usize, text: Option<&'static str>, double: Option<f64>, beta: f64, se: f64, reference: f64 }
fn row(at: usize, text: &'static str, reference: f64) -> Row { Row { at, text: Some(text), double: None, beta: f64::NAN, se: f64::NAN, reference } }
fn zero(at: usize, text: Option<&'static str>, beta: f64, se: f64, reference: f64) -> Row { Row { at, text, double: Some(0.0), beta, se, reference } }
fn bare(at: usize, double: f64, reference: f64) -> Row { Row { at, text: None, double: Some(double), beta: f64::NAN, se: f64::NAN, reference } }

/// The table, the texts, and the reference table (the same, with the reference p-values).
fn tables(names: &[String], rows: &[Row], id: &str) -> (Frame, Vec<Option<String>>, Frame) {
    let p: Vec<f64> = rows.iter().map(|r| r.double.unwrap_or_else(|| r.text.unwrap().parse().unwrap())).collect();
    let make = |p: Vec<f64>| {
        let mut d = Frame::new();
        d.push("rsid", Value::str(rows.iter().map(|r| names[r.at].clone()).collect::<Vec<_>>()));
        d.push("pval", Value::dbl(p));
        d.push("id", Value::str(vec![id; rows.len()]));
        d.push("beta", Value::dbl(rows.iter().map(|r| r.beta).collect()));
        d.push("se", Value::dbl(rows.iter().map(|r| r.se).collect()));
        d
    };
    // only p-values below the smallest normal double are replaced
    let reference: Vec<f64> = rows.iter().zip(&p).map(|(r, &p)| if p < f64::MIN_POSITIVE { r.reference } else { assert_eq!(r.reference, p); p }).collect();
    assert!(rows.iter().zip(&p).all(|(r, &p)| p >= f64::MIN_POSITIVE || r.reference < 1e-290));
    (make(p), rows.iter().map(|r| r.text.map(|t| t.to_string())).collect(), make(reference))
}

/// One table through `ld_clump_local` and `ld_clump` with the change alone, on the three
/// paths, against the exact mode on the reference table: the same rows, PLINK's index
/// variants in the same order of its file, and a warning of tied p-values in the one exactly
/// when in the other. Without the change, and through the entry points without texts when
/// there are none, the exact mode. Returns (the rows differ from the exact mode on the table
/// itself, the messages, PLINK's index variants or their order in its file differ from the
/// exact mode's).
fn against_reference(what: &str, names: &[String], rows: &[Row], r2: f64, clump_p: f64, with_texts: bool) -> (bool, Vec<String>, bool) {
    let (dat, texts, reference) = tables(names, rows, "x");
    let texts = if with_texts { Some(&texts[..]) } else { None };
    let mut seen = Vec::new();
    for run in RUNS {
        let panel = big(run);
        // ld_clump_local
        let (want, want_plink) = ld_clump_local_run(&reference, 10000.0, r2, clump_p, Ok(&panel), run);
        let (exact, exact_plink) = ld_clump_local_run(&dat, 10000.0, r2, clump_p, Ok(&panel), run);
        let (none, none_plink, no_notes) = ld_clump_local_fixes_texts(&dat, 10000.0, r2, clump_p, Ok(&panel), run, Fixes::none(), texts);
        assert!(rsids(&none) == rsids(&exact) && none_plink == exact_plink && no_notes.is_empty(), "{what} {run:?}: without the change");
        let (got, plink, notes) = ld_clump_local_fixes_texts(&dat, 10000.0, r2, clump_p, Ok(&panel), run, only(), texts);
        assert_eq!(rsids(&got), rsids(&want), "{what} {run:?}: the rows");
        assert_eq!(plink.as_ref().unwrap().kept, want_plink.as_ref().unwrap().kept, "{what} {run:?}: the order of PLINK's index variants");
        assert!(got.warnings.is_empty() && want.warnings.is_empty());
        // PLINK's log too (it counts the clumps)
        assert_eq!(plink.as_ref().unwrap().log, want_plink.as_ref().unwrap().log, "{what} {run:?}: PLINK's log");
        let differs = rsids(&got) != rsids(&exact);
        assert_eq!(!notes.is_empty(), differs, "{what} {run:?}: a message exactly when the rows differ: {notes:?}");
        if !with_texts {
            let (a, b, c) = ld_clump_local_fixes(&dat, 10000.0, r2, clump_p, Ok(&panel), run, only());
            assert!(rsids(&a) == rsids(&got) && b == plink && c == notes, "{what} {run:?}: the entry point without texts");
        }
        // ld_clump (one id)
        let want2 = ld_clump_run(&reference, 10000.0, r2, clump_p, &panel, run);
        let exact2 = ld_clump_run(&dat, 10000.0, r2, clump_p, &panel, run);
        let (none2, no_notes2) = ld_clump_fixes_texts(&dat, 10000.0, r2, clump_p, &panel, run, Fixes::none(), texts);
        assert!(rsids(&none2) == rsids(&exact2) && none2.warnings == exact2.warnings && no_notes2.is_empty());
        let (got2, notes2) = ld_clump_fixes_texts(&dat, 10000.0, r2, clump_p, &panel, run, only(), texts);
        assert_eq!(rsids(&got2), rsids(&want2), "{what} {run:?}: ld_clump, the rows");
        assert_eq!(rsids(&got2), rsids(&got));
        // a tie that is left is still warned of (in the original's words, which count the
        // rows that the double ties); a tie that the change resolved is not
        assert_eq!(got2.warnings.len(), want2.warnings.len(), "{what} {run:?}: ld_clump, the warning: {:?} against {:?}", got2.warnings, want2.warnings);
        if got2.warnings.len() == 1 { assert_eq!(got2.warnings, exact2.warnings); }
        let output_differs = rsids(&got2) != rsids(&exact2) || got2.warnings != exact2.warnings;
        assert_eq!(!notes2.is_empty(), output_differs, "{what} {run:?}: ld_clump, a message exactly when the output differs: {notes2:?}");
        assert!(notes2.iter().all(|n| n.starts_with("mr_fast: clump-tiny-p: id x: ")), "{notes2:?}");
        if !with_texts {
            let (a, b) = ld_clump_fixes(&dat, 10000.0, r2, clump_p, &panel, run, only());
            assert!(rsids(&a) == rsids(&got2) && a.warnings == got2.warnings && b == notes2);
        }
        let order_differs = plink.as_ref().unwrap().kept != exact_plink.as_ref().unwrap().kept;
        seen.push((rsids(&got), plink.unwrap().kept, notes.clone(), notes2, differs, order_differs));
    }
    assert!(seen.iter().all(|s| *s == seen[0]), "{what}: the three paths");
    let s = seen.swap_remove(0);
    (s.4, s.2, s.5)
}

/// With r2 0.999 nearly every variant is its own index variant, so the order of PLINK's file
/// is the order in which the candidates were taken; with r2 0.001 neighbours fall into one
/// clump and the first candidate alone is kept. Both are run for every case.
fn both_r2(what: &str, names: &[String], rows: &[Row], with_texts: bool) -> Vec<(bool, Vec<String>, bool)> {
    [0.999, 0.2, 0.001].iter().map(|&r2| against_reference(&format!("{what}, r2 {r2}"), names, rows, r2, 1.0, with_texts)).collect()
}

#[test]
fn p_values_as_written() {
    let names = bim_names();
    // 1. written values that a double does not hold, and two it holds as subnormal numbers:
    // by the value as written, whatever the places in the panel (100 .. 107 here)
    let rows = [
        row(100, "3E-400", 2e-300), row(101, "1E-500", 1e-300), row(102, "2.3E-328", 4e-300), row(103, "2.2E-328", 3e-300),
        row(104, "1e-310", 6e-300), row(105, "4.8E-323", 5e-300), row(106, "1e-20", 1e-20), row(107, "1e-10", 1e-10),
    ];
    let r = both_r2("as written", &names, &rows, true);
    // with r2 0.001 one variant is kept: the first of the panel in the exact mode, the smallest written here
    assert!(r[2].0);
    assert_eq!(r[2].1, vec!["mr_fast: clump-tiny-p: 6 p-values below the smallest double were put in order (6 as written, 0 by effect over standard error, 0 left as the original ties them); 1 index variants are others than the original's".to_string()]);
    // the example of docs/notes/low.md: three variants in one clump
    let panel = big(Run::PLAIN);
    let example = |rows: &[Row]| {
        let (dat, texts, _) = tables(&names, rows, "x");
        let exact = ld_clump_local_run(&dat, 10000.0, 0.001, 1.0, Ok(&panel), Run::PLAIN).0;
        let (got, _, notes) = ld_clump_local_fixes_texts(&dat, 10000.0, 0.001, 1.0, Ok(&panel), Run::PLAIN, only(), Some(&texts));
        assert_eq!(notes.len(), 1);
        (rsids(&exact), rsids(&got))
    };
    assert_eq!(example(&[row(100, "3E-400", 2e-300), row(101, "1E-500", 1e-300), row(102, "2.2E-328", 3e-300)]), (vec![names[100].clone()], vec![names[101].clone()]));
    assert_eq!(example(&[zero(100, Some("0"), 0.10, 0.01, 3e-300), zero(101, Some("0"), 0.30, 0.01, 1e-300), zero(102, Some("0"), 0.20, 0.01, 2e-300)]), (vec![names[100].clone()], vec![names[101].clone()]));
    // the same without the texts: the four zeros stay tied, the two subnormal doubles keep
    // their order, and the clumping is the original's
    let rows = [
        bare(100, 0.0, 1e-300), bare(101, 0.0, 1e-300), bare(102, 0.0, 1e-300), bare(103, 0.0, 1e-300),
        bare(104, 1e-310, 3e-300), bare(105, 4.8e-323, 2e-300), bare(106, 1e-20, 1e-20), bare(107, 1e-10, 1e-10),
    ];
    assert!(both_r2("without texts", &names, &rows, false).iter().all(|x| !x.0 && !x.2 && x.1.is_empty()));
    // equal texts stay tied (place in the panel), and a text is told from its neighbour in
    // the last digit, at any exponent
    let rows = [
        row(110, "1.60E-346", 2e-300), row(111, "16e-347", 2e-300), row(112, "1.59E-346", 1e-300), row(113, "0.2E-399", 0.5e-300),
        row(114, "1E-400", 0.25e-300), row(115, "1E-999999999", 0.125e-300), row(116, "1e-30", 1e-30),
    ];
    assert!(both_r2("equal texts", &names, &rows, true)[2].0);
    // two texts that are one subnormal double (10 * 2^-1074): "4.8E-323" is the smaller
    assert_eq!("4.8E-323".parse::<f64>().unwrap().to_bits(), "5.0E-323".parse::<f64>().unwrap().to_bits());
    let rows = [row(120, "5.0E-323", 2e-300), row(121, "4.8E-323", 1e-300), row(122, "1e-30", 1e-30)];
    assert!(both_r2("one double", &names, &rows, true)[0].2);
    // a text that does not say what the double says is left aside: the double decides
    let (dat, _, _) = tables(&names, &[bare(130, 0.0, 1e-300), bare(131, 0.0, 1e-300), bare(132, 1e-30, 1e-30)], "x");
    let texts = vec![Some("1e-5".to_string()), Some("NA".to_string()), Some("-3".to_string())];
    let panel = big(Run::PLAIN);
    let exact = ld_clump_local_run(&dat, 10000.0, 0.999, 1.0, Ok(&panel), Run::PLAIN);
    let (got, plink, notes) = ld_clump_local_fixes_texts(&dat, 10000.0, 0.999, 1.0, Ok(&panel), Run::PLAIN, only(), Some(&texts));
    assert!(rsids(&got) == rsids(&exact.0) && plink == exact.1 && notes.is_empty());
}

#[test]
fn zeros_by_effect_over_standard_error() {
    let names = bim_names();
    // 2. written as 0, or without a text: the larger |beta / se| first; equal ones tied;
    // rows without an effect, with a standard error of 0 or without one, after them, tied
    let rows = [
        zero(200, Some("0"), 0.10, 0.01, 3e-300),            // |z| 10
        zero(201, None, -0.30, 0.01, 1e-300),                // |z| 30
        zero(202, Some("0.0"), 0.20, 0.01, 2e-300),          // |z| 20
        zero(203, Some("0e0"), -0.20, 0.01, 2e-300),         // |z| 20: tied with the row before
        zero(204, None, 0.5, 0.0, 4e-300),                   // a standard error of 0
        zero(205, Some("0"), f64::NAN, 0.01, 4e-300),        // no effect
        zero(206, None, 0.5, f64::INFINITY, 4e-300),
        row(207, "1e-12", 1e-12),
    ];
    let r = both_r2("zeros", &names, &rows, true);
    assert!(r[2].0);
    assert_eq!(r[2].1, vec!["mr_fast: clump-tiny-p: 7 p-values below the smallest double were put in order (0 as written, 4 by effect over standard error, 3 left as the original ties them); 2 index variants are others than the original's".to_string()]);
    assert!(both_r2("zeros, no texts", &names, &rows, false)[2].0);
    // 3. nothing to order by: the original's ties, the original's rows, and no message
    let rows = [bare(210, 0.0, 1e-300), bare(211, 0.0, 1e-300), bare(212, 0.0, 1e-300), bare(213, 1e-9, 1e-9)];
    assert!(both_r2("ties", &names, &rows, true).iter().all(|x| !x.0 && !x.2 && x.1.is_empty()));
    // a mixture: the zeros with an effect, the zeros without, then the positive values as
    // written or, without a text, as the subnormal double is, and then the normal doubles
    let rows = [
        row(220, "1e-15", 1e-15),
        bare(221, 3e-310, 8e-300),
        row(222, "2.1E-309", 9e-300),
        row(223, "7E-700", 6e-300),
        zero(224, None, f64::NAN, f64::NAN, 3e-300),
        zero(225, Some("0"), 0.4, 0.02, 2e-300),             // |z| 20
        row(226, "6E-700", 5e-300),
        zero(227, Some("0"), 0.9, 0.02, 1e-300),             // |z| 45
        bare(228, 4.8e-323, 7e-300),
        zero(229, Some("0"), f64::NAN, 1.0, 3e-300),
        row(230, "1e-300", 1e-300 * 1e10),                   // a normal double: not touched
    ];
    // (the last row has the normal double 1e-300 in the table; its reference is that value)
    let mut rows = rows;
    rows[10].reference = 1e-300;
    // the reference values of the others must be below it
    for r in rows.iter_mut().take(10) { if r.reference < 1e-290 { r.reference *= 1e-5; } }
    assert!(both_r2("mixture", &names, &rows, true)[2].0);
    // the threshold is the double's: clump_p below a p-value keeps it out as before
    let rows = [zero(240, Some("0"), 0.1, 0.01, 2e-300), zero(241, Some("0"), 0.5, 0.01, 1e-300), row(242, "1e-3", 1e-3), row(243, "0.5", 0.5)];
    let (differs, _, _) = against_reference("clump_p", &names, &rows, 0.001, 1e-5, true);
    assert!(differs);
    against_reference("clump_p", &names, &rows, 0.999, 1e-5, true);
}

/// `ld_clump` over several ids, and its warning of tied smallest p-values.
#[test]
fn several_ids_and_the_warning() {
    let names = bim_names();
    let parts = [
        // a: two zeros that the texts tell apart: the original warns of a tie, the change orders them
        tables(&names, &[row(301, "1E-500", 2e-300), row(300, "1E-400", 3e-300), row(302, "1e-9", 1e-9)], "a"),
        // b: two zeros and nothing to order them by: the warning stays
        tables(&names, &[bare(310, 0.0, 1e-300), bare(311, 0.0, 1e-300), bare(312, 1e-9, 1e-9)], "b"),
        // c: ordinary p-values
        tables(&names, &[row(320, "1e-12", 1e-12), row(321, "1e-9", 1e-9)], "c"),
        // d: two zeros told apart by effect over standard error, in the order of the panel
        // already: the rows are the original's, the warning is not given
        tables(&names, &[zero(330, Some("0"), 0.9, 0.01, 1e-300), zero(331, Some("0"), 0.2, 0.01, 2e-300), row(332, "1e-9", 1e-9)], "d"),
    ];
    type Part = (Frame, Vec<Option<String>>, Frame);
    let bind = |pick: &dyn Fn(&Part) -> &Frame| {
        let mut out = Frame::new();
        for c in ["rsid", "pval", "id", "beta", "se"] {
            let v = match pick(&parts[0]).get(c).unwrap() {
                Value::Str(..) => Value::Str(parts.iter().flat_map(|p| match pick(p).get(c) { Some(Value::Str(s, _)) => s.clone(), _ => panic!() }).collect(), None),
                _ => Value::Dbl(parts.iter().flat_map(|p| match pick(p).get(c) { Some(Value::Dbl(s, _)) => s.clone(), _ => panic!() }).collect(), None),
            };
            out.push(c, v);
        }
        out
    };
    let (dat, reference) = (bind(&|p| &p.0), bind(&|p| &p.2));
    let texts: Vec<Option<String>> = parts.iter().flat_map(|p| p.1.clone()).collect();
    let mut seen = Vec::new();
    for run in RUNS {
        let panel = big(run);
        let exact = ld_clump_run(&dat, 10000.0, 0.001, 1.0, &panel, run);
        let want = ld_clump_run(&reference, 10000.0, 0.001, 1.0, &panel, run);
        let (got, notes) = ld_clump_fixes_texts(&dat, 10000.0, 0.001, 1.0, &panel, run, only(), Some(&texts));
        assert_eq!(rsids(&got), rsids(&want), "{run:?}");
        // the original warns for a, b and d; the reference, whose ties are those that are left, for b
        assert_eq!(exact.warnings.len(), 3, "{:?}", exact.warnings);
        assert_eq!(want.warnings.len(), 1);
        assert_eq!(got.warnings, vec![exact.warnings[1].clone()]);
        assert!(got.warnings[0].starts_with("2 variants for b share the smallest p-value (0)"), "{:?}", got.warnings);
        seen.push((rsids(&got), notes, rsids(&exact)));
    }
    assert!(seen.iter().all(|s| *s == seen[0]));
    let (got, notes, exact) = seen.swap_remove(0);
    assert_eq!(exact, vec![names[300].clone(), names[310].clone(), names[320].clone(), names[330].clone()]);
    assert_eq!(got, vec![names[301].clone(), names[310].clone(), names[320].clone(), names[330].clone()]);
    assert_eq!(notes, vec![
        "mr_fast: clump-tiny-p: id a: 2 p-values below the smallest double were put in order (2 as written, 0 by effect over standard error, 0 left as the original ties them); 1 index variants are others than the original's; the warning of tied smallest p-values is not given".to_string(),
        "mr_fast: clump-tiny-p: id d: 2 p-values below the smallest double were put in order (0 as written, 2 by effect over standard error, 0 left as the original ties them); 0 index variants are others than the original's; the warning of tied smallest p-values is not given".to_string(),
    ]);
}

fn fixtures() -> PathBuf { PathBuf::from(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures")) }

/// The bundled key of clumping and the fixtures of `ld_clump` with the change alone, on the
/// three paths: their tables have p-values of 0 and subnormal ones, but neither texts nor
/// effects, so the ties are the original's and nothing may differ.
#[test]
fn bundled_key_with_the_change() {
    let (mut calls, mut with_tiny, mut altered, mut said) = (0, 0, 0, 0);
    let tiny_rows = |d: &Frame| match d.get("pval") { Some(Value::Dbl(p, _)) => p.iter().filter(|&&p| (0.0..f64::MIN_POSITIVE).contains(&p)).count(), _ => 0 };
    for run in RUNS {
        let panel = big(run);
        for case in golden::cases("clump_") {
            let dat = case.frame("in.tsv");
            for call in case.calls() {
                let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
                let exact = ld_clump_local_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&panel), run);
                let fixed = ld_clump_local_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&panel), run, only());
                calls += 1;
                if tiny_rows(&dat) > 0 { with_tiny += 1; }
                if fixed.0.lines("x") != exact.0.lines("x") || fixed.1 != exact.1 { altered += 1; }
                said += fixed.2.len();
            }
        }
        let mut cases: Vec<golden::Case> = std::fs::read_dir(fixtures()).unwrap().filter_map(|e| e.ok()).filter(|e| e.path().join("calls.tsv").exists())
            .map(|e| golden::Case { name: e.file_name().to_string_lossy().into_owned(), dir: e.path() }).filter(|c| c.name.starts_with("ld_clump_")).collect();
        cases.sort_by(|a, b| a.name.cmp(&b.name));
        for case in cases {
            let dat = case.frame("in.tsv");
            for call in case.calls() {
                let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
                let exact = ld_clump_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), &panel, run);
                let (fixed, notes) = ld_clump_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), &panel, run, only());
                calls += 1;
                if tiny_rows(&dat) > 0 { with_tiny += 1; }
                if fixed.lines("x") != exact.lines("x") { altered += 1; }
                said += notes.len();
            }
        }
    }
    eprintln!("clump-tiny-p alone, bundled key (45 calls) and fixtures of ld_clump (13 calls), on three paths: {calls} runs, {with_tiny} on a table with a p-value below the smallest normal double, {altered} with another result, {said} messages");
    assert_eq!(calls, 3 * 58);
    assert_eq!((altered, said), (0, 0));
}

fn read_cols(path: &Path) -> (Vec<String>, Vec<Vec<String>>) {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines();
    let names: Vec<String> = lines.next().unwrap().split('\t').map(|s| s.to_string()).collect();
    let mut cols = vec![Vec::new(); names.len()];
    for l in lines { for (c, f) in l.split('\t').enumerate() { cols[c].push(f.to_string()); } }
    (names, cols)
}
/// The SNP column of a `.clumped` file of PLINK, in the order of the file.
fn snp_column(path: &Path) -> Vec<String> {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let at = lines.next().unwrap().split_whitespace().position(|f| f == "SNP").unwrap();
    lines.map(|l| l.split_whitespace().nth(at).unwrap().to_string()).collect()
}

/// The public campaigns (skipped unless MR_FAST_CLUMP_KEYS is set, as in tests/fixes.rs).
/// As stored, their tables have no texts and no effects: the change alone gives the exact
/// mode. With MR_FAST_CLUMP_TINY_REF naming a directory that holds, for a trait,
/// `<trait>.ss.tsv` (per row of the clump input: variant, chromosome, position, effect,
/// standard error and the p-value as the source table writes it) and the files
/// `<trait>.D.clumped` and `<trait>.B.clumped` that PLINK 1.9 itself wrote when those rows
/// were given replacement p-values in the order of the written values (D) or, for the rows
/// stored as 0, of |effect / standard error| (B): the change must take the candidates in
/// exactly PLINK's order there, so the SNP columns must be equal, line for line.
#[test]
fn public_keys_with_the_change() {
    let Ok(dirs) = std::env::var("MR_FAST_CLUMP_KEYS") else { eprintln!("MR_FAST_CLUMP_KEYS is not set: skipped"); return; };
    let reference = std::env::var("MR_FAST_CLUMP_TINY_REF").ok().map(PathBuf::from);
    let run = Run::new(std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), false);
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = PathBuf::from(dir);
        let clumped = dir.join("work").join("clumped");
        if dir.join("panel").join("EUR.bed").exists() {
            let panel = Panel::open_with(dir.join("panel").join("EUR").to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s));
            let mut traits: Vec<String> = std::fs::read_dir(&clumped).unwrap().filter_map(|e| e.ok()).filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".in.tsv").map(|s| s.to_string())).collect();
            traits.sort();
            for name in &traits {
                let (_, cols) = read_cols(&clumped.join(format!("{name}.in.tsv")));
                let stored: Vec<f64> = cols[1].iter().map(|s| s.parse().unwrap()).collect();
                let frame = |p: Vec<f64>, effects: Option<(&Vec<String>, &Vec<String>)>| {
                    let mut d = Frame::new();
                    d.push("rsid", Value::str(cols[0].clone()));
                    d.push("pval", Value::dbl(p));
                    if let Some((b, s)) = effects {
                        d.push("beta", Value::dbl(b.iter().map(|x| x.parse().unwrap()).collect()));
                        d.push("se", Value::dbl(s.iter().map(|x| x.parse().unwrap()).collect()));
                    }
                    d
                };
                // as stored: no texts, no effects
                let dat = frame(stored.clone(), None);
                let (exact, exact_plink) = ld_clump_local_run(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run);
                let (fixed, plink, notes) = ld_clump_local_fixes(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run, only());
                let zeros = stored.iter().filter(|&&p| p == 0.0).count();
                let tiny = stored.iter().filter(|&&p| p < f64::MIN_POSITIVE).count();
                assert!(rsids(&fixed) == rsids(&exact) && plink == exact_plink && notes.is_empty(), "{name}: as stored");
                let mut line = format!("clump-tiny-p alone, {name}: {} rows, {zeros} stored as 0, {} as subnormal numbers; as stored (no texts, no effects): the exact mode, no message", stored.len(), tiny - zeros);
                let ss = reference.as_ref().map(|r| r.join(format!("{name}.ss.tsv"))).filter(|p| p.exists() && tiny > 0);
                if let Some(ss) = ss {
                    let reference = reference.as_ref().unwrap();
                    // <trait>.ss.tsv has no header line: variant, chromosome, position, effect, standard error, p as written
                    let text = std::fs::read_to_string(&ss).unwrap();
                    let by_name: std::collections::HashMap<&str, Vec<&str>> = text.lines().map(|l| { let f: Vec<&str> = l.split('\t').collect(); (f[0], f) }).collect();
                    let field = |k: usize| -> Vec<String> { cols[0].iter().map(|n| by_name[n.as_str()][k].to_string()).collect() };
                    let (beta, se, written) = (field(3), field(4), field(5));
                    let kept_exact: HashSet<String> = rsids(&exact).into_iter().collect();
                    // D: the p-values as the source writes them (the doubles they read as), with the texts
                    let dat = frame(written.iter().map(|t| t.parse().unwrap()).collect(), None);
                    let texts: Vec<Option<String>> = written.iter().map(|t| Some(t.clone())).collect();
                    let (_, plink, notes) = ld_clump_local_fixes_texts(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run, only(), Some(&texts));
                    let got = plink.unwrap().kept;
                    let want = snp_column(&reference.join(format!("{name}.D.clumped")));
                    assert_eq!(got, want, "{name}: against PLINK's own run D");
                    let gone = kept_exact.iter().filter(|k| !got.contains(k)).count();
                    line += &format!("; with the texts: PLINK's run D line for line ({} index variants, {gone} of the exact mode's replaced, {} new); {}", got.len(), got.iter().filter(|k| !kept_exact.contains(*k)).count(), notes.join(" | "));
                    // the plain path gives the same
                    let plain_panel = Panel::open_with(dir.join("panel").join("EUR").to_str().unwrap(), Run::PLAIN).unwrap_or_else(|s| panic!("{:?}", s));
                    let (_, plain, plain_notes) = ld_clump_local_fixes_texts(&dat, 10000.0, 0.001, 1.0, Ok(&plain_panel), Run::PLAIN, only(), Some(&texts));
                    assert!(plain.unwrap().kept == got && plain_notes == notes, "{name}: the plain path");
                    // B: the stored p-values, no texts, with effect and standard error
                    let dat = frame(stored.clone(), Some((&beta, &se)));
                    let (_, plink, notes) = ld_clump_local_fixes(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run, only());
                    let got = plink.unwrap().kept;
                    let want = snp_column(&reference.join(format!("{name}.B.clumped")));
                    assert_eq!(got, want, "{name}: against PLINK's own run B");
                    let gone = kept_exact.iter().filter(|k| !got.contains(k)).count();
                    line += &format!("; without texts, with effects: PLINK's run B line for line ({} index variants, {gone} replaced, {} new); {}", got.len(), got.iter().filter(|k| !kept_exact.contains(*k)).count(), notes.join(" | "));
                }
                eprintln!("{line}");
            }
        } else if dir.join("panel.bed").exists() {
            let panel = Panel::open_with(dir.join("panel").to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s));
            let (_, cols) = read_cols(&clumped.join("in.tsv"));
            let p: Vec<f64> = cols[1].iter().map(|s| s.parse().unwrap()).collect();
            let tiny = p.iter().filter(|&&p| p < f64::MIN_POSITIVE).count();
            let mut dat = Frame::new();
            dat.push("rsid", Value::str(cols[0].clone()));
            dat.push("pval", Value::dbl(p));
            dat.push("id", Value::str(cols[2].clone()));
            let exact = ld_clump_run(&dat, 10000.0, 0.1, 1.0, &panel, run);
            let texts: Vec<Option<String>> = cols[1].iter().map(|t| Some(t.clone())).collect();
            let (fixed, notes) = ld_clump_fixes_texts(&dat, 10000.0, 0.1, 1.0, &panel, run, only(), Some(&texts));
            assert!(fixed.lines("x") == exact.lines("x") && notes.is_empty());
            eprintln!("clump-tiny-p alone, {}: one call of ld_clump ({} rows, {tiny} below the smallest normal double), with the texts of the table: the exact mode, no message", dir.display(), cols[0].len());
        }
    }
}
