// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The change `clump-names` of the default mode (ieugwasr: R/ld_clump.R, `ld_clump_local`):
//! what it changes, that nothing changes without it, that the fast path gives what the plain
//! path gives with it, and how often it acts on the answer keys.
use mr_base::golden::{self, Case};
use mr_base::{Frame, Outcome, Value};
use mr_fixes::{Fixes, CLUMP_NAMES};
use mr_plink::{ld_clump_fixes, ld_clump_local_fixes, ld_clump_local_run, ld_clump_run, Panel, Run};
use std::collections::HashSet;
use std::path::PathBuf;

const RUNS: [Run; 3] = [Run::PLAIN, Run { threads: 1, plain: false }, Run { threads: 4, plain: false }];
fn only() -> Fixes { Fixes::none().with(CLUMP_NAMES) }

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
/// The table of a case with its names as text, whatever they look like.
fn text_names(case: &Case) -> Frame {
    let mut f = case.frame("in.tsv");
    let t = case.table("in.tsv");
    for (name, v) in f.cols.iter_mut() {
        if name == "rsid" || name == "id" { *v = Value::Str(t.col(name).unwrap().iter().map(|s| Some(s.clone())).collect(), None); }
    }
    f
}
fn names_of(dat: &Frame) -> Vec<Option<String>> {
    match dat.get("rsid") { Some(Value::Str(s, _)) => s.clone(), _ => panic!("rsid") }
}
fn kept_names(o: &Outcome) -> Vec<Option<String>> {
    match &o.value { Ok(Value::Frame(f)) => names_of(f), other => panic!("{other:?}") }
}
/// The names of the index variants in PLINK's `.clumped` file, read here as plain text: the
/// field under SNP of every line after the header.
fn index_names(clumped: &[u8]) -> HashSet<String> {
    let text = String::from_utf8(clumped.to_vec()).unwrap();
    let mut lines = text.lines().filter(|l| !l.trim().is_empty());
    let at = lines.next().unwrap().split_whitespace().position(|f| f == "SNP").unwrap();
    lines.map(|l| l.split_whitespace().nth(at).unwrap().to_string()).collect()
}
fn some(names: &[&str]) -> Vec<Option<String>> { names.iter().map(|s| Some(s.to_string())).collect() }

/// The fixtures with names that `read.table` converts (made with the original: see
/// tests/fixtures/make_fixtures.R). With the change, the rows kept are exactly those whose
/// name stands in PLINK's own file; the original's answers, which the exact mode
/// reproduces, lose some of them and keep none that is not there.
#[test]
fn rows_kept_are_those_of_plinks_file() {
    let (mut calls, mut altered, mut gained, mut dropped) = (0, Vec::new(), 0, 0);
    for case in cases("odd_names_") {
        let dat = text_names(&case);
        let names = names_of(&dat);
        for call in case.calls() {
            let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
            let mut seen = Vec::new();
            for run in RUNS {
                let odd = panel("odd", run);
                let (exact, plink) = ld_clump_local_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&odd), run);
                let (none, plink_none, no_notes) = ld_clump_local_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&odd), run, Fixes::none());
                assert_eq!(none, exact, "{}/{} {run:?}", case.name, call.name);
                assert_eq!(plink_none, plink);
                assert!(no_notes.is_empty());
                let (fixed, plink_fixed, notes) = ld_clump_local_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&odd), run, only());
                // PLINK's part is not touched
                assert_eq!(plink_fixed, plink);
                // the right rows, found here from PLINK's file
                let index = index_names(plink.as_ref().unwrap().clumped.as_deref().unwrap());
                let want: Vec<Option<String>> = names.iter().filter(|n| n.as_ref().is_some_and(|n| index.contains(n))).cloned().collect();
                assert_eq!(kept_names(&fixed), want, "{}/{} {run:?}", case.name, call.name);
                assert_eq!(want.len(), index.len(), "every index variant is a row of the table");
                assert!(fixed.warnings.is_empty());
                seen.push((fixed, notes, exact));
            }
            // the three paths agree, messages included
            assert!(seen.iter().all(|s| s.0 == seen[0].0 && s.1 == seen[0].1), "{}/{}", case.name, call.name);
            let (fixed, notes, exact) = seen.swap_remove(0);
            calls += 1;
            let was: Option<Vec<Option<String>>> = exact.value.is_ok().then(|| kept_names(&exact));
            // the exact mode is the original's stored answer, except where the port refuses
            match &was {
                Some(was) => {
                    let stored = case.expected(&call.name);
                    let rsid = stored.iter().find(|l| l.starts_with(&format!("{}$rsid", call.name))).unwrap();
                    assert_eq!(rsid.split(' ').skip(1).filter(|f| !f.is_empty()).map(|f| Some(f.to_string())).collect::<Vec<_>>(), *was);
                }
                None => assert_eq!(case.name, "odd_names_complex"),
            }
            let is = kept_names(&fixed);
            if was.as_ref() == Some(&is) {
                assert!(notes.is_empty(), "{notes:?}");
            } else {
                assert_eq!(notes.len(), 1);
                assert!(notes[0].starts_with("mr_fast: clump-names: the names of PLINK's "), "{}", notes[0]);
                altered.push(format!("{}/{}", case.name, call.name));
                if let Some(was) = &was {
                    let (g, d) = (is.iter().filter(|n| !was.contains(n)).count(), was.iter().filter(|n| !is.contains(n)).count());
                    assert!(notes[0].ends_with(&format!(": {g} rows are kept that the original loses, {d} rows that it keeps are not ({} kept)", is.len())), "{}", notes[0]);
                    gained += g;
                    dropped += d;
                }
            }
        }
    }
    eprintln!("clump-names alone, fixtures with odd names: {calls} calls, {} with other rows {:?}; {gained} rows kept that the original loses, {dropped} rows it keeps that are not variants of PLINK's file", altered.len(), altered);
    assert_eq!(calls, 12);
    // none of these tables has two names that convert to the same value, so the original
    // keeps no row wrongly here; it only loses rows
    assert_eq!(dropped, 0);
    assert!(gained > 0);
}

/// Single cases, each with the answer written out. The panel has the variants "007", "T",
/// "NA" and "1e3" among others; with r2 0.99 nearly every variant is its own index variant.
#[test]
fn names_that_read_as_numbers_are_kept() {
    let odd = panel("odd", Run::PLAIN);
    let table = |names: &[Option<&str>]| {
        let mut d = Frame::new();
        d.push("rsid", Value::Str(names.iter().map(|n| n.map(|s| s.to_string())).collect(), None));
        d.push("pval", Value::dbl((0..names.len()).map(|i| 1e-9 * (i + 1) as f64).collect()));
        d
    };
    let run_both = |d: &Frame| {
        let (exact, plink) = ld_clump_local_run(d, 10000.0, 0.99, 1.0, Ok(&odd), Run::PLAIN);
        let (fixed, _, notes) = ld_clump_local_fixes(d, 10000.0, 0.99, 1.0, Ok(&odd), Run::PLAIN, only());
        (kept_names(&exact), kept_names(&fixed), notes, index_names(plink.unwrap().clumped.as_deref().unwrap()))
    };
    // one variant, "007": PLINK reports it, read.table reads 7, and "007" is not "7"
    let (exact, fixed, notes, index) = run_both(&table(&[Some("007")]));
    assert_eq!(index, HashSet::from(["007".to_string()]));
    assert_eq!(exact, some(&[]));
    assert_eq!(fixed, some(&["007"]));
    assert_eq!(notes, vec!["mr_fast: clump-names: the names of PLINK's 1 index variants were taken as text, where read.table reads them as integers: 1 rows are kept that the original loses, 0 rows that it keeps are not (1 kept)".to_string()]);
    // logical values and a number in exponent form
    let (exact, fixed, _, index) = run_both(&table(&[Some("T"), Some("TRUE")]));
    assert_eq!(index.len(), 2);
    assert_eq!((exact, fixed), (some(&["TRUE"]), some(&["T", "TRUE"])));
    let (exact, fixed, _, index) = run_both(&table(&[Some("1e3"), Some("12")]));
    assert_eq!(index.len(), 2);
    assert_eq!((exact, fixed), (some(&["12"]), some(&["1e3", "12"])));
    // a variant named "NA" beside an ordinary name: read.table makes it a missing value
    let (exact, fixed, notes, index) = run_both(&table(&[Some("NA"), Some("rsA")]));
    assert_eq!(index.len(), 2);
    assert_eq!((exact, fixed), (some(&["rsA"]), some(&["NA", "rsA"])));
    assert!(notes[0].contains("reads them as text, with \"NA\" as a missing value: 1 rows are kept that the original loses, 0 rows"), "{}", notes[0]);
    // Two variants in LD, "00" the stronger: PLINK's only index variant is "00" and "0" is
    // clumped under it. read.table reads 0, so the original returns the row "0", the variant
    // that was clumped away, and not the index variant.
    let mut d = table(&[Some("00"), Some("0")]);
    d.cols[1].1 = Value::dbl(vec![1e-9, 1e-3]);
    let exact = ld_clump_local_run(&d, 10000.0, 0.001, 1.0, Ok(&odd), Run::PLAIN);
    assert_eq!(index_names(exact.1.unwrap().clumped.as_deref().unwrap()), HashSet::from(["00".to_string()]));
    let (fixed, _, notes) = ld_clump_local_fixes(&d, 10000.0, 0.001, 1.0, Ok(&odd), Run::PLAIN, only());
    assert_eq!((kept_names(&exact.0), kept_names(&fixed)), (some(&["0"]), some(&["00"])));
    assert!(notes[0].ends_with("reads them as integers: 1 rows are kept that the original loses, 1 rows that it keeps are not (1 kept)"), "{}", notes[0]);
    // ordinary names: nothing changes and nothing is said
    let (exact, fixed, notes, _) = run_both(&table(&[Some("rsA"), Some("a_b"), Some("1:1000")]));
    assert_eq!(exact, fixed);
    assert_eq!(exact.len(), 3);
    assert!(notes.is_empty());
    // A row without a name. write.table writes it as "NA", PLINK finds the variant of that
    // name, read.table reads a missing value back, and the original keeps the row as if it
    // were that variant. With names as text a missing name is no variant.
    let (exact, fixed, notes, index) = run_both(&table(&[None, Some("rsA")]));
    assert_eq!(index, HashSet::from(["NA".to_string(), "rsA".to_string()]));
    assert_eq!((exact, fixed), (vec![None, Some("rsA".to_string())], some(&["rsA"])));
    assert!(notes[0].ends_with(": 0 rows are kept that the original loses, 1 rows that it keeps are not (1 kept)"), "{}", notes[0]);
    // integer names in the table: the same rows in both modes
    let mut d = Frame::new();
    d.push("rsid", Value::Int(vec![Some(12), Some(3), Some(9)], None));
    d.push("pval", Value::dbl(vec![1e-9, 2e-9, 3e-9]));
    let exact = ld_clump_local_run(&d, 10000.0, 0.99, 1.0, Ok(&odd), Run::PLAIN).0;
    let (fixed, _, notes) = ld_clump_local_fixes(&d, 10000.0, 0.99, 1.0, Ok(&odd), Run::PLAIN, only());
    assert_eq!(exact, fixed);
    assert!(notes.is_empty());
}

/// `ld_clump` over several ids on the panel with odd names: every id is clumped with names
/// as text, the messages name their id, and the three paths agree.
#[test]
fn ld_clump_with_names_as_text() {
    let ids = [("a", vec!["007", "12", "3"]), ("b", vec!["rsA", "a_b"]), ("c", vec!["T", "F"]), ("d", vec!["9"]), ("e", vec!["1e3", "5.5", "NA"])];
    let mut d = Frame::new();
    let rows: Vec<(&str, &str)> = ids.iter().flat_map(|(id, names)| names.iter().map(move |n| (*id, *n))).collect();
    d.push("rsid", Value::str(rows.iter().map(|r| r.1).collect::<Vec<_>>()));
    d.push("pval", Value::dbl((0..rows.len()).map(|i| 1e-8 * (i + 1) as f64).collect()));
    d.push("id", Value::str(rows.iter().map(|r| r.0).collect::<Vec<_>>()));
    let mut seen = Vec::new();
    for run in RUNS {
        let odd = panel("odd", run);
        let exact = ld_clump_run(&d, 10000.0, 0.99, 1.0, &odd, run);
        let (none, no_notes) = ld_clump_fixes(&d, 10000.0, 0.99, 1.0, &odd, run, Fixes::none());
        assert_eq!(none, exact);
        assert!(no_notes.is_empty());
        seen.push((ld_clump_fixes(&d, 10000.0, 0.99, 1.0, &odd, run, only()), exact));
    }
    assert!(seen.iter().all(|s| *s == seen[0]));
    let ((fixed, notes), exact) = seen.swap_remove(0);
    // with r2 0.99 every one of these variants is an index variant (checked in
    // names_that_read_as_numbers_are_kept for most of them): all rows are kept
    assert_eq!(kept_names(&fixed), some(&["007", "12", "3", "rsA", "a_b", "T", "F", "9", "1e3", "5.5", "NA"]));
    // the original loses "007" (read as 7), "T" and "F" (as TRUE and FALSE), "1e3" (as 1000) and "NA"
    assert_eq!(kept_names(&exact), some(&["12", "3", "rsA", "a_b", "9", "5.5"]));
    assert_eq!(notes.len(), 3, "{notes:?}");
    for (note, id) in notes.iter().zip(["a", "c", "e"]) { assert!(note.starts_with(&format!("mr_fast: clump-names: id {id}: the names of PLINK's ")), "{note}"); }
}

/// The bundled key of clumping and the fixtures of `ld_clump`: with the change alone, on the
/// three paths, against the exact mode. Their names are ordinary, so nothing may differ.
#[test]
fn bundled_key_with_the_change() {
    let (mut calls, mut altered, mut said) = (0, 0, 0);
    for run in RUNS {
        let big = panel("big", run);
        for case in golden::cases("clump_") {
            let dat = case.frame("in.tsv");
            for call in case.calls() {
                let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
                let exact = ld_clump_local_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&big), run);
                let (none, plink, no_notes) = ld_clump_local_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&big), run, Fixes::none());
                assert_eq!((&none, &plink), (&exact.0, &exact.1));
                assert!(no_notes.is_empty());
                let (fixed, plink, notes) = ld_clump_local_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&big), run, only());
                assert_eq!(plink, exact.1);
                calls += 1;
                if fixed != exact.0 { altered += 1; eprintln!("  other rows: {}/{} {run:?}", case.name, call.name); }
                if !notes.is_empty() { said += 1; }
            }
        }
        for case in cases("ld_clump_") {
            let dat = case.frame("in.tsv");
            for call in case.calls() {
                let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
                let exact = ld_clump_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), &big, run);
                let (none, no_notes) = ld_clump_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), &big, run, Fixes::none());
                assert_eq!(none, exact);
                assert!(no_notes.is_empty());
                let (fixed, notes) = ld_clump_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), &big, run, only());
                calls += 1;
                if fixed != exact { altered += 1; eprintln!("  other rows: {}/{} {run:?}", case.name, call.name); }
                if !notes.is_empty() { said += 1; }
            }
        }
    }
    eprintln!("clump-names alone, bundled key (45 calls of ld_clump_local) and fixtures of ld_clump (13 calls), on three paths: {calls} runs, {altered} with another result, {said} with a message");
    assert_eq!(calls, 3 * (45 + 13));
    assert_eq!((altered, said), (0, 0));
}

fn read_tsv(path: &std::path::Path) -> Frame {
    let t = mr_base::Table::read(path).unwrap_or_else(|e| panic!("{e}"));
    let mut f = t.typed(&HashSet::from(["pval".to_string()]));
    for (name, v) in f.cols.iter_mut() {
        if name != "pval" { *v = Value::Str(t.col(name).unwrap().iter().map(|s| Some(s.clone())).collect(), None); }
    }
    f
}

/// The public campaigns (skipped unless MR_FAST_CLUMP_KEYS names their directories, separated
/// by `:`): a directory with `panel/EUR.bed` and `work/clumped/<trait>.in.tsv` is clumped as
/// validation/public/02_run_originals.R does (`ld_clump_local`, 10,000 kb, r2 0.001), one
/// with `panel.bed` and `work/clumped/in.tsv` as 03_run_qtl.R does (`ld_clump`, r2 0.1). With
/// the change alone against the exact mode, and the exact mode against the stored rows.
#[test]
fn public_keys_with_the_change() {
    let Ok(dirs) = std::env::var("MR_FAST_CLUMP_KEYS") else { eprintln!("MR_FAST_CLUMP_KEYS is not set: skipped"); return; };
    let run = Run::new(std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), false);
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = PathBuf::from(dir);
        let clumped = dir.join("work").join("clumped");
        if dir.join("panel").join("EUR.bed").exists() {
            let panel = Panel::open_with(dir.join("panel").join("EUR").to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s));
            let mut names: Vec<String> = std::fs::read_dir(&clumped).unwrap().filter_map(|e| e.ok()).filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".in.tsv").map(|s| s.to_string())).collect();
            names.sort();
            let (mut altered, mut said, mut rows, mut kept) = (0, 0, 0, 0);
            for name in &names {
                let dat = read_tsv(&clumped.join(format!("{name}.in.tsv")));
                let exact = ld_clump_local_run(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run).0;
                let (fixed, _, notes) = ld_clump_local_fixes(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run, only());
                let stored: Vec<Option<String>> = std::fs::read_to_string(clumped.join(format!("{name}.kept.txt"))).unwrap().lines().map(|l| Some(l.to_string())).collect();
                assert_eq!(kept_names(&exact), stored, "{name}: the exact mode against the original");
                if fixed != exact { altered += 1; }
                if !notes.is_empty() { said += 1; }
                rows += dat.nrow();
                kept += stored.len();
            }
            eprintln!("clump-names alone, {}: {} calls of ld_clump_local ({rows} rows, {kept} kept), {altered} with another result, {said} with a message", dir.display(), names.len());
            assert_eq!((altered, said), (0, 0));
        } else if dir.join("panel.bed").exists() {
            let panel = Panel::open_with(dir.join("panel").to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s));
            let dat = read_tsv(&clumped.join("in.tsv"));
            let exact = ld_clump_run(&dat, 10000.0, 0.1, 1.0, &panel, run);
            let (fixed, notes) = ld_clump_fixes(&dat, 10000.0, 0.1, 1.0, &panel, run, only());
            let Some(Value::Str(id, _)) = dat.get("id") else { panic!("id") };
            let ids: HashSet<&String> = id.iter().flatten().collect();
            let kept = kept_names(&exact).len();
            let stored = std::fs::read_to_string(clumped.join("kept.tsv")).unwrap().lines().count() - 1;
            assert_eq!(kept, stored, "the exact mode against the original: the number of rows kept");
            eprintln!("clump-names alone, {}: one call of ld_clump over {} ids ({} rows, {kept} kept), {} with another result, {} messages", dir.display(), ids.len(), dat.nrow(), (fixed != exact) as usize, notes.len());
            assert!(fixed == exact && notes.is_empty());
        } else {
            eprintln!("{}: no panel, skipped", dir.display());
        }
    }
}
