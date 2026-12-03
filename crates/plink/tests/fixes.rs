// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The changes `clump-names` (ieugwasr: R/ld_clump.R, `ld_clump_local`) and
//! `clump-single-variant` (`ld_clump`) of the default mode:
//! what it changes, that nothing changes without it, that the fast path gives what the plain
//! path gives with it, and how often it acts on the answer keys.
use fast_base::golden::{self, Case};
use fast_base::{Frame, Outcome, Value};
use mr_fixes::{Fixes, CLUMP_NAMES, CLUMP_SINGLE_VARIANT};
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
    let t = fast_base::Table::read(path).unwrap_or_else(|e| panic!("{e}"));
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

// ---- clump-single-variant ----

fn single() -> Fixes { Fixes::none().with(CLUMP_SINGLE_VARIANT) }

fn take(v: &Value, idx: &[usize]) -> Value {
    match v {
        Value::Dbl(x, _) => Value::Dbl(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Int(x, _) => Value::Int(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Lgl(x, _) => Value::Lgl(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Str(x, _) => Value::Str(idx.iter().map(|&i| x[i].clone()).collect(), None),
        other => other.clone(),
    }
}
fn id_keys(dat: &Frame) -> Vec<Option<String>> {
    match dat.get("id") {
        Some(Value::Str(s, _)) => s.clone(),
        Some(Value::Int(x, _)) => x.iter().map(|x| x.map(|i| i.to_string())).collect(),
        Some(Value::Lgl(x, _)) => x.iter().map(|x| x.map(|b| b.to_string())).collect(),
        other => panic!("id: {other:?}"),
    }
}
/// The rows of the ids that have exactly one row.
fn single_rows(dat: &Frame) -> Vec<usize> {
    let ids = id_keys(dat);
    let mut count: std::collections::HashMap<&String, usize> = std::collections::HashMap::new();
    for i in ids.iter().flatten() { *count.entry(i).or_insert(0) += 1; }
    (0..ids.len()).filter(|&i| ids[i].as_ref().is_some_and(|k| count[k] == 1)).collect()
}

/// The reference for an id with one row: the same id with a second row, in the exact mode.
/// After the row of every such id a copy of it is put whose variant has a name that is in no
/// panel and whose p-value is 2. PLINK passes over a line whose variant it does not know
/// (whatever its p-value), so the row can be neither an index variant nor clump the other
/// row, and `ld_clump_local` never returns it; and 2 is above every p-value PLINK accepts, so
/// the smallest p-value of the id is still the first row's alone and `warn_tied_pval` says
/// what it says for the row by itself (nothing). What the exact mode returns for the id is
/// then what "clumped as any other id" means for its one row. `p_col` is the column of the
/// p-values (`pval`, or `p` when the table has that instead).
fn with_a_second_row(dat: &Frame, p_col: &str) -> Frame {
    let singles: HashSet<usize> = single_rows(dat).into_iter().collect();
    let mut idx = Vec::new();
    let mut added = Vec::new();
    for i in 0..dat.nrow() {
        idx.push(i);
        if singles.contains(&i) { added.push(idx.len()); idx.push(i); }
    }
    let mut out = Frame { cols: dat.cols.iter().map(|(n, v)| (n.clone(), take(v, &idx))).collect(), rownames: None };
    for (name, v) in out.cols.iter_mut() {
        match (name.as_str(), v) {
            ("rsid", Value::Str(s, _)) => for (k, &j) in added.iter().enumerate() { s[j] = Some(format!("in_no_panel_{k}")); },
            (n, Value::Dbl(x, _)) if n == p_col => for &j in &added { x[j] = 2.0; },
            _ => {}
        }
    }
    out
}

/// One call of `ld_clump` with the change alone, on the three paths, against the exact mode
/// (what differs, and that a message names every id whose row goes) and against the
/// reference of `with_a_second_row` (the same rows, warnings and error). Returns the rows of
/// the table that the exact mode keeps and the change does not, or None when the call stops.
fn single_case(what: &str, dat: &Frame, p_col: Option<&str>, kb: f64, r2: f64, p: f64, which: &str) -> Option<Vec<usize>> {
    let mut seen = Vec::new();
    for run in RUNS {
        let panel = panel(which, run);
        let exact = ld_clump_run(dat, kb, r2, p, &panel, run);
        let (none, no_notes) = ld_clump_fixes(dat, kb, r2, p, &panel, run, Fixes::none());
        // (compared by their lines: a missing p-value is not equal to itself as a number)
        assert_eq!(none.lines("x"), exact.lines("x"), "{what} {run:?}");
        assert!(no_notes.is_empty());
        let reference = p_col.map(|c| ld_clump_run(&with_a_second_row(dat, c), kb, r2, p, &panel, run));
        seen.push((ld_clump_fixes(dat, kb, r2, p, &panel, run, single()), exact, reference));
    }
    let text = |s: &((Outcome, Vec<String>), Outcome, Option<Outcome>)| (s.0 .0.lines("x"), s.0 .1.clone(), s.1.lines("x"), s.2.as_ref().map(|r| r.lines("x")));
    assert!(seen.iter().all(|s| text(s) == text(&seen[0])), "{what}: the three paths");
    let ((fixed, notes), exact, reference) = seen.swap_remove(0);
    let cols = |o: &Outcome| match &o.value { Ok(Value::Frame(f)) => Ok(f.cols.clone()), Ok(other) => panic!("{other:?}"), Err(e) => Err(e.clone()) };
    if let Some(reference) = &reference {
        // the rows, the warnings and the error
        assert_eq!(fixed.lines("x"), reference.lines("x"), "{what}: against the id with a second row");
    }
    assert!(notes.iter().all(|n| n.starts_with("mr_fast: clump-single-variant: id ")), "{notes:?}");
    let (Ok(was), Ok(is)) = (cols(&exact), cols(&fixed)) else {
        // the exact mode stops: so does the change, the same way; or a single row stops the call
        if exact.value.is_err() { assert_eq!(fixed.lines("x"), exact.lines("x"), "{what}"); } else { assert!(notes.last().unwrap().contains(" stops the call"), "{notes:?}"); }
        return None;
    };
    // which rows of the table went: the exact mode keeps the rows in the order of the ids, and
    // the change keeps a part of them in the same order
    let row_of = |f: &Vec<(String, Value)>, i: usize| -> Vec<String> { f.iter().map(|(_, v)| format!("{:?}", take(v, &[i]))).collect() };
    let n_was = was.first().map_or(0, |c| c.1.len());
    let n_is = is.first().map_or(0, |c| c.1.len());
    let (mut gone, mut j) = (Vec::new(), 0);
    for i in 0..n_was {
        if j < n_is && row_of(&was, i) == row_of(&is, j) { j += 1; } else { gone.push(row_of(&was, i)); }
    }
    assert_eq!(j, n_is, "{what}: the change only takes rows away");
    // every row that went is the one row of its id, and a message names it
    let singles = single_rows(dat);
    // (a row is told by its id and its variant, which no id of these tables has twice among its single rows)
    let key_cols: Vec<&str> = ["id", "rsid"].into_iter().filter(|c| dat.get(c).is_some()).collect();
    let key = |f: &dyn Fn(&str) -> Value| -> Vec<String> { key_cols.iter().map(|c| format!("{:?}", f(c))).collect() };
    let mut gone_rows = Vec::new();
    for i in 0..n_was {
        if !gone.contains(&row_of(&was, i)) { continue; }
        let k = key(&|c| take(&was.iter().find(|(m, _)| m == c).unwrap().1, &[i]));
        let at: Vec<usize> = singles.iter().copied().filter(|&r| key(&|c| take(dat.get(c).unwrap(), &[r])) == k).collect();
        assert_eq!(at.len(), 1, "{what}: a row that went is the one row of an id: {k:?}");
        gone_rows.push(at[0]);
    }
    assert_eq!(notes.len(), gone.len(), "{what}: {notes:?}");
    Some(gone_rows)
}

fn bim_names(which: &str) -> Vec<String> {
    let prefix = if which == "odd" { fixtures().join("odd_panel").join("panel.bim") } else { golden::root().join("clump_panel").join("panel.bim") };
    std::fs::read_to_string(prefix).unwrap().lines().map(|l| l.split_whitespace().nth(1).unwrap().to_string()).collect()
}

/// Synthetic cases on the panel of the bundled key, each id with its answer written out.
#[test]
fn an_id_with_one_row_is_clumped_as_any_other() {
    let names = bim_names("big");
    let table = |rows: &[(&str, &str, f64)]| {
        let mut d = Frame::new();
        d.push("rsid", Value::str(rows.iter().map(|r| r.1).collect::<Vec<_>>()));
        d.push("pval", Value::dbl(rows.iter().map(|r| r.2).collect()));
        d.push("id", Value::str(rows.iter().map(|r| r.0).collect::<Vec<_>>()));
        d
    };
    let (v1, v2, v3, v4, v5) = (names[10].as_str(), names[300].as_str(), names[600].as_str(), names[650].as_str(), names[800].as_str());
    let d = table(&[
        ("in_panel", v1, 1e-6),                      // kept in both modes
        ("not_in_panel", "rs_nowhere", 1e-9),        // the original keeps it; PLINK does not know it
        ("above_clump_p", v2, 0.5),                  // the original keeps it; above clump_p = 0.01
        ("missing_p", v3, fast_base::NA_REAL),         // the original keeps it; PLINK passes over the line
        ("two_rows", v4, 1e-7), ("two_rows", v5, 1e-8),
    ]);
    let big = panel("big", Run::PLAIN);
    let exact = ld_clump_run(&d, 250.0, 0.1, 0.01, &big, Run::PLAIN);
    assert_eq!(kept_names(&exact), some(&[v1, "rs_nowhere", v2, v3, v4, v5]));
    let (fixed, notes) = ld_clump_fixes(&d, 250.0, 0.1, 0.01, &big, Run::PLAIN, single());
    assert_eq!(kept_names(&fixed), some(&[v1, v4, v5]));
    assert!(fixed.warnings.is_empty());
    assert_eq!(notes, vec![
        "mr_fast: clump-single-variant: id not_in_panel: its one row (variant rs_nowhere) is not kept: the variant is not in the panel. The original keeps a single row without asking PLINK.".to_string(),
        format!("mr_fast: clump-single-variant: id above_clump_p: its one row (variant {v2}) is not kept: PLINK does not make it an index variant (a p-value above clump_p or missing), or its name does not come back as written. The original keeps a single row without asking PLINK."),
        format!("mr_fast: clump-single-variant: id missing_p: its one row (variant {v3}) is not kept: PLINK does not make it an index variant (a p-value above clump_p or missing), or its name does not come back as written. The original keeps a single row without asking PLINK."),
    ]);
    assert_eq!(single_case("synthetic", &d, Some("pval"), 250.0, 0.1, 0.01, "big"), Some(vec![1, 2, 3]));
    // with clump_p = 1 the row with p = 0.5 stays
    assert_eq!(single_case("synthetic, clump_p 1", &d, Some("pval"), 250.0, 0.1, 1.0, "big"), Some(vec![1, 3]));
    // only ids with one row in the panel and below the threshold: the rows of the exact mode
    let d = table(&[("a", v1, 1e-6), ("b", v2, 1e-3), ("c", v4, 1e-7), ("c", v5, 1e-8)]);
    assert_eq!(single_case("all kept", &d, Some("pval"), 250.0, 0.1, 1.0, "big"), Some(vec![]));
    // A negative p-value stops PLINK on any line, and ld_clump_local then stops, and with it
    // the whole call: for an id with two rows in the original, and so for one row here.
    let d = table(&[("a", v1, 1e-6), ("negative", v2, -0.5), ("c", v4, 1e-7)]);
    assert_eq!(single_case("negative p", &d, Some("pval"), 250.0, 0.1, 1.0, "big"), None);
    let (fixed, notes) = ld_clump_fixes(&d, 250.0, 0.1, 1.0, &big, Run::PLAIN, single());
    assert!(matches!(&fixed.value, Err(e) if e.starts_with("plink clumping failed (exit status ")), "{:?}", fixed.value);
    assert_eq!(notes.len(), 1);
    assert!(notes[0].starts_with("mr_fast: clump-single-variant: id negative: its one row (variant ") && notes[0].contains(" stops the call"), "{}", notes[0]);
    // a p-value above 1 stops PLINK only for a variant of the panel
    let d = table(&[("a", v1, 1e-6), ("above_one", "rs_nowhere", 1.5), ("c", v4, 1e-7)]);
    assert_eq!(single_case("p above 1, not in panel", &d, Some("pval"), 250.0, 0.1, 1.0, "big"), Some(vec![1]));
    // with clump-names as well: an id whose one variant is named "007" (the odd panel)
    let d = table(&[("x", "007", 1e-6), ("y", "rsA", 1e-6)]);
    let odd = panel("odd", Run::PLAIN);
    let (alone, _) = ld_clump_fixes(&d, 10000.0, 0.99, 1.0, &odd, Run::PLAIN, single());
    assert_eq!(kept_names(&alone), some(&["rsA"]));   // as an id with several rows: lost by read.table
    let (both, notes) = ld_clump_fixes(&d, 10000.0, 0.99, 1.0, &odd, Run::PLAIN, single().with(CLUMP_NAMES));
    assert_eq!(kept_names(&both), some(&["007", "rsA"]));
    assert_eq!(notes.len(), 1);   // clump-names says what it did for id x; the row is kept
    assert!(notes[0].starts_with("mr_fast: clump-names: id x: "), "{}", notes[0]);
}

/// The fixtures of `ld_clump` (made with the original) and the bundled key of clumping (run
/// here through `ld_clump`, which the key itself does not call) with the change alone.
#[test]
fn bundled_key_with_single_variant() {
    let (mut calls, mut altered, mut rows_gone, mut stopped) = (0, Vec::new(), 0, Vec::new());
    for case in cases("ld_clump_") {
        let dat = case.frame("in.tsv");
        // the reference with a second row needs the columns it changes
        let p_col = if dat.get("rsid").is_none() { None } else if dat.get("pval").is_some() { Some("pval") } else if dat.get("p").is_some() { Some("p") } else { None };
        for call in case.calls() {
            let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
            let what = format!("{}/{}", case.name, call.name);
            calls += 1;
            match single_case(&what, &dat, p_col, num("clump_kb"), num("clump_r2"), num("clump_p"), "big") {
                Some(gone) => { if !gone.is_empty() { altered.push(format!("{what}: {}", gone.len())); rows_gone += gone.len(); } }
                None => stopped.push(what),
            }
        }
    }
    eprintln!("clump-single-variant alone, fixtures of ld_clump: {calls} calls, {} with other rows {:?} ({rows_gone} rows not kept), calls that stop {:?}", altered.len(), altered, stopped);
    assert_eq!(calls, 13);
    let (mut key_calls, mut key_altered) = (0, 0);
    for case in golden::cases("clump_") {
        let dat = case.frame("in.tsv");
        if dat.get("id").is_none() || dat.get("rsid").is_none() || dat.get("pval").is_none() { continue; }
        for call in case.calls() {
            let num = |k: &str| call.arg(k).unwrap().parse::<f64>().unwrap();
            key_calls += 1;
            // ld_clump_local takes no ids: the change has nothing to do there
            for run in RUNS {
                let big = panel("big", run);
                let exact = ld_clump_local_run(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&big), run);
                let fixed = ld_clump_local_fixes(&dat, num("clump_kb"), num("clump_r2"), num("clump_p"), Ok(&big), run, single());
                assert!(fixed.0 == exact.0 && fixed.1 == exact.1 && fixed.2.is_empty());
            }
            if single_case(&format!("{}/{}", case.name, call.name), &dat, Some("pval"), num("clump_kb"), num("clump_r2"), num("clump_p"), "big").is_some_and(|g| !g.is_empty()) { key_altered += 1; }
        }
    }
    eprintln!("clump-single-variant alone, bundled key: {key_calls} calls of ld_clump_local with an id column, none altered (the function takes no ids); the same tables through ld_clump: {key_altered} with other rows");
}

/// The public campaigns (MR_FAST_CLUMP_KEYS, as above). The ten traits are one id each with
/// many rows. The table of the genes: the rows that go are exactly the single rows whose
/// variant is not in the panel, found here from the panel's variant file.
#[test]
fn public_keys_with_single_variant() {
    let Ok(dirs) = std::env::var("MR_FAST_CLUMP_KEYS") else { eprintln!("MR_FAST_CLUMP_KEYS is not set: skipped"); return; };
    let run = Run::new(std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1), false);
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = PathBuf::from(dir);
        let clumped = dir.join("work").join("clumped");
        if dir.join("panel").join("EUR.bed").exists() {
            let panel = Panel::open_with(dir.join("panel").join("EUR").to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s));
            let mut names: Vec<String> = std::fs::read_dir(&clumped).unwrap().filter_map(|e| e.ok()).filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".in.tsv").map(|s| s.to_string())).collect();
            names.sort();
            let (mut altered, mut said) = (0, 0);
            for name in &names {
                let dat = read_tsv(&clumped.join(format!("{name}.in.tsv")));
                let local = ld_clump_local_run(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run).0;
                let (local_fixed, _, n1) = ld_clump_local_fixes(&dat, 10000.0, 0.001, 1.0, Ok(&panel), run, single());
                let exact = ld_clump_run(&dat, 10000.0, 0.001, 1.0, &panel, run);
                let (fixed, n2) = ld_clump_fixes(&dat, 10000.0, 0.001, 1.0, &panel, run, single());
                if local_fixed.lines("x") != local.lines("x") || fixed.lines("x") != exact.lines("x") { altered += 1; }
                said += n1.len() + n2.len();
            }
            eprintln!("clump-single-variant alone, {}: {} traits, each through ld_clump_local (as the key) and through ld_clump: {altered} with another result, {said} messages", dir.display(), names.len());
            assert_eq!((altered, said), (0, 0));
        } else if dir.join("panel.bed").exists() {
            let panel = Panel::open_with(dir.join("panel").to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s));
            let dat = read_tsv(&clumped.join("in.tsv"));
            let rsid = names_of(&dat);
            let ids = id_keys(&dat);
            let Some(Value::Dbl(pval, _)) = dat.get("pval") else { panic!("pval") };
            let in_bim: HashSet<String> = std::fs::read_to_string(dir.join("panel.bim")).unwrap().lines().map(|l| l.split_whitespace().nth(1).unwrap().to_string()).collect();
            let singles = single_rows(&dat);
            // what must go: the single rows not in the panel (none has a p-value above 1 or missing)
            assert!(singles.iter().all(|&i| pval[i] <= 1.0));
            let must_go: HashSet<(String, String)> = singles.iter().filter(|&&i| !in_bim.contains(rsid[i].as_ref().unwrap())).map(|&i| (ids[i].clone().unwrap(), rsid[i].clone().unwrap())).collect();
            let pairs = |o: &Outcome| -> Vec<(String, String)> { match &o.value { Ok(Value::Frame(f)) => id_keys(f).into_iter().zip(names_of(f)).map(|(a, b)| (a.unwrap(), b.unwrap())).collect(), other => panic!("{other:?}") } };
            let exact = ld_clump_run(&dat, 10000.0, 0.1, 1.0, &panel, run);
            let (fixed, notes) = ld_clump_fixes(&dat, 10000.0, 0.1, 1.0, &panel, run, single());
            let (was, is) = (pairs(&exact), pairs(&fixed));
            let want: Vec<(String, String)> = was.iter().filter(|r| !must_go.contains(r)).cloned().collect();
            assert_eq!(is, want, "the rows of the exact mode without the single rows that are not in the panel");
            assert_eq!(was.len() - is.len(), must_go.len());
            assert_eq!(notes.len(), must_go.len());
            assert!(notes.iter().all(|n| n.starts_with("mr_fast: clump-single-variant: id ") && n.contains(" is not kept: the variant is not in the panel.")));
            assert_eq!(fixed.warnings, exact.warnings);
            // and the reference: every such id with a second row, in the exact mode
            let reference = ld_clump_run(&with_a_second_row(&dat, "pval"), 10000.0, 0.1, 1.0, &panel, run);
            assert_eq!(pairs(&reference), is, "against the ids with a second row");
            assert_eq!(reference.warnings, fixed.warnings);
            // the plain path gives the same
            let plain_panel = Panel::open_with(dir.join("panel").to_str().unwrap(), Run::PLAIN).unwrap_or_else(|s| panic!("{:?}", s));
            let (plain, plain_notes) = ld_clump_fixes(&dat, 10000.0, 0.1, 1.0, &plain_panel, Run::PLAIN, single());
            assert!(plain.lines("x") == fixed.lines("x") && plain_notes == notes, "the plain path");
            let n_ids: HashSet<&String> = ids.iter().flatten().collect();
            eprintln!("clump-single-variant alone, {}: one call of ld_clump over {} ids ({} rows): {} ids with one row, {} of them not in the panel; {} rows kept in the exact mode, {} with the change; the rows that went are exactly those {}, {} messages", dir.display(), n_ids.len(), dat.nrow(), singles.len(), must_go.len(), was.len(), is.len(), must_go.len(), notes.len());
        } else {
            eprintln!("{}: no panel, skipped", dir.display());
        }
    }
}
