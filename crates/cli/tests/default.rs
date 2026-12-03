// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The default mode on the command line, and its two changes that are made there:
//! `seed-per-pair` and `pair-isolation` (docs/notes/cli.md). Follows no original.
//!
//! The test of both is one statement: what the default mode writes for a unit (a pair of
//! `id.exposure` and `id.outcome`, or an id of the clumping table) is what the exact mode
//! writes for a table that holds the rows of that unit alone, run with the seed that the
//! default mode states for the unit. It is checked for every unit of every table of the
//! bundled answer key, and of the public keys when MR_FAST_CLI_KEYS names them (the files of
//! `mr()` only with MR_FAST_CLI_KEYS_MR as well; MR_FAST_KEY_ONLY: a part of a name).
//! Then: a unit does not depend on the other units of the table, on their order or on the
//! threads; and each of the two changes alone against the exact mode on the bundled key.
mod common;
use common::{parallel, run, run_raw, scratch, strs};
use fast_base::golden::{self, Call, Case};
use mr_fast_cli::mode::pair_seed;
use mr_fast_cli::tables::{Cell, Raw};
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

// ---- tables and units as the test sees them ----

fn exists(path: &str) -> bool { Path::new(path).exists() }
fn read(path: &str) -> Option<Raw> { if exists(path) { Some(Raw::read(path).unwrap_or_else(|e| panic!("{e}"))) } else { None } }
fn show(c: &Cell) -> String { if c.quoted { format!("\"{}\"", c.text) } else { c.text.clone() } }
fn row(t: &Raw, r: usize) -> Vec<String> { t.cols.iter().map(|c| show(&c[r])).collect() }

/// A table as its lines, and the rows of each unit: the distinct values of the columns `ids`
/// in the order of their first row. The ids of the tables used here are plain words.
struct Split {
    header: String,
    lines: Vec<String>,
    units: Vec<(Vec<String>, Vec<usize>)>,
}
fn split(path: &str, ids: &[&str]) -> Split {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{path}: {e}"));
    let mut lines = text.lines().map(|l| l.to_string());
    let header = lines.next().unwrap_or_default();
    let lines: Vec<String> = lines.filter(|l| !l.is_empty()).collect();
    let unquote = |s: &str| s.trim_matches('"').to_string();
    let at: Vec<usize> = ids.iter().map(|id| header.split('\t').position(|c| unquote(c) == *id).unwrap_or_else(|| panic!("{path}: no column {id}"))).collect();
    let mut units: Vec<(Vec<String>, Vec<usize>)> = Vec::new();
    for (i, l) in lines.iter().enumerate() {
        let f: Vec<&str> = l.split('\t').collect();
        let k: Vec<String> = at.iter().map(|&j| unquote(f[j])).collect();
        match units.iter_mut().find(|u| u.0 == k) { Some(u) => u.1.push(i), None => units.push((k, vec![i])) }
    }
    Split { header, lines, units }
}
impl Split {
    fn write(&self, path: &Path, rows: &[usize]) {
        std::fs::write(path, std::iter::once(&self.header).chain(rows.iter().map(|&i| &self.lines[i])).map(|l| format!("{l}\n")).collect::<String>()).expect("a table of one unit");
    }
}

/// The rows of a table of the default mode that belong to a unit, without the column `seed`
/// (which must hold `seed` in each of them).
fn rows_of(t: &Raw, ids: &[(&str, &str)], seed: Option<i32>) -> Result<(Vec<String>, Vec<Vec<String>>), String> {
    if t.names.is_empty() { return Ok((Vec::new(), Vec::new())); }
    let cols: Vec<&Vec<Cell>> = ids.iter().map(|(n, _)| t.col(n).ok_or_else(|| format!("no column {n}"))).collect::<Result<_, _>>()?;
    let mine: Vec<usize> = (0..t.nrow()).filter(|&r| ids.iter().zip(&cols).all(|((_, v), c)| c[r].text == *v)).collect();
    let mut names = t.names.clone();
    let mut rows: Vec<Vec<String>> = mine.iter().map(|&r| row(t, r)).collect();
    if let Some(s) = seed {
        if names.last().map(|n| n.as_str()) != Some("seed") { return Err("the last column is not seed".into()); }
        names.pop();
        for r in rows.iter_mut() { let got = r.pop().unwrap(); if got != s.to_string() { return Err(format!("seed {got}, expected {s}")); } }
    }
    Ok((names, rows))
}

/// The rows of a unit in a table of the default mode against the table the exact mode wrote
/// for the unit alone: the same fields, column by column; a column that only other units
/// have is `NA`. No table from the exact mode (it stopped, or returned NULL): no rows.
fn same_rows(what: &str, got: &(Vec<String>, Vec<Vec<String>>), exact: Option<&Raw>) -> Result<(), String> {
    let (names, rows) = got;
    let Some(exact) = exact.filter(|t| !t.names.is_empty()) else {
        return if rows.is_empty() { Ok(()) } else { Err(format!("{what}: {} rows, the exact mode wrote none", rows.len())) };
    };
    if rows.len() != exact.nrow() { return Err(format!("{what}: {} rows, the exact mode wrote {}", rows.len(), exact.nrow())); }
    if rows.is_empty() { return Ok(()); }
    for n in &exact.names { if !names.contains(n) { return Err(format!("{what}: no column {n}")); } }
    let mut used = vec![0usize; exact.names.len()];
    for (j, n) in names.iter().enumerate() {
        // a name that is there twice: its columns in their order
        let place = exact.names.iter().enumerate().filter(|(_, m)| *m == n).map(|(k, _)| k).nth(names[..j].iter().filter(|m| *m == n).count());
        for (r, fields) in rows.iter().enumerate() {
            let want = match place { Some(k) => { used[k] = 1; show(&exact.cols[k][r]) } None => "NA".to_string() };
            if fields[j] != want { return Err(format!("{what}: row {} of the unit, column {n}: {}, the exact mode wrote {want}", r + 1, fields[j])); }
        }
    }
    if used.iter().any(|&u| u == 0) { return Err(format!("{what}: a column of the exact mode is missing")); }
    Ok(())
}

/// The warnings and the error of each call of a run of the exact mode, from its log:
/// (the R call, kind, text with its line ends as `\n`).
fn said_exact(log: &str) -> Vec<(String, String, String)> {
    let mut out: Vec<(String, String, String)> = Vec::new();
    let mut call = String::new();
    let mut open = false;
    for line in log.lines() {
        if let Some(c) = line.strip_prefix("call: ") { call = c.to_string(); open = false; }
        else if let Some(w) = line.strip_prefix("Warning: ") { out.push((call.clone(), "warning".into(), w.to_string())); open = true; }
        else if let Some(e) = line.strip_prefix("Error: ") { out.push((call.clone(), "error".into(), e.to_string())); open = true; }
        else if ["mr_fast", "wrote: ", "exit status: ", "mode: ", "seed: ", "command: ", "PLINK exit status: "].iter().any(|p| line.starts_with(p)) { open = false; }
        else if open { let last = out.last_mut().unwrap(); last.2.push_str("\\n"); last.2.push_str(line); }
    }
    out
}
/// The text of a field: a quote inside a field in quotes is written twice.
fn unquoted(c: &Cell) -> String { if c.quoted { c.text.replace("\"\"", "\"") } else { c.text.clone() } }
/// The lines of `PREFIX.messages.tsv` of a unit: (analysis, kind, text).
fn said_default(messages: &Raw, ids: &[(&str, &str)]) -> Vec<(String, String, String)> {
    let col = |n: &str| messages.col(n).unwrap_or_else(|| panic!("messages.tsv has no column {n}"));
    (0..messages.nrow()).filter(|&r| ids.iter().all(|(n, v)| col(n)[r].text == *v))
        .map(|r| (col("analysis")[r].text.clone(), col("kind")[r].text.clone(), unquoted(&col("text")[r]))).collect()
}

/// The default mode with the two changes of the command line and no other: what these tests
/// run, so that they say the same when the corrections inside the library are on.
fn two_only() -> Vec<String> { strs(&["--without", &all_but(&["seed-per-pair", "pair-isolation"])]) }
/// The names of the changes that say they altered a unit in a call (the lines of the kind
/// `changed` start with the name), and the other lines.
fn changed_and_said(lines: Vec<(String, String, String)>) -> (Vec<String>, Vec<(String, String, String)>) {
    let names = lines.iter().filter(|l| l.1 == "changed").map(|l| l.2.split(": ").next().unwrap_or("").to_string()).collect();
    (names, lines.into_iter().filter(|l| l.1 != "changed").collect())
}
/// The rule of the default mode with every change on: a unit differs from the exact mode on
/// the unit alone where, and only where, a line `changed` names a change for it. A difference
/// without such a line fails, and so does a line without a difference. The one exception is
/// `presso-sample-one`, whose line says that the result is the original's (only the random
/// stream is left in another state).
fn judge(what: &str, changed: &[String], difference: Option<String>) -> Result<(), String> {
    for n in changed { if !mr_fixes::ALL.iter().any(|f| f.name == n) { return Err(format!("{what}: a line `changed` of the unknown change {n}")); } }
    let altering: Vec<&String> = changed.iter().filter(|n| *n != "presso-sample-one").collect();
    match (altering.is_empty(), difference) {
        (true, Some(d)) => Err(format!("{d} (and no line `changed`)")),
        (false, None) => Err(format!("{what}: a line `changed` ({}) and no difference from the exact mode", altering.iter().map(|s| s.as_str()).collect::<Vec<_>>().join(", "))),
        (false, Some(_)) => { CHANGED.with(|c| c.set(c.get() + 1)); Ok(()) }
        _ => Ok(()),
    }
}
thread_local! {
    /// How many units and calls of the run at hand differed from the exact mode with a line
    /// `changed` that says so (a run is made on one thread).
    static CHANGED: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}
fn changed_so_far() -> usize { CHANGED.with(|c| c.replace(0)) }
fn all_but(keep: &[&str]) -> String { mr_fixes::ALL.iter().map(|f| f.name).filter(|n| !keep.contains(n)).collect::<Vec<_>>().join(",") }

// ---- mr ----

const MR_FILES: [(&str, &str); 7] = [("mr", "mr("), ("heterogeneity", "mr_heterogeneity("), ("pleiotropy", "mr_pleiotropy_test("), ("singlesnp", "mr_singlesnp("),
    ("leaveoneout", "mr_leaveoneout("), ("directionality", "directionality_test("), ("steiger_filtering", "steiger_filtering(")];

/// `mr_fast mr` on a table in the default mode against the exact mode on each pair alone.
/// `options`: what is asked for (no `--dat`, `--out`, `--seed`, `--exact`). The analyses
/// asked for in one run must draw no random numbers when there are several of them, because
/// the exact mode runs them on one stream and the default mode starts each from the seed.
/// Returns the number of pairs compared.
fn mr_pairs_alone(dat: &str, options: &[String], seed: Option<&str>, dir: &Path, name: &str, full: bool) -> Result<(usize, usize), String> {
    changed_so_far();
    let d = dir.join(format!("{name}.default")).to_str().unwrap().to_string();
    let mut args = strs(&["mr", "--dat", dat]);
    if let Some(s) = seed { args.extend(strs(&["--seed", s])); }
    args.extend(options.iter().cloned());
    if !full { args.extend(two_only()); }
    let (ran, stderr) = run(&args, &d);
    if ran.status != 0 && ran.status != 1 { return Err(format!("default mode: exit status {}: {stderr}", ran.status)); }
    let messages = read(&format!("{d}.messages.tsv")).ok_or("no messages.tsv")?;
    let parts = split(dat, &["id.exposure", "id.outcome"]);
    let base: i32 = seed.map(|s| s.parse().unwrap()).unwrap_or(1);
    let any_error = messages.col("kind").map(|c| c.iter().any(|k| k.text == "error")).unwrap_or(false);
    let mut rows_seen: BTreeMap<&str, usize> = BTreeMap::new();
    for (k, (ids, rows)) in parts.units.iter().enumerate() {
        let s = pair_seed(base, &ids[0], &ids[1]);
        let one = dir.join(format!("{name}.pair{k}.tsv"));
        parts.write(&one, rows);
        let e = dir.join(format!("{name}.pair{k}")).to_str().unwrap().to_string();
        let mut args = strs(&["mr", "--exact", "--seed", &s.to_string(), "--dat", one.to_str().unwrap()]);
        args.extend(options.iter().cloned());
        let (exact, _) = run(&args, &e);
        let key = [("id.exposure", ids[0].as_str()), ("id.outcome", ids[1].as_str())];
        let what = |a: &str| format!("pair {} {} ({a})", ids[0], ids[1]);
        // what the exact mode said, under the names of the analyses
        let said: Vec<(String, String, String)> = said_exact(&std::fs::read_to_string(format!("{e}.log")).map_err(|e| e.to_string())?).into_iter()
            .map(|(call, kind, text)| (MR_FILES.iter().find(|(_, c)| call.starts_with(c)).map(|(n, _)| n.to_string()).unwrap_or(call), kind, text)).collect();
        if (exact.status == 3) != said.iter().any(|m| m.1 == "error") { return Err(format!("{}: exit status {} of the exact mode", what("status"), exact.status)); }
        let here = said_default(&messages, &key);
        for (analysis, _) in MR_FILES {
            let of = |v: &[(String, String, String)]| v.iter().filter(|m| m.0 == analysis).cloned().collect::<Vec<_>>();
            let (changed, mine) = changed_and_said(of(&here));
            let mut difference = if mine != of(&said) { Some(format!("{}: messages.tsv has {mine:?}, the exact mode said {:?}", what(analysis), of(&said))) } else { None };
            let (default_table, exact_table) = (read(&format!("{d}.{analysis}.tsv")), read(&format!("{e}.{analysis}.tsv")));
            match default_table {
                None => if exact_table.is_some() { return Err(format!("{}: no table in the default mode", what(analysis))); },
                Some(t) => {
                    let got = rows_of(&t, &key, Some(s)).map_err(|m| format!("{}: {m}", what(analysis)))?;
                    *rows_seen.entry(analysis).or_insert(0) += got.1.len();
                    if let Err(m) = same_rows(&what(analysis), &got, exact_table.as_ref()) { difference.get_or_insert(m); }
                }
            }
            judge(&what(analysis), &changed, difference)?;
        }
    }
    // every row of the default mode belongs to a pair
    for (analysis, n) in rows_seen { let t = read(&format!("{d}.{analysis}.tsv")).unwrap(); if t.nrow() != n { return Err(format!("{analysis}: {} rows, {n} of them of the pairs", t.nrow())); } }
    if ran.status != any_error as i32 { return Err(format!("exit status {} of the default mode, a pair stopped: {any_error}", ran.status)); }
    Ok((parts.units.len(), changed_so_far()))
}

/// The options of `mr_fast mr` for a call of the key (without `--dat`, the seed and the
/// mode), as `key.rs` gives them; None for a call the command cannot express.
fn mr_options(call: &Call) -> Option<Vec<String>> {
    let mut args = Vec::new();
    let pass = |args: &mut Vec<String>, names: &[&str]| {
        for (k, v) in &call.args { if names.contains(&k.as_str()) { args.push(format!("--{}", k.replace('_', "-"))); args.push(v.clone()); } }
    };
    pass(&mut args, &["nboot", "phi", "penk", "alpha"]);
    let known: &[&str] = match call.function.as_str() {
        "mr" | "mr_heterogeneity" => &["method_list"],
        "mr_singlesnp" => &["single_method", "all_method"],
        "mr_leaveoneout" => &["method"],
        _ => &[],
    };
    if call.args.iter().any(|(k, _)| !known.contains(&k.as_str()) && !["nboot", "phi", "penk", "alpha"].contains(&k.as_str())) { return None; }
    match call.function.as_str() {
        "mr" => pass(&mut args, &["method_list"]),
        "mr_heterogeneity" => {
            args.extend(strs(&["--mr", "false", "--heterogeneity"]));
            if let Some(l) = call.arg("method_list") { args.extend(strs(&["--heterogeneity-method-list", l])); }
        }
        "mr_pleiotropy_test" => args.extend(strs(&["--mr", "false", "--pleiotropy"])),
        "mr_singlesnp" => { args.extend(strs(&["--mr", "false", "--singlesnp"])); pass(&mut args, &["single_method", "all_method"]); }
        "mr_leaveoneout" => {
            args.extend(strs(&["--mr", "false", "--leaveoneout"]));
            if let Some(m) = call.arg("method") { args.extend(strs(&["--leaveoneout-method", m])); }
        }
        "directionality_test" => args.extend(strs(&["--mr", "false", "--directionality"])),
        "steiger_filtering" => args.extend(strs(&["--mr", "false", "--steiger-filtering"])),
        _ => return None,
    }
    Some(args)
}
fn seed_of(case: &Case, call: &Call) -> Option<String> {
    let t = case.table("calls.tsv");
    let i = t.col("call").unwrap().iter().position(|c| *c == call.name).unwrap();
    Some(t.col("seed").unwrap()[i].clone()).filter(|s| !s.is_empty() && s != "NA")
}
fn jobs(prefix: &str) -> Vec<(Case, Call)> {
    let mut jobs = Vec::new();
    for case in golden::cases(prefix) { for call in case.calls() { jobs.push((Case { name: case.name.clone(), dir: case.dir.clone() }, call)); } }
    jobs
}
fn report(what: &str, results: Vec<Result<(usize, usize), String>>, at_least: usize) {
    let different: Vec<&String> = results.iter().filter_map(|r| r.as_ref().err()).collect();
    let units: usize = results.iter().filter_map(|r| r.as_ref().ok()).map(|r| r.0).sum();
    let changed: usize = results.iter().filter_map(|r| r.as_ref().ok()).map(|r| r.1).sum();
    eprintln!("{what}: {} runs of the default mode, {units} units; in {changed} units and calls a line `changed` and a difference from the exact mode on the unit alone, everywhere else equal to it; {} runs different", results.len(), different.len());
    for d in different.iter().take(30) { eprintln!("  DIFFERENT {d}"); }
    assert!(different.is_empty());
    assert!(units >= at_least, "{units} units");
}

/// The name of a run: the two changes of the command line alone, or every change.
fn tag(full: bool) -> &'static str { if full { "full" } else { "two" } }
fn mode_words(full: bool) -> &'static str { if full { "every change on" } else { "the two changes of the command line" } }

fn mr_group(prefix: &str, full: bool) -> Vec<Result<(usize, usize), String>> {
    let dir = scratch(&format!("default_{}_{prefix}", tag(full)));
    let jobs = jobs(prefix);
    parallel(jobs.len(), &|i| {
        let (case, call) = &jobs[i];
        let Some(options) = mr_options(call) else { return Ok((0, 0)) };
        let at = dir.join(&case.name);
        std::fs::create_dir_all(&at).unwrap();
        mr_pairs_alone(case.dir.join("dat.tsv").to_str().unwrap(), &options, seed_of(case, call).as_deref(), &at, &call.name, full).map_err(|e| format!("{}/{}: {e}", case.name, call.name))
    })
}

/// Every call of `mr()` of the bundled key: each pair of its table in the default mode is the
/// exact mode on the pair alone with the seed of the pair.
#[test]
#[ignore = "full tier (a release, and every change to a result path): cargo test --release --workspace -- --include-ignored"]
fn mr_each_pair_is_the_exact_mode_on_the_pair_alone() { report("bundled key `mr_`", mr_group("mr_", false), 95); }
/// With every change on: the same, but for the pairs and calls that a line `changed` names.
#[test]
#[ignore = "full tier (a release, and every change to a result path): cargo test --release --workspace -- --include-ignored"]
fn mr_with_every_change() { report("bundled key `mr_`, every change on", mr_group("mr_", true), 95); }

/// The same for the heterogeneity, pleiotropy, single-SNP, leave-one-out and Steiger calls.
#[test]
fn sensitivity_each_pair_is_the_exact_mode_on_the_pair_alone() { report("bundled key `sens_`", mr_group("sens_", false), 182); }
#[test]
fn sensitivity_with_every_change() { report("bundled key `sens_`, every change on", mr_group("sens_", true), 182); }

// ---- presso ----

/// `mr_fast presso` in the default mode against the exact mode on each pair alone.
fn presso_pairs_alone(dat: &str, options: &[String], seed: Option<&str>, dir: &Path, name: &str, full: bool) -> Result<(usize, usize), String> {
    changed_so_far();
    let d = dir.join(format!("{name}.default")).to_str().unwrap().to_string();
    let mut args = strs(&["presso", "--dat", dat]);
    if let Some(s) = seed { args.extend(strs(&["--seed", s])); }
    args.extend(options.iter().cloned());
    if !full { args.extend(two_only()); }
    let (ran, stderr) = run(&args, &d);
    if ran.status != 0 && ran.status != 1 { return Err(format!("default mode: exit status {}: {stderr}", ran.status)); }
    let wrapper = options.iter().any(|o| o == "--run-mr-presso");
    let messages = read(&format!("{d}.messages.tsv")).ok_or("no messages.tsv")?;
    let tables: Vec<Raw> = ["presso", "presso_global", "presso_outliers"].iter().map(|t| read(&format!("{d}.{t}.tsv")).ok_or_else(|| format!("no {t}.tsv"))).collect::<Result<_, _>>()?;
    if tables[1].names.iter().any(|n| n == "message") { return Err("presso_global.tsv has a column message in the default mode".into()); }
    let parts = split(dat, &["id.exposure", "id.outcome"]);
    let base: i32 = seed.map(|s| s.parse().unwrap()).unwrap_or(1);
    let any_error = messages.col("kind").map(|c| c.iter().any(|k| k.text == "error")).unwrap_or(false);
    let mut rows_seen = [0usize; 3];
    for (k, (ids, rows)) in parts.units.iter().enumerate() {
        let s = pair_seed(base, &ids[0], &ids[1]);
        let one = dir.join(format!("{name}.pair{k}.tsv"));
        parts.write(&one, rows);
        let e = dir.join(format!("{name}.pair{k}")).to_str().unwrap().to_string();
        let mut args = strs(&["presso", "--exact", "--seed", &s.to_string(), "--dat", one.to_str().unwrap()]);
        args.extend(options.iter().cloned());
        let (exact, _) = run(&args, &e);
        let key = [("id.exposure", ids[0].as_str()), ("id.outcome", ids[1].as_str())];
        let what = |a: &str| format!("pair {} {} ({a})", ids[0], ids[1]);
        let mut exact_tables: Vec<Option<Raw>> = ["presso", "presso_global", "presso_outliers"].iter().map(|t| read(&format!("{e}.{t}.tsv"))).collect();
        // what the exact mode said of the pair: its warnings, then the message it stopped with
        // (in the column `message`, or the error of run_mr_presso)
        let analysis = if wrapper { "run_mr_presso" } else { "mr_presso" };
        let mut said: Vec<(String, String, String)> = said_exact(&std::fs::read_to_string(format!("{e}.log")).map_err(|e| e.to_string())?).into_iter().map(|(_, kind, text)| (analysis.to_string(), kind, text)).collect();
        if let Some(g) = exact_tables[1].as_mut() {
            let m = g.names.iter().position(|n| n == "message").ok_or("the exact mode wrote no column message")?;
            let stopped: Vec<usize> = (0..g.nrow()).filter(|&r| !(g.cols[m][r].text == "NA" && !g.cols[m][r].quoted)).collect();
            for &r in &stopped { said.push((analysis.to_string(), "error".into(), g.cols[m][r].text.clone())); }
            // the default mode has neither the column nor the rows of the pairs that stopped
            g.names.remove(m);
            g.cols.remove(m);
            for c in g.cols.iter_mut() { let mut r = 0; c.retain(|_| { r += 1; !stopped.contains(&(r - 1)) }); }
        }
        if let Some(o) = exact_tables[2].as_mut() {
            // `row` is the number of the row in the table of the default mode's run
            if let Some(c) = o.names.iter().position(|n| n == "row") { for x in o.cols[c].iter_mut() { let r: usize = x.text.parse().map_err(|_| "row")?; x.text = (rows[r - 1] + 1).to_string(); } }
        }
        let (changed, mine) = changed_and_said(said_default(&messages, &key));
        let mut difference = if said != mine { Some(format!("{}: messages.tsv has {mine:?}, the exact mode said {said:?}", what("messages"))) } else { None };
        let stopped = said.iter().any(|m| m.1 == "error");
        if exact.status != if !stopped { 0 } else if wrapper { 3 } else { 1 } { return Err(format!("{}: exit status {} of the exact mode", what("status"), exact.status)); }
        for (j, t) in ["presso", "presso_global", "presso_outliers"].iter().enumerate() {
            let got = rows_of(&tables[j], &key, Some(s)).map_err(|m| format!("{}: {m}", what(t)))?;
            rows_seen[j] += got.1.len();
            if let Err(m) = same_rows(&what(t), &got, exact_tables[j].as_ref()) { difference.get_or_insert(m); }
        }
        judge(&what("mr_presso"), &changed, difference)?;
    }
    for j in 0..3 { if tables[j].nrow() != rows_seen[j] { return Err(format!("table {j}: {} rows, {} of them of the pairs", tables[j].nrow(), rows_seen[j])); } }
    if ran.status != any_error as i32 { return Err(format!("exit status {} of the default mode, a pair stopped: {any_error}", ran.status)); }
    Ok((parts.units.len(), changed_so_far()))
}

/// Every call of the bundled key of MR-PRESSO, and `mr_presso` with both tests on every table.
#[test]
fn presso_each_pair_is_the_exact_mode_on_the_pair_alone() { presso_bundled(false); }
#[test]
fn presso_with_every_change() { presso_bundled(true); }
fn presso_bundled(full: bool) {
    let dir = scratch(&format!("default_{}_presso_", tag(full)));
    let mut list: Vec<(String, String, Vec<String>, Option<String>)> = Vec::new();
    for (case, call) in jobs("presso_") {
        let mut options = Vec::new();
        for (k, v) in &call.args { if ["NbDistribution", "SignifThreshold"].contains(&k.as_str()) { options.extend(strs(&[&format!("--{k}"), v])); } }
        let seed = seed_of(&case, &call).or(call.arg("global_seed").filter(|s| *s != "NA").map(|s| s.to_string()));
        match call.function.as_str() {
            "mr_presso" => {
                for (k, v) in &call.args { if ["OUTLIERtest", "DISTORTIONtest"].contains(&k.as_str()) { options.extend(strs(&[&format!("--{k}"), v])); } }
                options.push("--all-rows".into());
            }
            "run_mr_presso" => options.push("--run-mr-presso".into()),
            _ => continue,
        }
        list.push((case.name.clone(), call.name.clone(), options, seed));
    }
    for case in golden::cases("presso_") {
        list.push((case.name.clone(), "both_tests".into(), strs(&["--OUTLIERtest", "--DISTORTIONtest", "--NbDistribution", "300"]), None));
    }
    let results = parallel(list.len(), &|i| {
        let (case, name, options, seed) = &list[i];
        let at = dir.join(case);
        std::fs::create_dir_all(&at).unwrap();
        presso_pairs_alone(golden::root().join(case).join("dat.tsv").to_str().unwrap(), options, seed.as_deref(), &at, name, full).map_err(|e| format!("{case}/{name}: {e}"))
    });
    report(&format!("bundled key `presso_`, {}", mode_words(full)), results, 86);
}

// ---- harmonise ----

/// `mr_fast harmonise` in the default mode against the exact mode on each pair of an
/// exposure and an outcome alone. The action of an outcome, when there is one per outcome, is
/// read from what the exact mode wrote for the whole table.
fn harmonise_pairs_alone(exposure: &str, outcome: &str, action: &str, dir: &Path, name: &str, full: bool) -> Result<(usize, usize), String> {
    changed_so_far();
    let d = dir.join(format!("{name}.default")).to_str().unwrap().to_string();
    let (ran, stderr) = run(&[strs(&["harmonise", "--exposure", exposure, "--outcome", outcome, "--action", action]), if full { Vec::new() } else { two_only() }].concat(), &d);
    let w = dir.join(format!("{name}.whole")).to_str().unwrap().to_string();
    let (whole, _) = run(&strs(&["harmonise", "--exact", "--exposure", exposure, "--outcome", outcome, "--action", action]), &w);
    let has = |file: &str, col: &str| std::fs::read_to_string(file).ok().and_then(|t| t.lines().next().map(|h| h.split('\t').any(|c| c.trim_matches('"') == col))).unwrap_or(false);
    let apart = has(exposure, "SNP") && has(outcome, "SNP") && has(exposure, "id.exposure") && has(outcome, "id.outcome");
    let several = action.contains(',');
    // tables that cannot be taken apart by id are one unit: the call as a whole
    if !apart { return if (ran.status == 1) == (whole.status == 3) { Ok((0, 0)) } else { Err(format!("exit status {} for tables that cannot be taken apart, {} in the exact mode", ran.status, whole.status)) }; }
    // several actions, and the exact mode stopped on the whole table: which outcome has which
    // action cannot be read from it
    if several && whole.status != 0 { return Ok((0, 0)); }
    if ran.status != 0 && ran.status != 1 { return Err(format!("default mode: exit status {}: {stderr}", ran.status)); }
    let messages = read(&format!("{d}.messages.tsv")).ok_or("no messages.tsv")?;
    let table = read(&format!("{d}.harmonised.tsv")).ok_or("no harmonised.tsv")?;
    let (e, o) = (split(exposure, &["id.exposure", "SNP"]), split(outcome, &["id.outcome", "SNP"]));
    // the exposures and outcomes in the order of their first rows, with their rows and variants
    let by_id = |s: &Split| -> Vec<(String, Vec<usize>, Vec<String>)> {
        let mut v: Vec<(String, Vec<usize>, Vec<String>)> = Vec::new();
        for (k, rows) in &s.units {
            match v.iter_mut().find(|x| x.0 == k[0]) { Some(x) => { x.1.extend(rows); x.2.push(k[1].clone()); } None => v.push((k[0].clone(), rows.clone(), vec![k[1].clone()])) }
        }
        for x in v.iter_mut() { x.1.sort(); }
        v
    };
    let (es, os) = (by_id(&e), by_id(&o));
    let action_of = |id: &str| -> String {
        if !several { return action.to_string(); }
        let t = read(&format!("{w}.harmonised.tsv")).unwrap();
        let r = (0..t.nrow()).find(|&r| t.col("id.outcome").unwrap()[r].text == id);
        match r { Some(r) => t.col("action").unwrap()[r].text.clone(), None => action.split(',').next().unwrap().to_string() }
    };
    let any_error = messages.col("kind").map(|c| c.iter().any(|k| k.text == "error")).unwrap_or(false);
    let (mut n, mut rows_seen) = (0, 0);
    for (ke, (eid, erows, esnps)) in es.iter().enumerate() {
        for (ko, (oid, orows, osnps)) in os.iter().enumerate() {
            if !esnps.iter().any(|s| osnps.contains(s)) { continue; }
            let (fe, fo) = (dir.join(format!("{name}.e{ke}.tsv")), dir.join(format!("{name}.o{ko}.tsv")));
            e.write(&fe, erows);
            o.write(&fo, orows);
            let x = dir.join(format!("{name}.e{ke}o{ko}")).to_str().unwrap().to_string();
            let l = if action.contains('L') && !action_of(oid).contains('L') { "L" } else { "" };
            let (exact, _) = run(&strs(&["harmonise", "--exact", "--exposure", fe.to_str().unwrap(), "--outcome", fo.to_str().unwrap(), "--action", &format!("{}{l}", action_of(oid))]), &x);
            let key = [("id.exposure", eid.as_str()), ("id.outcome", oid.as_str())];
            let what = format!("pair {eid} {oid}");
            let said: Vec<(String, String, String)> = said_exact(&std::fs::read_to_string(format!("{x}.log")).map_err(|e| e.to_string())?).into_iter().map(|(_, kind, text)| ("harmonise_data".to_string(), kind, text)).collect();
            let _ = exact;
            let (changed, mine) = changed_and_said(said_default(&messages, &key));
            let mut difference = if said != mine { Some(format!("{what}: messages.tsv has {mine:?}, the exact mode said {said:?}")) } else { None };
            let got = rows_of(&table, &key, None).map_err(|m| format!("{what}: {m}"))?;
            rows_seen += got.1.len();
            if let Err(m) = same_rows(&what, &got, read(&format!("{x}.harmonised.tsv")).as_ref()) { difference.get_or_insert(m); }
            judge(&what, &changed, difference)?;
            n += 1;
        }
    }
    if n > 0 && table.nrow() != rows_seen { return Err(format!("{} rows, {rows_seen} of them of the pairs", table.nrow())); }
    if n > 0 && ran.status != any_error as i32 { return Err(format!("exit status {} of the default mode, a pair stopped: {any_error}", ran.status)); }
    Ok((n, changed_so_far()))
}

#[test]
fn harmonise_each_pair_is_the_exact_mode_on_the_pair_alone() { harmonise_bundled(false); }
#[test]
fn harmonise_with_every_change() { harmonise_bundled(true); }
fn harmonise_bundled(full: bool) {
    let dir = scratch(&format!("default_{}_harmonise_", tag(full)));
    let jobs = jobs("harmonise_");
    let results = parallel(jobs.len(), &|i| {
        let (case, call) = &jobs[i];
        if call.function != "harmonise_data" { return Ok((0, 0)); }
        let l = if call.arg("action_type") == Some("integer") { "L" } else { "" };
        let action = call.arg("action").unwrap().split(',').map(|a| format!("{a}{l}")).collect::<Vec<_>>().join(",");
        let at = dir.join(&case.name);
        std::fs::create_dir_all(&at).unwrap();
        harmonise_pairs_alone(case.dir.join("exposure.tsv").to_str().unwrap(), case.dir.join("outcome.tsv").to_str().unwrap(), &action, &at, &call.name, full).map_err(|e| format!("{}/{}: {e}", case.name, call.name))
    });
    report(&format!("bundled key `harmonise_`, {}", mode_words(full)), results, 40);
}

// ---- clump ----

fn panel() -> String { golden::root().join("clump_panel").join("panel").to_str().unwrap().to_string() }

/// `mr_fast clump` (ld_clump) in the default mode against the exact mode on each id alone.
fn clump_ids_alone(bfile: &str, input: &str, options: &[String], dir: &Path, name: &str, full: bool) -> Result<(usize, usize), String> {
    changed_so_far();
    let d = dir.join(format!("{name}.default")).to_str().unwrap().to_string();
    let mut args = strs(&["clump", "--bfile", bfile, "--in", input]);
    args.extend(options.iter().cloned());
    if !full { args.extend(two_only()); }
    let (ran, stderr) = run(&args, &d);
    if ran.status != 0 && ran.status != 1 { return Err(format!("default mode: exit status {}: {stderr}", ran.status)); }
    let messages = read(&format!("{d}.messages.tsv")).ok_or("no messages.tsv")?;
    let table = read(&format!("{d}.clumped.tsv")).ok_or("no clumped.tsv")?;
    let parts = split(input, &["id"]);
    let any_error = messages.col("kind").map(|c| c.iter().any(|k| k.text == "error")).unwrap_or(false);
    let mut rows_seen = 0;
    for (k, (ids, rows)) in parts.units.iter().enumerate() {
        let one = dir.join(format!("{name}.id{k}.tsv"));
        parts.write(&one, rows);
        let e = dir.join(format!("{name}.id{k}")).to_str().unwrap().to_string();
        let mut args = strs(&["clump", "--exact", "--bfile", bfile, "--in", one.to_str().unwrap()]);
        args.extend(options.iter().cloned());
        let (exact, _) = run(&args, &e);
        let key = [("id", ids[0].as_str())];
        let said: Vec<(String, String, String)> = said_exact(&std::fs::read_to_string(format!("{e}.log")).map_err(|e| e.to_string())?).into_iter().map(|(_, kind, text)| ("ld_clump".to_string(), kind, text)).collect();
        let _ = exact;
        let (changed, mine) = changed_and_said(said_default(&messages, &key));
        let mut difference = if said != mine { Some(format!("id {}: messages.tsv has {mine:?}, the exact mode said {said:?}", ids[0])) } else { None };
        let got = rows_of(&table, &key, None).map_err(|m| format!("id {}: {m}", ids[0]))?;
        rows_seen += got.1.len();
        if let Err(m) = same_rows(&format!("id {}", ids[0]), &got, read(&format!("{e}.clumped.tsv")).as_ref()) { difference.get_or_insert(m); }
        judge(&format!("id {}", ids[0]), &changed, difference)?;
    }
    if table.nrow() != rows_seen { return Err(format!("{} rows, {rows_seen} of them of the ids", table.nrow())); }
    if ran.status != any_error as i32 { return Err(format!("exit status {} of the default mode, an id stopped: {any_error}", ran.status)); }
    Ok((parts.units.len(), changed_so_far()))
}

/// The tables of the bundled key that have a column id, each with the arguments of its calls,
/// and a table of every variant of the panel under 40 ids.
#[test]
fn clump_each_id_is_the_exact_mode_on_the_id_alone() { clump_bundled(false); }
#[test]
fn clump_with_every_change() { clump_bundled(true); }
fn clump_bundled(full: bool) {
    let dir = scratch(&format!("default_{}_clump_", tag(full)));
    let mut list: Vec<(String, String, Vec<String>)> = Vec::new();
    for (case, call) in jobs("clump_") {
        let input = case.dir.join("in.tsv");
        if !input.exists() || !std::fs::read_to_string(&input).unwrap().lines().next().unwrap().split('\t').any(|c| c == "id") { continue; }
        let mut options = Vec::new();
        for (k, v) in &call.args { if ["clump_kb", "clump_r2", "clump_p"].contains(&k.as_str()) { options.extend(strs(&[&format!("--{}", k.replace('_', "-")), v])); } }
        list.push((format!("{}.{}", case.name, call.name), input.to_str().unwrap().to_string(), options));
    }
    let bim = std::fs::read_to_string(format!("{}.bim", panel())).unwrap();
    let names: Vec<&str> = bim.lines().filter_map(|l| l.split_whitespace().nth(1)).collect();
    let many = dir.join("many.tsv");
    std::fs::write(&many, format!("rsid\tpval\tid\n{}", names.iter().enumerate().map(|(i, n)| format!("{n}\t{}e-{}\tid{}\n", 1 + i % 9, 1 + (i * 7) % 23, (i * 13) % 40)).collect::<String>())).unwrap();
    list.push(("many".into(), many.to_str().unwrap().to_string(), strs(&["--clump-r2", "0.1", "--clump-p", "1", "--clump-kb", "250"])));
    let results = parallel(list.len(), &|i| {
        let (name, input, options) = &list[i];
        clump_ids_alone(&panel(), input, options, &dir, name, full).map_err(|e| format!("{name}: {e}"))
    });
    report(&format!("bundled key `clump_`, {}", mode_words(full)), results, 60);
}

// ---- the commands without units: mv, and clump with ld_clump_local ----

/// A call that is one unit as a whole (`mv`, `clump --function ld_clump_local`): the default
/// mode against the exact mode on the same input. The lines of the changes are on stderr,
/// `mr_fast: <name>: ...`; the same rule holds as for the units.
fn whole_call(args: &[String], dir: &Path, name: &str) -> Result<(usize, usize), String> {
    changed_so_far();
    let files = |out: &str| -> BTreeMap<String, Vec<u8>> {
        std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok()).filter_map(|e| {
            let f = e.file_name().to_string_lossy().into_owned();
            let suffix = f.strip_prefix(&format!("{out}."))?.to_string();
            if suffix == "log" { None } else { Some((suffix, std::fs::read(e.path()).unwrap())) }
        }).collect()
    };
    let (e, d) = (format!("{name}.exact"), format!("{name}.default"));
    let (exact, _) = run(&[args.to_vec(), strs(&["--exact"])].concat(), dir.join(&e).to_str().unwrap());
    let (default, stderr) = run(args, dir.join(&d).to_str().unwrap());
    let changed: Vec<String> = stderr.lines().filter_map(|l| l.strip_prefix("mr_fast: ")).filter_map(|l| mr_fixes::ALL.iter().find(|f| l.starts_with(&format!("{}: ", f.name))).map(|f| f.name.to_string())).collect();
    let difference = if exact.status != default.status { Some(format!("exit status {} in the default mode, {} in the exact mode", default.status, exact.status)) }
        else if exact.messages != default.messages { Some("other warnings or another error than in the exact mode".to_string()) }
        else if files(&e) != files(&d) { Some("other files than in the exact mode".to_string()) }
        else { None };
    judge(name, &changed, difference.map(|m| format!("{name}: {m}")))?;
    Ok((1, changed_so_far()))
}

#[test]
fn mv_with_every_change() {
    let dir = scratch("default_full_mv");
    let mut list: Vec<(String, Vec<String>)> = Vec::new();
    for prefix in ["mv_", "mvh_"] {
        for (case, call) in jobs(prefix) {
            let mut args = strs(&["mv", "--exposures", case.dir.join("exposures.tsv").to_str().unwrap(), "--outcome", case.dir.join("outcome.tsv").to_str().unwrap(), "--function", &call.function]);
            if prefix == "mvh_" && call.function != "mv_harmonise_data" { args.push("--harmonise".into()); }
            for (k, v) in &call.args { if ["harmonise_strictness", "intercept", "instrument_specific", "pval_threshold"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{}", k.replace('_', "-")), v])); } }
            list.push((format!("{}.{}", case.name, call.name), args));
        }
    }
    let results = parallel(list.len(), &|i| whole_call(&list[i].1, &dir, &list[i].0));
    report("bundled keys `mv_` and `mvh_`, every change on (a call is a unit)", results, 418);
}

#[test]
fn ld_clump_local_with_every_change() {
    let dir = scratch("default_full_clump_local");
    let mut list: Vec<(String, Vec<String>)> = Vec::new();
    for (case, call) in jobs("clump_") {
        if call.function != "ld_clump_local" { continue; }
        let mut args = strs(&["clump", "--function", "ld_clump_local", "--bfile", &panel(), "--in", case.dir.join("in.tsv").to_str().unwrap(), "--plink-files"]);
        for (k, v) in &call.args { if ["clump_kb", "clump_r2", "clump_p"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{}", k.replace('_', "-")), v])); } }
        list.push((format!("{}.{}", case.name, call.name), args));
    }
    let results = parallel(list.len(), &|i| whole_call(&list[i].1, &dir, &list[i].0));
    report("bundled key `clump_` with ld_clump_local, every change on (a call is a unit)", results, 45);
}

// ---- a unit does not depend on the other units, their order or the threads ----

/// What a run of the default mode left for each unit: every row of every table and of
/// messages.tsv, by the ids of the unit (the first `ids` fields that name it).
fn by_unit(out: &str, tables: &[&str], ids: &[&str]) -> BTreeMap<Vec<String>, Vec<String>> {
    let mut map: BTreeMap<Vec<String>, Vec<String>> = BTreeMap::new();
    for t in tables.iter().chain(&["messages"]) {
        let Some(table) = read(&format!("{out}.{t}.tsv")) else { panic!("{out}.{t}.tsv is not there") };
        if table.names.is_empty() { continue; }
        let at: Vec<usize> = ids.iter().map(|n| table.names.iter().position(|m| m == n).unwrap_or_else(|| panic!("{t}: no column {n}"))).collect();
        let row_col = table.names.iter().position(|n| n == "row" && *t == "presso_outliers");
        for r in 0..table.nrow() {
            let mut fields = row(&table, r);
            // the number of a row in the input changes with the input; the variant is named beside it
            if let Some(c) = row_col { fields[c] = "-".into(); }
            map.entry(at.iter().map(|&j| table.cols[j][r].text.clone()).collect()).or_default().push(format!("{t}: {} | {}", table.names.join("\t"), fields.join("\t")));
        }
    }
    map
}

/// The lines of a table (after its header) in another arrangement.
fn rearranged(path: &str, to: &Path, order: &dyn Fn(usize, &Split) -> Vec<usize>, k: usize, ids: &[&str]) {
    let s = split(path, ids);
    s.write(to, &order(k, &s));
}

fn independence(command: &str, dat_option: &str, dat: &str, options: &[&str], tables: &[&str], ids: &[&str], dir: &Path) -> usize {
    let s = split(dat, ids);
    let n = s.units.len();
    assert!(n >= 3, "{dat}: {n} units");
    let run_on = |file: &str, more: &[&str], name: &str| -> BTreeMap<Vec<String>, Vec<String>> {
        let out = dir.join(name).to_str().unwrap().to_string();
        let mut args = strs(&[command, dat_option, file]);
        args.extend(strs(options));
        args.extend(strs(more));
        let (ran, stderr) = run(&args, &out);
        assert!(ran.status == 0 || ran.status == 1, "{name}: {stderr}");
        by_unit(&out, tables, ids)
    };
    let whole = run_on(dat, &[], "whole");
    assert!(whole.len() >= 3, "{dat}: {} units have rows", whole.len());
    // the threads
    for (name, more) in [("plain", &["--plain"][..]), ("t1", &["--threads", "1"][..]), ("t4", &["--threads", "4"][..]), ("t7", &["--threads", "7"][..])] {
        assert!(run_on(dat, more, name) == whole, "{dat}: {name} differs");
    }
    // the units in the opposite order; the rows of the units dealt into one another (the rows of
    // a unit keep their order); the table in two files; every unit alone; all but one
    let reversed: &dyn Fn(usize, &Split) -> Vec<usize> = &|_, s| s.units.iter().rev().flat_map(|u| u.1.clone()).collect();
    let dealt: &dyn Fn(usize, &Split) -> Vec<usize> = &|_, s| {
        let longest = s.units.iter().map(|u| u.1.len()).max().unwrap_or(0);
        (0..longest).flat_map(|j| s.units.iter().rev().filter_map(move |u| u.1.get(j).copied())).collect()
    };
    let half: &dyn Fn(usize, &Split) -> Vec<usize> = &|k, s| s.units.iter().enumerate().filter(|(i, _)| i % 2 == k).flat_map(|(_, u)| u.1.clone()).collect();
    let alone: &dyn Fn(usize, &Split) -> Vec<usize> = &|k, s| s.units[k].1.clone();
    let without: &dyn Fn(usize, &Split) -> Vec<usize> = &|k, s| s.units.iter().enumerate().filter(|(i, _)| *i != k).flat_map(|(_, u)| u.1.clone()).collect();
    let mut compared = 0;
    for (name, order, count) in [("reversed", reversed, 1), ("dealt", dealt, 1), ("half", half, 2), ("alone", alone, n), ("without", without, n.min(3))] {
        let mut together: BTreeMap<Vec<String>, Vec<String>> = BTreeMap::new();
        for k in 0..count {
            let file = dir.join(format!("{name}{k}.tsv"));
            rearranged(dat, &file, order, k, ids);
            let got = run_on(file.to_str().unwrap(), &["--threads", "3"], &format!("{name}{k}"));
            for (unit, rows) in &got { assert!(whole.get(unit) == Some(rows), "{dat}: the unit {unit:?} differs in `{name}{k}`\n{rows:#?}\n{:#?}", whole.get(unit)); compared += 1; }
            together.extend(got);
        }
        if name != "without" { assert!(together == whole, "{dat}: `{name}` does not give every unit"); }
    }
    compared
}

#[test]
fn a_pair_does_not_depend_on_the_other_pairs_their_order_or_the_threads() {
    let dir = scratch("default_independence");
    let g = |case: &str| golden::root().join(case).join("dat.tsv").to_str().unwrap().to_string();
    let sub = |name: &str| { let d = dir.join(name); std::fs::create_dir_all(&d).unwrap(); d };
    let mut n = 0;
    // methods that draw, in every analysis that takes methods
    let all: &[&str] = &["--seed", "11", "--nboot", "40", "--method-list", "mr_ivw,mr_weighted_median,mr_simple_mode,mr_egger_regression_bootstrap,mr_two_sample_ml,mr_sign",
        "--heterogeneity", "--pleiotropy", "--singlesnp", "--all-method", "mr_ivw,mr_weighted_mode", "--leaveoneout", "--leaveoneout-method", "mr_simple_median", "--directionality", "--steiger-filtering"];
    let mr_tables = ["mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "directionality", "steiger_filtering"];
    let pair = ["id.exposure", "id.outcome"];
    for case in ["mr_multi_pairs", "sens_multi_pairs", "mr_multi_pairs_shuffled"] {
        n += independence("mr", "--dat", &g(case), all, &mr_tables, &pair, &sub(case));
    }
    let presso_tables = ["presso", "presso_global", "presso_outliers"];
    n += independence("presso", "--dat", &g("presso_multi_pairs_wrapper"), &["--OUTLIERtest", "--DISTORTIONtest", "--NbDistribution", "200", "--seed", "3"], &presso_tables, &pair, &sub("presso"));
    n += independence("presso", "--dat", &g("presso_multi_pairs_wrapper"), &["--run-mr-presso", "--NbDistribution", "200"], &presso_tables, &pair, &sub("presso_wrapper"));
    // clumping: the ids of a table of every variant of the panel
    let bim = std::fs::read_to_string(format!("{}.bim", panel())).unwrap();
    let names: Vec<&str> = bim.lines().filter_map(|l| l.split_whitespace().nth(1)).collect();
    let many = dir.join("clump.in.tsv");
    std::fs::write(&many, format!("rsid\tpval\tid\n{}", names.iter().enumerate().map(|(i, n)| format!("{n}\t{}e-{}\tid{}\n", 1 + i % 9, 1 + (i * 7) % 23, (i * 13) % 7)).collect::<String>())).unwrap();
    n += independence("clump", "--in", many.to_str().unwrap(), &["--bfile", &panel(), "--clump-r2", "0.1", "--clump-p", "1", "--clump-kb", "250"], &["clumped"], &["id"], &sub("clump"));
    eprintln!("independence: {n} times a unit in another table (other units, other order, other threads) gave the rows it gives in the whole table");
    assert!(n >= 100);
}

// ---- pair-isolation: the synthetic case ----

/// Three pairs; the second has a variant whose standard error of the outcome is 0, on which
/// `lm()` inside `mr_ivw` stops ("NA/NaN/Inf in 'x'"). The exact mode writes nothing (the R
/// call stops). The default mode gives the two other pairs, and what it gives for them is
/// what the original gives on an input where the error does not arise: the table without the
/// second pair, in the exact mode. `mr_ivw` draws nothing, so this is `pair-isolation` alone.
#[test]
fn a_pair_that_stops_does_not_stop_the_others() {
    let dir = scratch("default_isolation");
    let header = "SNP\tbeta.exposure\tse.exposure\tbeta.outcome\tse.outcome\tid.exposure\tid.outcome\texposure\toutcome\tmr_keep";
    let rows = |e: &str, zero: bool| -> String {
        (1..=5).map(|i| format!("rs{i}\t{}\t0.01\t{}\t{}\t{e}\to\t{e}\to\tTRUE\n", 0.1 * i as f64, 0.05 * i as f64 + 0.001 * (i * i % 3) as f64, if zero && i == 3 { "0".to_string() } else { format!("{}", 0.01 + 0.001 * i as f64) })).collect()
    };
    let with = dir.join("three.tsv");
    let without = dir.join("two.tsv");
    std::fs::write(&with, format!("{header}\n{}{}{}", rows("a", false), rows("b", true), rows("c", false))).unwrap();
    std::fs::write(&without, format!("{header}\n{}{}", rows("a", false), rows("c", false))).unwrap();
    let options = ["--method-list", "mr_ivw", "--heterogeneity"];
    let go = |file: &Path, more: &[&str], name: &str| {
        let out = dir.join(name).to_str().unwrap().to_string();
        let mut args = strs(&["mr", "--dat", file.to_str().unwrap()]);
        args.extend(strs(&options));
        args.extend(strs(more));
        let (ran, stderr) = run(&args, &out);
        (ran.status, stderr, out)
    };
    // the exact mode: the call stops, nothing is written for it
    let (status, stderr, out) = go(&with, &["--exact"], "exact_three");
    assert!(status == 3 && stderr.contains("Error: NA/NaN/Inf in 'x'") && !exists(&format!("{out}.mr.tsv")) && !exists(&format!("{out}.heterogeneity.tsv")) && !exists(&format!("{out}.messages.tsv")), "{stderr}");
    // the reference: the original on the table without the pair
    let (status, _, reference) = go(&without, &["--exact"], "exact_two");
    assert_eq!(status, 0);
    // pair-isolation alone, and the default mode (the seed changes nothing here)
    for (name, more, seeded) in [("isolation", vec!["--without".to_string(), all_but(&["pair-isolation"])], false), ("default", two_only(), true)] {
        let more: Vec<&str> = more.iter().map(|s| s.as_str()).collect();
        let (status, stderr, out) = go(&with, &more, name);
        assert_eq!(status, 1, "{stderr}");
        for t in ["mr", "heterogeneity"] {
            let (got, want) = (std::fs::read_to_string(format!("{out}.{t}.tsv")).unwrap(), std::fs::read_to_string(format!("{reference}.{t}.tsv")).unwrap());
            let got: Vec<String> = got.lines().map(|l| if seeded { l.rsplit_once('\t').unwrap().0.to_string() } else { l.to_string() }).collect();
            assert_eq!(got, want.lines().collect::<Vec<_>>(), "{name} {t}");
        }
        assert_eq!(std::fs::read_to_string(format!("{out}.messages.tsv")).unwrap(),
            "command\tanalysis\tid.exposure\tid.outcome\tkind\ttext\nmr\tmr\tb\to\terror\tNA/NaN/Inf in 'x'\nmr\theterogeneity\tb\to\terror\tNA/NaN/Inf in 'x'\n");
        // stderr: one line per distinct text with its count, not one per pair
        assert!(stderr.contains("mr_fast: mr: error in 1 of 3 pairs: NA/NaN/Inf in 'x'\n") && stderr.contains("mr_fast: heterogeneity: error in 1 of 3 pairs: NA/NaN/Inf in 'x'\n")
            && stderr.contains("mr_fast: 1 of 3 pairs stopped in at least one call") && !stderr.contains("Error: "), "{stderr}");
    }
    // seed-per-pair without pair-isolation: the call stops as in R
    let (status, stderr, out) = go(&with, &["--without", "pair-isolation"], "seed_only");
    assert!(status == 3 && stderr.contains("Error: NA/NaN/Inf in 'x'") && !exists(&format!("{out}.mr.tsv")) && !exists(&format!("{out}.messages.tsv")), "{stderr}");
}

/// One random stream through the pairs with `pair-isolation` alone: the pairs before a pair
/// that stops are what the exact mode gives without it, and the stream goes on behind it.
/// With every change off the default mode is the exact mode, file by file.
#[test]
fn the_changes_one_by_one() {
    let dir = scratch("default_one_by_one");
    let dat = golden::root().join("mr_multi_pairs").join("dat.tsv").to_str().unwrap().to_string();
    let go = |more: &[&str], name: &str| -> (i32, String) {
        let out = dir.join(name).to_str().unwrap().to_string();
        let mut args = strs(&["mr", "--dat", &dat, "--seed", "42", "--nboot", "100", "--singlesnp", "--all-method", "mr_weighted_median,mr_ivw"]);
        args.extend(strs(more));
        let (ran, stderr) = run(&args, &out);
        assert!(ran.status == 0, "{name}: {stderr}");
        (ran.status, out)
    };
    let file = |out: &str, t: &str| std::fs::read_to_string(format!("{out}.{t}.tsv")).unwrap();
    let (_, exact) = go(&["--exact"], "exact");
    // every change off: the exact mode
    let (_, off) = go(&["--without", &all_but(&[])], "all_off");
    for t in ["mr", "singlesnp"] { assert_eq!(file(&exact, t), file(&off, t)); }
    assert!(!exists(&format!("{off}.messages.tsv")));
    // pair-isolation alone: one stream through the pairs and the calls, so where no pair stops
    // the tables are those of the exact mode
    let (_, isolation) = go(&["--without", &all_but(&["pair-isolation"])], "isolation");
    for t in ["mr", "singlesnp"] { assert_eq!(file(&exact, t), file(&isolation, t), "{t}"); }
    assert_eq!(file(&isolation, "messages").lines().count(), 1);
    // seed-per-pair alone and the default mode give the same rows (no pair stops), with the
    // column seed; the methods that draw give other numbers than on R's one stream
    let (_, seeded) = go(&["--without", &all_but(&["seed-per-pair"])], "seeded");
    let two = two_only();
    let (_, default) = go(&[&two[0], &two[1]], "default");
    for t in ["mr", "singlesnp"] {
        assert_eq!(file(&seeded, t), file(&default, t), "{t}");
        assert!(file(&default, t).lines().next().unwrap().ends_with("\tseed"));
        assert_ne!(file(&default, t).lines().map(|l| l.rsplit_once('\t').unwrap().0).collect::<Vec<_>>(), file(&exact, t).lines().collect::<Vec<_>>());
    }
    // the log names the mode and the changes that are on
    let log = |out: &str| std::fs::read_to_string(format!("{out}.log")).unwrap();
    assert!(log(&exact).contains("\nmode: exact (the originals as they are; no change is on)\n"));
    assert!(log(&default).contains("\nmode: default; changes of mr that are on: seed-per-pair, pair-isolation; switched off: "));
    let (_, every) = go(&[], "every_change");
    assert!(log(&every).contains("\nmode: default; changes of mr that are on: seed-per-pair, pair-isolation, ") && log(&every).contains("; switched off: none\n"));
    assert!(log(&isolation).contains("\nmode: default; changes of mr that are on: pair-isolation; switched off: seed-per-pair, "));
    assert!(log(&default).contains("\nseed: 42; every pair starts from a seed of its own"));
    // without --seed the seed is 1, and the log says so
    let out = dir.join("no_seed").to_str().unwrap().to_string();
    let (ran, _) = run(&strs(&["mr", "--dat", &dat, "--nboot", "50"]), &out);
    assert_eq!(ran.status, 0);
    assert!(log(&out).contains("\nseed: 1 (the default: --seed is not given); "));
    let t = read(&format!("{out}.mr.tsv")).unwrap();
    assert_eq!(t.col("seed").unwrap()[0].text, pair_seed(1, &t.col("id.exposure").unwrap()[0].text, &t.col("id.outcome").unwrap()[0].text).to_string());
}

/// The ids are text. The seed of a pair is made from its ids as the file has them, and the
/// pair is read as a table of its own: so `007` gives the seed of `007` (not of 7), and the
/// same bytes whether its rows stand beside a pair `abc` (a column of text) or alone (a
/// column of whole numbers, in which R shows the id as 7).
#[test]
fn the_seed_is_made_from_the_id_as_the_file_has_it() {
    let dir = scratch("default_ids");
    let header = "SNP\tbeta.exposure\tse.exposure\tbeta.outcome\tse.outcome\tid.exposure\tid.outcome\texposure\toutcome\tmr_keep";
    let rows = |e: &str| -> String { (1..=4).map(|i| format!("rs{i}\t{}\t0.01\t{}\t0.02\t{e}\to\t{e}\to\tTRUE\n", 0.1 * i as f64, 0.03 * i as f64 + 0.002 * (i % 2) as f64)).collect() };
    let (both, alone) = (dir.join("both.tsv"), dir.join("alone.tsv"));
    std::fs::write(&both, format!("{header}\n{}{}", rows("abc"), rows("007"))).unwrap();
    std::fs::write(&alone, format!("{header}\n{}", rows("007"))).unwrap();
    let go = |file: &Path, name: &str| -> Vec<String> {
        let out = dir.join(name).to_str().unwrap().to_string();
        // mr_meta_fixed stops (the package meta is not there): a line for every pair
        let (ran, stderr) = run(&strs(&["mr", "--dat", file.to_str().unwrap(), "--method-list", "mr_ivw,mr_weighted_median", "--nboot", "30", "--singlesnp", "--single-method", "mr_meta_fixed"]), &out);
        assert_eq!(ran.status, 1, "{stderr}");
        // the messages name the pair as the file does
        let m = read(&format!("{out}.messages.tsv")).unwrap();
        assert!(m.col("id.exposure").unwrap().iter().any(|c| c.text == "007") && !m.col("id.exposure").unwrap().iter().any(|c| c.text == "7"));
        std::fs::read_to_string(format!("{out}.mr.tsv")).unwrap().lines().filter(|l| l.ends_with(&format!("\t{}", pair_seed(1, "007", "o")))).map(|l| l.to_string()).collect()
    };
    let (in_both, in_alone) = (go(&both, "both"), go(&alone, "alone"));
    assert_eq!(in_both.len(), 2);
    assert_eq!(in_both, in_alone);
    assert_ne!(pair_seed(1, "007", "o"), pair_seed(1, "7", "o"));
}

/// Every correction has its switch. On the small case of each (`mr_fast_cli::corrected`, the
/// cases of `selftest`): with every change on the run gives the right value and says that
/// the change altered it; with `--without NAME` it says nothing of NAME and gives another
/// value; with NAME as the only correction it says so again; with every correction off it
/// gives what the exact mode gives.
#[test]
fn each_correction_has_its_switch() {
    use mr_fast_cli::corrected::{cases, cells, said, Right};
    let dir = scratch("default_switches");
    let at = dir.to_str().unwrap().to_string();
    let (files, cases) = cases();
    for (name, bytes) in &files { std::fs::write(dir.join(name), bytes).unwrap(); }
    let go = |args: &str, more: &[String], name: &str| -> String {
        let out = dir.join(name).to_str().unwrap().to_string();
        let mut a: Vec<String> = args.split(' ').filter(|x| !x.is_empty()).map(|x| x.replace('@', &at)).collect();
        a.extend(more.iter().cloned());
        run(&a, &out);
        out
    };
    for f in mr_fixes::ALL { assert!(f.name == "seed-per-pair" || f.name == "pair-isolation" || cases.iter().any(|c| c.change == f.name), "no case for {}", f.name); }
    for case in &cases {
        let (n, t) = (case.change, case.tag);
        let right = match &case.right { Right::Exact(args) => cells(case, &go(args, &[], &format!("{t}.right"))), Right::Cells(c) => Some(c.iter().map(|r| r.iter().map(|x| x.to_string()).collect()).collect()) };
        assert!(right.as_ref().map(|r| !r.is_empty()).unwrap_or(false), "{t}: no right value");
        let all = go(&case.run, &[], &format!("{t}.all"));
        assert!(said(&all, n) && cells(case, &all) == right, "{t}: every change on");
        let without = go(&case.run, &strs(&["--without", n]), &format!("{t}.without"));
        assert!(!said(&without, n), "{t}: --without {n} still says it");
        let only = go(&case.run, &strs(&["--without", &all_but(&["seed-per-pair", "pair-isolation", n])]), &format!("{t}.only"));
        assert!(said(&only, n), "{t}: alone it does not say it");
        let none = go(&case.run, &two_only(), &format!("{t}.none"));
        assert!(!said(&none, n), "{t}: with every correction off");
        if let Some(exact) = &case.exact {
            let exact = go(exact, &[], &format!("{t}.exact"));
            assert!(cells(case, &without) != right, "{t}: --without {n} gives the corrected value");
            assert!(cells(case, &none) == cells(case, &exact) && cells(case, &exact) != right, "{t}: with every correction off the value is not the exact mode's");
        } else {
            // the one change that alters no result
            assert!(cells(case, &without) == right && cells(case, &none) == right, "{t}");
        }
    }
}

/// `clump-single-variant` makes an id with one row go through PLINK, so such an id can now
/// stop: a negative p-value stops PLINK. It is isolated like any other id: no rows for it,
/// its error and the line of the change in messages.tsv, exit status 1, the other ids kept.
/// The exact mode keeps the row without asking PLINK.
#[test]
fn a_single_row_that_stops_is_isolated() {
    let dir = scratch("default_single_stops");
    let bim = std::fs::read_to_string(format!("{}.bim", panel())).unwrap();
    let names: Vec<&str> = bim.lines().filter_map(|l| l.split_whitespace().nth(1)).collect();
    let input = dir.join("in.tsv");
    std::fs::write(&input, format!("rsid\tpval\tid\n{}\t1e-6\ta\n{}\t-0.5\tnegative\n{}\t1e-7\tc\n{}\t1e-8\tc\n", names[10], names[300], names[650], names[800])).unwrap();
    let go = |more: &[&str], name: &str| {
        let out = dir.join(name).to_str().unwrap().to_string();
        let (ran, stderr) = run(&[strs(&["clump", "--bfile", &panel(), "--in", input.to_str().unwrap(), "--clump-kb", "250", "--clump-r2", "0.1", "--clump-p", "1"]), strs(more)].concat(), &out);
        let rsid: Vec<String> = read(&format!("{out}.clumped.tsv")).map(|t| t.col("rsid").unwrap().iter().map(|c| c.text.clone()).collect()).unwrap_or_default();
        (ran.status, stderr, rsid, out)
    };
    let (status, _, rsid, _) = go(&["--exact"], "exact");
    assert_eq!((status, rsid), (0, strs(&[names[10], names[300], names[650], names[800]])));
    let (status, stderr, rsid, out) = go(&[], "default");
    assert_eq!((status, rsid), (1, strs(&[names[10], names[650], names[800]])), "{stderr}");
    let m = read(&format!("{out}.messages.tsv")).unwrap();
    let lines: Vec<(String, String, String)> = (0..m.nrow()).map(|r| (m.col("id").unwrap()[r].text.clone(), m.col("kind").unwrap()[r].text.clone(), m.col("text").unwrap()[r].text.clone())).collect();
    assert_eq!(lines.len(), 2, "{lines:?}");
    assert!(lines[0].0 == "negative" && lines[0].1 == "changed" && lines[0].2.starts_with("clump-single-variant: id negative: its one row") && lines[0].2.contains("stops the call"), "{lines:?}");
    assert!(lines[1].0 == "negative" && lines[1].1 == "error" && lines[1].2.starts_with("plink clumping failed (exit status "), "{lines:?}");
    // without the change the id keeps its row, as in the exact mode
    let (status, _, rsid, _) = go(&["--without", "clump-single-variant"], "without");
    assert_eq!((status, rsid.len()), (0, 4));
}

/// `steiger-kept-variants`: a pair none of whose rows is kept (`mr_keep` FALSE) has no row
/// in the table of `--directionality`, as it has none in the table of `mr()`; a line of the
/// kind `changed` says so, and nothing stopped: the exit status is 0. The exact mode gives
/// the pair its row of the Steiger test.
#[test]
fn a_pair_without_a_kept_row_has_no_row_and_stops_nothing() {
    let dir = scratch("default_no_kept_row");
    let header = "SNP\tid.exposure\texposure\tid.outcome\toutcome\tpval.exposure\tpval.outcome\tsamplesize.exposure\tsamplesize.outcome\tbeta.exposure\tse.exposure\tbeta.outcome\tse.outcome\tmr_keep";
    let rows = |e: &str, keep: [&str; 4]| -> String { (0..4).map(|i| format!("rs{}\t{e}\t{e}\to1\to1\t{}\t{}\t30000\t50000\t{}\t0.01\t{}\t0.005\t{}\n", i + 1, ["1e-12", "3e-9", "2e-10", "5e-8"][i], ["0.03", "1e-4", "0.2", "0.01"][i], 0.07 + 0.01 * i as f64, 0.011 + 0.002 * i as f64, keep[i])).collect() };
    let dat = dir.join("dat.tsv");
    std::fs::write(&dat, format!("{header}\n{}{}", rows("e1", ["TRUE", "FALSE", "TRUE", "TRUE"]), rows("e2", ["FALSE"; 4]))).unwrap();
    let go = |more: &[&str], name: &str| {
        let out = dir.join(name).to_str().unwrap().to_string();
        let (ran, stderr) = run(&[strs(&["mr", "--dat", dat.to_str().unwrap(), "--method-list", "mr_ivw", "--directionality"]), strs(more)].concat(), &out);
        let ids = |t: &str| -> Vec<String> { read(&format!("{out}.{t}.tsv")).and_then(|t| t.col("id.exposure").map(|c| c.iter().map(|x| x.text.clone()).collect())).unwrap_or_default() };
        (ran.status, stderr, ids("mr"), ids("directionality"), out)
    };
    let (status, _, mr, steiger, _) = go(&["--exact"], "exact");
    assert_eq!((status, mr, steiger), (0, strs(&["e1"]), strs(&["e1", "e2"])));
    let (status, stderr, mr, steiger, out) = go(&[], "default");
    assert_eq!((status, mr, steiger), (0, strs(&["e1"]), strs(&["e1"])), "{stderr}");
    let m = read(&format!("{out}.messages.tsv")).unwrap();
    let of_e2: Vec<(String, String)> = (0..m.nrow()).filter(|&r| m.col("id.exposure").unwrap()[r].text == "e2").map(|r| (m.col("kind").unwrap()[r].text.clone(), m.col("text").unwrap()[r].text.clone())).collect();
    assert_eq!(of_e2.len(), 1, "{of_e2:?}");
    assert!(of_e2[0].0 == "changed" && of_e2[0].1.starts_with("steiger-kept-variants: 4 of 4 rows of the pair are not used by mr()") && of_e2[0].1.contains("the pair has no row in the result"), "{of_e2:?}");
    let (status, _, _, steiger, _) = go(&["--without", "steiger-kept-variants"], "without");
    assert_eq!((status, steiger), (0, strs(&["e1", "e2"])));
}

#[test]
fn the_command_changes_and_the_help() {
    let (status, out, _) = run_raw(&strs(&["changes"]));
    assert_eq!(status, 0);
    for f in mr_fixes::ALL { assert!(out.lines().any(|l| l.starts_with(f.name) && l.ends_with(f.what)), "{}", f.name); }
    for command in ["harmonise", "mr", "presso", "mv", "clump", "ld"] {
        let (_, out, _) = run_raw(&strs(&[command, "--help"]));
        assert!(out.contains("--exact") && out.contains("--without LIST"), "{command} --help");
    }
    let (_, out, _) = run_raw(&strs(&["--help"]));
    assert!(out.contains("\n  changes "));
}

// ---- each change alone against the exact mode, on the bundled key ----

/// The largest relative difference between two tables of the same shape, or None when they
/// differ in shape or in a field that is no number.
fn largest_difference(a: &Raw, b: &Raw) -> Option<f64> {
    if a.names != b.names || a.nrow() != b.nrow() { return None; }
    let mut worst: f64 = 0.0;
    for (x, y) in a.cols.iter().flatten().zip(b.cols.iter().flatten()) {
        if x == y { continue; }
        let (p, q): (f64, f64) = (x.text.parse().ok()?, y.text.parse().ok()?);
        if p.is_nan() || q.is_nan() { return None; }
        worst = worst.max((p - q).abs() / p.abs().max(q.abs()));
    }
    Some(worst)
}

/// With one of the two changes on and every other change off, each call of the bundled key
/// against the exact mode: how many calls write other tables, and how.
#[test]
#[ignore = "full tier (a release, and every change to a result path): cargo test --release --workspace -- --include-ignored"]
fn each_of_the_two_changes_against_the_exact_mode() {
    let dir = scratch("default_measure");
    // (name, command line without the mode and --out, tables)
    let mut list: Vec<(String, Vec<String>, Vec<&'static str>)> = Vec::new();
    for prefix in ["mr_", "sens_"] {
        for (case, call) in jobs(prefix) {
            let Some(options) = mr_options(&call) else { continue };
            let mut args = strs(&["mr", "--dat", case.dir.join("dat.tsv").to_str().unwrap(), "--seed", &seed_of(&case, &call).unwrap_or_else(|| "1".into())]);
            args.extend(options);
            list.push((format!("{}.{}", case.name, call.name), args, MR_FILES.iter().map(|f| f.0).collect()));
        }
    }
    for (case, call) in jobs("presso_") {
        let mut args = strs(&["presso", "--dat", case.dir.join("dat.tsv").to_str().unwrap(), "--seed", &seed_of(&case, &call).or(call.arg("global_seed").filter(|s| *s != "NA").map(|s| s.to_string())).unwrap_or_else(|| "1".into())]);
        for (k, v) in &call.args { if ["NbDistribution", "SignifThreshold"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{k}"), v])); } }
        match call.function.as_str() {
            "mr_presso" => { for (k, v) in &call.args { if ["OUTLIERtest", "DISTORTIONtest"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{k}"), v])); } } args.push("--all-rows".into()); }
            "run_mr_presso" => args.push("--run-mr-presso".into()),
            _ => continue,
        }
        list.push((format!("{}.{}", case.name, call.name), args, vec!["presso", "presso_global", "presso_outliers"]));
    }
    for (case, call) in jobs("harmonise_") {
        if call.function != "harmonise_data" { continue; }
        let l = if call.arg("action_type") == Some("integer") { "L" } else { "" };
        let action = call.arg("action").unwrap().split(',').map(|a| format!("{a}{l}")).collect::<Vec<_>>().join(",");
        list.push((format!("{}.{}", case.name, call.name), strs(&["harmonise", "--exposure", case.dir.join("exposure.tsv").to_str().unwrap(), "--outcome", case.dir.join("outcome.tsv").to_str().unwrap(), "--action", &action]), vec!["harmonised"]));
    }
    for (case, call) in jobs("clump_") {
        let input = case.dir.join("in.tsv");
        if !input.exists() { continue; }
        let mut args = strs(&["clump", "--bfile", &panel(), "--in", input.to_str().unwrap()]);
        for (k, v) in &call.args { if ["clump_kb", "clump_r2", "clump_p"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{}", k.replace('_', "-")), v])); } }
        list.push((format!("{}.{}", case.name, call.name), args, vec!["clumped"]));
    }
    for change in ["pair-isolation", "seed-per-pair"] {
        // what a call gave against the exact mode: same bytes; the same rows in another order;
        // rows where the exact mode stopped; other numbers (the largest relative difference);
        // anything else
        let results: Vec<(String, &str, f64, String)> = parallel(list.len(), &|i| {
            let (name, args, tables) = &list[i];
            let command = args[0].as_str();
            if change == "seed-per-pair" && command != "mr" && command != "presso" { return (command.to_string(), "not concerned", 0.0, String::new()); }
            let (e, d) = (dir.join(format!("{change}.{name}.exact")).to_str().unwrap().to_string(), dir.join(format!("{change}.{name}.one")).to_str().unwrap().to_string());
            let (exact, _) = run(&[args.clone(), strs(&["--exact"])].concat(), &e);
            let (one, stderr) = run(&[args.clone(), strs(&["--without", &all_but(&[change])])].concat(), &d);
            let (mut class, mut worst) = ("the same bytes", 0.0f64);
            for t in tables {
                let (a, b) = (read(&format!("{e}.{t}.tsv")), read(&format!("{d}.{t}.tsv")));
                let (a, mut b) = match (a, b) {
                    (None, None) => continue,
                    (None, Some(b)) => { class = if b.nrow() > 0 { "rows where the exact mode stopped or returned NULL" } else if class == "the same bytes" { "an empty table where the exact mode wrote none" } else { class }; continue; }
                    (Some(_), None) => { class = "no table where the exact mode wrote one"; continue; }
                    (Some(a), Some(b)) => (a, b),
                };
                // with pair-isolation a pair of presso that stopped has no row, and the column
                // `message` of the exact mode is not written
                let mut a = a;
                if let Some(m) = a.names.iter().position(|n| n == "message").filter(|_| *t == "presso_global" && !b.names.iter().any(|n| n == "message")) {
                    let stopped: Vec<usize> = (0..a.nrow()).filter(|&r| !(a.cols[m][r].text == "NA" && !a.cols[m][r].quoted)).collect();
                    a.names.remove(m);
                    a.cols.remove(m);
                    for c in a.cols.iter_mut() { let mut r = 0; c.retain(|_| { r += 1; !stopped.contains(&(r - 1)) }); }
                    if !stopped.is_empty() && class == "the same bytes" { class = "no row for a pair that has its message in the exact mode"; }
                }
                // the two columns the default mode adds or leaves out
                if change == "seed-per-pair" && b.names.last().map(|n| n.as_str()) == Some("seed") { b.names.pop(); b.cols.pop(); }
                let rows = |t: &Raw| { let mut v: Vec<Vec<String>> = (0..t.nrow()).map(|r| row(t, r)).collect(); v.sort(); v };
                if a.names == b.names && a.cols == b.cols { continue; }
                if a.names == b.names && rows(&a) == rows(&b) { if class == "the same bytes" { class = "the same rows in another order"; } continue; }
                match largest_difference(&a, &b) {
                    Some(w) => { worst = worst.max(w); if class != "another table" { class = "other numbers"; } }
                    None => class = "another table",
                }
            }
            let _ = (exact, one);
            (command.to_string(), class, worst, if class == "another table" || class.starts_with("no table") { format!("{name}: {}", stderr.lines().next().unwrap_or("")) } else { name.clone() })
        });
        let mut counts: BTreeMap<(String, &str), (usize, f64, Vec<String>)> = BTreeMap::new();
        for (command, class, worst, name) in results {
            let c = counts.entry((command, class)).or_insert((0, 0.0, Vec::new()));
            c.0 += 1;
            c.1 = c.1.max(worst);
            c.2.push(name);
        }
        eprintln!("only {change} on, against the exact mode, on the bundled key:");
        for ((command, class), (n, worst, names)) in &counts {
            if *class == "not concerned" { continue; }
            let list = if *class == "the same bytes" || *class == "other numbers" { String::new() } else { format!(" [{}]", names.join(", ")) };
            eprintln!("  {command}: {n} calls: {class}{}{list}", if *class == "other numbers" { format!(" (largest relative difference {worst:.3e})") } else { String::new() });
        }
        // pair-isolation changes no number
        if change == "pair-isolation" { assert!(!counts.keys().any(|k| k.1 == "other numbers" || k.1 == "another table" || k.1.starts_with("no table")), "pair-isolation changed a number or lost a table"); }
    }
}

// ---- the public keys ----

fn public(part: &str, full: bool, one: &(dyn Fn(&Path, &str, &[String], &Path) -> Result<(usize, usize), String> + Sync)) {
    let Ok(dirs) = std::env::var("MR_FAST_CLI_KEYS") else { eprintln!("MR_FAST_CLI_KEYS is not set: skipped"); return; };
    let only = std::env::var("MR_FAST_KEY_ONLY").ok();
    for (d, dir) in dirs.split(':').filter(|d| !d.is_empty()).enumerate() {
        let dir = PathBuf::from(dir);
        if !dir.join("expected").is_dir() { eprintln!("{}: absent, skipped", dir.display()); continue; }
        let suffix = format!(".{part}.txt");
        let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
            .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(&suffix).map(|s| s.to_string()))
            .filter(|n| only.as_ref().map(|o| n.contains(o.as_str())).unwrap_or(true)).collect();
        names.sort();
        let out_dir = scratch(&format!("default_public_{}_{part}_{d}", tag(full)));
        let results = parallel(names.len(), &|i| {
            let want: Vec<String> = std::fs::read_to_string(dir.join("expected").join(format!("{}{suffix}", names[i]))).unwrap().lines().map(|s| s.to_string()).collect();
            let at = out_dir.join(&names[i]);
            std::fs::create_dir_all(&at).unwrap();
            let r = one(&dir, &names[i], &want, &at).map_err(|e| format!("{}: {e}", names[i]));
            // the tables of the pairs are many: they are removed when the file is identical
            if r.is_ok() { let _ = std::fs::remove_dir_all(&at); }
            r
        });
        report(&format!("public key {} ({part}), {}", dir.display(), mode_words(full)), results, 1);
    }
}
fn pairs(dir: &Path, name: &str, kind: &str) -> String { dir.join("pairs").join(format!("{name}{kind}.tsv")).to_str().unwrap().to_string() }

fn public_mr_with(full: bool) {
    if std::env::var("MR_FAST_CLI_KEYS_MR").is_err() { eprintln!("MR_FAST_CLI_KEYS_MR is not set: skipped"); return; }
    public("mr", full, &|dir, name, want, at| {
        let all = want.first().map(|l| l.starts_with("mr$") || l.starts_with("mr ")).unwrap_or(false);
        mr_pairs_alone(&pairs(dir, name, ""), &if all { strs(&["--method-list", "all"]) } else { Vec::new() }, Some("42"), at, "mr", full)
    });
}
#[test]
fn public_mr() { public_mr_with(false); }
#[test]
fn public_mr_with_every_change() { public_mr_with(true); }

/// The five analyses of the key in one run: with their default methods none of them draws.
fn public_sensitivity_with(full: bool) {
    public("sensitivity", full, &|dir, name, _, at| {
        mr_pairs_alone(&pairs(dir, name, ""), &strs(&["--mr", "false", "--heterogeneity", "--pleiotropy", "--singlesnp", "--leaveoneout", "--directionality"]), None, at, "sens", full)
    });
}
#[test]
fn public_sensitivity() { public_sensitivity_with(false); }
#[test]
fn public_sensitivity_with_every_change() { public_sensitivity_with(true); }

fn public_presso_with(full: bool) {
    public("presso", full, &|dir, name, want, at| {
        // the pairs the original could not afford are left out here as well
        if want.iter().any(|l| l.starts_with("presso NOT_RUN")) { return Ok((0, 0)); }
        presso_pairs_alone(&pairs(dir, name, ""), &strs(&["--OUTLIERtest", "--DISTORTIONtest"]), Some("42"), at, "presso", full)
    });
}
#[test]
fn public_presso() { public_presso_with(false); }
#[test]
fn public_presso_with_every_change() { public_presso_with(true); }

fn public_harmonise_with(full: bool) {
    public("harmonise", full, &|dir, name, _, at| harmonise_pairs_alone(&pairs(dir, name, ".exposure"), &pairs(dir, name, ".outcome"), "2", at, "harmonise", full));
}
#[test]
fn public_harmonise() { public_harmonise_with(false); }
#[test]
fn public_harmonise_with_every_change() { public_harmonise_with(true); }
