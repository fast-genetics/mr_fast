// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The answer keys made from public data (validation/public/02_run_originals.R and
//! 03_run_qtl.R) through the binary. Skipped unless MR_FAST_CLI_KEYS names their work
//! directories, separated by `:`, each with `pairs/<name>.tsv` (a harmonised table),
//! `pairs/<name>.exposure.tsv` and `.outcome.tsv`, and `expected/<name>.harmonise.txt`,
//! `.mr.txt`, `.sensitivity.txt` and `.presso.txt`. The files of `mr()` take a quarter of an
//! hour and are run only when MR_FAST_CLI_KEYS_MR is set as well. MR_FAST_KEY_ONLY: a part of
//! a name, to run only those files.
mod common;
use common::{parallel, run, scratch, strs};
use mr_fast_cli::readback::{self, Key, Ran};
use mr_fast_cli::session::Message;
use mr_fast_cli::tables::Raw;
use std::path::{Path, PathBuf};

fn lines_of(path: PathBuf) -> Vec<String> { std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display())).lines().map(|s| s.to_string()).collect() }

/// The lines of a file of the key by the name of the call they start with, in their order.
fn by_tag(lines: &[String]) -> Vec<(String, Vec<String>)> {
    let mut out: Vec<(String, Vec<String>)> = Vec::new();
    for l in lines {
        let tag = l.split(['$', ' ']).next().unwrap().to_string();
        match out.last_mut() { Some((t, v)) if *t == tag => v.push(l.clone()), _ => out.push((tag, vec![l.clone()])) }
    }
    out
}

/// One file of the key through the binary: Ok(calls compared), or what differs.
type OneFile = dyn Fn(&Path, &str, &[String], &str) -> Result<usize, String> + Sync;

fn keys(part: &str, one: &OneFile) {
    let Ok(dirs) = std::env::var("MR_FAST_CLI_KEYS") else { eprintln!("MR_FAST_CLI_KEYS is not set: skipped"); return; };
    let only = std::env::var("MR_FAST_KEY_ONLY").ok();
    let mut failed = 0;
    for (d, dir) in dirs.split(':').filter(|d| !d.is_empty()).enumerate() {
        let dir = PathBuf::from(dir);
        if !dir.join("expected").is_dir() { eprintln!("{}: absent, skipped", dir.display()); continue; }
        let suffix = format!(".{part}.txt");
        let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
            .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(&suffix).map(|s| s.to_string()))
            .filter(|n| only.as_ref().map(|o| n.contains(o.as_str())).unwrap_or(true)).collect();
        names.sort();
        let out_dir = scratch(&format!("public_{part}_{d}"));
        let results = parallel(names.len(), &|i| {
            let want = lines_of(dir.join("expected").join(format!("{}{suffix}", names[i])));
            one(&dir, &names[i], &want, out_dir.join(&names[i]).to_str().unwrap()).map_err(|e| format!("{}: {e}", names[i]))
        });
        let calls: usize = results.iter().filter_map(|r| r.as_ref().ok()).sum();
        let different: Vec<&String> = results.iter().filter_map(|r| r.as_ref().err()).collect();
        eprintln!("answer key {} ({part}) through the binary: {} files, {} identical ({calls} calls), {} different", dir.display(), names.len(), names.len() - different.len(), different.len());
        for d in different.iter().take(20) { eprintln!("  DIFFERENT {d}"); }
        failed += different.len();
    }
    assert_eq!(failed, 0);
}

fn pairs(dir: &Path, name: &str, kind: &str) -> String { dir.join("pairs").join(format!("{name}{kind}.tsv")).to_str().unwrap().to_string() }

#[test]
fn harmonise() {
    keys("harmonise", &|dir, name, want, out| {
        let (ran, _) = run(&strs(&["harmonise", "--exact", "--exposure", &pairs(dir, name, ".exposure"), "--outcome", &pairs(dir, name, ".outcome"), "--action", "2"]), out);
        readback::frame("harmonise", want, &format!("{out}.harmonised.tsv"), &ran).map(|_| 1)
    });
}

/// `set.seed(42); mr(dat)` with the default list of methods (the lines `mr_default`) or with
/// every method (the lines `mr`).
#[test]
fn mr() {
    if std::env::var("MR_FAST_CLI_KEYS_MR").is_err() { eprintln!("MR_FAST_CLI_KEYS_MR is not set: skipped"); return; }
    keys("mr", &|dir, name, want, out| {
        let tag = want.first().map(|l| l.split(['$', ' ']).next().unwrap().to_string()).unwrap_or_default();
        let mut args = strs(&["mr", "--exact", "--seed", "42", "--dat", &pairs(dir, name, "")]);
        if tag == "mr" { args.extend(strs(&["--method-list", "all"])); }
        let (ran, _) = run(&args, out);
        readback::frame(&tag, want, &format!("{out}.mr.tsv"), &ran).map(|_| 1)
    });
}

/// The five analyses of a file in one run, in the order of the command, which is the order of
/// the key: the warnings on stderr are those of the five calls one after the other.
#[test]
fn sensitivity() {
    keys("sensitivity", &|dir, name, want, out| {
        let (ran, _) = run(&strs(&["mr", "--exact", "--mr", "false", "--heterogeneity", "--pleiotropy", "--singlesnp", "--leaveoneout", "--directionality", "--dat", &pairs(dir, name, "")]), out);
        let files = [("heterogeneity", "heterogeneity.tsv"), ("pleiotropy", "pleiotropy.tsv"), ("singlesnp", "singlesnp.tsv"), ("leaveoneout", "leaveoneout.tsv"), ("steiger", "directionality.tsv")];
        let tags = by_tag(want);
        if tags.iter().map(|t| t.0.as_str()).collect::<Vec<_>>() != files.iter().map(|f| f.0).collect::<Vec<_>>() { return Err("the key does not hold the five calls".into()); }
        let mut all = Key::default();
        let mut errors = Vec::new();
        for ((tag, lines), (_, suffix)) in tags.iter().zip(files) {
            let k = readback::key(tag, lines)?;
            readback::frame_value(&k, &format!("{out}.{suffix}")).map_err(|e| format!("{tag}: {e}"))?;
            all.warnings.extend(k.warnings);
            errors.extend(k.error);
        }
        let got: Vec<String> = ran.messages.iter().filter_map(|m| match m { Message::Error(e) => Some(e.replace('\n', "\\n")), _ => None }).collect();
        if got != errors { return Err(format!("errors {got:?}, the key has {errors:?}")); }
        let warnings_only = Ran { status: 0, messages: ran.messages.iter().filter(|m| matches!(m, Message::Warning(_))).cloned().collect(), out: out.to_string() };
        readback::check_messages(&all, &warnings_only, 0)?;
        let status = if errors.is_empty() { 0 } else { 3 };
        if ran.status != status { return Err(format!("exit status {}, expected {status}", ran.status)); }
        Ok(tags.len())
    });
}

/// The warnings of each pair, from the lines `mr_fast: pair <ids>` of stderr.
fn warnings_by_pair(stderr: &str) -> Vec<(String, Vec<String>)> {
    let mut out: Vec<(String, Vec<String>)> = Vec::new();
    for line in stderr.lines() {
        if let Some(ids) = line.strip_prefix("mr_fast: pair ") { out.push((ids.to_string(), Vec::new())); }
        else if let Some(w) = line.strip_prefix("Warning: ") { out.last_mut().expect("a warning before any pair").1.push(w.to_string()); }
    }
    out
}

/// `mr_presso(..., OUTLIERtest = TRUE, DISTORTIONtest = TRUE, seed = 42)` on the kept variants:
/// of the one pair of a table (the lines `presso`), or of every exposure of a table with at
/// least four kept variants (the lines `presso:<id.exposure>`; the command also runs the
/// others, on which mr_presso stops).
#[test]
fn presso() {
    keys("presso", &|dir, name, want, out| {
        if want.iter().any(|l| l.starts_with("presso NOT_RUN")) { return Ok(0); }
        let (ran, stderr) = run(&strs(&["presso", "--exact", "--seed", "42", "--OUTLIERtest", "--DISTORTIONtest", "--dat", &pairs(dir, name, "")]), out);
        let global = Raw::read(&format!("{out}.presso_global.tsv"))?;
        let text = |col: &str, r: usize| global.col(col).map(|c| c[r].text.clone()).unwrap_or_default();
        let id_names: Vec<&String> = global.names.iter().take_while(|n| *n != "Global Test RSSobs").collect();
        let ids = |r: usize| id_names.iter().map(|n| text(n, r)).collect::<Vec<_>>().join("\t");
        let warned = warnings_by_pair(&stderr);
        let tags = by_tag(want);
        let mut in_key = vec![false; global.nrow()];
        for (tag, lines) in &tags {
            let row = match tag.strip_prefix("presso:") {
                Some(gene) => (0..global.nrow()).find(|&r| text("id.exposure", r) == gene).ok_or_else(|| format!("no pair of the exposure {gene}"))?,
                None if global.nrow() == 1 => 0,
                None => return Err(format!("{} pairs in the table, the key has one call", global.nrow())),
            };
            in_key[row] = true;
            let k = readback::key(tag, lines)?;
            readback::presso_pair(&k, out, row).map_err(|e| format!("{tag}: {e}"))?;
            let got: Vec<String> = warned.iter().filter(|(i, _)| *i == ids(row)).flat_map(|(_, w)| w.clone()).collect();
            if got != k.warnings { return Err(format!("{tag}: warnings {got:?}, the key has {:?}", k.warnings)); }
        }
        // the pairs the key leaves out have fewer than four kept variants
        for r in 0..global.nrow() { if !in_key[r] && text("message", r) != "Not enough intrumental variables" { return Err(format!("the pair {} is not in the key and has the message {}", ids(r), text("message", r))); } }
        let status = if (0..global.nrow()).any(|r| text("message", r) != "NA") { 1 } else { 0 };
        if ran.status != status { return Err(format!("exit status {}, expected {status}", ran.status)); }
        Ok(tags.len())
    });
}
