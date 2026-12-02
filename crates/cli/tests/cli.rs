// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The conventions of the command line: help, version, what is refused with exit status 2,
//! the exit statuses, the log, the self-test; and that the comparison with the answer key
//! (`readback`) does see a difference of one bit.
mod common;
use common::{run, run_raw, scratch, strs};
use fast_base::golden;
use mr_fast_cli::readback;

fn golden_file(case: &str, name: &str) -> String { golden::root().join(case).join(name).to_str().unwrap().to_string() }

#[test]
fn help_and_version() {
    let (status, out, _) = run_raw(&strs(&["--version"]));
    assert_eq!((status, out.trim()), (0, concat!("mr_fast ", env!("CARGO_PKG_VERSION"))));
    let (status, out, _) = run_raw(&strs(&["--help"]));
    assert!(status == 0 && out.contains("usage: mr_fast <command>"));
    for command in ["harmonise", "mr", "presso", "mv", "clump", "ld", "selftest"] {
        let (status, out, err) = run_raw(&strs(&[command, "--help"]));
        assert!(status == 0 && out.starts_with(&format!("mr_fast {command}")) && err.is_empty(), "{command} --help");
    }
    assert_eq!(run_raw(&[]).0, 2);
    assert_eq!(run_raw(&strs(&["fit"])).0, 2);
}

#[test]
fn refused_with_status_2() {
    let dir = scratch("cli_refused");
    let out = dir.join("x").to_str().unwrap().to_string();
    let dat = golden_file("mr_n0010_plain", "dat.tsv");
    let refused = |args: &[&str], part: &str| {
        let (status, _, err) = run_raw(&strs(args));
        assert!(status == 2 && err.contains(part), "{args:?}: status {status}, stderr {err}");
    };
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out, "--colour", "red"], "unknown option '--colour'");
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out, "--seed", "1", "--seed", "2"], "given twice");
    refused(&["mr", "--exact", "--dat", &dat, "--out"], "needs a value");
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out, "stray"], "unexpected argument");
    refused(&["mr", "--exact", "--out", &out], "'--dat' is required");
    refused(&["mr", "--exact", "--without", "seed-per-pair", "--dat", &dat, "--out", &out, "--seed", "1"], "--without cannot be given with --exact");
    refused(&["mr", "--without", "seed-per-pear", "--dat", &dat, "--out", &out], "no change is named `seed-per-pear` (the names: seed-per-pair, pair-isolation, ");
    refused(&["presso", "--without", "nothing", "--dat", &dat, "--out", &out], "no change is named");
    refused(&["harmonise", "--exact", "--without", "pair-isolation", "--exposure", &dat, "--outcome", &dat, "--out", &out], "--without cannot be given with --exact");
    refused(&["clump", "--without", "x", "--bfile", &golden_file("clump_panel", "panel"), "--in", &golden_file("clump_subset", "in.tsv"), "--out", &out], "no change is named");
    refused(&["ld", "--exact", "--without", "clump-names", "--bfile", &golden_file("clump_panel", "panel"), "--variants", &dat, "--out", &out], "--without cannot be given with --exact");
    refused(&["mv", "--without", "x", "--exposures", &dat, "--outcome", &dat, "--out", &out], "no change is named");
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out], "--seed is required with --exact: mr_weighted_median draws");
    refused(&["presso", "--exact", "--dat", &dat, "--out", &out], "--seed is required");
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out, "--seed", "1.5"], "--seed");
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out, "--mr", "false"], "nothing to run");
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out, "--seed", "1", "--nboot", "many"], "--nboot");
    refused(&["mr", "--exact", "--dat", &dat, "--out", &out, "--seed", "1", "--single-method", "mr_ivw"], "--singlesnp is off");
    refused(&["mr", "--exact", "--dat", &dir.join("absent.tsv").to_str().unwrap(), "--out", &out, "--seed", "1"], "absent.tsv");
    refused(&["harmonise", "--exposure", &dat, "--outcome", &dat, "--out", &out, "--action", "two"], "--action");
    refused(&["mv", "--exposures", &dat, "--outcome", &dat, "--out", &out, "--function", "mv_lasso"], "--function");
    refused(&["mv", "--exposures", &dat, "--outcome", &dat, "--out", &out, "--function", "mv_ivw", "--intercept"], "no such argument");
    refused(&["mv", "--exposures", &dat, "--outcome", &dat, "--out", &out, "--harmonise-strictness", "1"], "--harmonise is off");
    refused(&["mv", "--exposures", &golden_file("mv_k2_n30", "outcome.tsv"), "--outcome", &golden_file("mv_k2_n30", "outcome.tsv"), "--out", &out], "id.exposure is needed");
    refused(&["clump", "--bfile", &dir.join("no_panel").to_str().unwrap(), "--in", &golden_file("clump_subset", "in.tsv"), "--out", &out], "PLINK would stop");
    refused(&["clump", "--bfile", &golden_file("clump_panel", "panel"), "--in", &golden_file("clump_subset", "in.tsv"), "--out", &out, "--plink-files"], "--function ld_clump_local");
    assert!(std::fs::read_dir(&dir).unwrap().next().is_none(), "a refused command line wrote a file");
}

/// A run without random methods needs no seed; the log has the command line and no more of
/// the machine than the user typed; every file the command names is written.
#[test]
fn mr_with_every_analysis() {
    let dir = scratch("cli_every_analysis");
    let dat = golden_file("sens_n010_plain", "dat.tsv");
    let out = dir.join("all").to_str().unwrap().to_string();
    let (ran, stderr) = run(&strs(&["mr", "--exact", "--dat", &dat, "--method-list", "mr_ivw,mr_egger_regression", "--heterogeneity", "--pleiotropy", "--singlesnp", "--leaveoneout", "--directionality", "--steiger-filtering"]), &out);
    assert_eq!(ran.status, 0, "{stderr}");
    for suffix in ["mr.tsv", "heterogeneity.tsv", "pleiotropy.tsv", "singlesnp.tsv", "leaveoneout.tsv", "directionality.tsv", "steiger_filtering.tsv", "log"] {
        assert!(std::path::Path::new(&format!("{out}.{suffix}")).exists(), "{suffix}");
    }
    // each analysis is the R call on the same table: the same as the key gives for it alone
    let case = golden::cases("sens_n010_plain").remove(0);
    for (call, suffix) in [("het_default", "heterogeneity.tsv"), ("pleiotropy", "pleiotropy.tsv"), ("single_default", "singlesnp.tsv"), ("loo_default", "leaveoneout.tsv"), ("steiger", "directionality.tsv"), ("steiger_filtering", "steiger_filtering.tsv")] {
        let k = readback::key(call, &case.expected(call)).unwrap();
        readback::frame_value(&k, &format!("{out}.{suffix}")).unwrap_or_else(|e| panic!("{call}: {e}"));
    }
    let log = std::fs::read_to_string(format!("{out}.log")).unwrap();
    assert!(log.starts_with(&format!("mr_fast {}\ncommand: mr_fast mr --exact --dat {dat} ", env!("CARGO_PKG_VERSION"))) && log.ends_with("exit status: 0\n"), "{log}");
    let typed = [dat.as_str(), out.as_str()];
    for word in log.split_whitespace() { assert!(!word.starts_with('/') || typed.iter().any(|t| word.starts_with(t)), "the log names {word}"); }
}

/// One call stops (the original's message, exit status 3, no file for it); the others are run.
#[test]
fn a_call_that_stops() {
    let dir = scratch("cli_stops");
    let out = dir.join("x").to_str().unwrap().to_string();
    let dat = golden_file("sens_n010_plain", "dat.tsv");
    let (ran, stderr) = run(&strs(&["mr", "--exact", "--dat", &dat, "--method-list", "mr_ivw", "--singlesnp", "--single-method", "mr_meta_fixed", "--all-method", "mr_ivw", "--leaveoneout"]), &out);
    assert_eq!(ran.status, 3, "{stderr}");
    assert!(stderr.contains("Error: Package \"meta\" must be installed to use this function.\n"));
    assert!(std::path::Path::new(&format!("{out}.mr.tsv")).exists() && std::path::Path::new(&format!("{out}.leaveoneout.tsv")).exists());
    assert!(!std::path::Path::new(&format!("{out}.singlesnp.tsv")).exists());
    // a file of an earlier run under the same name does not survive a call that stops
    std::fs::write(format!("{out}.singlesnp.tsv"), "old\n").unwrap();
    let (ran, _) = run(&strs(&["mr", "--exact", "--dat", &dat, "--mr", "false", "--singlesnp", "--single-method", "mr_meta_fixed", "--all-method", "mr_ivw"]), &out);
    assert!(ran.status == 3 && !std::path::Path::new(&format!("{out}.singlesnp.tsv")).exists() && !std::path::Path::new(&format!("{out}.mr.tsv")).exists());
}

/// presso on a table of several pairs: every pair is seeded anew, so a pair gives what it
/// gives alone; a pair that stops has its message and exit status 1.
#[test]
fn presso_pairs() {
    let dir = scratch("cli_presso_pairs");
    let table = std::fs::read_to_string(golden_file("presso_multi_pairs_wrapper", "dat.tsv")).unwrap();
    let header = table.lines().next().unwrap().to_string();
    let col = header.split('\t').position(|c| c == "id.exposure").unwrap();
    let ocol = header.split('\t').position(|c| c == "id.outcome").unwrap();
    let all = dir.join("all.tsv");
    // the three pairs of the case, and three variants of a fourth, which are too few
    let extra: String = table.lines().skip(1).take(3).map(|l| l.replace("e1", "e9") + "\n").collect();
    std::fs::write(&all, format!("{table}{extra}")).unwrap();
    let out = dir.join("all").to_str().unwrap().to_string();
    let options = ["presso", "--exact", "--seed", "7", "--OUTLIERtest", "--DISTORTIONtest", "--NbDistribution", "300"];
    let (ran, stderr) = run(&[strs(&options), strs(&["--dat", all.to_str().unwrap()])].concat(), &out);
    assert_eq!(ran.status, 1, "{stderr}");
    let read = |path: String| mr_fast_cli::tables::Raw::read(&path).unwrap();
    let global = read(format!("{out}.presso_global.tsv"));
    let message: Vec<&str> = global.col("message").unwrap().iter().map(|c| c.text.as_str()).collect();
    assert_eq!(message, ["NA", "NA", "NA", "Not enough intrumental variables"]);
    assert!(stderr.contains("mr_fast: stopped: Not enough intrumental variables"));
    for (pair, (e, o)) in [("e1", "o1"), ("e2", "o1"), ("e1", "o2")].iter().enumerate() {
        let one = dir.join(format!("{e}_{o}.tsv"));
        let rows: String = table.lines().skip(1).filter(|l| { let f: Vec<&str> = l.split('\t').collect(); f[col] == *e && f[ocol] == *o }).map(|l| format!("{l}\n")).collect();
        std::fs::write(&one, format!("{header}\n{rows}")).unwrap();
        let alone = dir.join(format!("{e}_{o}")).to_str().unwrap().to_string();
        let (ran, stderr) = run(&[strs(&options), strs(&["--dat", one.to_str().unwrap()])].concat(), &alone);
        assert_eq!(ran.status, 0, "{stderr}");
        let (a, b) = (read(format!("{alone}.presso_global.tsv")), &global);
        for (name, c) in a.names.iter().zip(&a.cols) { assert_eq!(c[0], b.col(name).unwrap()[pair], "{e} {o} {name}"); }
        let (a, b) = (read(format!("{alone}.presso.tsv")), read(format!("{out}.presso.tsv")));
        for (name, c) in a.names.iter().zip(&a.cols) { assert_eq!(c[..], b.col(name).unwrap()[2 * pair..2 * pair + 2], "{e} {o} {name}"); }
    }
}

/// ld_clump (the default of `clump`): one clumping per id, each the same as ld_clump_local
/// on the rows of that id.
#[test]
fn clump_per_id() {
    let dir = scratch("cli_clump_per_id");
    let panel = golden_file("clump_panel", "panel");
    let one = std::fs::read_to_string(golden_file("clump_subset", "in.tsv")).unwrap();
    let two: String = one.lines().enumerate().map(|(i, l)| if i > 0 && i % 2 == 0 { l.replace("\te1", "\te2") + "\n" } else { format!("{l}\n") }).collect();
    let input = dir.join("in.tsv");
    std::fs::write(&input, &two).unwrap();
    let out = dir.join("by_id").to_str().unwrap().to_string();
    let (ran, stderr) = run(&strs(&["clump", "--exact", "--bfile", &panel, "--in", input.to_str().unwrap(), "--clump-r2", "0.1", "--clump-p", "1"]), &out);
    assert_eq!(ran.status, 0, "{stderr}");
    let rsid = |path: String| -> Vec<String> { mr_fast_cli::tables::Raw::read(&path).unwrap().col("rsid").unwrap().iter().map(|c| c.text.clone()).collect() };
    let mut separately = Vec::new();
    for id in ["e1", "e2"] {
        let part = dir.join(format!("{id}.tsv"));
        std::fs::write(&part, two.lines().enumerate().filter(|(i, l)| *i == 0 || l.ends_with(id)).map(|(_, l)| format!("{l}\n")).collect::<String>()).unwrap();
        let o = dir.join(id).to_str().unwrap().to_string();
        let (ran, stderr) = run(&strs(&["clump", "--exact", "--function", "ld_clump_local", "--bfile", &panel, "--in", part.to_str().unwrap(), "--clump-r2", "0.1", "--clump-p", "1"]), &o);
        assert_eq!(ran.status, 0, "{stderr}");
        separately.extend(rsid(format!("{o}.clumped.tsv")));
    }
    let together = rsid(format!("{out}.clumped.tsv"));
    assert!(!together.is_empty() && together.len() < two.lines().count() - 1);
    assert_eq!(together, separately);
}

#[test]
fn selftest() {
    let (status, out, err) = run_raw(&strs(&["selftest"]));
    assert!(status == 0 && out.starts_with("selftest: ok"), "{out}{err}");
}

/// The comparison is on the bits: one number that is the neighbouring double, a warning
/// that is missing or another exit status is a difference.
#[test]
fn the_comparison_sees_one_bit() {
    let dir = scratch("cli_one_bit");
    let case = golden::cases("mr_n0010_plain").remove(0);
    let out = dir.join("x").to_str().unwrap().to_string();
    let (ran, _) = run(&strs(&["mr", "--exact", "--seed", "1", "--nboot", "100", "--dat", &golden_file("mr_n0010_plain", "dat.tsv")]), &out);
    let lines = case.expected("default_list");
    let path = format!("{out}.mr.tsv");
    readback::frame("default_list", &lines, &path, &ran).unwrap();
    let text = std::fs::read_to_string(&path).unwrap();
    // the standard error of the first row, as the next double above it (the last digit of a
    // text of 17 digits can change without the double changing, so the text is made from the bits)
    let mut rows: Vec<Vec<String>> = text.lines().map(|l| l.split('\t').map(|s| s.to_string()).collect()).collect();
    let se = rows[0].iter().position(|c| c == "se").unwrap();
    let x: f64 = rows[1][se].parse().unwrap();
    rows[1][se] = mr_fast_cli::tables::fmt_f64(f64::from_bits(x.to_bits() + 1));
    std::fs::write(&path, rows.iter().map(|r| r.join("\t") + "\n").collect::<String>()).unwrap();
    let e = readback::frame("default_list", &lines, &path, &ran).unwrap_err();
    assert!(e.contains("$se"), "{e}");
    std::fs::write(&path, &text).unwrap();
    let mut with_warning = lines.clone();
    with_warning.insert(0, "default_list WARNING NaNs produced".to_string());
    assert!(readback::frame("default_list", &with_warning, &path, &ran).is_err());
    let other_status = readback::Ran { status: 3, messages: Vec::new(), out: out.clone() };
    assert!(readback::frame("default_list", &lines, &path, &other_status).is_err());
}
