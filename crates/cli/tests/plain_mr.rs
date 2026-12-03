// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The shortcuts and the threads of `mr_fast mr` against its plain path: every call of the
//! bundled answer key that the command runs (`tests/golden/mr_*` and `sens_*`) is run with
//! `--plain`, without it, with `--threads 1` and with `--threads 4`, and the four runs must
//! leave the same bytes in every file, the same stderr and the same exit status. (That the
//! plain path gives what the originals gave is the matter of `key.rs`.) Follows no original.
mod common;
use common::{parallel, scratch, strs};
use fast_base::golden::{self, Call, Case};
use std::collections::BTreeMap;
use std::path::Path;
use std::process::Command;

/// The options of `mr_fast mr` for a call of the key, as `key.rs` gives them; None for a call
/// the command cannot express.
fn options(case: &Case, call: &Call) -> Option<Vec<String>> {
    let mut args = strs(&["mr", "--exact", "--dat", case.dir.join("dat.tsv").to_str().unwrap()]);
    let t = case.table("calls.tsv");
    let i = t.col("call").unwrap().iter().position(|c| *c == call.name).unwrap();
    let seed = t.col("seed").unwrap()[i].clone();
    if !seed.is_empty() && seed != "NA" { args.extend(strs(&["--seed", &seed])); }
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

/// What a run left: the exit status, stderr, and every file by its name. The log holds the
/// command line; the options that say how the work is organised are taken out of it.
fn run_in(dir: &Path, args: &[String], extra: &[&str]) -> (i32, String, BTreeMap<String, Vec<u8>>) {
    std::fs::create_dir_all(dir).expect("directory of a run");
    let mut all = args.to_vec();
    all.extend(strs(&["--out", "r"]));
    all.extend(strs(extra));
    let o = Command::new(env!("CARGO_BIN_EXE_mr_fast")).args(&all).current_dir(dir).stdin(std::process::Stdio::null()).output().expect("the binary mr_fast");
    let mut files = BTreeMap::new();
    for e in std::fs::read_dir(dir).expect("directory of a run") {
        let e = e.expect("entry");
        let name = e.file_name().to_string_lossy().into_owned();
        let mut bytes = std::fs::read(e.path()).expect("file of a run");
        if name == "r.log" {
            let text = String::from_utf8(bytes).expect("log");
            let tail = format!(" {}", extra.join(" "));
            bytes = text.lines().map(|l| if l.starts_with("command: ") && !extra.is_empty() { l.strip_suffix(tail.as_str()).expect("the options at the end of the command line").to_string() } else { l.to_string() })
                .collect::<Vec<_>>().join("\n").into_bytes();
        }
        files.insert(name, bytes);
    }
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stderr).into_owned(), files)
}

fn group(prefix: &str) -> (usize, Vec<String>) {
    let dir = scratch(&format!("plain_{prefix}"));
    let mut jobs: Vec<(Case, Call)> = Vec::new();
    for case in golden::cases(prefix) {
        for call in case.calls() { jobs.push((Case { name: case.name.clone(), dir: case.dir.clone() }, call)); }
    }
    let results = parallel(jobs.len(), &|i| -> Option<Result<(), String>> {
        let (case, call) = &jobs[i];
        let args = options(case, call)?;
        let at = dir.join(&case.name).join(&call.name);
        let plain = run_in(&at.join("plain"), &args, &["--plain"]);
        for (name, extra) in [("default", &[][..]), ("threads1", &["--threads", "1"][..]), ("threads4", &["--threads", "4"][..])] {
            let got = run_in(&at.join(name), &args, extra);
            let what = if got.0 != plain.0 { "the exit status" } else if got.1 != plain.1 { "stderr" } else if got.2 != plain.2 { "a file" } else { continue };
            return Some(Err(format!("{}/{}: {what} of the run `{}` is not that of --plain (mr_fast {})", case.name, call.name, extra.join(" "), args.join(" "))));
        }
        // a run that left nothing would compare equal
        if !plain.2.contains_key("r.log") { return Some(Err(format!("{}/{}: no log", case.name, call.name))); }
        Some(Ok(()))
    });
    let run = results.iter().flatten().count();
    (run, results.into_iter().flatten().filter_map(|r| r.err()).collect())
}

#[test]
#[ignore = "full tier (a release, and every change to a result path): cargo test --release --workspace -- --include-ignored"]
fn mr_with_and_without_shortcuts() {
    let (run, different) = group("mr_");
    for d in &different { eprintln!("  DIFFERENT {d}"); }
    eprintln!("answer key `mr_`: {run} calls run with --plain, without, with --threads 1 and --threads 4; {} differ", different.len());
    assert!(different.is_empty());
    assert_eq!(run, 95);
}

#[test]
fn sensitivity_with_and_without_shortcuts() {
    let (run, different) = group("sens_");
    for d in &different { eprintln!("  DIFFERENT {d}"); }
    eprintln!("answer key `sens_`: {run} calls run with --plain, without, with --threads 1 and --threads 4; {} differ", different.len());
    assert!(different.is_empty());
    assert_eq!(run, 182);
}

/// One run with every analysis and methods that draw in each of them, so that each call
/// starts in the random stream where the call before it ended; among them calls that stop
/// (a method without Q in mr_heterogeneity stops it after the draws of the first pair, a
/// name that is no method stops mr_singlesnp at its first call), after which the stream goes
/// on. On tables of several pairs, with rows that are not kept, zeros and missing values.
#[test]
fn one_stream_through_all_analyses() {
    let dir = scratch("plain_stream");
    let sets: [&[&str]; 4] = [
        &["--method-list", "mr_weighted_median,mr_ivw,mr_simple_mode,mr_two_sample_ml,mr_egger_regression_bootstrap,mr_penalised_weighted_median", "--heterogeneity", "--heterogeneity-method-list", "mr_ivw,mr_weighted_median,mr_two_sample_ml",
          "--singlesnp", "--all-method", "mr_weighted_median,mr_weighted_mode", "--leaveoneout", "--leaveoneout-method", "mr_simple_median", "--pleiotropy", "--nboot", "30"],
        &["--method-list", "mr_simple_mode_nome,mr_weighted_mode_nome,mr_simple_median", "--heterogeneity", "--heterogeneity-method-list", "mr_ivw,mr_simple_mode,mr_weighted_median",
          "--singlesnp", "--all-method", "mr_simple_median", "--leaveoneout", "--leaveoneout-method", "mr_weighted_mode", "--nboot", "20"],
        &["--method-list", "mr_weighted_mode,nothing", "--singlesnp", "--single-method", "nothing", "--leaveoneout", "--leaveoneout-method", "mr_egger_regression_bootstrap", "--nboot", "25"],
        &["--mr", "false", "--heterogeneity", "--heterogeneity-method-list", "mr_weighted_median,mr_egger_regression_bootstrap", "--singlesnp", "--single-method", "mr_weighted_median", "--all-method", "mr_simple_mode,mr_two_sample_ml",
          "--leaveoneout", "--leaveoneout-method", "mr_penalised_weighted_median", "--nboot", "15", "--phi", "0.5"],
    ];
    let cases = ["mr_multi_pairs", "mr_multi_pairs_shuffled", "sens_multi_pairs", "sens_keep_false", "mr_zero_bx_n15", "mr_na_n15", "mr_se_zero_n15", "mr_outliers_n15", "mr_n0050_plain", "sens_none_kept"];
    let mut jobs: Vec<(String, Vec<String>)> = Vec::new();
    for case in cases {
        for (k, set) in sets.iter().enumerate() {
            let dat = golden::root().join(case).join("dat.tsv");
            let mut args = strs(&["mr", "--exact", "--seed", "7", "--dat", dat.to_str().unwrap()]);
            args.extend(strs(set));
            jobs.push((format!("{case}/{k}"), args));
        }
    }
    let results = parallel(jobs.len(), &|i| -> Result<(bool, bool), String> {
        let (name, args) = &jobs[i];
        let plain = run_in(&dir.join(name).join("plain"), args, &["--plain"]);
        for (variant, extra) in [("default", &[][..]), ("threads1", &["--threads", "1"][..]), ("threads3", &["--threads", "3"][..])] {
            let got = run_in(&dir.join(name).join(variant), args, extra);
            let what = if got.0 != plain.0 { "the exit status" } else if got.1 != plain.1 { "stderr" } else if got.2 != plain.2 { "a file" } else { continue };
            return Err(format!("{name}: {what} of the run `{}` is not that of --plain (mr_fast {})", extra.join(" "), args.join(" ")));
        }
        if plain.1.contains("mr_fast: the layout") { return Err(format!("{name}: the layout did not check")); }
        Ok((plain.0 == 3, plain.2.len() > 2))
    });
    let different: Vec<&String> = results.iter().filter_map(|r| r.as_ref().err()).collect();
    for d in &different { eprintln!("  DIFFERENT {d}"); }
    assert!(different.is_empty());
    // some runs had a call that stopped, and went on to write the tables of the calls after it
    let stopped_and_wrote = results.iter().filter(|r| matches!(r, Ok((true, true)))).count();
    let clean = results.iter().filter(|r| matches!(r, Ok((false, _)))).count();
    assert!(stopped_and_wrote >= 5 && clean >= 5, "{stopped_and_wrote} runs with a call that stopped, {clean} without");
}
