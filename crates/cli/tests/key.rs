// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The bundled answer key (`tests/golden`) through the binary: every call of the key that a
//! command can express is run with `mr_fast` on the input files of its case, the tables it
//! writes are read back, and every value is compared on its bits with `expected/<call>.txt`
//! (`mr_fast_cli::readback`); the warnings and the error against stderr, and the exit status.
//! For clumping and the LD matrix also PLINK's own file byte for byte, its exit status and
//! the lines of its log that the key keeps.
mod common;
use common::{parallel, run, scratch, strs};
use fast_base::golden::{self, Call, Case};
use mr_fast_cli::readback::{self, Ran};

/// What a group of cases gave: calls identical, the differences, and the calls the command
/// line cannot express with the reason.
#[derive(Default)]
struct Report {
    identical: usize,
    different: Vec<String>,
    not_expressible: Vec<String>,
}

/// One call: the options of the command (without `--out`), and the comparison of what it
/// left; or the reason why the command line cannot express the call.
type Plan = Result<(Vec<String>, Box<dyn Fn(&Call, &[String], &Ran) -> Result<(), String> + Send>), String>;

fn run_group(prefix: &str, plan: &(dyn Fn(&Case, &Call) -> Plan + Sync)) -> Report {
    let dir = scratch(&format!("key_{prefix}"));
    let only = std::env::var("GOLDEN_ONLY").ok();
    let mut jobs: Vec<(Case, Call)> = Vec::new();
    for case in golden::cases(prefix) {
        if only.as_ref().map(|o| !case.name.contains(o.as_str())).unwrap_or(false) { continue; }
        for call in case.calls() { jobs.push((Case { name: case.name.clone(), dir: case.dir.clone() }, call)); }
    }
    let results = parallel(jobs.len(), &|i| {
        let (case, call) = &jobs[i];
        let id = format!("{}/{}", case.name, call.name);
        let (args, check) = match plan(case, call) { Ok(p) => p, Err(reason) => return Err(format!("{id}: {reason}")) };
        let out = dir.join(&case.name).join(&call.name);
        let (ran, stderr) = run(&args, out.to_str().unwrap());
        Ok(check(call, &case.expected(&call.name), &ran).map_err(|e| format!("{id} ({}): {e}\n      command: mr_fast {}\n      stderr: {}", call.function, args.join(" "), stderr.lines().take(3).collect::<Vec<_>>().join(" | "))))
    });
    let mut rep = Report::default();
    for r in results {
        match r { Err(reason) => rep.not_expressible.push(reason), Ok(Ok(())) => rep.identical += 1, Ok(Err(d)) => rep.different.push(d) }
    }
    eprintln!("answer key `{prefix}` through the binary: {} calls run, {} identical, {} different, {} not expressible on the command line",
              rep.identical + rep.different.len(), rep.identical, rep.different.len(), rep.not_expressible.len());
    for d in &rep.different { eprintln!("  DIFFERENT {d}"); }
    for d in &rep.not_expressible { eprintln!("  NOT EXPRESSIBLE {d}"); }
    rep
}

fn file(case: &Case, name: &str) -> String { case.dir.join(name).to_str().unwrap().to_string() }
/// The seed of a call as `calls.tsv` holds it (it may be negative).
fn seed(case: &Case, call: &Call) -> Option<String> {
    let t = case.table("calls.tsv");
    let i = t.col("call").unwrap().iter().position(|c| *c == call.name).unwrap();
    Some(t.col("seed").unwrap()[i].clone()).filter(|s| !s.is_empty() && s != "NA")
}
/// `--name value` for every argument of the call that is one of `names` (R's `a_b` is `--a-b`).
fn pass(call: &Call, args: &mut Vec<String>, names: &[&str]) {
    for (k, v) in &call.args { if names.contains(&k.as_str()) { args.push(format!("--{}", k.replace('_', "-"))); args.push(v.clone()); } }
}
fn frame_check(suffix: &'static str) -> Box<dyn Fn(&Call, &[String], &Ran) -> Result<(), String> + Send> {
    Box::new(move |call, lines, ran| readback::frame(&call.name, lines, &format!("{}.{suffix}", ran.out), ran))
}
fn done(rep: &Report, calls: usize) {
    assert!(rep.different.is_empty() && rep.not_expressible.is_empty(), "{} different, {} not expressible", rep.different.len(), rep.not_expressible.len());
    if std::env::var("GOLDEN_ONLY").is_err() { assert_eq!(rep.identical, calls); }
}

#[test]
fn harmonise() {
    let rep = run_group("harmonise_", &|case, call| {
        if call.function != "harmonise_data" { return Err(format!("no command for {}", call.function)); }
        // the type of `action` (R integer or double) is recorded with the call: 2L is an integer
        let l = if call.arg("action_type") == Some("integer") { "L" } else { "" };
        let action = call.arg("action").unwrap().split(',').map(|a| format!("{a}{l}")).collect::<Vec<_>>().join(",");
        Ok((strs(&["harmonise", "--exact", "--exposure", &file(case, "exposure.tsv"), "--outcome", &file(case, "outcome.tsv"), "--action", &action]), frame_check("harmonised.tsv")))
    });
    done(&rep, 44);
}

/// `mr()` and the analyses that go with it: one call of the key is one run of `mr_fast mr`
/// with that call alone (`--mr false` for the analyses), so that the random stream starts at
/// the seed of the call.
fn mr_plan(case: &Case, call: &Call) -> Plan {
    let mut args = strs(&["mr", "--exact", "--dat", &file(case, "dat.tsv")]);
    if let Some(s) = seed(case, call) { args.extend(strs(&["--seed", &s])); }
    pass(call, &mut args, &["nboot", "phi", "penk", "alpha"]);
    let known: &[&str] = match call.function.as_str() {
        "mr" => &["method_list"],
        "mr_heterogeneity" => &["method_list"],
        "mr_singlesnp" => &["single_method", "all_method"],
        "mr_leaveoneout" => &["method"],
        _ => &[],
    };
    if let Some((k, _)) = call.args.iter().find(|(k, _)| !known.contains(&k.as_str()) && !["nboot", "phi", "penk", "alpha"].contains(&k.as_str())) {
        return Err(format!("the argument {k} of {} has no option", call.function));
    }
    let suffix = match call.function.as_str() {
        "mr" => { pass(call, &mut args, &["method_list"]); "mr.tsv" }
        "mr_heterogeneity" => {
            args.extend(strs(&["--mr", "false", "--heterogeneity"]));
            if let Some(l) = call.arg("method_list") { args.extend(strs(&["--heterogeneity-method-list", l])); }
            "heterogeneity.tsv"
        }
        "mr_pleiotropy_test" => { args.extend(strs(&["--mr", "false", "--pleiotropy"])); "pleiotropy.tsv" }
        "mr_singlesnp" => { args.extend(strs(&["--mr", "false", "--singlesnp"])); pass(call, &mut args, &["single_method", "all_method"]); "singlesnp.tsv" }
        "mr_leaveoneout" => {
            args.extend(strs(&["--mr", "false", "--leaveoneout"]));
            if let Some(m) = call.arg("method") { args.extend(strs(&["--leaveoneout-method", m])); }
            "leaveoneout.tsv"
        }
        "directionality_test" => { args.extend(strs(&["--mr", "false", "--directionality"])); "directionality.tsv" }
        "steiger_filtering" => { args.extend(strs(&["--mr", "false", "--steiger-filtering"])); "steiger_filtering.tsv" }
        other => return Err(format!("no command for {other}")),
    };
    Ok((args, frame_check(suffix)))
}

#[test]
fn mr() { done(&run_group("mr_", &mr_plan), 95); }

#[test]
fn sensitivity() { done(&run_group("sens_", &mr_plan), 182); }

#[test]
fn presso() {
    let rep = run_group("presso_", &|case, call| {
        let mut args = strs(&["presso", "--exact", "--dat", &file(case, "dat.tsv")]);
        pass(call, &mut args, &["NbDistribution", "SignifThreshold"]);
        // set.seed(global_seed) before the call, or the argument seed of mr_presso: the stream
        // is the same, because mr_presso sets its seed before anything else
        let global = call.arg("global_seed").filter(|s| *s != "NA").map(|s| s.to_string());
        match call.function.as_str() {
            "mr_presso" => {
                let Some(s) = seed(case, call).or(global) else { return Err("mr_presso without a seed (R's stream as the session left it)".into()); };
                args.extend(strs(&["--seed", &s]));
                pass(call, &mut args, &["OUTLIERtest", "DISTORTIONtest"]);
                // the key calls mr_presso on the table as it is; the command drops the rows
                // with mr_keep FALSE unless told not to
                let keep = case.table("dat.tsv");
                if keep.col("mr_keep").map(|c| c.iter().any(|v| v != "TRUE")).unwrap_or(true) { args.push("--all-rows".into()); }
                Ok((args, Box::new(|call: &Call, lines: &[String], ran: &Ran| readback::presso(&call.name, lines, ran))))
            }
            "run_mr_presso" => {
                let Some(s) = global else { return Err("run_mr_presso without a seed".into()); };
                args.extend(strs(&["--seed", &s, "--run-mr-presso"]));
                Ok((args, Box::new(|call: &Call, lines: &[String], ran: &Ran| readback::presso_wrapper(&call.name, lines, ran))))
            }
            other => Err(format!("no command for {other}")),
        }
    });
    done(&rep, 71);
}

/// The shortcuts of `presso` against the plain path: every call of the key, and `mr_presso`
/// with both tests on every table of the key (several pairs in some), once with `--plain`,
/// once with `--threads 1` and once with `--threads 4`. The three runs must leave the same
/// bytes in every table, the same log but for its line `command:` and the same stderr.
#[test]
fn presso_plain_and_threads() {
    let dir = scratch("key_presso_plain");
    let mut jobs: Vec<(String, Vec<String>)> = Vec::new();
    for case in golden::cases("presso_") {
        let dat = file(&case, "dat.tsv");
        for call in case.calls() {
            let mut args = strs(&["presso", "--exact", "--dat", &dat]);
            pass(&call, &mut args, &["NbDistribution", "SignifThreshold"]);
            let s = seed(&case, &call).or(call.arg("global_seed").filter(|s| *s != "NA").map(|s| s.to_string())).unwrap_or_else(|| "1".into());
            args.extend(strs(&["--seed", &s]));
            match call.function.as_str() {
                "mr_presso" => { pass(&call, &mut args, &["OUTLIERtest", "DISTORTIONtest"]); args.push("--all-rows".into()); }
                "run_mr_presso" => args.push("--run-mr-presso".into()),
                _ => continue,
            }
            jobs.push((format!("{}.{}", case.name, call.name), args));
        }
        for (name, more) in [("kept", vec![]), ("all", vec!["--all-rows"]), ("few", vec!["--NbDistribution", "90", "--SignifThreshold", "0.2"])] {
            let mut args = strs(&["presso", "--exact", "--dat", &dat, "--seed", "7", "--OUTLIERtest", "--DISTORTIONtest"]);
            args.extend(strs(&more));
            jobs.push((format!("{}.both_tests_{name}", case.name), args));
        }
    }
    let results = parallel(jobs.len(), &|i| {
        let (name, args) = &jobs[i];
        let mut runs = Vec::new();
        for (tag, more) in [("plain", vec!["--plain"]), ("t1", vec!["--threads", "1"]), ("t4", vec!["--threads", "4"])] {
            let out = dir.join(format!("{name}.{tag}")).to_str().unwrap().to_string();
            let mut a = args.clone();
            a.extend(strs(&more));
            let (ran, stderr) = run(&a, &out);
            let tables: Vec<Option<Vec<u8>>> = ["presso.tsv", "presso_global.tsv", "presso_outliers.tsv"].iter().map(|x| bytes(format!("{out}.{x}").into())).collect();
            let log: Vec<String> = lines_of(bytes(format!("{out}.log").into())).into_iter().filter(|l| !l.starts_with("command: ")).map(|l| l.replace(&out, "OUT")).collect();
            runs.push((tag, ran.status, stderr, tables, log));
        }
        let wrote = runs[0].3.iter().filter(|t| t.is_some()).count();
        for r in &runs[1..] {
            if (r.1, &r.2, &r.3, &r.4) != (runs[0].1, &runs[0].2, &runs[0].3, &runs[0].4) { return Err(format!("{name}: --{} differs from --plain\n      command: mr_fast {}", r.0, args.join(" "))); }
        }
        Ok(wrote)
    });
    let different: Vec<&String> = results.iter().filter_map(|r| r.as_ref().err()).collect();
    let tables: usize = results.iter().filter_map(|r| r.as_ref().ok()).sum();
    eprintln!("presso, the shortcuts against the plain path: {} command lines, each with --plain, --threads 1 and --threads 4; {} identical ({tables} tables), {} different", jobs.len(), jobs.len() - different.len(), different.len());
    for d in &different { eprintln!("  DIFFERENT {d}"); }
    assert!(different.is_empty());
    assert!(jobs.len() >= 71 && tables > 200);
}

/// The multivariable functions on the tables of the key, which are harmonised already (the
/// key builds the list mvdat from them, as `mr_fast mv` does without `--harmonise`).
#[test]
fn mv() {
    let rep = run_group("mv_", &|case, call| {
        let mut args = strs(&["mv", "--exact", "--exposures", &file(case, "exposures.tsv"), "--outcome", &file(case, "outcome.tsv"), "--function", &call.function]);
        pass(call, &mut args, &["intercept", "instrument_specific", "pval_threshold"]);
        Ok((args, Box::new(|call: &Call, lines: &[String], ran: &Ran| readback::mv(&call.name, lines, ran))))
    });
    done(&rep, 308);
}

/// `mv_harmonise_data` alone (the list mvdat as tables), and followed by one of the four
/// functions (`--harmonise`): the warnings of the harmonisation come first, and its error is
/// the error of the call.
#[test]
fn mv_harmonise() {
    let rep = run_group("mvh_", &|case, call| {
        let mut args = strs(&["mv", "--exact", "--exposures", &file(case, "exposures.tsv"), "--outcome", &file(case, "outcome.tsv"), "--function", &call.function]);
        if call.function != "mv_harmonise_data" { args.push("--harmonise".into()); }
        pass(call, &mut args, &["harmonise_strictness", "intercept", "instrument_specific", "pval_threshold"]);
        if call.function == "mv_harmonise_data" { return Ok((args, Box::new(|call: &Call, lines: &[String], ran: &Ran| readback::mvdat(&call.name, lines, ran)))); }
        Ok((args, Box::new(|call: &Call, lines: &[String], ran: &Ran| readback::mv(&call.name, lines, ran))))
    });
    done(&rep, 110);
}

/// The tables that `--function mv_harmonise_data` writes are an input of `mr_fast mv`: the
/// four functions on them give what they give after `--harmonise` (the key), wherever the
/// exposure ids are not missing and there is one outcome.
#[test]
fn mv_on_the_tables_of_mv_harmonise() {
    let dir = scratch("key_mvh_two_steps");
    let (mut identical, mut refused) = (0, Vec::new());
    for case in golden::cases("mvh_") {
        let calls = case.calls();
        if !calls.iter().any(|c| c.function != "mv_harmonise_data") { continue; }
        let step1 = dir.join(format!("{}.mvdat", case.name)).to_str().unwrap().to_string();
        let (ran, _) = run(&strs(&["mv", "--exact", "--exposures", &file(&case, "exposures.tsv"), "--outcome", &file(&case, "outcome.tsv"), "--function", "mv_harmonise_data"]), &step1);
        for call in calls.iter().filter(|c| c.function != "mv_harmonise_data") {
            let lines = case.expected(&call.name);
            let k = readback::key(&call.name, &lines).unwrap();
            if ran.status != 0 { assert!(k.error.is_some(), "{}/{}", case.name, call.name); continue; }
            let mut args = strs(&["mv", "--exact", "--exposures", &format!("{step1}.mvdat_exposures.tsv"), "--outcome", &format!("{step1}.mvdat_outcome.tsv"), "--function", &call.function]);
            pass(call, &mut args, &["intercept", "instrument_specific", "pval_threshold"]);
            let out = dir.join(format!("{}.{}", case.name, call.name)).to_str().unwrap().to_string();
            let (ran2, stderr) = run(&args, &out);
            if ran2.status == 2 { refused.push(format!("{}/{}: {}", case.name, call.name, stderr.trim())); continue; }
            // the warnings of the harmonisation belong to the first step
            let both = Ran { status: ran2.status, messages: ran.messages.iter().chain(&ran2.messages).cloned().collect(), out };
            readback::mv(&call.name, &lines, &both).unwrap_or_else(|e| panic!("{}/{}: {e}", case.name, call.name));
            identical += 1;
        }
    }
    eprintln!("mv on the tables of mv_harmonise_data: {identical} calls identical to the key, {} refused", refused.len());
    for r in &refused { eprintln!("  REFUSED {r}"); }
    assert!(identical >= 30 && refused.iter().all(|r| r.starts_with("mvh_several_outcomes/")));
}

fn panel() -> String { golden::root().join("clump_panel").join("panel").to_str().unwrap().to_string() }
fn bytes(path: std::path::PathBuf) -> Option<Vec<u8>> { std::fs::read(path).ok() }
fn lines_of(b: Option<Vec<u8>>) -> Vec<String> { String::from_utf8(b.unwrap_or_default()).unwrap().lines().map(|s| s.to_string()).collect() }
/// PLINK's exit status as `PREFIX.log` has it, and the lines of `PREFIX.plink.log` that `kept` keeps.
fn plink_log(out: &str, kept: &dyn Fn(&String) -> bool) -> Vec<String> {
    let status = lines_of(bytes(format!("{out}.log").into())).iter().find_map(|l| l.strip_prefix("PLINK exit status: ").map(|s| s.to_string())).unwrap_or_else(|| "none".into());
    let mut log = vec![format!("exit_status {status}")];
    log.extend(lines_of(bytes(format!("{out}.plink.log").into())).into_iter().filter(kept));
    log
}

#[test]
fn clump() {
    let rep = run_group("clump_", &|case, call| {
        if call.function != "ld_clump_local" { return Err(format!("no command for {}", call.function)); }
        let mut args = strs(&["clump", "--exact", "--function", "ld_clump_local", "--bfile", &panel(), "--in", &file(case, "in.tsv"), "--plink-files"]);
        pass(call, &mut args, &["clump_kb", "clump_r2", "clump_p"]);
        let expected = case.dir.join("expected");
        Ok((args, Box::new(move |call: &Call, lines: &[String], ran: &Ran| {
            readback::clump(&call.name, lines, ran)?;
            // PLINK's own file, and of its log the lines the key keeps (make_golden_clump.R)
            if bytes(format!("{}.clumped", ran.out).into()) != bytes(expected.join(format!("{}.clumped", call.name))) { return Err("PREFIX.clumped is not PLINK's file".into()); }
            let log = plink_log(&ran.out, &|l| l.starts_with("Warning") || l.starts_with("Error") || l.contains("clump"));
            if log != lines_of(bytes(expected.join(format!("{}.plink_log.txt", call.name)))) { return Err(format!("PLINK's log: {log:?}")); }
            Ok(())
        })))
    });
    done(&rep, 45);
}

#[test]
fn ld() {
    let lists = scratch("key_ld_lists");
    let rep = run_group("ld_", &|case, call| {
        if call.function != "ld_matrix_local" { return Err(format!("no command for {}", call.function)); }
        // --variants takes one name per line: the column of in.tsv without its header line
        let list = lists.join(format!("{}.txt", case.name));
        let text: String = std::fs::read_to_string(case.dir.join("in.tsv")).unwrap().lines().skip(1).map(|l| format!("{l}\n")).collect();
        std::fs::write(&list, text).unwrap();
        let alleles = if call.arg("with_alleles") == Some("TRUE") { "true" } else { "false" };
        let args = strs(&["ld", "--exact", "--bfile", &panel(), "--variants", list.to_str().unwrap(), "--with-alleles", alleles, "--plink-files"]);
        let expected = case.dir.join("expected");
        Ok((args, Box::new(move |call: &Call, lines: &[String], ran: &Ran| {
            readback::ld(&call.name, lines, ran)?;
            if bytes(format!("{}.ld", ran.out).into()) != bytes(expected.join("plink.ld")) { return Err("PREFIX.ld is not PLINK's file".into()); }
            let log = plink_log(&ran.out, &|l| l.starts_with("Warning") || l.starts_with("Error") || l.contains("--r ")
                || l.contains("variant and") || l.contains("variants and") || l.contains("variant remaining") || l.contains("variants remaining"));
            if log != lines_of(bytes(expected.join("plink_log.txt"))) { return Err(format!("PLINK's log: {log:?}")); }
            Ok(())
        })))
    });
    done(&rep, 24);
}

/// The plain path against the shortcuts, for clumping and the LD matrix: every call of the
/// bundled key (and `ld_clump` on each of its tables, one clumping per id), a larger matrix
/// and a table of many ids are run with
/// `--plain`, without it, and with `--threads 1` and `--threads 4`; every file written and
/// stderr must have the same bytes in the four runs. Only the line of `PREFIX.log` that
/// repeats the command line is left out, since the command lines differ.
#[test]
fn plain_and_shortcuts_write_the_same() {
    let dir = scratch("key_plain");
    let lists = scratch("key_plain_lists");
    let mut jobs: Vec<(String, Vec<String>)> = Vec::new();
    for case in golden::cases("clump_") {
        if !case.dir.join("in.tsv").exists() { continue; }
        for call in case.calls() {
            for function in ["ld_clump_local", "ld_clump"] {
                let mut args = strs(&["clump", "--exact", "--function", function, "--bfile", &panel(), "--in", &file(&case, "in.tsv")]);
                if function == "ld_clump_local" { args.push("--plink-files".into()); }
                pass(&call, &mut args, &["clump_kb", "clump_r2", "clump_p"]);
                jobs.push((format!("{}.{}.{function}", case.name, call.name), args));
            }
        }
    }
    for case in golden::cases("ld_") {
        let list = lists.join(format!("{}.txt", case.name));
        let text: String = std::fs::read_to_string(case.dir.join("in.tsv")).unwrap().lines().skip(1).map(|l| format!("{l}\n")).collect();
        std::fs::write(&list, text).unwrap();
        for call in case.calls() {
            let alleles = if call.arg("with_alleles") == Some("TRUE") { "true" } else { "false" };
            jobs.push((format!("{}.{}", case.name, call.name), strs(&["ld", "--exact", "--bfile", &panel(), "--variants", list.to_str().unwrap(), "--with-alleles", alleles, "--plink-files"])));
        }
    }
    // and beyond the key: the matrix of 300 variants of the panel (its rows are then formatted
    // on several threads), and a table of every variant under 40 ids (clumped side by side)
    let bim = std::fs::read_to_string(format!("{}.bim", panel())).unwrap();
    let names: Vec<&str> = bim.lines().filter_map(|l| l.split_whitespace().nth(1)).collect();
    let list = lists.join("many.txt");
    std::fs::write(&list, names.iter().skip(200).take(300).map(|n| format!("{n}\n")).collect::<String>()).unwrap();
    jobs.push(("many.ld".into(), strs(&["ld", "--exact", "--bfile", &panel(), "--variants", list.to_str().unwrap(), "--plink-files"])));
    let table = lists.join("many.tsv");
    std::fs::write(&table, format!("rsid\tpval\tid\n{}", names.iter().enumerate().map(|(i, n)| format!("{n}\t{}e-{}\tid{}\n", 1 + i % 9, 1 + (i * 7) % 23, (i * 13) % 40)).collect::<String>())).unwrap();
    for (name, r2) in [("many.clump_r0.001", "0.001"), ("many.clump_r0.5", "0.5")] {
        jobs.push((name.into(), strs(&["clump", "--exact", "--bfile", &panel(), "--in", table.to_str().unwrap(), "--clump-r2", r2, "--clump-p", "1", "--clump-kb", "250"])));
    }
    let key_jobs = jobs.len() - 3;
    let modes: [(&str, &[&str]); 4] = [("plain", &["--plain"]), ("default", &[]), ("threads1", &["--threads", "1"]), ("threads4", &["--threads", "4"])];
    /// The files of a run by suffix, the log without its command line.
    fn files(dir: &std::path::Path, name: &str) -> Vec<(String, Vec<u8>)> {
        let mut v: Vec<(String, Vec<u8>)> = std::fs::read_dir(dir).unwrap().filter_map(|e| e.ok()).filter_map(|e| {
            let f = e.file_name().to_string_lossy().into_owned();
            let suffix = f.strip_prefix(&format!("{name}."))?.to_string();
            let mut bytes = std::fs::read(e.path()).unwrap();
            if suffix == "log" { bytes = String::from_utf8(bytes).unwrap().lines().filter(|l| !l.starts_with("command: ")).map(|l| format!("{l}\n")).collect::<String>().into_bytes(); }
            Some((suffix, bytes))
        }).collect();
        v.sort();
        v
    }
    let results = parallel(jobs.len(), &|i| {
        let (name, args) = &jobs[i];
        let mut first: Option<(i32, String, Vec<(String, Vec<u8>)>)> = None;
        for (mode, extra) in modes {
            // the four runs write to the same prefix, one after the other (a run removes what
            // an earlier one left), so that the file names in stderr and in the log are the same
            for e in std::fs::read_dir(&dir).unwrap().filter_map(|e| e.ok()) {
                if e.file_name().to_string_lossy().starts_with(&format!("{name}.")) { std::fs::remove_file(e.path()).unwrap(); }
            }
            let mut a = args.clone();
            a.extend(strs(extra));
            let (ran, stderr) = run(&a, dir.join(name).to_str().unwrap());
            let got = (ran.status, stderr, files(&dir, name));
            if got.2.is_empty() { return Err(format!("{name} ({mode}): no file written")); }
            if name.starts_with("many.") && (got.0 != 0 || !got.2.iter().any(|f| f.0.ends_with(".tsv"))) { return Err(format!("{name} ({mode}): no table written")); }
            match &first {
                None => first = Some(got),
                Some(want) => {
                    if want.0 != got.0 { return Err(format!("{name}: exit status {} with --plain, {} with {mode}", want.0, got.0)); }
                    if want.1 != got.1 { return Err(format!("{name}: stderr differs between --plain and {mode}")); }
                    if want.2.iter().map(|f| &f.0).collect::<Vec<_>>() != got.2.iter().map(|f| &f.0).collect::<Vec<_>>() { return Err(format!("{name}: other files with --plain than with {mode}")); }
                    if let Some(f) = want.2.iter().zip(&got.2).find(|(a, b)| a.1 != b.1) { return Err(format!("{name}: PREFIX.{} differs between --plain and {mode}", f.0 .0)); }
                }
            }
        }
        Ok(first.unwrap().2.len())
    });
    let different: Vec<&String> = results.iter().filter_map(|r| r.as_ref().err()).collect();
    let files_compared: usize = results.iter().filter_map(|r| r.as_ref().ok()).sum();
    eprintln!("plain path against the shortcuts: {} command lines in 4 modes, {} identical ({files_compared} files each time), {} different", jobs.len(), jobs.len() - different.len(), different.len());
    for d in &different { eprintln!("  DIFFERENT {d}"); }
    assert!(different.is_empty());
    assert_eq!(key_jobs, 2 * 45 + 24);
}
