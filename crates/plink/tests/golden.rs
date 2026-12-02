// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The bundled answer key of clumping and of the LD matrix (`tests/golden/clump_*`, `ld_*`,
//! made by validation/golden/make_golden_clump.R and make_golden_ld.R): what
//! `ieugwasr::ld_clump_local` and `ld_matrix_local` return, PLINK's `.clumped` and `.ld`
//! files byte for byte, its exit status and the lines of its log that the key keeps. Every
//! call is made on the plain path and on the fast path with one and with four threads.
use fast_base::golden::{self, Call, Case};
use fast_base::{Outcome, Value};
use mr_plink::{ld_clump_local_run, ld_matrix_local_run, Panel, Run};

const RUNS: [Run; 3] = [Run::PLAIN, Run { threads: 1, plain: false }, Run { threads: 4, plain: false }];

fn panel(run: Run) -> Panel {
    let prefix = golden::root().join("clump_panel").join("panel");
    Panel::open_with(prefix.to_str().unwrap(), run).unwrap_or_else(|s| panic!("{:?}", s))
}
fn read(case: &Case, name: &str) -> Option<Vec<u8>> { std::fs::read(case.dir.join("expected").join(name)).ok() }
fn number(call: &Call, name: &str) -> f64 { call.arg(name).unwrap().parse().unwrap() }
fn lines_of(bytes: Option<Vec<u8>>) -> Vec<String> { String::from_utf8(bytes.unwrap_or_default()).unwrap().lines().map(|s| s.to_string()).collect() }

#[test]
fn clump_answer_key() { for run in RUNS { clump_answer_key_on(run); } }
fn clump_answer_key_on(run: Run) {
    let panel = panel(run);
    let files_differ = std::cell::RefCell::new(Vec::<String>::new());
    let rep = golden::run("clump_", &|case, call| {
        let dat = case.frame("in.tsv");
        let (out, plink) = ld_clump_local_run(&dat, number(call, "clump_kb"), number(call, "clump_r2"), number(call, "clump_p"), Ok(&panel), run);
        let plink = plink.expect("PLINK was run");
        // PLINK's own file, and of its log the lines the key keeps (make_golden_clump.R:
        // grep("^Warning|^Error|clump|--clump"), without the lines of the options)
        if plink.clumped != read(case, &format!("{}.clumped", call.name)) { files_differ.borrow_mut().push(format!("{}/{}.clumped", case.name, call.name)); }
        let mut log = vec![format!("exit_status {}", plink.status)];
        log.extend(plink.log.iter().filter(|l| l.starts_with("Warning") || l.starts_with("Error") || l.contains("clump")).cloned());
        if log != lines_of(read(case, &format!("{}.plink_log.txt", call.name))) { files_differ.borrow_mut().push(format!("{}/{}.plink_log.txt: {:?}", case.name, call.name, log)); }
        // the key holds the column rsid of what ld_clump_local returned
        Some(match out.value {
            Ok(Value::Frame(f)) => Outcome { warnings: out.warnings, value: Ok(f.get("rsid").cloned().unwrap_or(Value::Null)) },
            other => Outcome { warnings: out.warnings, value: other },
        })
    });
    let files_differ = files_differ.into_inner();
    for f in &files_differ { eprintln!("  DIFFERENT FILE {f}"); }
    assert!(rep.different.is_empty() && rep.not_ported.is_empty() && files_differ.is_empty(), "clump ({run:?}): {} different, {} not ported, {} files differ", rep.different.len(), rep.not_ported.len(), files_differ.len());
    assert_eq!(rep.identical, 45);
}

#[test]
fn ld_answer_key() { for run in RUNS { ld_answer_key_on(run); } }
fn ld_answer_key_on(run: Run) {
    let panel = panel(run);
    let files_differ = std::cell::RefCell::new(Vec::<String>::new());
    let rep = golden::run_lines("ld_", &|case, call| {
        let table = case.table("in.tsv");
        let variants: Vec<&str> = table.col("variant").map(|c| c.iter().map(|s| s.as_str()).collect()).unwrap_or_default();
        let res = ld_matrix_local_run(&variants, call.arg("with_alleles") == Some("TRUE"), Ok(&panel), run);
        // the files of the case are those of the second PLINK run (make_golden_ld.R:
        // grep("^Warning|^Error|variants? (and|remaining)|--r "))
        let (status, log, ld) = match &res.plink {
            Some(p) => (p.status, p.log.clone(), p.ld.clone()),
            None => { let p = mr_plink::ld_matrix(&panel, &variants); (p.status, p.log, p.ld) }
        };
        if ld != read(case, "plink.ld") { files_differ.borrow_mut().push(format!("{}/plink.ld", case.name)); }
        let kept = |l: &String| l.starts_with("Warning") || l.starts_with("Error") || l.contains("--r ")
            || l.contains("variant and") || l.contains("variants and") || l.contains("variant remaining") || l.contains("variants remaining");
        let mut lines = vec![format!("exit_status {status}")];
        lines.extend(log.iter().filter(|l| kept(l)).cloned());
        if lines != lines_of(read(case, "plink_log.txt")) { files_differ.borrow_mut().push(format!("{}/plink_log.txt: {:?}", case.name, lines)); }
        // the matrix, and on a second line the names of its rows
        let mut out = res.outcome.lines(&call.name);
        if res.outcome.value.is_ok() { out.extend(Outcome::ok(Value::str(res.names.clone())).lines(&format!("{}_names", call.name))); }
        Some(out)
    });
    let files_differ = files_differ.into_inner();
    for f in &files_differ { eprintln!("  DIFFERENT FILE {f}"); }
    assert!(rep.different.is_empty() && rep.not_ported.is_empty() && files_differ.is_empty(), "ld ({run:?}): {} different, {} not ported, {} files differ", rep.different.len(), rep.not_ported.len(), files_differ.len());
    assert_eq!(rep.identical, 24);
}
