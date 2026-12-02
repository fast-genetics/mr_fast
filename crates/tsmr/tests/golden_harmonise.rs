// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `harmonise_data` against the answer key: the bundled cases (`tests/golden/harmonise_*`), and
//! a larger key made from public data when it is there.
use fast_base::golden;
use fast_base::{Outcome, Table, Value};
use mr_tsmr::harmonise::{harmonise_data, harmonise_data_typed};
use std::collections::HashSet;
use std::path::Path;

#[test]
fn bundled_answer_key() {
    let rep = golden::run("harmonise_", &|case, call| {
        if call.function != "harmonise_data" { return None; }
        let action: Vec<i32> = call.arg("action")?.split(',').map(|a| a.parse().expect("action")).collect();
        let (e, o) = (case.frame("exposure.tsv"), case.frame("outcome.tsv"));
        // the type of `action` (R integer or double) passes into the result and is recorded with the call
        Some(if call.arg("action_type") == Some("double") { harmonise_data(&e, &o, &action) } else { harmonise_data_typed(&e, &o, &Value::int(action)) })
    });
    assert!(rep.different.is_empty() && rep.not_ported.is_empty(), "{} different, {} not ported", rep.different.len(), rep.not_ported.len());
    assert_eq!(rep.identical, 44);
}

/// The columns `read_exact` was told are numbers (`NUM` of validation/public/02_run_originals.R);
/// the others have the type `fread` gave them.
const NUM: [&str; 10] = ["beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome"];

fn key_from(dir: &Path) -> (usize, Vec<String>) {
    let doubles: HashSet<String> = NUM.iter().map(|s| s.to_string()).collect();
    let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
        .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".harmonise.txt").map(|s| s.to_string())).collect();
    names.sort();
    let (mut identical, mut different) = (0, Vec::new());
    for name in names {
        let read = |kind: &str| Table::read(&dir.join("pairs").join(format!("{name}.{kind}.tsv"))).unwrap_or_else(|e| panic!("{e}")).typed(&doubles);
        let got: Outcome = harmonise_data(&read("exposure"), &read("outcome"), &[2]);
        let got = got.lines("harmonise");
        let want: Vec<String> = std::fs::read_to_string(dir.join("expected").join(format!("{name}.harmonise.txt"))).unwrap().lines().map(|s| s.to_string()).collect();
        if got == want { identical += 1; continue; }
        let i = (0..got.len().max(want.len())).find(|&i| got.get(i) != want.get(i)).unwrap();
        let cut = |s: Option<&String>| s.map(|s| s.chars().take(160).collect::<String>()).unwrap_or_else(|| "<no line>".into());
        let field = match (got.get(i), want.get(i)) {
            (Some(g), Some(w)) => g.split(' ').zip(w.split(' ')).position(|(a, b)| a != b).map(|k| format!(" field {k}: {} (original {})", g.split(' ').nth(k).unwrap(), w.split(' ').nth(k).unwrap())).unwrap_or_default(),
            _ => String::new(),
        };
        different.push(format!("{name}: {} lines, expected {}; line {}{field}\n      port     {}\n      original {}", got.len(), want.len(), i + 1, cut(got.get(i)), cut(want.get(i))));
    }
    (identical, different)
}

/// MR_FAST_HARMONISE_KEYS: directories separated by `:`, each with `pairs/<name>.exposure.tsv`,
/// `pairs/<name>.outcome.tsv` and `expected/<name>.harmonise.txt` (the work directories of
/// validation/public). Skipped when the variable is not set or a directory is absent.
#[test]
fn public_answer_key() {
    let Ok(dirs) = std::env::var("MR_FAST_HARMONISE_KEYS") else { eprintln!("MR_FAST_HARMONISE_KEYS is not set: skipped"); return; };
    let mut failed = 0;
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = Path::new(dir);
        if !dir.join("expected").is_dir() { eprintln!("{}: absent, skipped", dir.display()); continue; }
        let (identical, different) = key_from(dir);
        eprintln!("answer key {}: {} calls identical, {} different", dir.display(), identical, different.len());
        for d in different.iter().take(20) { eprintln!("  DIFFERENT {d}"); }
        failed += different.len();
    }
    assert_eq!(failed, 0);
}
