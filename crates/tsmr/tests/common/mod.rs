// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Shared by the tests of `mr()` and of the sensitivity analyses: the arguments of a call of
//! the bundled answer key, and the answer keys made from public data
//! (validation/public/02_run_originals.R and 03_run_qtl.R, stage `originals`).
#![allow(dead_code)]
use fast_base::golden::{Call, Case};
use fast_base::{Frame, Outcome, Table};
use fast_rlib::rng::Rng;
use mr_tsmr::mr::{default_heterogeneity_methods, default_methods, mr, Parameters, METHOD_LIST};
use mr_tsmr::sensitivity::{mr_heterogeneity, mr_leaveoneout, mr_pleiotropy_test, mr_singlesnp};
use mr_tsmr::steiger::{directionality_test, steiger_filtering};
use std::collections::HashSet;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

/// `default_parameters()` with the entries the call changes.
pub fn parameters(call: &Call) -> Parameters {
    let mut p = Parameters::default();
    if let Some(v) = call.arg("nboot") { p.nboot = v.parse().expect("nboot"); }
    if let Some(v) = call.arg("phi") { p.phi = v.parse().expect("phi"); }
    if let Some(v) = call.arg("penk") { p.penk = v.parse().expect("penk"); }
    if let Some(v) = call.arg("alpha") { p.alpha = v.parse().expect("alpha"); }
    p
}

/// The seed of a call as `calls.tsv` holds it (it may be negative).
pub fn seed(case: &Case, call: &Call) -> i32 {
    let t = case.table("calls.tsv");
    let i = t.col("call").unwrap().iter().position(|c| *c == call.name).unwrap();
    t.col("seed").unwrap()[i].parse().expect("seed")
}

/// One call of the answer key through the port; None for a function this part does not hold.
pub fn port(case: &Case, call: &Call) -> Option<Outcome> {
    let dat = case.frame("dat.tsv");
    let par = parameters(call);
    let mut rng = Rng::set_seed(seed(case, call));
    let list = |name: &str, default: Vec<&'static str>| -> Vec<String> {
        match call.arg(name) { Some(a) => a.split(',').map(|s| s.to_string()).collect(), None => default.iter().map(|s| s.to_string()).collect() }
    };
    let strs = |v: &[String]| -> Vec<&'static str> { v.iter().map(|s| &*Box::leak(s.clone().into_boxed_str())).collect() };
    Some(match call.function.as_str() {
        "mr" => mr(&dat, &par, &strs(&list("method_list", default_methods())), &mut rng),
        "mr_heterogeneity" => mr_heterogeneity(&dat, &par, &strs(&list("method_list", default_heterogeneity_methods())), &mut rng),
        "mr_pleiotropy_test" => mr_pleiotropy_test(&dat),
        "mr_singlesnp" => mr_singlesnp(&dat, &par, call.arg("single_method").unwrap_or("mr_wald_ratio"), &strs(&list("all_method", vec!["mr_ivw", "mr_egger_regression"])), &mut rng),
        "mr_leaveoneout" => mr_leaveoneout(&dat, &par, call.arg("method").unwrap_or("mr_ivw"), &mut rng),
        "directionality_test" => directionality_test(&dat),
        "steiger_filtering" => steiger_filtering(&dat),
        _ => return None,
    })
}

/// MR_FAST_EXTRA_KEYS: a directory of further cases in the layout of `tests/golden` (made with
/// the functions of validation/golden/make_golden.R on other inputs), compared like the
/// bundled ones. Skipped when the variable is not set.
pub fn extra_keys() {
    let Ok(root) = std::env::var("MR_FAST_EXTRA_KEYS") else { eprintln!("MR_FAST_EXTRA_KEYS is not set: skipped"); return; };
    let mut dirs: Vec<PathBuf> = std::fs::read_dir(&root).expect("MR_FAST_EXTRA_KEYS").filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.join("calls.tsv").exists()).collect();
    dirs.sort();
    let (mut identical, mut different) = (0, 0);
    for dir in dirs {
        let case = Case { name: dir.file_name().unwrap().to_string_lossy().into_owned(), dir };
        for call in case.calls() {
            let got = port(&case, &call).map(|o| o.lines(&call.name)).unwrap_or_default();
            let want = case.expected(&call.name);
            if got == want { identical += 1; continue; }
            different += 1;
            let i = (0..got.len().max(want.len())).find(|&i| got.get(i) != want.get(i)).unwrap();
            let cut = |s: Option<&String>| s.map(|s| s.chars().take(300).collect::<String>()).unwrap_or_else(|| "<no line>".into());
            eprintln!("  DIFFERENT {}/{} ({}): {} lines, expected {}; line {}\n      port     {}\n      original {}", case.name, call.name, call.function, got.len(), want.len(), i + 1, cut(got.get(i)), cut(want.get(i)));
        }
    }
    eprintln!("further cases {root}: {identical} calls identical, {different} different");
    assert_eq!(different, 0);
}

/// The methods of the key: all of `mr_method_list()` but the two that call other packages.
pub fn all_methods() -> Vec<&'static str> { METHOD_LIST.iter().map(|m| m.obj).filter(|m| *m != "mr_raps" && *m != "mr_ivw_radial").collect() }

/// The columns `read_exact` was told are numbers (`NUM` of the scripts); the others have the
/// type `fread` gave them.
const NUM: [&str; 10] = ["beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome"];

/// A harmonised table as `fwrite` wrote it (character fields in double quotes).
pub fn read_pairs(path: &Path) -> Frame {
    let text = std::fs::read_to_string(path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let doubles: HashSet<String> = NUM.iter().map(|s| s.to_string()).collect();
    Table::parse(&text.replace('"', "")).unwrap_or_else(|e| panic!("{}: {e}", path.display())).typed(&doubles)
}

/// What the port returns for one file of the key: `mr` or the five sensitivity analyses.
fn lines_of(part: &str, dat: &Frame, want: &[String]) -> Vec<String> {
    let par = Parameters::default();
    if part == "mr" {
        // the tag of the lines says which list of methods the original was given
        let default_list = want.first().map(|l| l.starts_with("mr_default")).unwrap_or(false);
        let mut rng = Rng::set_seed(42);
        if default_list { mr(dat, &par, &default_methods(), &mut rng).lines("mr_default") } else { mr(dat, &par, &all_methods(), &mut rng).lines("mr") }
    } else {
        // none of these draws a random number with the default methods
        let mut rng = Rng::set_seed(42);
        let mut out = mr_heterogeneity(dat, &par, &default_heterogeneity_methods(), &mut rng).lines("heterogeneity");
        out.extend(mr_pleiotropy_test(dat).lines("pleiotropy"));
        out.extend(mr_singlesnp(dat, &par, "mr_wald_ratio", &["mr_ivw", "mr_egger_regression"], &mut rng).lines("singlesnp"));
        out.extend(mr_leaveoneout(dat, &par, "mr_ivw", &mut rng).lines("leaveoneout"));
        out.extend(directionality_test(dat).lines("steiger"));
        out
    }
}

fn key_from(dir: &Path, part: &str) -> (usize, Vec<String>) {
    let suffix = format!(".{part}.txt");
    let only = std::env::var("MR_FAST_KEY_ONLY").ok();
    let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
        .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(&suffix).map(|s| s.to_string()))
        .filter(|n| only.as_ref().map(|o| n.contains(o.as_str())).unwrap_or(true)).collect();
    names.sort();
    let next = AtomicUsize::new(0);
    let identical = AtomicUsize::new(0);
    let different: Mutex<Vec<String>> = Mutex::new(Vec::new());
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    std::thread::scope(|s| {
        for _ in 0..threads {
            s.spawn(|| loop {
                let k = next.fetch_add(1, Ordering::SeqCst);
                if k >= names.len() { break; }
                let name = &names[k];
                let want: Vec<String> = std::fs::read_to_string(dir.join("expected").join(format!("{name}{suffix}"))).unwrap().lines().map(|s| s.to_string()).collect();
                let dat = read_pairs(&dir.join("pairs").join(format!("{name}.tsv")));
                let got = lines_of(part, &dat, &want);
                if got == want { identical.fetch_add(1, Ordering::SeqCst); continue; }
                let i = (0..got.len().max(want.len())).find(|&i| got.get(i) != want.get(i)).unwrap();
                let cut = |s: Option<&String>| s.map(|s| s.chars().take(160).collect::<String>()).unwrap_or_else(|| "<no line>".into());
                let field = match (got.get(i), want.get(i)) {
                    (Some(g), Some(w)) => g.split(' ').zip(w.split(' ')).position(|(a, b)| a != b).map(|k| format!(" field {k}: {} (original {})", g.split(' ').nth(k).unwrap(), w.split(' ').nth(k).unwrap())).unwrap_or_default(),
                    _ => String::new(),
                };
                different.lock().unwrap().push(format!("{name}: {} lines, expected {}; line {}{field}\n      port     {}\n      original {}", got.len(), want.len(), i + 1, cut(got.get(i)), cut(want.get(i))));
            });
        }
    });
    let mut d = different.into_inner().unwrap();
    d.sort();
    (identical.into_inner(), d)
}

/// MR_FAST_MR_KEYS: directories separated by `:`, each with `pairs/<name>.tsv` (a harmonised
/// table) and `expected/<name>.mr.txt` and `expected/<name>.sensitivity.txt` (the work
/// directories of validation/public). Skipped when the variable is not set or a directory is
/// absent. MR_FAST_KEY_ONLY: a part of a name, to run only those files.
pub fn public_keys(part: &str) {
    let Ok(dirs) = std::env::var("MR_FAST_MR_KEYS") else { eprintln!("MR_FAST_MR_KEYS is not set: skipped"); return; };
    let mut failed = 0;
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = PathBuf::from(dir);
        if !dir.join("expected").is_dir() { eprintln!("{}: absent, skipped", dir.display()); continue; }
        let (identical, different) = key_from(&dir, part);
        eprintln!("answer key {} ({part}): {} files identical, {} different", dir.display(), identical, different.len());
        for d in different.iter().take(20) { eprintln!("  DIFFERENT {d}"); }
        failed += different.len();
    }
    assert_eq!(failed, 0);
}
