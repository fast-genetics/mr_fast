// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The count of what each correction of the default mode changes, through the commands
//! (step 7 of the method: every change is counted against the mode without it on the whole
//! answer key). Writes `docs/notes/counts.md`.
//!
//! ```text
//! cargo run --release -p mr_fast_cli --example changes_report -- \
//!     [--traits DIR] [--qtl DIR] [--traits-panel PREFIX] [--qtl-panel PREFIX] [--work DIR] [--out FILE]
//! ```
//!
//! `--traits` and `--qtl` are the work directories of the two public campaigns
//! (validation/public: `pairs/`, `expected/`, `clumped/`); without them only the bundled key
//! is counted. The panels are looked for beside them (`../panel/EUR`, `../panel`).
//!
//! The baseline of every count is the default mode with the two changes of the command line
//! (`seed-per-pair`, `pair-isolation`) and no correction. Against it: each correction alone
//! on top of the two, and all together. A unit is a pair (`mr`, `presso`, `harmonise`), an id
//! (`clump` with `ld_clump`) or a call (`mv`, `ld_clump_local`). Follows no original.
use fast_base::golden::{self, Call, Case};
use mr_fast_cli::session::Message;
use mr_fast_cli::tables::Raw;
use std::collections::BTreeMap;
use std::path::{Path, PathBuf};
use std::sync::atomic::{AtomicUsize, Ordering};
use std::sync::Mutex;

const LAYOUT: [&str; 2] = ["seed-per-pair", "pair-isolation"];

fn strs(v: &[&str]) -> Vec<String> { v.iter().map(|s| s.to_string()).collect() }

/// One command line on one input, and what it writes.
struct Job {
    command: &'static str,
    key: &'static str,
    name: String,
    /// Without the mode and `--out`.
    args: Vec<String>,
    tables: Vec<&'static str>,
    ids: Vec<&'static str>,
    /// Whether a correction reaches a call of this command line. Where none does, only the
    /// run with all changes is compared with the baseline.
    reached: bool,
}

/// What a run left for each unit: the rows of every table (by the name of the table), its
/// errors and its warnings (by the call).
#[derive(Default, Clone, PartialEq)]
struct Unit {
    rows: BTreeMap<String, (Vec<String>, Vec<Vec<String>>)>,
    errors: Vec<String>,
    warnings: Vec<String>,
    /// The changes that say they altered the unit (the lines of the kind `changed`).
    changed: Vec<String>,
}
struct Ran {
    units: BTreeMap<Vec<String>, Unit>,
    /// How many units the run had (the log says it), or 1 for a call that is one unit.
    count: usize,
}

fn run(job: &Job, without: &str, out: &str) -> Ran {
    let mut args = job.args.clone();
    args.extend(strs(&["--without", without, "--out", out]));
    // the command lines run side by side, each on one thread (mv has no threads to set)
    if job.command != "mv" { args.extend(strs(&["--threads", "1"])); }
    let (status, session) = mr_fast_cli::run(&args, true);
    let mut units: BTreeMap<Vec<String>, Unit> = BTreeMap::new();
    let whole = job.ids.is_empty();
    for t in &job.tables {
        let path = format!("{out}.{t}.tsv");
        let Ok(table) = Raw::read(&path) else { continue };
        if table.names.is_empty() { continue; }
        let at: Option<Vec<usize>> = job.ids.iter().map(|n| table.names.iter().position(|m| m == n)).collect();
        // `row` of the outlier table is a number of the input, not a result
        let names: Vec<String> = table.names.clone();
        for r in 0..table.nrow() {
            let key: Vec<String> = match (&at, whole) { (Some(at), false) => at.iter().map(|&j| table.cols[j][r].text.clone()).collect(), _ => Vec::new() };
            let entry = units.entry(key).or_default().rows.entry(t.to_string()).or_insert_with(|| (names.clone(), Vec::new()));
            entry.1.push(table.cols.iter().map(|c| c[r].text.clone()).collect());
        }
    }
    let mut count = 1;
    if whole {
        let u = units.entry(Vec::new()).or_default();
        for m in &session.messages { match m { Message::Error(e) => u.errors.push(e.clone()), Message::Warning(w) => u.warnings.push(w.clone()) } }
        if status == 3 && u.errors.is_empty() { u.errors.push("stopped".into()); }
        // the lines `mr_fast: <name>: ...` of a call that is one unit are in the log
        for l in std::fs::read_to_string(format!("{out}.log")).unwrap_or_default().lines() {
            if let Some(f) = mr_fixes::ALL.iter().find(|f| l.starts_with(&format!("mr_fast: {}: ", f.name))) { u.changed.push(f.name.to_string()); }
        }
    } else {
        if let Ok(m) = Raw::read(&format!("{out}.messages.tsv")) {
            let col = |n: &str| m.col(n).cloned().unwrap_or_default();
            let (analysis, kind, text) = (col("analysis"), col("kind"), col("text"));
            let ids: Vec<Vec<mr_fast_cli::tables::Cell>> = job.ids.iter().map(|n| col(n)).collect();
            for r in 0..m.nrow() {
                let u = units.entry(ids.iter().map(|c| c[r].text.clone()).collect()).or_default();
                let line = format!("{}: {}", analysis[r].text, text[r].text);
                match kind[r].text.as_str() { "error" => u.errors.push(line), "warning" => u.warnings.push(line), _ => u.changed.push(text[r].text.split(": ").next().unwrap_or("").to_string()) }
            }
        }
        count = std::fs::read_to_string(format!("{out}.log")).ok().and_then(|log| log.lines().find_map(|l| {
            let rest = l.strip_prefix("call: ")?.split(" for each of ").nth(1)?;
            rest.split(' ').next()?.parse::<usize>().ok()
        })).unwrap_or(0);
    }
    for suffix in job.tables.iter().map(|t| format!("{t}.tsv")).chain(["messages.tsv".to_string(), "log".to_string(), "clumped".to_string(), "plink.log".to_string()]) { let _ = std::fs::remove_file(format!("{out}.{suffix}")); }
    Ran { units, count }
}

/// The count of one change, in one command and key.
#[derive(Default, Clone)]
struct Count {
    units: usize,
    /// Units with a line `changed`.
    said: usize,
    differ: usize,
    error_gone: usize,
    newly_stop: usize,
    largest: f64,
    column: String,
    kinds: BTreeMap<String, usize>,
}
impl Count {
    fn add(&mut self, o: &Count) {
        self.units += o.units; self.said += o.said; self.differ += o.differ; self.error_gone += o.error_gone; self.newly_stop += o.newly_stop;
        if o.largest > self.largest { self.largest = o.largest; self.column = o.column.clone(); }
        for (k, n) in &o.kinds { *self.kinds.entry(k.clone()).or_insert(0) += n; }
    }
}

fn number(s: &str) -> Option<f64> { if s == "NA" { None } else { mr_fast_cli::tables::parse_number(s) } }

/// One run against the baseline, unit by unit.
fn compare(base: &Ran, other: &Ran) -> Count {
    let mut c = Count { units: base.count.max(other.count), ..Count::default() };
    let empty = Unit::default();
    let keys: std::collections::BTreeSet<&Vec<String>> = base.units.keys().chain(other.units.keys()).collect();
    for k in keys {
        let (a, b) = (base.units.get(k).unwrap_or(&empty), other.units.get(k).unwrap_or(&empty));
        if !b.changed.is_empty() { c.said += 1; }
        if (&a.rows, &a.errors, &a.warnings) == (&b.rows, &b.errors, &b.warnings) { continue; }
        let mut kinds: Vec<String> = Vec::new();
        if a.rows != b.rows { c.differ += 1; }
        if !a.errors.is_empty() && b.errors.len() < a.errors.len() { c.error_gone += 1; kinds.push("an error is gone".into()); }
        if b.errors.len() > a.errors.len() { c.newly_stop += 1; kinds.push("stops where the baseline does not".into()); }
        if a.errors.len() == b.errors.len() && a.errors != b.errors { kinds.push("stops with another message".into()); }
        if a.warnings.len() == b.warnings.len() && a.warnings != b.warnings { kinds.push("another warning".into()); }
        if a.warnings.len() > b.warnings.len() { kinds.push("a warning is gone".into()); }
        if a.warnings.len() < b.warnings.len() { kinds.push("a new warning".into()); }
        let tables: std::collections::BTreeSet<&String> = a.rows.keys().chain(b.rows.keys()).collect();
        for t in tables {
            let none = (Vec::new(), Vec::new());
            let ((an, ar), (bn, br)) = (a.rows.get(t).unwrap_or(&none), b.rows.get(t).unwrap_or(&none));
            if ar.len() < br.len() { kinds.push(format!("rows where the baseline has fewer ({t})")); continue; }
            if ar.len() > br.len() { kinds.push(format!("fewer rows than the baseline ({t})")); continue; }
            if an != bn { kinds.push(format!("other columns ({t})")); continue; }
            for (ra, rb) in ar.iter().zip(br) {
                for (j, (x, y)) in ra.iter().zip(rb).enumerate() {
                    if x == y { continue; }
                    let col = &an[j];
                    match (number(x), number(y)) {
                        (Some(p), Some(q)) if !p.is_nan() && !q.is_nan() => {
                            let d = if p == q { 0.0 } else { (p - q).abs() / p.abs().max(q.abs()) };
                            if d > c.largest { c.largest = d; c.column = format!("{t}: {col}"); }
                        }
                        (None, Some(_)) if x == "NA" => kinds.push(format!("a number where the baseline has NA ({t}: {col})")),
                        (Some(_), None) if y == "NA" => kinds.push(format!("NA where the baseline has a number ({t}: {col})")),
                        _ if (x == "TRUE" || x == "FALSE") && (y == "TRUE" || y == "FALSE") => kinds.push(format!("{x} becomes {y} ({t}: {col})")),
                        _ => kinds.push(format!("another value ({t}: {col})")),
                    }
                }
            }
        }
        kinds.sort();
        kinds.dedup();
        for kind in kinds { *c.kinds.entry(kind).or_insert(0) += 1; }
    }
    c
}

// ---- the jobs ----

fn mr_options(call: &Call) -> Option<Vec<String>> {
    let mut args = Vec::new();
    let pass = |args: &mut Vec<String>, names: &[&str]| { for (k, v) in &call.args { if names.contains(&k.as_str()) { args.push(format!("--{}", k.replace('_', "-"))); args.push(v.clone()); } } };
    pass(&mut args, &["nboot", "phi", "penk", "alpha"]);
    match call.function.as_str() {
        "mr" => pass(&mut args, &["method_list"]),
        "mr_heterogeneity" => { args.extend(strs(&["--mr", "false", "--heterogeneity"])); if let Some(l) = call.arg("method_list") { args.extend(strs(&["--heterogeneity-method-list", l])); } }
        "mr_pleiotropy_test" => args.extend(strs(&["--mr", "false", "--pleiotropy"])),
        "mr_singlesnp" => { args.extend(strs(&["--mr", "false", "--singlesnp"])); pass(&mut args, &["single_method", "all_method"]); }
        "mr_leaveoneout" => { args.extend(strs(&["--mr", "false", "--leaveoneout"])); if let Some(m) = call.arg("method") { args.extend(strs(&["--leaveoneout-method", m])); } }
        "directionality_test" => args.extend(strs(&["--mr", "false", "--directionality"])),
        "steiger_filtering" => args.extend(strs(&["--mr", "false", "--steiger-filtering"])),
        _ => return None,
    }
    Some(args)
}

const MR_TABLES: [&str; 7] = ["mr", "heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "directionality", "steiger_filtering"];
const PRESSO_TABLES: [&str; 3] = ["presso", "presso_global", "presso_outliers"];
const PAIR: [&str; 2] = ["id.exposure", "id.outcome"];

fn path(p: PathBuf) -> String { p.to_string_lossy().into_owned() }
fn seed_of(case: &Case, call: &Call) -> String {
    let t = case.table("calls.tsv");
    let i = t.col("call").unwrap().iter().position(|c| *c == call.name).unwrap();
    let s = t.col("seed").unwrap()[i].clone();
    if !s.is_empty() && s != "NA" { return s; }
    call.arg("global_seed").filter(|s| *s != "NA").unwrap_or("1").to_string()
}

fn bundled() -> Vec<Job> {
    let mut jobs = Vec::new();
    let each = |prefix: &str| -> Vec<(Case, Call)> { golden::cases(prefix).into_iter().flat_map(|c| c.calls().into_iter().map(move |call| (Case { name: c.name.clone(), dir: c.dir.clone() }, call))).collect() };
    for prefix in ["mr_", "sens_"] {
        for (case, call) in each(prefix) {
            let Some(options) = mr_options(&call) else { continue };
            let mut args = strs(&["mr", "--dat", &path(case.dir.join("dat.tsv")), "--seed", &seed_of(&case, &call)]);
            args.extend(options);
            let reached = args.iter().any(|a| a == "--directionality");
            jobs.push(Job { command: "mr", key: "bundled", name: format!("{}.{}", case.name, call.name), args, tables: MR_TABLES.to_vec(), ids: PAIR.to_vec(), reached });
        }
    }
    for (case, call) in each("presso_") {
        let mut args = strs(&["presso", "--dat", &path(case.dir.join("dat.tsv")), "--seed", &seed_of(&case, &call)]);
        for (k, v) in &call.args { if ["NbDistribution", "SignifThreshold"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{k}"), v])); } }
        match call.function.as_str() {
            "mr_presso" => { for (k, v) in &call.args { if ["OUTLIERtest", "DISTORTIONtest"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{k}"), v])); } } args.push("--all-rows".into()); }
            "run_mr_presso" => args.push("--run-mr-presso".into()),
            _ => continue,
        }
        jobs.push(Job { command: "presso", key: "bundled", name: format!("{}.{}", case.name, call.name), args, tables: PRESSO_TABLES.to_vec(), ids: PAIR.to_vec(), reached: true });
    }
    for (case, call) in each("harmonise_") {
        if call.function != "harmonise_data" { continue; }
        let l = if call.arg("action_type") == Some("integer") { "L" } else { "" };
        let action = call.arg("action").unwrap_or("2").split(',').map(|a| format!("{a}{l}")).collect::<Vec<_>>().join(",");
        jobs.push(Job { command: "harmonise", key: "bundled", name: format!("{}.{}", case.name, call.name), args: strs(&["harmonise", "--exposure", &path(case.dir.join("exposure.tsv")), "--outcome", &path(case.dir.join("outcome.tsv")), "--action", &action]),
            tables: vec!["harmonised"], ids: PAIR.to_vec(), reached: true });
    }
    let panel = path(golden::root().join("clump_panel").join("panel"));
    for (case, call) in each("clump_") {
        let input = case.dir.join("in.tsv");
        if !input.exists() { continue; }
        let mut options = Vec::new();
        for (k, v) in &call.args { if ["clump_kb", "clump_r2", "clump_p"].contains(&k.as_str()) { options.extend(strs(&[&format!("--{}", k.replace('_', "-")), v])); } }
        let has_id = std::fs::read_to_string(&input).ok().and_then(|t| t.lines().next().map(|h| h.split('\t').any(|c| c == "id"))).unwrap_or(false);
        for function in ["ld_clump", "ld_clump_local"] {
            if function == "ld_clump" && !has_id { continue; }
            let mut args = strs(&["clump", "--function", function, "--bfile", &panel, "--in", &path(input.clone())]);
            args.extend(options.clone());
            jobs.push(Job { command: "clump", key: "bundled", name: format!("{}.{}.{function}", case.name, call.name), args, tables: vec!["clumped"], ids: if function == "ld_clump" { vec!["id"] } else { Vec::new() }, reached: true });
        }
    }
    for prefix in ["mv_", "mvh_"] {
        for (case, call) in each(prefix) {
            let mut args = strs(&["mv", "--exposures", &path(case.dir.join("exposures.tsv")), "--outcome", &path(case.dir.join("outcome.tsv")), "--function", &call.function]);
            if prefix == "mvh_" && call.function != "mv_harmonise_data" { args.push("--harmonise".into()); }
            for (k, v) in &call.args { if ["harmonise_strictness", "intercept", "instrument_specific", "pval_threshold"].contains(&k.as_str()) { args.extend(strs(&[&format!("--{}", k.replace('_', "-")), v])); } }
            jobs.push(Job { command: "mv", key: "bundled", name: format!("{}.{}", case.name, call.name), args, tables: vec!["mv", "mv_marginal_outcome", "mv_plots", "mvdat_exposures", "mvdat_outcome", "mvdat_expname", "mvdat_outname"], ids: Vec::new(), reached: call.function != "mv_harmonise_data" });
        }
    }
    jobs
}

/// The jobs of a public campaign: what its key holds (`expected/<name>.<part>.txt`), on its
/// tables (`pairs/`), and its clumping tables.
fn public(dir: &Path, key: &'static str, panel: &str, clump_options: &[&str]) -> Vec<Job> {
    let mut jobs = Vec::new();
    let names = |part: &str| -> Vec<(String, Vec<String>)> {
        let suffix = format!(".{part}.txt");
        let mut v: Vec<(String, Vec<String>)> = std::fs::read_dir(dir.join("expected")).into_iter().flatten().filter_map(|e| e.ok())
            .filter_map(|e| { let n = e.file_name().to_string_lossy().strip_suffix(&suffix)?.to_string(); Some((n, std::fs::read_to_string(e.path()).ok()?.lines().take(3).map(|l| l.to_string()).collect())) }).collect();
        v.sort();
        v
    };
    let pairs = |name: &str, kind: &str| path(dir.join("pairs").join(format!("{name}{kind}.tsv")));
    for (n, _) in names("harmonise") {
        jobs.push(Job { command: "harmonise", key, name: n.clone(), args: strs(&["harmonise", "--exposure", &pairs(&n, ".exposure"), "--outcome", &pairs(&n, ".outcome"), "--action", "2"]), tables: vec!["harmonised"], ids: PAIR.to_vec(), reached: true });
    }
    for (n, head) in names("mr") {
        let mut args = strs(&["mr", "--seed", "42", "--dat", &pairs(&n, "")]);
        if head.first().map(|l| l.starts_with("mr$") || l.starts_with("mr ")).unwrap_or(false) { args.extend(strs(&["--method-list", "all"])); }
        jobs.push(Job { command: "mr", key, name: format!("{n}.mr"), args, tables: MR_TABLES.to_vec(), ids: PAIR.to_vec(), reached: false });
    }
    for (n, _) in names("sensitivity") {
        jobs.push(Job { command: "mr", key, name: format!("{n}.sensitivity"), args: strs(&["mr", "--mr", "false", "--heterogeneity", "--pleiotropy", "--singlesnp", "--leaveoneout", "--directionality", "--dat", &pairs(&n, "")]),
            tables: MR_TABLES.to_vec(), ids: PAIR.to_vec(), reached: true });
    }
    for (n, head) in names("presso") {
        // the pairs the original could not afford are left out, as in the answer key
        if head.iter().any(|l| l.starts_with("presso NOT_RUN")) { continue; }
        jobs.push(Job { command: "presso", key, name: n.clone(), args: strs(&["presso", "--seed", "42", "--OUTLIERtest", "--DISTORTIONtest", "--dat", &pairs(&n, "")]), tables: PRESSO_TABLES.to_vec(), ids: PAIR.to_vec(), reached: true });
        // presso-corrected-estimate acts where the distortion test is not asked
        jobs.push(Job { command: "presso", key, name: format!("{n}.outlier_test_only"), args: strs(&["presso", "--seed", "42", "--OUTLIERtest", "--dat", &pairs(&n, "")]), tables: PRESSO_TABLES.to_vec(), ids: PAIR.to_vec(), reached: true });
    }
    let mut tables: Vec<PathBuf> = std::fs::read_dir(dir.join("clumped")).into_iter().flatten().filter_map(|e| e.ok()).map(|e| e.path()).filter(|p| p.to_string_lossy().ends_with("in.tsv")).collect();
    tables.sort();
    for t in tables {
        let mut args = strs(&["clump", "--bfile", panel, "--in", &path(t.clone())]);
        args.extend(strs(clump_options));
        jobs.push(Job { command: "clump", key, name: t.file_name().unwrap().to_string_lossy().into_owned(), args, tables: vec!["clumped"], ids: vec!["id"], reached: true });
    }
    jobs
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let get = |k: &str| argv.iter().position(|a| a == k).and_then(|i| argv.get(i + 1)).cloned();
    if argv.iter().any(|a| a == "--help") || argv.iter().enumerate().any(|(i, a)| i % 2 == 0 && !["--traits", "--qtl", "--traits-panel", "--qtl-panel", "--work", "--out"].contains(&a.as_str())) {
        eprintln!("changes_report [--traits DIR] [--qtl DIR] [--traits-panel PREFIX] [--qtl-panel PREFIX] [--work DIR] [--out FILE]");
        std::process::exit(2);
    }
    let work = PathBuf::from(get("--work").unwrap_or_else(|| path(std::env::temp_dir().join(format!("mr_fast_changes_report_{}", std::process::id())))));
    std::fs::create_dir_all(&work).expect("the work directory");
    let out = get("--out").unwrap_or_else(|| "docs/notes/counts.md".to_string());
    let mut jobs = bundled();
    if let Some(d) = get("--traits") { let d = PathBuf::from(d); let panel = get("--traits-panel").unwrap_or_else(|| path(d.join("..").join("panel").join("EUR"))); jobs.extend(public(&d, "public, traits", &panel, &[])); }
    if let Some(d) = get("--qtl") { let d = PathBuf::from(d); let panel = get("--qtl-panel").unwrap_or_else(|| path(d.join("..").join("panel"))); jobs.extend(public(&d, "public, QTL", &panel, &["--clump-r2", "0.1", "--clump-p", "1"])); }

    let corrections = |command: &str| -> Vec<&'static str> { mr_fixes::ALL.iter().filter(|f| !LAYOUT.contains(&f.name) && f.part.split(", ").any(|p| p == command)).map(|f| f.name).collect() };
    let all_but = |keep: &[&str]| mr_fixes::ALL.iter().map(|f| f.name).filter(|n| !LAYOUT.contains(n) && !keep.contains(n)).collect::<Vec<_>>().join(",");
    // (change, command, key) -> count; "all together" is the change of that name
    let counts: Mutex<BTreeMap<(String, &'static str, &'static str), Count>> = Mutex::new(BTreeMap::new());
    let next = AtomicUsize::new(0);
    let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
    std::thread::scope(|scope| {
        for w in 0..threads {
            let (jobs, counts, next, work, corrections, all_but) = (&jobs, &counts, &next, &work, &corrections, &all_but);
            scope.spawn(move || loop {
                let i = next.fetch_add(1, Ordering::SeqCst);
                if i >= jobs.len() { break; }
                let job = &jobs[i];
                let prefix = path(work.join(format!("w{w}")));
                let names = corrections(job.command);
                let base = run(job, &all_but(&[]), &prefix);
                let together = compare(&base, &run(job, "", &prefix));
                let mut mine: Vec<(String, Count)> = Vec::new();
                for n in &names {
                    // a correction that reaches no call of this command line changes nothing
                    let c = if job.reached { compare(&base, &run(job, &all_but(&[n]), &prefix)) } else { Count { units: together.units, ..Count::default() } };
                    mine.push((n.to_string(), c));
                }
                if !job.reached && together.kinds.len() + together.differ > 0 { eprintln!("{}: a change reached a call that none was said to reach", job.name); std::process::exit(1); }
                mine.push(("all together".to_string(), together));
                let mut counts = counts.lock().unwrap();
                for (n, c) in mine { counts.entry((n, job.command, job.key)).or_default().add(&c); }
                if (i + 1) % 200 == 0 { eprintln!("{} of {} command lines", i + 1, jobs.len()); }
            });
        }
    });
    let _ = std::fs::remove_dir_all(&work);

    let counts = counts.into_inner().unwrap();
    let mut md = String::new();
    md.push_str("# What each correction changes, counted through the commands\n\n");
    md.push_str("Made by\n\n```bash\ncargo run --release -p mr_fast_cli --example changes_report -- \\\n    --traits <work directory of the public campaign of traits> --qtl <work directory of the public QTL campaign> \\\n    --out docs/notes/counts.md\n```\n\n");
    md.push_str("(`crates/cli/examples/changes_report.rs`; without `--traits` and `--qtl` only the bundled key is counted.)\n\n");
    md.push_str("The baseline is the default mode with the two changes of the command line (`seed-per-pair`,\n`pair-isolation`) and no correction. Against it: each correction alone on top of the two, and\nall together. A unit is a pair of an exposure and an outcome (`mr`, `presso`, `harmonise`), an id\n(`clump` with `ld_clump`) or a call (`mv`, and `clump` with `ld_clump_local` on the bundled key).\n");
    md.push_str("\"Says so\": the units with a line `changed` (in `PREFIX.messages.tsv`, or on stderr for a call\nthat is one unit). \"Rows differ\": a field of a row of the unit, or the number of its rows, in any table of the\ncommand. \"Error gone\": the baseline has an error for the unit in a call and the run has none.\n\"Newly stop\": the opposite. The largest relative difference is taken over the numbers that\nboth runs have in the same place.\n\n");
    md.push_str(&format!("Keys counted: {}.\n", { let mut k: Vec<&str> = jobs.iter().map(|j| j.key).collect(); k.dedup(); k.sort(); k.dedup(); k.join("; ") }));
    md.push_str("The bundled key: every call of `tests/golden` that the commands run. The public keys: the\ntables of `harmonise`, of `mr()` (seed 42; the default methods or all, as the key has them), of the\nfive sensitivity analyses, of MR-PRESSO with both tests and once more with the outlier test alone\n(seed 42; the pairs the original could not afford are left out), and the clumping tables.\nThe multivariable functions have no public key. No correction reaches `mr()`,\n`mr_heterogeneity()`, `mr_pleiotropy_test()`, `mr_singlesnp()`, `mr_leaveoneout()`,\n`steiger_filtering()` or `mv_harmonise_data()`: command lines that ask for nothing else are\nrun with all corrections together, which must change nothing (the program stops otherwise),\nand are counted as units in which the single corrections change nothing.\n\n");
    md.push_str("| Change | Command | Key | Units | Says so | Rows differ | Error gone | Newly stop | Largest relative difference (table: column) | Discrete differences (units) |\n|---|---|---|---|---|---|---|---|---|---|\n");
    let order: Vec<String> = mr_fixes::ALL.iter().map(|f| f.name.to_string()).filter(|n| !LAYOUT.contains(&n.as_str())).chain(["all together".to_string()]).collect();
    for change in &order {
        for ((n, command, key), c) in &counts {
            if n != change { continue; }
            let largest = if c.largest > 0.0 { format!("{:.3e} ({})", c.largest, c.column) } else { "none".to_string() };
            let kinds = if c.kinds.is_empty() { "none".to_string() } else { c.kinds.iter().map(|(k, n)| format!("{k}: {n}")).collect::<Vec<_>>().join("; ") };
            let name = if change == "all together" { change.clone() } else { format!("`{change}`") };
            md.push_str(&format!("| {name} | `{command}` | {key} | {} | {} | {} | {} | {} | {largest} | {kinds} |\n", c.units, c.said, c.differ, c.error_gone, c.newly_stop));
        }
    }
    std::fs::write(&out, md).unwrap_or_else(|e| { eprintln!("{out}: {e}"); std::process::exit(2) });
    eprintln!("{} command lines; wrote {out}", jobs.len());
}
