// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mr_presso` and `run_mr_presso` against the answer key: the bundled cases
//! (`tests/golden/presso_*`), and the larger keys made from public data when they are there.
use fast_base::golden;
use fast_base::{Frame, Outcome, Table, Value};
use mr_presso::{mr_presso, run_mr_presso};
use fast_rlib::rng::Rng;
use std::collections::HashSet;
use std::path::{Path, PathBuf};

fn direct(d: &Frame, outlier: bool, distortion: bool, thr: f64, nb: f64, seed: Option<i32>, rng: &mut Rng) -> Outcome {
    mr_presso(d, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], outlier, distortion, thr, nb, seed, rng)
}

#[test]
fn bundled_answer_key() {
    let rep = golden::run("presso_", &|case, call| {
        let d = case.frame("dat.tsv");
        let nb: f64 = call.arg("NbDistribution")?.parse().ok()?;
        let thr: f64 = call.arg("SignifThreshold")?.parse().ok()?;
        // set.seed(global_seed) before the call, when the call has one; the stream is R's own otherwise,
        // and every such call of the key restarts it with its `seed` argument
        let mut rng = Rng::set_seed(call.arg("global_seed").and_then(|s| s.parse().ok()).unwrap_or(0));
        match call.function.as_str() {
            "run_mr_presso" => Some(run_mr_presso(&d, nb, thr, &mut rng)),
            "mr_presso" => Some(direct(&d, call.arg("OUTLIERtest")? == "TRUE", call.arg("DISTORTIONtest")? == "TRUE", thr, nb, call.seed.map(|s| s as i32), &mut rng)),
            _ => None,
        }
    });
    assert!(rep.different.is_empty() && rep.not_ported.is_empty(), "{} different, {} not ported", rep.different.len(), rep.not_ported.len());
    assert_eq!(rep.identical, 71);
}

/// The columns `read_exact` was told are numbers (`NUM` of validation/public/02_run_originals.R).
const NUM: [&str; 10] = ["beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome"];

/// A table that `fwrite` wrote with its text fields in double quotes.
fn read_quoted(path: &Path) -> Frame {
    let mut t = Table::read(path).unwrap_or_else(|e| panic!("{e}"));
    let unquote = |s: &mut String| if s.len() >= 2 && s.starts_with('"') && s.ends_with('"') { *s = s[1..s.len() - 1].to_string(); };
    t.names.iter_mut().for_each(unquote);
    t.cols.iter_mut().flatten().for_each(unquote);
    t.typed(&NUM.iter().map(|s| s.to_string()).collect::<HashSet<String>>())
}

/// The rows of `d` for which `keep` holds, with their row names (their numbers in `d`).
fn rows(d: &Frame, keep: &dyn Fn(usize) -> bool) -> Frame {
    let idx: Vec<usize> = (0..d.nrow()).filter(|&i| keep(i)).collect();
    let mut out = Frame::new();
    for name in ["beta.outcome", "beta.exposure", "se.outcome", "se.exposure"] {
        let Some(Value::Dbl(v, _)) = d.get(name) else { panic!("{name}") };
        out.push(name, Value::dbl(idx.iter().map(|&i| v[i]).collect()));
    }
    out.rownames = Some(idx.iter().map(|&i| (i + 1).to_string()).collect());
    out
}

/// One file of a public key: the lines the port gives for `<name>.presso.txt`, or None when the
/// original was not run on this table (a line `presso NOT_RUN ...`).
fn public_file(dir: &Path, name: &str, want: &[String]) -> Option<Vec<String>> {
    if want.iter().any(|l| l.starts_with("presso NOT_RUN")) { return None; }
    let d = read_quoted(&dir.join("pairs").join(format!("{name}.tsv")));
    let Some(Value::Lgl(keep, _)) = d.get("mr_keep") else { panic!("mr_keep") };
    let mut rng = Rng::set_seed(0);
    let mut got = Vec::new();
    if want.iter().any(|l| l.starts_with("presso:")) {
        // validation/public/03_run_qtl.R: one call per exposure with at least four kept variants,
        // the exposures in the order of table(), which sorts their names
        let Some(Value::Str(id, _)) = d.get("id.exposure") else { panic!("id.exposure") };
        let mut genes: Vec<&String> = id.iter().flatten().collect();
        genes.sort();
        genes.dedup();
        for g in genes {
            let k = rows(&d, &|i| keep[i] == Some(true) && id[i].as_ref() == Some(g));
            if k.nrow() < 4 { continue; }
            got.extend(direct(&k, true, true, 0.05, 1000.0, Some(42), &mut rng).lines(&format!("presso:{g}")));
        }
    } else {
        // validation/public/02_run_originals.R: one call on the kept variants
        let k = rows(&d, &|i| keep[i] == Some(true));
        got = direct(&k, true, true, 0.05, 1000.0, Some(42), &mut rng).lines("presso");
    }
    Some(got)
}

/// MR_FAST_PRESSO_KEYS: directories separated by `:`, each with `pairs/<name>.tsv` and
/// `expected/<name>.presso.txt` (the work directories of validation/public). Skipped when the
/// variable is not set or a directory is absent. The files are run on several threads.
#[test]
fn public_answer_key() {
    let Ok(dirs) = std::env::var("MR_FAST_PRESSO_KEYS") else { eprintln!("MR_FAST_PRESSO_KEYS is not set: skipped"); return; };
    let mut failed = 0;
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = PathBuf::from(dir);
        if !dir.join("expected").is_dir() { eprintln!("{}: absent, skipped", dir.display()); continue; }
        let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
            .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".presso.txt").map(|s| s.to_string())).collect();
        names.sort();
        let next = std::sync::atomic::AtomicUsize::new(0);
        let results = std::sync::Mutex::new(Vec::new());
        let threads = std::thread::available_parallelism().map(|n| n.get()).unwrap_or(1);
        std::thread::scope(|s| {
            for _ in 0..threads {
                s.spawn(|| loop {
                    let i = next.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    let Some(name) = names.get(i) else { break };
                    let want: Vec<String> = std::fs::read_to_string(dir.join("expected").join(format!("{name}.presso.txt"))).unwrap().lines().map(|s| s.to_string()).collect();
                    let calls = want.iter().filter(|l| l.contains("$Main MR results$Exposure ") || l.contains(" ERROR ")).count();
                    let got = public_file(&dir, name, &want);
                    results.lock().unwrap().push((i, calls, got, want));
                });
            }
        });
        let mut results = results.into_inner().unwrap();
        results.sort_by_key(|r| r.0);
        let (mut files, mut calls, mut not_run, mut different) = (0, 0, 0, Vec::new());
        for (i, c, got, want) in results {
            let Some(got) = got else { not_run += 1; continue };
            if got == want { files += 1; calls += c; continue; }
            let l = (0..got.len().max(want.len())).find(|&l| got.get(l) != want.get(l)).unwrap();
            let cut = |s: Option<&String>| s.map(|s| s.chars().take(200).collect::<String>()).unwrap_or_else(|| "<no line>".into());
            different.push(format!("{}: {} lines, expected {}; line {}\n      port     {}\n      original {}", names[i], got.len(), want.len(), l + 1, cut(got.get(l)), cut(want.get(l))));
        }
        eprintln!("answer key {}: {} files identical ({} calls), {} different, {} files where the original was not run", dir.display(), files, calls, different.len(), not_run);
        for d in different.iter().take(20) { eprintln!("  DIFFERENT {d}"); }
        failed += different.len();
    }
    assert_eq!(failed, 0);
}

/// Degenerate input that the bundled key does not hold (`tests/edge`, made by `make_edge.R`
/// there): regressions of rank 0, a standard error of 0 or below, a number of simulations that
/// is not whole, a single variant that is not an outlier, more outliers than other variants.
#[test]
fn edge_cases() {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/edge");
    let mut names: Vec<String> = std::fs::read_dir(&dir).expect("tests/edge").filter_map(|e| e.ok())
        .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".txt").map(|s| s.to_string())).collect();
    names.sort();
    let mut different = Vec::new();
    for name in &names {
        let text = std::fs::read_to_string(dir.join(format!("{name}.txt"))).unwrap();
        let mut lines = text.lines();
        let head = lines.next().unwrap();
        let arg = |k: &str| head.split(' ').find_map(|f| f.strip_prefix(k).and_then(|f| f.strip_prefix('='))).unwrap_or_else(|| panic!("{k}"));
        let want: Vec<&str> = lines.collect();
        let t = Table::read(&dir.join(format!("{name}.tsv"))).unwrap_or_else(|e| panic!("{e}"));
        let d = t.typed(&t.names.iter().cloned().collect::<HashSet<String>>());
        let mut rng = Rng::set_seed(0);
        let got = mr_presso(&d, "by", &["bx"], "sy", &["sx"], arg("OUTLIERtest") == "TRUE", arg("DISTORTIONtest") == "TRUE",
                            arg("SignifThreshold").parse().unwrap(), arg("NbDistribution").parse().unwrap(), Some(arg("seed").parse().unwrap()), &mut rng).lines(name);
        if got != want {
            let l = (0..got.len().max(want.len())).find(|&l| got.get(l).map(|s| s.as_str()) != want.get(l).copied()).unwrap();
            different.push(format!("{name}: line {}\n      port     {}\n      original {}", l + 1, got.get(l).map(|s| s.as_str()).unwrap_or("<no line>"), want.get(l).copied().unwrap_or("<no line>")));
        }
    }
    for d in &different { eprintln!("  DIFFERENT {d}"); }
    assert!(different.is_empty(), "{} of {} different", different.len(), names.len());
    assert_eq!(names.len(), 14);
}

/// The path with the shortcuts ([`mr_presso_fast`], [`run_mr_presso_fast`]) against the plain
/// path on every call of the bundled key and every edge case, on one thread and on three: the
/// same lines (value, warnings, error), and the stream left in the same place (the next
/// number drawn from it is the same).
#[test]
fn shortcuts_against_the_plain_path() {
    use mr_presso::{mr_presso_fast, run_mr_presso_fast, Stream};
    let mut compared = 0;
    let mut same = |what: &str, plain: &dyn Fn(&mut Rng) -> Outcome, fast: &dyn Fn(&mut Stream, usize) -> Outcome, seed: i32| {
        let mut rng = Rng::set_seed(seed);
        let want = plain(&mut rng);
        let next = rng.unif_rand().to_bits();
        for threads in [1, 3] {
            let mut stream = Stream::set_seed(seed);
            let got = fast(&mut stream, threads);
            assert_eq!(got.lines("x"), want.lines("x"), "{what}, {threads} threads");
            assert_eq!(stream.unif_rand().to_bits(), next, "{what}, {threads} threads: the place in the stream");
        }
        compared += 1;
    };
    for case in golden::cases("presso_") {
        let d = case.frame("dat.tsv");
        for call in case.calls() {
            let (Some(nb), Some(thr)) = (call.arg("NbDistribution").and_then(|s| s.parse::<f64>().ok()), call.arg("SignifThreshold").and_then(|s| s.parse::<f64>().ok())) else { continue };
            let global = call.arg("global_seed").and_then(|s| s.parse().ok()).unwrap_or(0);
            let what = format!("{}/{}", case.name, call.name);
            match call.function.as_str() {
                "run_mr_presso" => same(&what, &|rng| run_mr_presso(&d, nb, thr, rng), &|stream, threads| run_mr_presso_fast(&d, nb, thr, stream, threads), global),
                "mr_presso" => {
                    let (o, t, seed) = (call.arg("OUTLIERtest") == Some("TRUE"), call.arg("DISTORTIONtest") == Some("TRUE"), call.seed.map(|s| s as i32));
                    same(&what, &|rng| direct(&d, o, t, thr, nb, seed, rng),
                         &|stream, threads| mr_presso_fast(&d, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], o, t, thr, nb, seed, stream, threads), global);
                    // and with both tests, a low number of simulations and the stream as it is
                    same(&what, &|rng| direct(&d, true, true, 0.3, 200.0, None, rng),
                         &|stream, threads| mr_presso_fast(&d, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], true, true, 0.3, 200.0, None, stream, threads), 3);
                }
                _ => {}
            }
        }
    }
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/edge");
    let mut names: Vec<String> = std::fs::read_dir(&dir).expect("tests/edge").filter_map(|e| e.ok())
        .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".txt").map(|s| s.to_string())).collect();
    names.sort();
    for name in &names {
        let text = std::fs::read_to_string(dir.join(format!("{name}.txt"))).unwrap();
        let head = text.lines().next().unwrap().to_string();
        let arg = |k: &str| head.split(' ').find_map(|f| f.strip_prefix(k).and_then(|f| f.strip_prefix('='))).unwrap_or_else(|| panic!("{k}")).to_string();
        let t = Table::read(&dir.join(format!("{name}.tsv"))).unwrap_or_else(|e| panic!("{e}"));
        let d = t.typed(&t.names.iter().cloned().collect::<HashSet<String>>());
        let (o, dt, thr, nb, seed) = (arg("OUTLIERtest") == "TRUE", arg("DISTORTIONtest") == "TRUE", arg("SignifThreshold").parse::<f64>().unwrap(), arg("NbDistribution").parse::<f64>().unwrap(), arg("seed").parse::<i32>().unwrap());
        for s in [Some(seed), None] {
            same(name, &|rng| mr_presso(&d, "by", &["bx"], "sy", &["sx"], o, dt, thr, nb, s, rng),
                 &|stream, threads| mr_presso_fast(&d, "by", &["bx"], "sy", &["sx"], o, dt, thr, nb, s, stream, threads), 21);
        }
    }
    eprintln!("the shortcuts against the plain path: {compared} calls, each on 1 and on 3 threads, identical");
    assert!(compared >= 71 + 28);
}
