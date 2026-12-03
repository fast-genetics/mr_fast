// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The changes `presso-sample-one` and `presso-corrected-estimate` of the default mode
//! (MR-PRESSO: R/mr_presso.R, `getRandomBias` and steps 4 and 5): what each changes, that nothing changes without it, that the path with the
//! shortcuts gives what the plain path gives with it, and how often it acts on the answer keys.
use fast_base::golden;
use fast_base::{Frame, Outcome, Table, Value};
use mr_fixes::{Fixes, PRESSO_CORRECTED_ESTIMATE, PRESSO_SAMPLE_ONE};
use mr_presso::{mr_presso, mr_presso_fast_fixes, mr_presso_fixes, run_mr_presso, run_mr_presso_fast_fixes, run_mr_presso_fixes, Stream};
use fast_rlib::rng::Rng;
use std::collections::HashSet;
use std::path::{Path, PathBuf};

fn only() -> Fixes { Fixes::none().with(PRESSO_SAMPLE_ONE) }

/// Six variants with the same exposure effect and the same weights, so that the estimate
/// without a variant is the mean of the five other outcome effects. Five are far from it
/// (outliers at any threshold); the outcome effect of the one in row `at` (from 0) is the
/// mean of the five others, 0.06, so its residual is nothing and it is no outlier.
fn five_outliers(at: usize) -> Frame {
    let mut by = vec![1.0, -1.0, 0.5, -0.5, 0.3];
    by.insert(at, 0.06);
    let mut d = Frame::new();
    d.push("by", Value::dbl(by));
    d.push("bx", Value::dbl(vec![1.0; 6]));
    d.push("sy", Value::dbl(vec![0.01; 6]));
    d.push("sx", Value::dbl(vec![0.001; 6]));
    d
}

const NB: f64 = 50.0;

fn call(d: &Frame, seed: Option<i32>, rng: &mut Rng, fixes: Fixes) -> (Outcome, Vec<String>) {
    mr_presso_fixes(d, "by", &["bx"], "sy", &["sx"], true, true, 0.05, NB, seed, rng, fixes)
}

/// The stream of `set.seed(seed)` after `draws` uniform numbers: the next one.
fn next_after(seed: i32, draws: usize) -> u64 {
    let mut rng = Rng::set_seed(seed);
    for _ in 0..draws { rng.unif_rand(); }
    rng.unif_rand().to_bits()
}

/// What the call must take from the stream when the one variant that is not an outlier is
/// drawn: per replicate 6 + 6 normal numbers of two uniform numbers each (R's inversion), and
/// in the distortion test, per replicate, n - k = 1 draw among one variant, which is one
/// uniform number (`x[sample.int(length(x))]` with `x` of length one; checked in R 4.3.3:
/// `set.seed(1); sample.int(1); runif(1)` gives the second number of `set.seed(1); runif(2)`).
const DRAWS: usize = 50 * (2 * 12) + 50;

#[test]
fn the_one_variant_left_is_drawn() {
    for at in 0..6 {
        let d = five_outliers(at);
        let lines = |o: &Outcome| o.lines("x");
        let mut exact_rng = Rng::set_seed(0);
        let (exact, exact_notes) = call(&d, Some(11), &mut exact_rng, Fixes::none());
        let mut fixed_rng = Rng::set_seed(0);
        let (fixed, notes) = call(&d, Some(11), &mut fixed_rng, only());
        // the case is the one meant: five outliers, the variant of row `at` is the other one
        let outliers: Vec<String> = (1..=6).filter(|&i| i != at + 1).map(|i| i.to_string()).collect();
        assert!(lines(&exact).contains(&format!("x$MR-PRESSO results$Distortion Test$Outliers Indices {}", outliers.join(" "))), "{:?}", lines(&exact));
        // without the change: the original, and no message
        let mut rng = Rng::set_seed(0);
        assert_eq!(lines(&mr_presso(&d, "by", &["bx"], "sy", &["sx"], true, true, 0.05, NB, Some(11), &mut rng)), lines(&exact));
        assert_eq!(rng.unif_rand().to_bits(), exact_rng.clone().unif_rand().to_bits());
        assert!(exact_notes.is_empty());
        // the result of the call is the same in both modes: the regression of a replicate
        // takes the first n - k = 1 of c(outliers, draw), which is the first outlier
        assert_eq!(lines(&fixed), lines(&exact));
        // with the change the stream stands where plain counting puts it
        assert_eq!(fixed_rng.unif_rand().to_bits(), next_after(11, DRAWS), "row {at}");
        let exact_next = exact_rng.unif_rand().to_bits();
        if at == 0 {
            // sample(1) is a permutation of 1 .. 1: the original draws the variant too
            assert_eq!(exact_next, next_after(11, DRAWS));
            assert!(notes.is_empty());
        } else {
            // sample(at + 1) permutes 1 .. at + 1: more numbers are taken from the stream
            assert_ne!(exact_next, next_after(11, DRAWS), "row {at}");
            assert_eq!(notes.len(), 1);
            assert_eq!(notes[0], format!("mr_fast: presso-sample-one: the one variant that is not an outlier (row {}) was drawn in the distortion test. The result is the original's, the random stream is left in another state.", at + 1));
            assert!(!notes[0].contains('\u{2014}'));
        }
    }
}

/// `run_mr_presso` continues one stream over the pairs: after a pair with one variant that
/// is not an outlier, the next pair starts where the change leaves the stream, and its
/// result is the one `mr_presso` gives from the place that plain counting finds.
#[test]
fn the_next_pair_of_run_mr_presso_starts_from_the_counted_place() {
    // the second pair has no outlier and a global p-value in the middle, which moves with the stream
    let mut second = Frame::new();
    let bx = [0.1, 0.2, 0.15, 0.3, 0.25, 0.12];
    let noise = [0.01, -0.012, 0.008, -0.015, 0.011, 0.004];
    second.push("by", Value::dbl((0..6).map(|i| 0.3 * bx[i] + noise[i]).collect()));
    second.push("bx", Value::dbl(bx.to_vec()));
    second.push("sy", Value::dbl(vec![0.01; 6]));
    second.push("sx", Value::dbl(vec![0.01; 6]));
    let first = five_outliers(4);
    let mut dat = Frame::new();
    let col = |name: &str| -> Vec<f64> {
        [&first, &second].iter().flat_map(|f| match f.get(name) { Some(Value::Dbl(v, _)) => v.clone(), _ => panic!() }).collect()
    };
    let text = |a: &str, b: &str| Value::str((0..12).map(|i| if i < 6 { a } else { b }).collect::<Vec<_>>());
    dat.push("beta.outcome", Value::dbl(col("by")));
    dat.push("beta.exposure", Value::dbl(col("bx")));
    dat.push("se.outcome", Value::dbl(col("sy")));
    dat.push("se.exposure", Value::dbl(col("sx")));
    dat.push("id.exposure", text("e1", "e2"));
    dat.push("id.outcome", text("o", "o"));
    dat.push("exposure", text("E1", "E2"));
    dat.push("outcome", text("O", "O"));
    dat.push("mr_keep", Value::lgl(vec![true; 12]));

    let mut rng = Rng::set_seed(5);
    let (got, notes) = run_mr_presso_fixes(&dat, NB, 0.05, &mut rng, only());
    assert_eq!(notes.len(), 1, "{notes:?}");
    assert!(notes[0].starts_with("mr_fast: presso-sample-one: pair 1 of the list: the one variant that is not an outlier (row 5) was drawn"), "{}", notes[0]);
    // the second pair by itself, from the stream of set.seed(5) after the counted draws of the first
    let mut counted = Rng::set_seed(5);
    for _ in 0..DRAWS { counted.unif_rand(); }
    let mut x = Frame::new();
    for (to, from) in [("beta.outcome", "by"), ("beta.exposure", "bx"), ("se.outcome", "sy"), ("se.exposure", "sx")] { x.push(to, second.get(from).unwrap().clone()); }
    x.rownames = Some((7..=12).map(|i| i.to_string()).collect());
    let want = mr_presso(&x, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], true, true, 0.05, NB, None, &mut counted);
    let got_lines = got.lines("x");
    let second_lines: Vec<String> = got_lines.iter().filter(|l| l.starts_with("x$2$")).cloned().collect();
    // (the warnings of a pair are those of the whole call in run_mr_presso)
    assert_eq!(second_lines, want.lines("x$2").into_iter().filter(|l| l.starts_with("x$2$")).collect::<Vec<_>>());
    assert!(second_lines.len() >= 8);
    // the original starts the second pair elsewhere, and so do its numbers differ
    let mut rng = Rng::set_seed(5);
    let exact = run_mr_presso(&dat, NB, 0.05, &mut rng);
    assert_ne!(exact.lines("x"), got_lines);
    let mut rng = Rng::set_seed(5);
    let (none, no_notes) = run_mr_presso_fixes(&dat, NB, 0.05, &mut rng, Fixes::none());
    assert_eq!(none.lines("x"), exact.lines("x"));
    assert!(no_notes.is_empty());
}

fn edge_cases() -> Vec<(String, Frame, String)> {
    let dir = Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/edge");
    let mut names: Vec<String> = std::fs::read_dir(&dir).expect("tests/edge").filter_map(|e| e.ok())
        .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".txt").map(|s| s.to_string())).collect();
    names.sort();
    names.into_iter().map(|name| {
        let head = std::fs::read_to_string(dir.join(format!("{name}.txt"))).unwrap().lines().next().unwrap().to_string();
        let t = Table::read(&dir.join(format!("{name}.tsv"))).unwrap_or_else(|e| panic!("{e}"));
        let d = t.typed(&t.names.iter().cloned().collect::<HashSet<String>>());
        (name, d, head)
    }).collect()
}
fn head_arg(head: &str, k: &str) -> String {
    head.split(' ').find_map(|f| f.strip_prefix(k).and_then(|f| f.strip_prefix('='))).unwrap_or_else(|| panic!("{k}")).to_string()
}

/// One call in the exact mode and with the change, on the plain path and with the shortcuts
/// on one and on three threads. Requires: without the change, the entry points that take a
/// set give what the old ones give and say nothing; with it, the shortcuts give the lines,
/// the messages and the place in the stream of the plain path. Returns whether the change
/// altered the lines of the call, and whether it said something.
fn both_modes(what: &str, seed: i32, plain: &dyn Fn(&mut Rng, Fixes) -> (Outcome, Vec<String>), fast: &dyn Fn(&mut Stream, usize, Fixes) -> (Outcome, Vec<String>)) -> (bool, bool) {
    let r = modes(what, seed, only(), plain, fast);
    (r.0, r.1)
}
/// The same for any set of changes; third, the lines of the call with the set.
fn modes(what: &str, seed: i32, set: Fixes, plain: &dyn Fn(&mut Rng, Fixes) -> (Outcome, Vec<String>), fast: &dyn Fn(&mut Stream, usize, Fixes) -> (Outcome, Vec<String>)) -> (bool, bool, Vec<String>) {
    let mut result = Vec::new();
    for fixes in [Fixes::none(), set] {
        let mut rng = Rng::set_seed(seed);
        let (want, notes) = plain(&mut rng, fixes);
        let next = rng.unif_rand().to_bits();
        if fixes.is_none() { assert!(notes.is_empty(), "{what}"); }
        for threads in [1, 3] {
            let mut stream = Stream::set_seed(seed);
            let (got, said) = fast(&mut stream, threads, fixes);
            assert_eq!(got.lines("x"), want.lines("x"), "{what}, {threads} threads, {fixes:?}");
            assert_eq!(said, notes, "{what}, {threads} threads, {fixes:?}");
            assert_eq!(stream.unif_rand().to_bits(), next, "{what}, {threads} threads, {fixes:?}: the place in the stream");
        }
        result.push((want.lines("x"), notes, next));
    }
    let (exact, fixed) = (&result[0], &result[1]);
    // a call that the change did not touch is the original's to the last bit, stream included
    if fixed.1.is_empty() { assert_eq!((&fixed.0, fixed.2), (&exact.0, exact.2), "{what}"); }
    (fixed.0 != exact.0, !fixed.1.is_empty(), fixed.0.clone())
}

/// The bundled key, the edge cases and the cases of this file: the change alone against the
/// exact mode, and the shortcuts against the plain path in both.
#[test]
fn bundled_key_with_the_change_and_shortcuts_against_the_plain_path() {
    // per call: its name, whether the change altered its lines, whether it said something
    let mut seen: Vec<(String, (bool, bool))> = Vec::new();
    let names = |seen: &[(String, (bool, bool))], which: usize| -> Vec<String> { seen.iter().filter(|s| if which == 0 { s.1 .0 } else { s.1 .1 }).map(|s| s.0.clone()).collect() };
    for case in golden::cases("presso_") {
        let d = case.frame("dat.tsv");
        for call in case.calls() {
            let (Some(nb), Some(thr)) = (call.arg("NbDistribution").and_then(|s| s.parse::<f64>().ok()), call.arg("SignifThreshold").and_then(|s| s.parse::<f64>().ok())) else { continue };
            let global = call.arg("global_seed").and_then(|s| s.parse().ok()).unwrap_or(0);
            let what = format!("{}/{}", case.name, call.name);
            match call.function.as_str() {
                "run_mr_presso" => seen.push((what.clone(), both_modes(&what, global, &|rng, f| run_mr_presso_fixes(&d, nb, thr, rng, f), &|s, t, f| run_mr_presso_fast_fixes(&d, nb, thr, s, t, f)))),
                "mr_presso" => {
                    let (o, t, seed) = (call.arg("OUTLIERtest") == Some("TRUE"), call.arg("DISTORTIONtest") == Some("TRUE"), call.seed.map(|s| s as i32));
                    seen.push((what.clone(), both_modes(&what, global,
                        &|rng, f| mr_presso_fixes(&d, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], o, t, thr, nb, seed, rng, f),
                        &|s, th, f| mr_presso_fast_fixes(&d, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], o, t, thr, nb, seed, s, th, f))));
                }
                _ => {}
            }
        }
    }
    eprintln!("presso-sample-one alone, bundled key: {} calls, with other lines {:?}, with a message {:?}", seen.len(), names(&seen, 0), names(&seen, 1));
    assert_eq!(seen.len(), 71);
    let bundled = seen.len();
    for (name, d, head) in edge_cases() {
        let (o, dt) = (head_arg(&head, "OUTLIERtest") == "TRUE", head_arg(&head, "DISTORTIONtest") == "TRUE");
        let (thr, nb, seed) = (head_arg(&head, "SignifThreshold").parse::<f64>().unwrap(), head_arg(&head, "NbDistribution").parse::<f64>().unwrap(), head_arg(&head, "seed").parse::<i32>().unwrap());
        for s in [Some(seed), None] {
            seen.push((name.clone(), both_modes(&name, 21, &|rng, f| mr_presso_fixes(&d, "by", &["bx"], "sy", &["sx"], o, dt, thr, nb, s, rng, f),
                                    &|st, th, f| mr_presso_fast_fixes(&d, "by", &["bx"], "sy", &["sx"], o, dt, thr, nb, s, st, th, f))));
        }
    }
    eprintln!("presso-sample-one alone, edge cases: {} calls, with other lines {:?}, with a message {:?}", seen.len() - bundled, names(&seen[bundled..], 0), names(&seen[bundled..], 1));
    let before = seen.len();
    for at in 0..6 {
        let d = five_outliers(at);
        let what = format!("five_outliers({at})");
        for s in [Some(11), None] {
            seen.push((what.clone(), both_modes(&what, 4, &|rng, f| call(&d, s, rng, f), &|st, th, f| mr_presso_fast_fixes(&d, "by", &["bx"], "sy", &["sx"], true, true, 0.05, NB, s, st, th, f))));
        }
    }
    // the cases of this file: a message for every row but the first, the lines never altered
    assert_eq!(names(&seen[before..], 1).len(), 10);
    assert!(names(&seen[before..], 0).is_empty());
}

/// Every call of a public key the original was run on: the table `mr_presso` was given.
fn for_public_calls(dir: &Path, names: &[String], each: &mut dyn FnMut(&Frame)) {
        for name in names {
            let want = std::fs::read_to_string(dir.join("expected").join(format!("{name}.presso.txt"))).unwrap();
            if want.lines().any(|l| l.starts_with("presso NOT_RUN")) { continue; }
            let mut t = Table::read(&dir.join("pairs").join(format!("{name}.tsv"))).unwrap_or_else(|e| panic!("{e}"));
            let unquote = |s: &mut String| if s.len() >= 2 && s.starts_with('"') && s.ends_with('"') { *s = s[1..s.len() - 1].to_string(); };
            t.names.iter_mut().for_each(unquote);
            t.cols.iter_mut().flatten().for_each(unquote);
            let d = t.typed(&NUM.iter().map(|s| s.to_string()).collect::<HashSet<String>>());
            let Some(Value::Lgl(keep, _)) = d.get("mr_keep") else { panic!("mr_keep") };
            let Some(Value::Str(id, _)) = d.get("id.exposure") else { panic!("id.exposure") };
            let groups: Vec<Option<&String>> = if want.lines().any(|l| l.starts_with("presso:")) {
                let mut genes: Vec<&String> = id.iter().flatten().collect();
                genes.sort();
                genes.dedup();
                genes.into_iter().map(Some).collect()
            } else { vec![None] };
            for g in groups {
                let idx: Vec<usize> = (0..d.nrow()).filter(|&i| keep[i] == Some(true) && g.is_none_or(|g| id[i].as_ref() == Some(g))).collect();
                if g.is_some() && idx.len() < 4 { continue; }
                let mut k = Frame::new();
                for c in ["beta.outcome", "beta.exposure", "se.outcome", "se.exposure"] {
                    let Some(Value::Dbl(v, _)) = d.get(c) else { panic!("{c}") };
                    k.push(c, Value::dbl(idx.iter().map(|&i| v[i]).collect()));
                }
                k.rownames = Some(idx.iter().map(|&i| (i + 1).to_string()).collect());
                each(&k);
            }
        }
}

const NUM: [&str; 10] = ["beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "eaf.exposure", "eaf.outcome", "pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome"];

/// The public keys (MR_FAST_PRESSO_KEYS, as in tests/golden.rs; skipped when it is not set):
/// every call the original was run on, with the change alone against the exact mode, with the
/// shortcuts on one thread. Counts the calls whose lines differ and those with a message.
#[test]
fn public_keys_with_the_change() {
    let Ok(dirs) = std::env::var("MR_FAST_PRESSO_KEYS") else { eprintln!("MR_FAST_PRESSO_KEYS is not set: skipped"); return; };
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = PathBuf::from(dir);
        if !dir.join("expected").is_dir() { eprintln!("{}: absent, skipped", dir.display()); continue; }
        let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
            .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".presso.txt").map(|s| s.to_string())).collect();
        names.sort();
        let (mut calls, mut altered, mut said, mut one_left) = (0, 0, 0, 0);
        for_public_calls(&dir, &names, &mut |k: &Frame| {
                let run = |f: Fixes| {
                    let mut s = Stream::set_seed(0);
                    let (o, notes) = mr_presso_fast_fixes(&k, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], true, true, 0.05, 1000.0, Some(42), &mut s, 1, f);
                    (o.lines("x"), notes, s.unif_rand().to_bits())
                };
                let (exact, fixed) = (run(Fixes::none()), run(only()));
                calls += 1;
                if exact.0 != fixed.0 { altered += 1; }
                if !fixed.1.is_empty() { said += 1; }
                if fixed.1.is_empty() { assert_eq!(exact.2, fixed.2); }
                // how many calls reach the distortion test with a single variant that is not an outlier
                let outliers = exact.0.iter().find_map(|l| l.strip_prefix("x$MR-PRESSO results$Distortion Test$Outliers Indices ")).map(|l| l.split(' ').count());
                if outliers == Some(k.nrow() - 1) { one_left += 1; }
        });
        eprintln!("presso-sample-one alone, {}: {calls} calls, {altered} with other lines, {said} with a message, {one_left} with one variant left that is not an outlier", dir.display());
        assert_eq!(altered, 0);
    }
}

// ---- presso-corrected-estimate ----

fn corrected() -> Fixes { Fixes::none().with(PRESSO_CORRECTED_ESTIMATE) }
fn main_rows(lines: &[String]) -> Vec<String> { lines.iter().filter(|l| l.contains("$Main MR results$")).cloned().collect() }
fn warnings_of(lines: &[String]) -> Vec<String> { lines.iter().filter(|l| l.contains(" WARNING ")).cloned().collect() }
fn has_outliers(with_distortion: &[String]) -> bool { with_distortion.iter().any(|l| l.starts_with("x$MR-PRESSO results$Distortion Test$Outliers Indices ") && l.as_bytes()[53].is_ascii_digit()) }

/// One table, with the outlier test and without the distortion test, on the plain path and
/// with the shortcuts on one and three threads (`modes` requires them equal), against the
/// exact mode run WITH the distortion test from the same state of the stream, which fits the
/// regression in question. Requires:
/// * the rows "Main MR results" and the warnings are those of that run, bit for bit;
/// * every other line (global test, outlier test) is that of the exact mode without the
///   distortion test, and so is the place in the stream (`modes` checks it when nothing was
///   said; here it is checked always);
/// * a message exactly when the lines differ from the exact mode, and that is exactly when
///   the run with the distortion test names outliers and fitted the regression.
/// Returns (the run with the distortion test names outliers, the change altered the call).
fn corrected_case(what: &str, d: &Frame, cols: [&str; 4], thr: f64, nb: f64, seed: Option<i32>, global: i32) -> (bool, bool) {
    let [by, bx, sy, sx] = cols;
    let plain = |distortion: bool, rng: &mut Rng, f: Fixes| mr_presso_fixes(d, by, &[bx], sy, &[sx], true, distortion, thr, nb, seed, rng, f);
    let (altered, said, fixed) = modes(what, global, corrected(), &|rng, f| plain(false, rng, f),
        &|s, t, f| mr_presso_fast_fixes(d, by, &[bx], sy, &[sx], true, false, thr, nb, seed, s, t, f));
    assert_eq!(altered, said, "{what}");
    let mut rng = Rng::set_seed(global);
    let with = plain(true, &mut rng, Fixes::none()).0.lines("x");
    let mut rng = Rng::set_seed(global);
    let without = plain(false, &mut rng, Fixes::none()).0.lines("x");
    let after_without = rng.unif_rand().to_bits();
    let mut rng = Rng::set_seed(global);
    plain(false, &mut rng, corrected());
    assert_eq!(rng.unif_rand().to_bits(), after_without, "{what}: the place in the stream");
    if with.iter().any(|l| l.contains(" ERROR ")) || without.iter().any(|l| l.contains(" ERROR ")) {
        // a call that stops, stops the same way
        assert_eq!(fixed, without, "{what}");
        return (false, altered);
    }
    assert_eq!(main_rows(&fixed), main_rows(&with), "{what}: the rows of the main results");
    assert_eq!(warnings_of(&fixed), warnings_of(&with), "{what}: the warnings");
    let rest = |l: &[String]| l.iter().filter(|l| !l.contains("$Main MR results$") && !l.contains(" WARNING ")).cloned().collect::<Vec<_>>();
    assert_eq!(rest(&fixed), rest(&without), "{what}: the other lines");
    // the regression was fitted (a number or NaN, not the NA of "no model") exactly when said
    let fitted = !main_rows(&with).iter().any(|l| l.contains("$Causal Estimate ") && l.ends_with(" NA")) && has_outliers(&with)
        && !with.iter().any(|l| l.contains("No outlier were identified"));
    assert_eq!(altered, fitted, "{what}");
    // with the distortion test asked, the change has nothing to do
    let (a, s, _) = modes(what, global, corrected(), &|rng, f| plain(true, rng, f), &|s, t, f| mr_presso_fast_fixes(d, by, &[bx], sy, &[sx], true, true, thr, nb, seed, s, t, f));
    assert!(!a && !s, "{what}: with the distortion test");
    (has_outliers(&with), altered)
}

/// Ten variants with the same exposure effect and weights; the first two are far from the
/// eight others, whose outcome effects have the mean 0.06125.
fn two_outliers() -> Frame {
    let mut d = Frame::new();
    d.push("by", Value::dbl(vec![0.5, -0.4, 0.06, 0.055, 0.07, 0.06, 0.07, 0.05, 0.06, 0.065]));
    d.push("bx", Value::dbl(vec![1.0; 10]));
    d.push("sy", Value::dbl(vec![0.01; 10]));
    d.push("sx", Value::dbl(vec![0.001; 10]));
    d
}

#[test]
fn the_corrected_estimate_without_the_distortion_test() {
    let d = two_outliers();
    let run = |distortion: bool, f: Fixes| { let mut rng = Rng::set_seed(0); mr_presso_fixes(&d, "by", &["bx"], "sy", &["sx"], true, distortion, 0.05, 400.0, Some(1), &mut rng, f) };
    // the original: outliers 1 and 2 are found, the corrected row is NA and the warning says none was
    let (exact, _) = run(false, Fixes::none());
    let lines = exact.lines("x");
    assert!(lines.contains(&"x$MR-PRESSO results$Outlier Test$Pvalue <0.025 <0.025 1 1 1 1 1 1 1 1".to_string()), "{lines:?}");
    assert!(lines.iter().any(|l| l.starts_with("x$Main MR results$Causal Estimate ") && l.ends_with(" NA")));
    assert_eq!(exact.warnings, vec![mr_presso::presso::WARN_NO_OUTLIER.to_string()]);
    // with the change: the regression on the eight others, and no such warning
    let (fixed, notes) = run(false, corrected());
    assert_eq!(notes, vec!["mr_fast: presso-corrected-estimate: 2 outliers were found and the distortion test was not asked. The outlier-corrected estimate is the regression without them, where the original gives NA.".to_string()]);
    assert!(fixed.warnings.is_empty());
    // what MRPRESSO 1.0 in R 4.3.3 gives for this table with DISTORTIONtest = TRUE (seed 1,
    // 400 simulations): estimate, standard error, t and p of the row "Outlier-corrected"
    let from_r = ["0x1.f5c28f5c28f5bp-5", "0x1.41c67ecb528dp-9", "0x1.8f317985cbedbp+4", "0x1.6c17a9289daa8p-25"];
    let fixed_lines = fixed.lines("x");
    for (name, want) in ["Causal Estimate", "Sd", "T-stat", "P-value"].iter().zip(from_r) {
        let line = fixed_lines.iter().find(|l| l.starts_with(&format!("x$Main MR results${name} "))).unwrap();
        assert_eq!(line.rsplit(' ').next().unwrap(), want, "{line}");
    }
    // and by plain arithmetic: equal weights and exposure effects of 1, so the mean of the eight
    let estimate = f64::from_bits(u64::from_str_radix("3faf5c28f5c28f5b", 16).unwrap());
    assert_eq!(fast_base::hex(estimate), from_r[0]);
    assert!((estimate - 0.06125).abs() < 1e-15);
    assert_eq!(corrected_case("two_outliers", &d, ["by", "bx", "sy", "sx"], 0.05, 400.0, Some(1), 0), (true, true));

    // every variant an outlier: no row is left to fit on. The original gives NA and its
    // warning, with the distortion test too ("All SNPs considered as outliers"), and so here.
    let mut all = Frame::new();
    all.push("by", Value::dbl(vec![1.0, -1.0, 0.5, -0.5, 0.3, -0.3]));
    all.push("bx", Value::dbl(vec![1.0; 6]));
    all.push("sy", Value::dbl(vec![0.01; 6]));
    all.push("sx", Value::dbl(vec![0.001; 6]));
    let mut rng = Rng::set_seed(0);
    let with = mr_presso(&all, "by", &["bx"], "sy", &["sx"], true, true, 0.05, 50.0, Some(2), &mut rng).lines("x");
    assert!(with.contains(&"x$MR-PRESSO results$Distortion Test$Outliers Indices All SNPs considered as outliers".to_string()), "{with:?}");
    assert_eq!(corrected_case("all_outliers", &all, ["by", "bx", "sy", "sx"], 0.05, 50.0, Some(2), 0), (false, false));
    // no outlier (the cases of presso-sample-one have five; a table that fits has none)
    assert_eq!(corrected_case("five_outliers", &five_outliers(3), ["by", "bx", "sy", "sx"], 0.05, NB, Some(11), 0), (true, true));
}

/// Every call of the bundled key and every edge case: as the key calls it (the change alone
/// against the exact mode), and with the outlier test and without the distortion test
/// against the exact mode with both (`corrected_case`). `run_mr_presso` asks for both tests,
/// so the change has nothing to do there.
#[test]
fn bundled_key_with_the_corrected_estimate() {
    let (mut own, mut own_altered, mut cases, mut with_outliers, mut altered) = (0, Vec::new(), 0, 0, 0);
    for case in golden::cases("presso_") {
        let d = case.frame("dat.tsv");
        for call in case.calls() {
            let (Some(nb), Some(thr)) = (call.arg("NbDistribution").and_then(|s| s.parse::<f64>().ok()), call.arg("SignifThreshold").and_then(|s| s.parse::<f64>().ok())) else { continue };
            let global = call.arg("global_seed").and_then(|s| s.parse().ok()).unwrap_or(0);
            let what = format!("{}/{}", case.name, call.name);
            own += 1;
            match call.function.as_str() {
                "run_mr_presso" => {
                    let r = modes(&what, global, corrected(), &|rng, f| run_mr_presso_fixes(&d, nb, thr, rng, f), &|s, t, f| run_mr_presso_fast_fixes(&d, nb, thr, s, t, f));
                    assert!(!r.0 && !r.1, "{what}");
                }
                "mr_presso" => {
                    let (o, t, seed) = (call.arg("OUTLIERtest") == Some("TRUE"), call.arg("DISTORTIONtest") == Some("TRUE"), call.seed.map(|s| s as i32));
                    let r = modes(&what, global, corrected(),
                        &|rng, f| mr_presso_fixes(&d, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], o, t, thr, nb, seed, rng, f),
                        &|s, th, f| mr_presso_fast_fixes(&d, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], o, t, thr, nb, seed, s, th, f));
                    assert_eq!(r.0, r.1, "{what}");
                    if r.0 { own_altered.push(what.clone()); }
                    let c = corrected_case(&what, &d, ["beta.outcome", "beta.exposure", "se.outcome", "se.exposure"], thr, nb, seed, global);
                    cases += 1; with_outliers += c.0 as usize; altered += c.1 as usize;
                }
                _ => { own -= 1; }
            }
        }
    }
    eprintln!("presso-corrected-estimate alone, bundled key: {own} calls as the key makes them, {} with other lines {:?}; the {cases} tables of mr_presso with the outlier test and without the distortion test: {with_outliers} with outliers, {altered} altered, each equal to the exact mode with the distortion test", own_altered.len(), own_altered);
    assert_eq!(own, 71);
    let (mut edge, mut edge_outliers, mut edge_altered, mut edge_own) = (0, 0, 0, Vec::new());
    for (name, d, head) in edge_cases() {
        let (o, dt) = (head_arg(&head, "OUTLIERtest") == "TRUE", head_arg(&head, "DISTORTIONtest") == "TRUE");
        let (thr, nb, seed) = (head_arg(&head, "SignifThreshold").parse::<f64>().unwrap(), head_arg(&head, "NbDistribution").parse::<f64>().unwrap(), head_arg(&head, "seed").parse::<i32>().unwrap());
        let r = modes(&name, 21, corrected(), &|rng, f| mr_presso_fixes(&d, "by", &["bx"], "sy", &["sx"], o, dt, thr, nb, Some(seed), rng, f),
                      &|st, th, f| mr_presso_fast_fixes(&d, "by", &["bx"], "sy", &["sx"], o, dt, thr, nb, Some(seed), st, th, f));
        if r.0 { edge_own.push(name.clone()); }
        let c = corrected_case(&name, &d, ["by", "bx", "sy", "sx"], thr, nb, Some(seed), 21);
        edge += 1; edge_outliers += c.0 as usize; edge_altered += c.1 as usize;
    }
    eprintln!("presso-corrected-estimate alone, edge cases: {edge} calls as they are made, with other lines {edge_own:?}; without the distortion test: {edge_outliers} with outliers, {edge_altered} altered, each equal to the exact mode with the distortion test");
    assert_eq!(edge, 14);
    assert!(altered > 0);
}

/// The public keys (MR_FAST_PRESSO_KEYS; skipped when it is not set). The keys ask for both
/// tests, so the change alone alters none of their calls (checked). Every table is also run
/// with the outlier test and without the distortion test, with the shortcuts on one thread,
/// and its main results and warnings must be those of the exact mode with both tests.
#[test]
fn public_keys_with_the_corrected_estimate() {
    let Ok(dirs) = std::env::var("MR_FAST_PRESSO_KEYS") else { eprintln!("MR_FAST_PRESSO_KEYS is not set: skipped"); return; };
    for dir in dirs.split(':').filter(|d| !d.is_empty()) {
        let dir = PathBuf::from(dir);
        if !dir.join("expected").is_dir() { eprintln!("{}: absent, skipped", dir.display()); continue; }
        let mut names: Vec<String> = std::fs::read_dir(dir.join("expected")).expect("expected").filter_map(|e| e.ok())
            .filter_map(|e| e.file_name().to_string_lossy().strip_suffix(".presso.txt").map(|s| s.to_string())).collect();
        names.sort();
        let (mut calls, mut own_altered, mut with_outliers, mut altered, mut all_outliers) = (0, 0, 0, 0, 0);
        for_public_calls(&dir, &names, &mut |k: &Frame| {
            let run = |distortion: bool, f: Fixes| {
                let mut s = Stream::set_seed(0);
                let (o, notes) = mr_presso_fast_fixes(k, "beta.outcome", &["beta.exposure"], "se.outcome", &["se.exposure"], true, distortion, 0.05, 1000.0, Some(42), &mut s, 1, f);
                (o.lines("x"), notes, s.unif_rand().to_bits())
            };
            let with = run(true, Fixes::none());
            let with_fixed = run(true, corrected());
            calls += 1;
            if with_fixed != with { own_altered += 1; }
            let without = run(false, Fixes::none());
            let fixed = run(false, corrected());
            assert_eq!(main_rows(&fixed.0), main_rows(&with.0));
            assert_eq!(warnings_of(&fixed.0), warnings_of(&with.0));
            assert_eq!(fixed.2, without.2);
            if has_outliers(&with.0) { with_outliers += 1; }
            if with.0.iter().any(|l| l.contains("All SNPs considered as outliers")) { all_outliers += 1; }
            assert_eq!(fixed.0 != without.0, !fixed.1.is_empty());
            if fixed.0 != without.0 { altered += 1; }
        });
        eprintln!("presso-corrected-estimate alone, {}: {calls} calls as the key makes them, {own_altered} with other lines; the same tables without the distortion test: {with_outliers} with outliers, {all_outliers} with every variant an outlier, {altered} altered, each equal in its main results and warnings to the exact mode with the distortion test", dir.display());
        assert_eq!(own_altered, 0);
        assert_eq!(altered, with_outliers);
    }
}
