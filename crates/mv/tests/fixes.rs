// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The changes of the default mode in the multivariable functions (step 7): `mv-aliased`,
//! `mv-residual-alignment`, and the one that has no name in `mr_fixes` yet
//! (`mr_mv::MV_PLOT_MISSING_EFFECT`). For each, a small synthetic input on which the exact mode
//! shows the error and the change gives the right value; the right value is what the exact
//! mode itself gives on an input where the error cannot arise (the aliased exposure or the
//! variant with the missing value taken out), and what plain arithmetic gives. Then the count
//! of what each change alters on the bundled answer key and on the differential fixture, which
//! fails when a count moves.
mod common;
use common::{bundled, differential, marginal, mvdat, result_of, subset, MvCall, Tally};
use fast_base::is_na;
use mr_fixes::Fixes;
use mr_mv::{Switches, MV_PLOT_MISSING_EFFECT};
use std::path::Path;

const ALIASED: Switches = Switches { aliased: true, residual_alignment: false, plot_missing_effect: false };
const ALIGNMENT: Switches = Switches { aliased: false, residual_alignment: true, plot_missing_effect: false };
const PLOT: Switches = Switches { aliased: false, residual_alignment: false, plot_missing_effect: true };
const EVERY: Switches = Switches { aliased: true, residual_alignment: true, plot_missing_effect: true };

fn call(function: &str, intercept: bool, instrument_specific: bool, pval_threshold: f64) -> MvCall {
    MvCall { function: function.to_string(), intercept, instrument_specific, pval_threshold, label: function.to_string() }
}
fn same_bits(a: f64, b: f64) -> bool { a.to_bits() == b.to_bits() }

/// Three exposures A, B, C and twelve variants: 1 to 4 are the instruments of A, 5 to 8 of B,
/// 9 to 12 of C. The outcome is 0.5 A - 0.3 B + 0.2 C without noise, so the right estimates
/// are 0.5, -0.3 and 0.2 whatever variants are used. A has no effect at all at the instruments
/// of B (exactly 0), so the regression on those four variants cannot estimate A.
fn three_exposures() -> mr_mv::MvDat {
    let a = vec![0.20, -0.10, 0.30, 0.15, 0.0, 0.0, 0.0, 0.0, 0.02, -0.01, 0.03, 0.01];
    let b = vec![0.01, 0.03, -0.02, 0.02, 0.25, -0.20, 0.10, 0.30, -0.02, 0.01, 0.02, 0.03];
    let c = vec![0.02, -0.01, 0.01, 0.03, 0.03, 0.01, -0.02, 0.02, 0.20, 0.30, -0.10, 0.25];
    let y: Vec<f64> = (0..12).map(|r| 0.5 * a[r] - 0.3 * b[r] + 0.2 * c[r]).collect();
    let p = |from: usize| (0..12).map(|r| if r >= from && r < from + 4 { 1e-10 } else { 0.5 }).collect::<Vec<f64>>();
    mvdat(&["A", "B", "C"], &[a, b, c], &[p(0), p(4), p(8)], &y, &[0.01; 12])
}

#[test]
fn aliased_exposure_another_exposures_estimate() {
    let d = three_exposures();
    for c in [call("mv_ivw", false, false, 5e-8), call("mv_multiple", false, true, 5e-8)] {
        // the exact mode: no error, no warning about it, and B has the estimate of C
        let exact = c.run_exact(&d);
        assert!(exact.value.is_ok(), "{}: {:?}", c.function, exact.value);
        assert!((result_of(&exact, "A", "b") - 0.5).abs() < 1e-12);
        assert!((result_of(&exact, "B", "b") - 0.2).abs() < 1e-12, "the original reports the estimate of C for B");
        assert!((result_of(&exact, "C", "b") - 0.2).abs() < 1e-12);
        // the change: B has its own estimate, by arithmetic -0.3
        let fixed = c.run(&d, ALIASED);
        assert!((result_of(&fixed.outcome, "A", "b") - 0.5).abs() < 1e-12);
        assert!((result_of(&fixed.outcome, "B", "b") + 0.3).abs() < 1e-12);
        assert!((result_of(&fixed.outcome, "C", "b") - 0.2).abs() < 1e-12);
        // and bit for bit what the exact mode gives for B when A is not in the input (then
        // nothing is aliased); A and C are untouched by the change
        let without_a = c.run_exact(&subset(&d, &(0..12).collect::<Vec<_>>(), &[1, 2]));
        for col in ["b", "se", "pval"] {
            assert!(same_bits(result_of(&fixed.outcome, "B", col), result_of(&without_a, "B", col)), "{} {col}", c.function);
            for id in ["A", "C"] { assert!(same_bits(result_of(&fixed.outcome, id, col), result_of(&exact, id, col))); }
        }
        assert_eq!(result_of(&fixed.outcome, "B", "nsnp"), 4.0);
        assert_eq!(fixed.changes, vec!["mr_fast: mv-aliased: exposure B: its own estimate is reported; the original reports the estimate of C in its place".to_string()], "{}", c.function);
        assert_eq!(fixed.outcome.warnings, exact.warnings);
    }
}

#[test]
fn aliased_exposure_is_na_and_nothing_stops() {
    // B is twice A at every variant: the regression estimates A and C, and cannot estimate B
    let a = vec![0.20, -0.10, 0.30, 0.15, 0.05, -0.25];
    let b: Vec<f64> = a.iter().map(|v| 2.0 * v).collect();
    let c = vec![0.02, 0.21, -0.11, 0.03, 0.30, 0.07];
    let y: Vec<f64> = (0..6).map(|r| 0.5 * a[r] + 0.2 * c[r]).collect();
    let d = mvdat(&["A", "B", "C"], &[a, b, c], &[vec![1e-10; 6], vec![1e-10; 6], vec![1e-10; 6]], &y, &[0.01; 6]);
    for (c, intercept) in [(call("mv_multiple", false, false, 5e-8), false), (call("mv_multiple", true, false, 5e-8), true), (call("mv_ivw", false, false, 5e-8), false)] {
        let exact = c.run_exact(&d);
        assert_eq!(exact.value, Err("subscript out of bounds".to_string()));
        let fixed = c.run(&d, ALIASED);
        let without_b = c.run_exact(&subset(&d, &(0..6).collect::<Vec<_>>(), &[0, 2]));
        for col in ["b", "se", "pval"] {
            assert!(is_na(result_of(&fixed.outcome, "B", col)), "{col} of the aliased exposure is NA");
            for id in ["A", "C"] { assert!(same_bits(result_of(&fixed.outcome, id, col), result_of(&without_b, id, col)), "{} {id} {col}", c.function); }
        }
        if !intercept { assert!((result_of(&fixed.outcome, "A", "b") - 0.5).abs() < 1e-12 && (result_of(&fixed.outcome, "C", "b") - 0.2).abs() < 1e-12); }
        assert_eq!(fixed.changes.len(), 2, "{:?}", fixed.changes);
        assert!(fixed.changes[0].starts_with("mr_fast: mv-aliased: exposure B: the regression cannot estimate it") && fixed.changes[0].ends_with("the original reports the estimate of C in its place"));
        assert_eq!(fixed.changes[1], "mr_fast: mv-aliased: exposure C: its own estimate is reported; the original stops (subscript out of bounds)");
    }
}

#[test]
fn aliased_exposure_in_the_second_regression() {
    // mv_basic regresses the residuals on the exposure, with an intercept, over the instruments
    // of the exposure: B has the same effect at each of its instruments, so its slope cannot be
    // estimated. The original stops; with the change B is NA and A has what it has without B's
    // stop (the exact mode gives the same A when B's instruments differ a little).
    let a = vec![0.20, -0.10, 0.30, 0.15, 0.05, -0.25, 0.11, 0.07];
    let b = vec![0.01, 0.03, -0.02, 0.02, 0.25, 0.25, 0.25, 0.25];
    let y = vec![0.11, -0.04, 0.17, 0.06, -0.05, -0.19, 0.0, -0.03];
    let p = |from: usize| (0..8).map(|r| if r >= from && r < from + 4 { 1e-10 } else { 0.5 }).collect::<Vec<f64>>();
    let d = mvdat(&["A", "B"], &[a.clone(), b.clone()], &[p(0), p(4)], &y, &[0.01; 8]);
    let c = call("mv_basic", true, true, 5e-8);
    assert_eq!(c.run_exact(&d).value, Err("subscript out of bounds".to_string()));
    let fixed = c.run(&d, ALIASED);
    assert!(fixed.outcome.value.is_ok());
    for col in ["b", "se", "pval"] { assert!(is_na(result_of(&fixed.outcome, "B", col))); }
    assert_eq!(result_of(&fixed.outcome, "B", "nsnp"), 4.0);
    // A alone, by hand: the residuals of y on B (with intercept) over all variants, then their
    // slope on A over the instruments of A
    let n = 8.0;
    let (mb, my) = (b.iter().sum::<f64>() / n, y.iter().sum::<f64>() / n);
    let slope = (0..8).map(|r| (b[r] - mb) * (y[r] - my)).sum::<f64>() / (0..8).map(|r| (b[r] - mb) * (b[r] - mb)).sum::<f64>();
    let res: Vec<f64> = (0..8).map(|r| y[r] - my - slope * (b[r] - mb)).collect();
    let (ma, mr) = (a[..4].iter().sum::<f64>() / 4.0, res[..4].iter().sum::<f64>() / 4.0);
    let want = (0..4).map(|r| (a[r] - ma) * (res[r] - mr)).sum::<f64>() / (0..4).map(|r| (a[r] - ma) * (a[r] - ma)).sum::<f64>();
    assert!((result_of(&fixed.outcome, "A", "b") - want).abs() < 1e-12);
    assert_eq!(fixed.changes.len(), 1);
    assert!(fixed.changes[0].starts_with("mr_fast: mv-aliased: exposure B: the regression cannot estimate it") && fixed.changes[0].ends_with("the original stops (subscript out of bounds)"));
    // mv_residual has its own test of the number of variants before it reads the table: with
    // more variants than that it stops as mv_basic does
    let d = mvdat(&["A", "B"], &[a, vec![0.25; 8]], &[vec![1e-10; 8], vec![1e-10; 8]], &y, &[0.01; 8]);
    let c = call("mv_residual", true, false, 5e-8);
    assert_eq!(c.run_exact(&d).value, Err("subscript out of bounds".to_string()));
    let fixed = c.run(&d, ALIASED);
    assert!(is_na(result_of(&fixed.outcome, "B", "b")) && !result_of(&fixed.outcome, "A", "b").is_nan());
}

/// Two exposures, six variants; the outcome is missing at variants 2, 4 and 6.
fn missing_outcome() -> mr_mv::MvDat {
    let a = vec![0.20, 0.11, -0.10, 0.07, 0.30, -0.25];
    let b = vec![0.01, 0.25, 0.13, -0.20, -0.12, 0.10];
    let na = fast_base::NA_REAL;
    let y = vec![0.11, na, -0.07, na, 0.12, na];
    mvdat(&["A", "B"], &[a, b], &[vec![1e-10; 6], vec![1e-10; 6]], &y, &[0.01; 6])
}

#[test]
fn residuals_stay_with_their_variants() {
    let d = missing_outcome();
    let complete = subset(&d, &[0, 2, 4], &[0, 1]);
    for c in [call("mv_residual", false, false, 5e-8), call("mv_residual", false, true, 5e-8), call("mv_basic", true, true, 5e-8)] {
        // the right values: the exact mode on the three complete variants, where no residual
        // can go astray
        let right = c.run_exact(&complete);
        let (rm, exact) = (marginal(&right), c.run_exact(&d));
        // the exact mode: no error, three residuals recycled over six variants, so that variant
        // 2 has the residual of variant 3, and the estimates are others
        assert!(exact.value.is_ok());
        let em = marginal(&exact);
        for col in 0..2 {
            for r in 0..6 { assert!(same_bits(em[col * 6 + r], rm[col * 3 + r % 3]), "recycled"); }
        }
        assert!(result_of(&exact, "A", "b") != result_of(&right, "A", "b"));
        // the change: each residual with its variant, NA where there is none, and the estimates
        // of the three complete variants bit for bit
        let fixed = c.run(&d, ALIGNMENT);
        let fm = marginal(&fixed.outcome);
        for col in 0..2 {
            for r in 0..6 {
                if r % 2 == 0 { assert!(same_bits(fm[col * 6 + r], rm[col * 3 + r / 2])); } else { assert!(is_na(fm[col * 6 + r])); }
            }
        }
        for id in ["A", "B"] { for col in ["b", "se", "pval"] { assert!(same_bits(result_of(&fixed.outcome, id, col), result_of(&right, id, col)), "{} {id} {col}", c.function); } }
        // nsnp is the original's count of the variants selected, those left out included
        assert_eq!(result_of(&fixed.outcome, "A", "nsnp"), 6.0);
        assert_eq!(fixed.changes.len(), 2);
        assert_eq!(fixed.changes[0], "mr_fast: mv-residual-alignment: exposure A: 3 of 6 variants have a missing value in the regression of the outcome on the other exposures and get the residual NA, the others keep their own residual; the original recycles the 3 residuals over the 6 variants, so that variants get the residuals of other variants");
    }
    // lengths that do not divide: the original stops, the change gives the same right values
    let d = subset(&d, &[0, 1, 2, 4, 5], &[0, 1]);
    let c = call("mv_residual", false, false, 5e-8);
    assert_eq!(c.run_exact(&d).value, Err("number of items to replace is not a multiple of replacement length".to_string()));
    let (fixed, right) = (c.run(&d, ALIGNMENT), c.run_exact(&complete));
    for id in ["A", "B"] { assert!(same_bits(result_of(&fixed.outcome, id, "b"), result_of(&right, id, "b"))); }
    assert!(fixed.changes[0].ends_with("the original stops (number of items to replace is not a multiple of replacement length)"));
}

#[test]
fn missing_effect_does_not_stop_where_the_plot_is_prepared() {
    // B has no effect at variant 2. The original stops in all four functions.
    let mut d = missing_outcome();
    d.outcome_beta = vec![0.11, 0.02, -0.07, 0.05, 0.12, -0.09];
    d.exposure_beta.set(1, 1, fast_base::NA_REAL);
    let complete = subset(&d, &[0, 2, 3, 4, 5], &[0, 1]);
    for c in [call("mv_multiple", false, false, 5e-8), call("mv_multiple", true, true, 5e-8), call("mv_ivw", false, false, 5e-8)] {
        assert_eq!(c.run_exact(&d).value, Err("NAs are not allowed in subscripted assignments".to_string()));
        let (fixed, right) = (c.run(&d, PLOT), c.run_exact(&complete));
        // lm leaves the variant out, as it does in every other function of the package: the
        // estimates are those of the five complete variants
        for id in ["A", "B"] { for col in ["b", "se", "pval"] { assert!(same_bits(result_of(&fixed.outcome, id, col), result_of(&right, id, col)), "{} {id} {col}", c.function); } }
        assert_eq!(fixed.changes.len(), 1, "{:?}", fixed.changes);
        assert!(fixed.changes[0].starts_with("mr_fast: mv-plot-missing-effect: exposure B: 1 variants have no effect on it; the original stops"));
    }
    // mv_residual and mv_basic need both changes: without the alignment the five residuals of
    // the regression on B do not fit the six variants
    for c in [call("mv_residual", false, false, 5e-8), call("mv_basic", true, true, 5e-8)] {
        assert_eq!(c.run_exact(&d).value, Err("number of items to replace is not a multiple of replacement length".to_string()));
        assert_eq!(c.run(&d, PLOT).outcome.value, Err("number of items to replace is not a multiple of replacement length".to_string()));
        assert_eq!(c.run(&d, ALIGNMENT).outcome.value, Err("NAs are not allowed in subscripted assignments".to_string()));
        let fixed = c.run(&d, EVERY);
        assert!(fixed.outcome.value.is_ok(), "{:?}", fixed.outcome.value);
        // A: its residuals come from the regression on B, which has five variants, and its
        // own regression is on those five: the same as on the complete input
        let right = c.run_exact(&complete);
        for col in ["b", "se", "pval"] { assert!(same_bits(result_of(&fixed.outcome, "A", col), result_of(&right, "A", col)), "{} A {col}", c.function); }
        // B: its residuals come from the regression on A over all six variants, and its own
        // regression leaves variant 2 out: not the complete input's numbers, but a number
        assert!(!result_of(&fixed.outcome, "B", "b").is_nan());
        assert!(fixed.changes.iter().any(|m| m.starts_with("mr_fast: mv-residual-alignment: exposure A: 1 of 6 variants")));
        assert!(fixed.changes.iter().any(|m| m.starts_with("mr_fast: mv-plot-missing-effect: exposure B")));
    }
}

#[test]
fn the_switches_follow_the_set() {
    assert_eq!(MV_PLOT_MISSING_EFFECT, Some(mr_fixes::MV_PLOT_MISSING_EFFECT));
    assert_eq!(Switches::of(Fixes::all()), Switches { aliased: true, residual_alignment: true, plot_missing_effect: true });
    assert_eq!(Switches::of(Fixes::none().with(mr_fixes::MV_PLOT_MISSING_EFFECT)), PLOT);
    assert_eq!(Switches::of(Fixes::none()), Switches::none());
    assert_eq!(Switches::of(Fixes::none().with(mr_fixes::MV_ALIASED)), ALIASED);
    assert_eq!(Switches::of(Fixes::none().with(mr_fixes::MV_RESIDUAL_ALIGNMENT)), ALIGNMENT);
    assert_eq!(Switches::of(Fixes::all().without(mr_fixes::MV_ALIASED).without(mr_fixes::MV_RESIDUAL_ALIGNMENT).without(mr_fixes::MV_PLOT_MISSING_EFFECT)), Switches::none());
}

// ---- the whole key: the exact mode is untouched, and what each change alters ----

fn every_call() -> Vec<(String, Vec<(mr_mv::MvDat, MvCall, Vec<String>)>)> {
    let mut sets = vec![("bundled key".to_string(), bundled()),
        ("differential fixture".to_string(), differential(Path::new(concat!(env!("CARGO_MANIFEST_DIR"), "/tests/fixtures/differential.txt"))))];
    if let Ok(more) = std::env::var("MR_FAST_MV_DIFFERENTIAL") {
        let mut all = Vec::new();
        for f in more.split(':').filter(|s| !s.is_empty()) { all.extend(differential(Path::new(f))); }
        sets.push(("further differential files".to_string(), all));
    }
    sets
}

fn tally(calls: &[(mr_mv::MvDat, MvCall, Vec<String>)], sw: Switches) -> Tally {
    let mut t = Tally::default();
    // MR_FAST_MV_SHOW=1 lists every call that a change alters, with both results in short
    let show = std::env::var("MR_FAST_MV_SHOW").is_ok();
    for (d, c, _) in calls {
        let (exact, fixed) = (c.run_exact(d), c.run(d, sw));
        if show && exact.lines("r") != fixed.outcome.lines("r") {
            let short = |o: &fast_base::Outcome| match &o.value { Err(m) => format!("stops: {m}"), Ok(_) => o.lines("r").into_iter().filter(|l| l.starts_with("r$result$id.exposure") || l.starts_with("r$result$b ")).collect::<Vec<_>>().join("; ") };
            eprintln!("  {sw:?} {}\n    exact: {}\n    fixed: {}\n    {}", c.label, short(&exact), short(&fixed.outcome), fixed.changes.join("\n    "));
        }
        t.add(&exact, &fixed);
    }
    t
}

#[test]
fn without_changes_every_function_is_the_exact_mode() {
    for (name, calls) in every_call() {
        for (d, c, _) in &calls {
            let exact = c.run_exact(d);
            for corrected in [c.run(d, Switches::none()), match c.function.as_str() {
                "mv_multiple" => mr_mv::mv_multiple_fixes(d, c.intercept, c.instrument_specific, c.pval_threshold, Fixes::none()),
                "mv_residual" => mr_mv::mv_residual_fixes(d, c.intercept, c.instrument_specific, c.pval_threshold, Fixes::none()),
                "mv_ivw" => mr_mv::mv_ivw_fixes(d, c.pval_threshold, Fixes::none()),
                _ => mr_mv::mv_basic_fixes(d, c.pval_threshold, Fixes::none()),
            }] {
                assert_eq!(corrected.outcome.lines("r"), exact.lines("r"), "{name}: {}", c.label);
                assert!(corrected.changes.is_empty());
            }
        }
    }
}

#[test]
fn what_each_change_alters_on_the_key() {
    let mut report = String::new();
    let mut got = Vec::new();
    for (name, calls) in every_call() {
        for (what, sw) in [("mv-aliased", ALIASED), ("mv-residual-alignment", ALIGNMENT), ("mv-plot-missing-effect", PLOT), ("all three", EVERY), ("Fixes::all()", Switches::of(Fixes::all()))] {
            let t = tally(&calls, sw);
            report.push_str(&format!("{name}, {what}: {t:?}\n"));
            // a message exactly where the output changed
            assert_eq!((t.message_without_change, t.change_without_message), (0, 0), "{name}, {what}: {t:?}");
            // no result turns into an error, except with mv-residual-alignment: a result that the
            // original computed from residuals of other variants, where no variant (or, without
            // mv-aliased, not enough of them) has a residual of its own
            if !sw.residual_alignment { assert_eq!(t.new_error, 0, "{name}, {what}: {t:?}"); }
            got.push((name.clone(), what, t));
        }
    }
    eprint!("{report}");
    let find = |name: &str, what: &str| got.iter().find(|(n, w, _)| n == name && *w == what).map(|(_, _, t)| t.clone()).unwrap();
    // the counts of docs/notes/mv.md; a count that moves is a change of behaviour
    let pinned = |t: Tally| (t.calls, t.changed, t.error_gone, t.other_error, t.other_result, t.wrong_exposure, t.na_against_number);
    assert_eq!(pinned(find("bundled key", "mv-aliased")), PINNED[0], "bundled, mv-aliased");
    assert_eq!(pinned(find("bundled key", "mv-residual-alignment")), PINNED[1], "bundled, mv-residual-alignment");
    assert_eq!(pinned(find("bundled key", "mv-plot-missing-effect")), PINNED[2], "bundled, mv-plot-missing-effect");
    assert_eq!(pinned(find("bundled key", "all three")), PINNED[3], "bundled, all three");
    assert_eq!(pinned(find("differential fixture", "mv-aliased")), PINNED[4], "fixture, mv-aliased");
    assert_eq!(pinned(find("differential fixture", "mv-residual-alignment")), PINNED[5], "fixture, mv-residual-alignment");
    assert_eq!(pinned(find("differential fixture", "mv-plot-missing-effect")), PINNED[6], "fixture, mv-plot-missing-effect");
    assert_eq!(pinned(find("differential fixture", "all three")), PINNED[7], "fixture, all three");
}

/// (calls, changed, error gone, another error, another result, of those the estimate of
/// another exposure, numbers that are NA on one side only).
const PINNED: [(usize, usize, usize, usize, usize, usize, usize); 8] = [
    (350, 40, 40, 0, 0, 0, 0), (350, 14, 0, 14, 0, 0, 0), (350, 18, 16, 2, 0, 0, 0), (350, 72, 72, 0, 0, 0, 0),
    (336, 44, 41, 1, 2, 2, 9), (336, 24, 23, 1, 0, 0, 0), (336, 0, 0, 0, 0, 0, 0), (336, 68, 64, 2, 2, 2, 9),
];

// ---- mv-harmonise-exposures: not implemented; what holds ----

/// `mv_harmonise_data` harmonises the outcome with the first exposure and never touches an
/// effect on an exposure. With the exposures on the same alleles (what `mv_extract_exposures`
/// and `mv_extract_exposures_local` return: they harmonise every exposure with the first) the
/// result is right. With exposure x2 reported for the other allele at rs2 and on the other
/// strand at rs3, its effect at rs2 keeps the sign of the other allele. Both are what the
/// original gives (checked with TwoSampleMR 0.7.14); no change of the default mode applies.
#[test]
fn harmonise_data_leaves_the_exposures_as_they_are() {
    use fast_base::{Frame, Value};
    let table = |x2_alleles: [[&str; 3]; 2], x2_eaf: [f64; 3], x2_beta: [f64; 3]| {
        let mut e = Frame::new();
        e.push("SNP", Value::str(vec!["rs1", "rs2", "rs3", "rs1", "rs2", "rs3"]));
        e.push("exposure", Value::str(vec!["x1", "x1", "x1", "x2", "x2", "x2"]));
        e.push("id.exposure", Value::str(vec!["x1", "x1", "x1", "x2", "x2", "x2"]));
        e.push("effect_allele.exposure", Value::str([["A", "T", "A"], x2_alleles[0]].concat()));
        e.push("other_allele.exposure", Value::str([["G", "C", "C"], x2_alleles[1]].concat()));
        e.push("eaf.exposure", Value::dbl([vec![0.2, 0.3, 0.4], x2_eaf.to_vec()].concat()));
        e.push("beta.exposure", Value::dbl([vec![0.1, 0.2, 0.3], x2_beta.to_vec()].concat()));
        e.push("se.exposure", Value::dbl(vec![0.01; 6]));
        e.push("pval.exposure", Value::dbl(vec![1e-9; 6]));
        e
    };
    // the outcome reports every variant for the allele that x1 does not use
    let mut o = Frame::new();
    o.push("SNP", Value::str(vec!["rs1", "rs2", "rs3"]));
    o.push("outcome", Value::str(vec!["y"; 3]));
    o.push("id.outcome", Value::str(vec!["y"; 3]));
    o.push("effect_allele.outcome", Value::str(vec!["G", "C", "C"]));
    o.push("other_allele.outcome", Value::str(vec!["A", "T", "A"]));
    o.push("eaf.outcome", Value::dbl(vec![0.8, 0.7, 0.6]));
    o.push("beta.outcome", Value::dbl(vec![-0.5, -0.6, -0.7]));
    o.push("se.outcome", Value::dbl(vec![0.02; 3]));
    o.push("pval.outcome", Value::dbl(vec![1e-5; 3]));
    // x2 on the alleles of x1: the outcome is turned to them, every effect is for one allele
    let (_, d) = mr_mv::mv_harmonise_data(&table([["A", "T", "A"], ["G", "C", "C"]], [0.2, 0.3, 0.4], [0.11, 0.22, 0.33]), &o, 2);
    let d = d.unwrap();
    assert_eq!(d.outcome_beta, vec![0.5, 0.6, 0.7]);
    assert_eq!(d.exposure_beta.data, vec![0.1, 0.2, 0.3, 0.11, 0.22, 0.33]);
    // x2 for the other allele at rs2 (effect -0.22 for C) and on the other strand at rs3: the
    // same variants, the same outcome, and the effect of x2 at rs2 is still the one for C
    let (_, d) = mr_mv::mv_harmonise_data(&table([["A", "C", "T"], ["G", "T", "G"]], [0.2, 0.7, 0.4], [0.11, -0.22, 0.33]), &o, 2);
    let d = d.unwrap();
    assert_eq!(d.outcome_beta, vec![0.5, 0.6, 0.7]);
    assert_eq!(d.exposure_beta.data, vec![0.1, 0.2, 0.3, 0.11, -0.22, 0.33]);
}
