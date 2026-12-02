// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! One small synthetic input per correction of the default mode, compiled into the binary:
//! the default mode must show the corrected value on it, and the exact mode the error. The
//! right value is never taken from the corrected code: it is what the exact mode gives on a
//! second input on which the error cannot arise (the table without the variant in question,
//! the allele column as text, the run with the distortion test), or it is written out. The
//! inputs are those of the tests of the parts (crates/tsmr/tests/fixes.rs,
//! crates/mv/tests/fixes.rs, crates/presso/tests/fixes.rs, crates/plink/tests/fixes.rs),
//! as tables. `mr_fast selftest` runs them, and the tests of this crate use them to check
//! that `--without NAME` switches each change. Follows no original.
use crate::mode::pair_seed;
use crate::tables::{fmt_f64, Raw};

const NA: f64 = fast_base::NA_REAL;

/// Where the right value of a case comes from.
pub enum Right {
    /// The exact mode with these options (on the second input).
    Exact(String),
    /// Written out: the rows of the columns compared.
    Cells(Vec<Vec<&'static str>>),
}

pub struct Case {
    /// The name of the change.
    pub change: &'static str,
    /// The name of the case in its files (a change can have more than one case).
    pub tag: &'static str,
    /// The command of the default mode, without `--out`; `@` stands for the directory.
    pub run: String,
    /// The same call in the exact mode: it must not give the right value (None for the one
    /// change that alters no result).
    pub exact: Option<String>,
    pub right: Right,
    /// The table compared (the suffix after the prefix), the rows of it (a column and the
    /// values kept), and the columns.
    pub table: &'static str,
    pub rows: Option<(&'static str, Vec<&'static str>)>,
    pub columns: Vec<&'static str>,
}

fn table(header: &[&str], rows: Vec<Vec<String>>) -> String {
    let mut out = header.join("\t") + "\n";
    for r in rows { out.push_str(&r.join("\t")); out.push('\n'); }
    out
}
fn text(s: &str) -> String { s.to_string() }

/// A harmonised table of one pair with what `directionality_test` reads; `skip` leaves a
/// variant out.
fn steiger(p_exp: [f64; 4], p_out: [f64; 4], n_out: [f64; 4], r: Option<([f64; 4], [f64; 4])>, skip: Option<usize>) -> String { steiger_with(p_exp, p_out, n_out, r, skip, None) }
/// The same with the effects and standard errors of the exposure (those of the outcome are
/// the same for every variant).
fn steiger_with(p_exp: [f64; 4], p_out: [f64; 4], n_out: [f64; 4], r: Option<([f64; 4], [f64; 4])>, skip: Option<usize>, effects: Option<([f64; 4], [f64; 4])>) -> String {
    let mut header = vec!["SNP", "id.exposure", "exposure", "id.outcome", "outcome", "pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome"];
    if r.is_some() { header.extend(["r.exposure", "r.outcome"]); }
    if effects.is_some() { header.extend(["beta.exposure", "se.exposure", "beta.outcome", "se.outcome"]); }
    let rows = (0..4).filter(|i| Some(*i) != skip).map(|i| {
        let mut row = vec![format!("rs{}", i + 1), text("e1"), text("e1"), text("o1"), text("o1"), fmt_f64(p_exp[i]), fmt_f64(p_out[i]), text("30000"), fmt_f64(n_out[i])];
        if let Some((re, ro)) = r { row.extend([fmt_f64(re[i]), fmt_f64(ro[i])]); }
        if let Some((b, se)) = effects { row.extend([fmt_f64(b[i]), fmt_f64(se[i]), text("0.01"), text("0.005")]); }
        row
    }).collect();
    table(&header, rows)
}

/// The two tables of `harmonise_data`: `alleles` are the effect alleles of the exposure as
/// the file has them, `extra` a further column of the exposure table.
fn harmonise(snps: usize, effect: &[&str], other_e: &[&str], eaf_e: &[f64], beta_e: &[f64], effect_o: &[&str], other_o: &[&str], eaf_o: &[f64], extra: Option<&str>) -> (String, String) {
    let mut he = vec!["SNP", "beta.exposure", "se.exposure", "effect_allele.exposure", "other_allele.exposure", "eaf.exposure", "exposure", "id.exposure"];
    if let Some(x) = extra { he.push(x); }
    let e = (0..snps).map(|i| {
        let mut row = vec![format!("rs{}", i + 1), fmt_f64(beta_e[i]), text("0.01"), text(effect[i]), text(other_e[i]), fmt_f64(eaf_e[i]), text("e1"), text("e1")];
        if extra.is_some() { row.push(text("x")); }
        row
    }).collect();
    let o = (0..snps).map(|i| vec![format!("rs{}", i + 1), fmt_f64(0.01 * (i + 1) as f64), text("0.005"), text(effect_o[i]), text(other_o[i]), fmt_f64(eaf_o[i]), text("o1"), text("o1")]).collect();
    (table(&he, e), table(&["SNP", "beta.outcome", "se.outcome", "effect_allele.outcome", "other_allele.outcome", "eaf.outcome", "outcome", "id.outcome"], o))
}

/// The two tables of `mr_fast mv`: the effects of each exposure on every variant, the
/// p-values that make a variant an instrument of an exposure, and the outcome. `keep` are
/// the variants and `exposures` the exposures that are written.
fn mv(names: &[&str], beta: &[Vec<f64>], pval: &[Vec<f64>], y: &[f64], keep: &[usize], exposures: &[usize]) -> (String, String) {
    let mut e = Vec::new();
    for &k in exposures { for &i in keep { e.push(vec![format!("rs{}", i + 1), text(names[k]), text(names[k]), fmt_f64(beta[k][i]), text("0.01"), fmt_f64(pval[k][i])]); } }
    let o = keep.iter().map(|&i| vec![format!("rs{}", i + 1), text("o1"), text("o1"), fmt_f64(y[i]), text("0.01"), text("0.5")]).collect();
    (table(&["SNP", "id.exposure", "exposure", "beta.exposure", "se.exposure", "pval.exposure"], e), table(&["SNP", "id.outcome", "outcome", "beta.outcome", "se.outcome", "pval.outcome"], o))
}

/// A harmonised table of one pair for MR-PRESSO: every variant with the exposure effect 1.
fn presso(by: &[f64]) -> String {
    table(&["SNP", "beta.exposure", "se.exposure", "beta.outcome", "se.outcome", "id.exposure", "id.outcome", "exposure", "outcome", "mr_keep"],
        by.iter().enumerate().map(|(i, y)| vec![format!("rs{}", i + 1), text("1"), text("0.001"), fmt_f64(*y), text("0.01"), text("e1"), text("o1"), text("e1"), text("o1"), text("TRUE")]).collect())
}

/// The inputs, by the name of their file, and the cases.
pub fn cases() -> (Vec<(String, Vec<u8>)>, Vec<Case>) {
    let mut files: Vec<(String, Vec<u8>)> = Vec::new();
    let mut cases: Vec<Case> = Vec::new();
    let mut file = |name: &str, content: String| files.push((name.to_string(), content.into_bytes()));

    // ---- the Steiger test (tsmr: steiger_outcome_r, steiger_p_zero, steiger_alignment) ----
    let (p_exp, p_out, n_out) = ([1e-12, 3e-9, 2e-10, 5e-8], [0.03, 1e-4, 0.2, 0.01], [50000.0; 4]);
    let steiger_columns = vec!["snp_r2.exposure", "snp_r2.outcome", "correct_causal_direction", "steiger_pval"];
    let steiger_columns = steiger_columns;
    let mut steiger_case = |change: &'static str, a: String, b: String| {
        file(&format!("fix.{change}.tsv"), a);
        file(&format!("fix.{change}.right.tsv"), b);
        cases.push(Case { change, tag: change, run: format!("mr --mr false --directionality --dat @/fix.{change}.tsv"), exact: Some(format!("mr --exact --mr false --directionality --dat @/fix.{change}.tsv")),
            right: Right::Exact(format!("mr --exact --mr false --directionality --dat @/fix.{change}.right.tsv")), table: "directionality.tsv", rows: None, columns: steiger_columns.clone() });
    };
    // a p-value of 0 at the exposure in the second variant: right is the table without it
    let zero_exp = { let mut p = p_exp; p[1] = 0.0; p };
    steiger_case("steiger-outcome-r", steiger(zero_exp, p_out, n_out, None, None), steiger(zero_exp, p_out, n_out, None, Some(1)));
    // a p-value of 0 at the outcome in the third variant: the original stops
    let zero_out = { let mut p = p_out; p[2] = 0.0; p };
    steiger_case("steiger-p-zero", steiger(p_exp, zero_out, n_out, None, None), steiger(p_exp, zero_out, n_out, None, Some(2)));
    // two variants without r.exposure, one of them without a p-value
    let (r_exp, r_out, no_p) = ([0.05, NA, NA, 0.03], [0.01, 0.02, 0.005, 0.012], { let mut p = p_exp; p[2] = NA; p });
    steiger_case("steiger-alignment", steiger(no_p, p_out, n_out, Some((r_exp, r_out)), None), steiger(no_p, p_out, n_out, Some((r_exp, r_out)), Some(2)));

    // The second variant is set aside by harmonisation (mr_keep FALSE). The original sums
    // over it all the same. Right: the original on the table without that row. (No effects
    // in the table, so every r comes from its p-value in both runs.)
    let keep = |t: String, flags: &[&str]| -> String { t.lines().enumerate().map(|(i, l)| format!("{l}\t{}\n", if i == 0 { "mr_keep" } else { flags[i - 1] })).collect() };
    file("fix.steiger-kept-variants.tsv", keep(steiger(p_exp, p_out, n_out, None, None), &["TRUE", "FALSE", "TRUE", "TRUE"]));
    file("fix.steiger-kept-variants.right.tsv", keep(steiger(p_exp, p_out, n_out, None, Some(1)), &["TRUE"; 3]));
    cases.push(Case { change: "steiger-kept-variants", tag: "steiger-kept-variants", run: text("mr --mr false --directionality --dat @/fix.steiger-kept-variants.tsv"), exact: Some(text("mr --exact --mr false --directionality --dat @/fix.steiger-kept-variants.tsv")),
        right: Right::Exact(text("mr --exact --mr false --directionality --dat @/fix.steiger-kept-variants.right.tsv")), table: "directionality.tsv", rows: None, columns: steiger_columns.clone() });

    // Every variant has its effect and standard error, at the exposure and at the outcome (the
    // p-value of the second variant at the exposure is 0, so the original gives it no r).
    // With the change every r comes from them. Right: the original on the table in which
    // every r is given, computed here by the formula of get_r_from_bsen:
    // F = (b / se)^2, r = sqrt(F / (n - 2 + F)).
    let (b_exp, se_exp): ([f64; 4], [f64; 4]) = ([0.07, 0.2, 0.06, 0.05], [0.01, 0.004, 0.01, 0.01]);
    let r_of = |b: f64, se: f64, n: f64| -> f64 { let f: f64 = (b / se) * (b / se); (f / (n - 2.0 + f)).sqrt() };
    let r_exp = [0, 1, 2, 3].map(|i| r_of(b_exp[i], se_exp[i], 30000.0));
    let r_out = [r_of(0.01, 0.005, 50000.0); 4];
    file("fix.steiger-r-from-beta.tsv", steiger_with(zero_exp, p_out, n_out, None, None, Some((b_exp, se_exp))));
    file("fix.steiger-r-from-beta.right.tsv", steiger_with(zero_exp, p_out, n_out, Some((r_exp, r_out)), None, Some((b_exp, se_exp))));
    cases.push(Case { change: "steiger-r-from-beta", tag: "steiger-r-from-beta", run: text("mr --mr false --directionality --dat @/fix.steiger-r-from-beta.tsv"), exact: Some(text("mr --exact --mr false --directionality --dat @/fix.steiger-r-from-beta.tsv")),
        right: Right::Exact(text("mr --exact --mr false --directionality --dat @/fix.steiger-r-from-beta.right.tsv")), table: "directionality.tsv", rows: None, columns: steiger_columns.clone() });

    // ---- harmonise_data (tsmr: harmonise_column_names, harmonise_text_alleles) ----
    // four variants: alleles that do not fit, a palindrome near one half, a clear palindrome;
    // with a column named `remove` the original keeps all four
    let h = |extra| harmonise(4, &["A", "A", "A", "C"], &["G", "G", "T", "G"], &[0.3, 0.2, 0.48, 0.1], &[0.1, 0.2, -0.1, 0.3], &["A", "A", "A", "C"], &["G", "C", "T", "G"], &[0.31, 0.2, 0.52, 0.12], extra);
    let ((e, o), (e_right, _)) = (h(Some("remove")), h(None));
    file("fix.harmonise-column-names.exposure.tsv", e);
    file("fix.harmonise-column-names.right.exposure.tsv", e_right);
    file("fix.harmonise-column-names.outcome.tsv", o);
    cases.push(Case { change: "harmonise-column-names", tag: "harmonise-column-names", run: text("harmonise --exposure @/fix.harmonise-column-names.exposure.tsv --outcome @/fix.harmonise-column-names.outcome.tsv"),
        exact: Some(text("harmonise --exact --exposure @/fix.harmonise-column-names.exposure.tsv --outcome @/fix.harmonise-column-names.outcome.tsv")),
        right: Right::Exact(text("harmonise --exact --exposure @/fix.harmonise-column-names.right.exposure.tsv --outcome @/fix.harmonise-column-names.outcome.tsv")),
        table: "harmonised.tsv", rows: None, columns: vec!["SNP", "mr_keep"] });
    // every effect allele of the exposure is T, and the file has the word TRUE (what R writes
    // for a column it read as logical); right is the file with the letter T
    let t = |word: &str| harmonise(3, &[word; 3], &["C", "G", "C"], &[0.3, 0.2, 0.4], &[0.1, 0.2, -0.1], &["T", "G", "A"], &["C", "T", "G"], &[0.31, 0.8, 0.4], None);
    let ((e, o), (e_right, _)) = (t("TRUE"), t("T"));
    file("fix.harmonise-text-alleles.exposure.tsv", e);
    file("fix.harmonise-text-alleles.right.exposure.tsv", e_right);
    file("fix.harmonise-text-alleles.outcome.tsv", o);
    cases.push(Case { change: "harmonise-text-alleles", tag: "harmonise-text-alleles", run: text("harmonise --exposure @/fix.harmonise-text-alleles.exposure.tsv --outcome @/fix.harmonise-text-alleles.outcome.tsv"),
        exact: Some(text("harmonise --exact --exposure @/fix.harmonise-text-alleles.exposure.tsv --outcome @/fix.harmonise-text-alleles.outcome.tsv")),
        right: Right::Exact(text("harmonise --exact --exposure @/fix.harmonise-text-alleles.right.exposure.tsv --outcome @/fix.harmonise-text-alleles.outcome.tsv")),
        table: "harmonised.tsv", rows: None, columns: vec!["SNP", "effect_allele.exposure", "effect_allele.outcome", "beta.outcome", "eaf.outcome", "mr_keep"] });

    // ---- the multivariable functions (mv: tests/fixes.rs) ----
    let mut mv_case = |change: &'static str, function: &str, tables: (String, String), right: (String, String), rows: Option<(&'static str, Vec<&'static str>)>| {
        for (name, content) in [("exposures", tables.0), ("outcome", tables.1), ("right.exposures", right.0), ("right.outcome", right.1)] { file(&format!("fix.{change}.{name}.tsv"), content); }
        let call = |mode: &str, which: &str| format!("mv{mode} --function {function} --exposures @/fix.{change}.{which}exposures.tsv --outcome @/fix.{change}.{which}outcome.tsv");
        cases.push(Case { change, tag: change, run: call("", ""), exact: Some(call(" --exact", "")), right: Right::Exact(call(" --exact", "right.")), table: "mv.tsv", rows, columns: vec!["id.exposure", "b", "se", "pval"] });
    };
    // three exposures; A has no effect at the instruments of B, so the regression on them
    // cannot estimate A and the original reports C's estimate for B. Right: B without A.
    let (a, b, c) = (vec![0.20, -0.10, 0.30, 0.15, 0.0, 0.0, 0.0, 0.0, 0.02, -0.01, 0.03, 0.01], vec![0.01, 0.03, -0.02, 0.02, 0.25, -0.20, 0.10, 0.30, -0.02, 0.01, 0.02, 0.03], vec![0.02, -0.01, 0.01, 0.03, 0.03, 0.01, -0.02, 0.02, 0.20, 0.30, -0.10, 0.25]);
    let y: Vec<f64> = (0..12).map(|r| 0.5 * a[r] - 0.3 * b[r] + 0.2 * c[r]).collect();
    let p = |from: usize| (0..12).map(|r| if r >= from && r < from + 4 { 1e-10 } else { 0.5 }).collect::<Vec<f64>>();
    let (beta, pval, all) = (vec![a, b, c], vec![p(0), p(4), p(8)], (0..12).collect::<Vec<_>>());
    mv_case("mv-aliased", "mv_ivw", mv(&["A", "B", "C"], &beta, &pval, &y, &all, &[0, 1, 2]), mv(&["A", "B", "C"], &beta, &pval, &y, &all, &[1, 2]), Some(("id.exposure", vec!["B"])));
    // two exposures; the outcome is missing at variants 2, 4 and 6. Right: the three others.
    let (beta, pval) = (vec![vec![0.20, 0.11, -0.10, 0.07, 0.30, -0.25], vec![0.01, 0.25, 0.13, -0.20, -0.12, 0.10]], vec![vec![1e-10; 6], vec![1e-10; 6]]);
    let y = [0.11, NA, -0.07, NA, 0.12, NA];
    mv_case("mv-residual-alignment", "mv_residual", mv(&["A", "B"], &beta, &pval, &y, &[0, 1, 2, 3, 4, 5], &[0, 1]), mv(&["A", "B"], &beta, &pval, &y, &[0, 2, 4], &[0, 1]), None);
    // B has no effect at variant 2: the original stops. Right: the five other variants.
    let (mut beta, y) = (beta, [0.11, 0.02, -0.07, 0.05, 0.12, -0.09]);
    beta[1][1] = NA;
    mv_case("mv-plot-missing-effect", "mv_multiple", mv(&["A", "B"], &beta, &pval, &y, &[0, 1, 2, 3, 4, 5], &[0, 1]), mv(&["A", "B"], &beta, &pval, &y, &[0, 2, 3, 4, 5], &[0, 1]), None);

    // ---- MR-PRESSO (presso: tests/fixes.rs) ----
    let s = pair_seed(1, "e1", "o1");
    let main = vec!["MR Analysis", "Causal Estimate", "Sd", "T-stat", "P-value"];
    // ten variants, the first two far from the others. Without the distortion test the
    // original gives NA for the outlier-corrected estimate; right is the run with it.
    file("fix.presso-corrected-estimate.tsv", presso(&[0.5, -0.4, 0.06, 0.055, 0.07, 0.06, 0.07, 0.05, 0.06, 0.065]));
    let call = |more: &str| format!("presso {more} --OUTLIERtest --NbDistribution 400 --dat @/fix.presso-corrected-estimate.tsv");
    cases.push(Case { change: "presso-corrected-estimate", tag: "presso-corrected-estimate", run: call("--seed 1"), exact: Some(call(&format!("--exact --seed {s}"))), right: Right::Exact(call(&format!("--exact --seed {s} --DISTORTIONtest"))),
        table: "presso.tsv", rows: Some(("MR Analysis", vec!["Outlier-corrected"])), columns: main.clone() });
    // six variants, five of them outliers: the one that is left is drawn. The result is the
    // original's (the random stream is left in another state), and the run says so.
    file("fix.presso-sample-one.tsv", presso(&[1.0, -1.0, 0.5, 0.06, -0.5, 0.3]));
    let call = |more: &str| format!("presso {more} --OUTLIERtest --DISTORTIONtest --NbDistribution 50 --dat @/fix.presso-sample-one.tsv");
    cases.push(Case { change: "presso-sample-one", tag: "presso-sample-one", run: call("--seed 1"), exact: None, right: Right::Exact(call(&format!("--exact --seed {s}"))), table: "presso.tsv", rows: None, columns: main });

    // ---- clumping (plink: tests/fixes.rs, the panel whose variants have odd names) ----
    files.push(("fix.odd.bed".into(), include_bytes!("../../plink/tests/fixtures/odd_panel/panel.bed").to_vec()));
    files.push(("fix.odd.bim".into(), include_bytes!("../../plink/tests/fixtures/odd_panel/panel.bim").to_vec()));
    files.push(("fix.odd.fam".into(), include_bytes!("../../plink/tests/fixtures/odd_panel/panel.fam").to_vec()));
    // The variants T and F of one id, rsA and a_b of another. With r2 0.99 each is its own
    // index variant (PLINK's file names all four), so every row is to be kept. The original
    // reads PLINK's names T and F back as TRUE and FALSE and loses both rows.
    files.push(("fix.clump-names.tsv".into(), b"rsid\tpval\tid\nT\t1e-8\tc\nF\t2e-8\tc\nrsA\t3e-8\tb\n1:1000\t4e-8\tb\n".to_vec()));
    let call = |mode: &str| format!("clump{mode} --bfile @/fix.odd --in @/fix.clump-names.tsv --clump-r2 0.99 --clump-p 1");
    cases.push(Case { change: "clump-names", tag: "clump-names", run: call(""), exact: Some(call(" --exact")), right: Right::Cells(vec![vec!["T"], vec!["F"], vec!["rsA"], vec!["1:1000"]]), table: "clumped.tsv", rows: None, columns: vec!["rsid"] });

    // ---- clumping on the panel of the bundled key (plink: tests/fixes.rs, tests/tiny.rs) ----
    files.push(("fix.big.bed".into(), include_bytes!("../../../tests/golden/clump_panel/panel.bed").to_vec()));
    files.push(("fix.big.bim".into(), include_bytes!("../../../tests/golden/clump_panel/panel.bim").to_vec()));
    files.push(("fix.big.fam".into(), include_bytes!("../../../tests/golden/clump_panel/panel.fam").to_vec()));
    let names: Vec<&str> = include_str!("../../../tests/golden/clump_panel/panel.bim").lines().filter_map(|l| l.split_whitespace().nth(1)).collect();
    // An id with one row whose variant no panel has, one with a row of the panel, one with two
    // rows. The original keeps a single row without asking PLINK. Right: the original itself
    // when each id with one row has a second row that PLINK cannot use (a variant of no
    // panel), so that the id goes through PLINK as an id with several rows does.
    let single = |second: bool| {
        let mut t = String::from("rsid\tpval\tid\n");
        for (id, variant, p) in [("in_panel", names[10], "1e-6"), ("not_in_panel", "rs_nowhere", "1e-9"), ("two_rows", names[650], "1e-7"), ("two_rows", names[800], "1e-8")] {
            t.push_str(&format!("{variant}\t{p}\t{id}\n"));
            if second && id != "two_rows" { t.push_str(&format!("rs_of_no_panel\t1e-3\t{id}\n")); }
        }
        t.into_bytes()
    };
    files.push(("fix.clump-single-variant.tsv".into(), single(false)));
    files.push(("fix.clump-single-variant.right.tsv".into(), single(true)));
    let call = |mode: &str, which: &str| format!("clump{mode} --bfile @/fix.big --in @/fix.clump-single-variant.{which}tsv --clump-kb 250 --clump-r2 0.1 --clump-p 0.01");
    cases.push(Case { change: "clump-single-variant", tag: "clump-single-variant", run: call("", ""), exact: Some(call(" --exact", "")), right: Right::Exact(call(" --exact", "right.")), table: "clumped.tsv", rows: None, columns: vec!["rsid"] });
    // Three neighbours of one clump (r2 0.001: one of them is kept). Their p-values are below
    // the smallest double and all read as 0, so the original keeps the first in the panel.
    // Right: the original on the table whose p-values are doubles in the order as written.
    let tiny = |p: [&str; 3], effects: Option<[&str; 3]>| {
        let mut t = String::from(if effects.is_some() { "rsid\tpval\tid\tb\tstderr\n" } else { "rsid\tpval\tid\n" });
        for i in 0..3 { t.push_str(&format!("{}\t{}\tx{}\n", names[100 + i], p[i], effects.map(|e| format!("\t{}\t0.01", e[i])).unwrap_or_default())); }
        t.into_bytes()
    };
    files.push(("fix.clump-tiny-p.tsv".into(), tiny(["3E-400", "1E-500", "2.2E-328"], None)));
    files.push(("fix.clump-tiny-p.right.tsv".into(), tiny(["2e-300", "1e-300", "3e-300"], None)));
    let call = |mode: &str, which: &str| format!("clump{mode} --bfile @/fix.big --in @/fix.clump-tiny-p.{which}tsv --clump-p 1");
    cases.push(Case { change: "clump-tiny-p", tag: "clump-tiny-p", run: call("", ""), exact: Some(call(" --exact", "")), right: Right::Exact(call(" --exact", "right.")), table: "clumped.tsv", rows: None, columns: vec!["rsid"] });
    // The same three written as 0, as a table that went through R has them, with effects
    // over standard errors of 10, 30 and 20 in columns of other names than beta and se.
    files.push(("fix.clump-tiny-p-effects.tsv".into(), tiny(["0", "0", "0"], Some(["0.10", "-0.30", "0.20"]))));
    let call = |mode: &str| format!("clump{mode} --bfile @/fix.big --in @/fix.clump-tiny-p-effects.tsv --clump-p 1 --beta-col b --se-col stderr");
    cases.push(Case { change: "clump-tiny-p", tag: "clump-tiny-p-effects", run: call(""), exact: Some(call(" --exact")), right: Right::Exact(text("clump --exact --bfile @/fix.big --in @/fix.clump-tiny-p.right.tsv --clump-p 1")), table: "clumped.tsv", rows: None, columns: vec!["rsid"] });
    (files, cases)
}

/// The cells of a case in the table a run wrote; None when there is no table.
pub fn cells(case: &Case, out: &str) -> Option<Vec<Vec<String>>> {
    let path = format!("{out}.{}", case.table);
    if !std::path::Path::new(&path).exists() { return None; }
    let t = Raw::read(&path).ok()?;
    let keep: Vec<usize> = match &case.rows {
        Some((col, values)) => { let c = t.col(col)?; (0..t.nrow()).filter(|&r| values.contains(&c[r].text.as_str())).collect() }
        None => (0..t.nrow()).collect(),
    };
    let cols: Vec<&Vec<crate::tables::Cell>> = case.columns.iter().map(|n| t.col(n)).collect::<Option<_>>()?;
    Some(keep.iter().map(|&r| cols.iter().map(|c| c[r].text.clone()).collect()).collect())
}

/// Whether the log of a run has a line of the change `name` (`mr_fast: <name>: ...`, or the
/// count of the units that have one).
pub fn said(out: &str, name: &str) -> bool {
    std::fs::read_to_string(format!("{out}.log")).map(|log| log.lines().any(|l| l.starts_with(&format!("mr_fast: {name}: ")) || l.contains(&format!(": changed in 1 of 1 pairs: {name}: ")) || l.contains(&format!(" ids: {name}: ")))).unwrap_or(false)
}

/// Writes the inputs into `dir` and runs every case. Returns what fails, one line per case.
pub fn run_in(dir: &str) -> Result<(usize, Vec<String>), String> {
    let (files, cases) = cases();
    for (name, bytes) in &files { std::fs::write(format!("{dir}/{name}"), bytes).map_err(|e| format!("{dir}/{name}: {e}"))?; }
    let go = |args: &str, out: &str| { let mut a: Vec<String> = args.split(' ').filter(|x| !x.is_empty()).map(|x| x.replace('@', dir)).collect(); a.extend(["--out".to_string(), out.to_string()]); crate::run(&a, true).0 };
    let mut failures = Vec::new();
    for case in &cases {
        let out = |what: &str| format!("{dir}/fix.{}.{what}", case.tag);
        go(&case.run, &out("default"));
        let got = cells(case, &out("default"));
        let right: Option<Vec<Vec<String>>> = match &case.right {
            Right::Exact(args) => { go(args, &out("right_run")); cells(case, &out("right_run")) }
            Right::Cells(c) => Some(c.iter().map(|r| r.iter().map(|x| x.to_string()).collect()).collect()),
        };
        let fail = |what: &str, failures: &mut Vec<String>| failures.push(format!("{}: {what}", case.tag));
        if right.as_ref().map(|r| r.is_empty()).unwrap_or(true) { fail("no right value to compare with", &mut failures); continue; }
        if got != right { fail("the default mode does not give the corrected value", &mut failures); }
        if !said(&out("default"), case.change) { fail("the run does not say that the change altered it", &mut failures); }
        if let Some(args) = &case.exact {
            go(args, &out("exact"));
            if cells(case, &out("exact")) == right { fail("the exact mode gives the corrected value: the case does not show the error", &mut failures); }
            if said(&out("exact"), case.change) { fail("the exact mode says that the change altered it", &mut failures); }
        }
    }
    Ok((cases.len(), failures))
}

#[cfg(test)]
mod tests {
    /// Every change that corrects an original has a case, and every case a name of its own (the two changes of the layout are
    /// checked by `selftest::default_mode`).
    #[test]
    fn a_case_for_every_correction() {
        let (_, cases) = super::cases();
        for f in mr_fixes::ALL {
            if f.name == "seed-per-pair" || f.name == "pair-isolation" { continue; }
            assert!(cases.iter().any(|c| c.change == f.name), "{}", f.name);
        }
        for c in &cases { assert_eq!(cases.iter().filter(|d| d.tag == c.tag).count(), 1, "{}", c.tag); }
    }
}
