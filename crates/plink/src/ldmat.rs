// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `plink --bfile B --extract F --r square --keep-allele-order --out O` of PLINK v1.90b7.2:
//! the matrix of correlations between the allele counts of the variants named in F. Follows
//! plink_filter.c (`extract_exclude_flag_norange`, `extract_exclude_process_token`) and
//! plink_ld.c (`ld_report`, `ld_report_matrix`, `ld_block_thread`, `ld_process_load2`,
//! `ld_dot_prod_batch`, `ld_matrix_emitn`).
//!
//! This is not the r of `--clump`: no haplotype frequencies are estimated. A genotype is -1,
//! 0 or 1 (two, one or no copy of the first allele of the `.bim` file), and r is the Pearson
//! correlation over the founders called at both variants, from five sums that PLINK
//! accumulates as integers. A variant without variation among them gives 0/0, written `nan`.
use crate::clump::{founders_line, load_log, not_ported, pass_line};
use crate::numfmt::dtoa_g;
use crate::panel::{Geno, Panel, Stop};
use crate::wrap::{wordwrap, wordwrap_open};

/// What a run of `plink --r square` leaves behind.
#[derive(Clone, Debug, PartialEq)]
pub struct LdResult {
    /// PLINK's exit status (-1: a case this port refuses, the log says which).
    pub status: i32,
    /// The lines of the log this port produces (see `ClumpResult::log`).
    pub log: Vec<String>,
    /// The bytes of the `.ld` file, when PLINK writes one: one line per variant, the cells
    /// with six significant digits, separated by tabs.
    pub ld: Option<Vec<u8>>,
    /// The variants kept by `--extract`, in the order of the panel (the order of the matrix).
    pub kept: Vec<usize>,
}

/// `--extract F`: the variants whose name is one of the tokens of the file (anything up to
/// the space separates tokens). Returns them in the order of the panel, and how many tokens
/// named a variant that an earlier token had named already.
pub fn extract(panel: &Panel, file: &[u8]) -> (Vec<usize>, usize) {
    let mut seen = vec![false; panel.len()];
    let mut duplicate_ct = 0usize;
    for tok in file.split(|&c| c <= b' ').filter(|t| !t.is_empty()) {
        let Some(first) = panel.find(tok) else { continue };
        if seen[first] { duplicate_ct += 1; continue; }
        seen[first] = true;
        for &other in panel.same_name(first) { seen[other as usize] = true; }
    }
    ((0..panel.len()).filter(|&i| seen[i]).collect(), duplicate_ct)
}

fn count(a: &[u64], b: &[u64]) -> i32 { a.iter().zip(b).map(|(x, y)| (x & y).count_ones() as i32).sum() }

/// One variant ready for the products: the samples with a call, and those with a genotype
/// of -1 or 1.
struct Var {
    g: Geno,
    called: Vec<u64>,
    hom: Vec<u64>,
}

/// One cell: the row variant is PLINK's "fixed" one (y), the column variant the "variable"
/// one (x). The five integers are what `ld_dot_prod` leaves in `dp_result`.
fn r_cell(y: &Var, x: &Var) -> f64 {
    let non_missing_ct = count(&y.called, &x.called);
    let dp0 = count(&y.g.hom1, &x.g.hom1) + count(&y.g.hom2, &x.g.hom2) - count(&y.g.hom1, &x.g.hom2) - count(&y.g.hom2, &x.g.hom1);
    let dp1 = count(&x.g.hom2, &y.called) - count(&x.g.hom1, &y.called);     // the sum of x
    let dp2 = count(&y.g.hom2, &x.called) - count(&y.g.hom1, &x.called);     // the sum of y
    let dp3 = -count(&x.hom, &y.called);                                     // minus the sum of x squared
    let dp4 = -count(&y.hom, &x.called);
    let non_missing_ctd = non_missing_ct as f64;
    let mut dxx = dp1 as f64;
    let dyy = dp2 as f64;
    let cov12 = dp0 as f64 * non_missing_ctd - dxx * dyy;
    dxx = (dp3 as f64 * non_missing_ctd + dxx * dxx) * (dp4 as f64 * non_missing_ctd + dyy * dyy);
    cov12 / dxx.sqrt()
}

/// The start of every run with `--extract`: the lines of the log, and the variants kept.
pub(crate) fn extract_step(panel: Result<&Panel, &Stop>, extract_file: &[u8]) -> Result<(Vec<String>, Vec<usize>), LdResult> {
    let fail = |log: Vec<String>, stop: Stop| { let mut log = log; log.extend(stop.log); LdResult { status: stop.status, log, ld: None, kept: Vec::new() } };
    let panel = match panel { Ok(p) => p, Err(stop) => return Err(fail(Vec::new(), stop.clone())) };
    if let Some(what) = panel.not_ported() { return Err(fail(Vec::new(), not_ported(what))); }
    let mut log = load_log(panel);
    let (kept, duplicate_ct) = extract(panel, extract_file);
    if kept.is_empty() { return Err(fail(log, Stop::new(12, "Error: No variants remaining after --extract.\n"))); }
    log.push(format!("--extract: {} variant{} remaining.", kept.len(), if kept.len() == 1 { "" } else { "s" }));
    if duplicate_ct != 0 { log.push(format!("Warning: At least {duplicate_ct} duplicate ID{} in --extract file.", if duplicate_ct == 1 { "" } else { "s" })); }
    if let Some(stop) = panel.bed_stop() { return Err(fail(log, stop.clone())); }
    log.extend(founders_line(panel));
    log.extend(pass_line(kept.len(), panel));
    Ok((log, kept))
}

/// The whole run. `extract_file` holds the bytes of the file given to `--extract`, and
/// `out_name` is the value of `--out` (it appears in the log).
pub fn plink_r_square(panel: Result<&Panel, &Stop>, extract_file: &[u8], out_name: &str) -> LdResult {
    let (mut log, kept) = match extract_step(panel, extract_file) { Ok(x) => x, Err(r) => return r };
    let panel = panel.ok().unwrap();
    if panel.founder_ct() < 2 {
        log.push("Warning: Skipping --r since there are less than two founders.".into());
        log.push("(--make-founders may come in handy here.)".into());
        return LdResult { status: 0, log, ld: None, kept };
    }
    if kept.len() > 400000 {
        log.extend(wordwrap("Error: Gigantic (over 400k loci) --r/--r2 unfiltered, non-distributed\ncomputation.  Rerun with the 'yes-really' modifier if you are SURE you have\nenough hard drive space and want to do this.\n"));
        return LdResult { status: 5, log, ld: None, kept };
    }
    let mut vars: Vec<Var> = Vec::with_capacity(kept.len());
    for &i in &kept {
        let g = match panel.geno(i) { Ok(g) => g, Err(_) => return LdResult { status: 7, log, ld: None, kept } };
        let called = (0..g.het.len()).map(|w| g.hom1[w] | g.het[w] | g.hom2[w]).collect();
        let hom = (0..g.het.len()).map(|w| g.hom1[w] | g.hom2[w]).collect();
        vars.push(Var { g, called, hom });
    }
    let mut out: Vec<u8> = Vec::new();
    for y in &vars {
        for x in &vars {
            dtoa_g(r_cell(y, x), &mut out);
            out.push(b'\t');
        }
        out.pop();
        out.push(b'\n');
    }
    // "--r square to O.ld ... " is logged first, and "done." completes the line
    log.extend(format!("{}done.", wordwrap_open(&format!("--r square to {out_name}.ld ... "), 16)).split('\n').map(|s| s.to_string()));
    LdResult { status: 0, log, ld: Some(out), kept }
}

/// The LD matrix as `ieugwasr::ld_matrix_local` asks PLINK for it: `ids` are written one per
/// line into the file for `--extract`. The names of the files in the log are `{in}`.
pub fn ld_matrix(panel: &Panel, ids: &[&str]) -> LdResult {
    let mut file = Vec::new();
    for id in ids { file.extend_from_slice(id.as_bytes()); file.push(b'\n'); }
    plink_r_square(Ok(panel), &file, "{in}")
}
