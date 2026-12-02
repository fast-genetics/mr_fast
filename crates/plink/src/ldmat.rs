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
//!
//! `plink_r_square` is the plain path. `plink_r_square_with` (the second half of this file)
//! writes the same file sooner: the five sums of a pair come from fewer counts (two sets
//! that share no sample are counted as one, and a variant without a missing call brings its
//! own totals), a cell and its mirror image, which PLINK computes from the same five sums
//! with the two variants exchanged and which are the same number, are computed and written
//! once, and the rows are worked on side by side.
use crate::clump::{founders_line, load_log, not_ported, pass_line};
use crate::numfmt::dtoa_g;
use crate::panel::{Geno, Panel, Run, Stop};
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
    r_of_sums(non_missing_ct, dp0, dp1, dp2, dp3, dp4)
}

/// r from the number of samples called at both variants and the five sums, as
/// `ld_block_thread` computes it.
fn r_of_sums(non_missing_ct: i32, dp0: i32, dp1: i32, dp2: i32, dp3: i32, dp4: i32) -> f64 {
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

// ---- the fast path: the same file, sooner ----

/// The cells of the matrix on and above its diagonal as PLINK writes them, row by row.
pub struct Triangle {
    m: usize,
    /// Row y: the texts of the cells (y, y), ..., (y, m - 1) end to end, and where each starts.
    rows: Vec<(Vec<u8>, Vec<u32>)>,
}
impl Triangle {
    pub fn len(&self) -> usize { self.m }
    pub fn is_empty(&self) -> bool { self.m == 0 }
    /// The text of the cell in row `i` and column `j`.
    pub fn cell(&self, i: usize, j: usize) -> &[u8] {
        let (a, b) = if i <= j { (i, j) } else { (j, i) };
        let (text, at) = &self.rows[a];
        &text[at[b - a] as usize..at[b - a + 1] as usize]
    }
    /// The `.ld` file.
    fn file(&self, threads: usize) -> Vec<u8> {
        let m = self.m;
        let rows = crate::par::map(m, threads, &|y| {
            let mut out: Vec<u8> = Vec::with_capacity(self.rows[y].0.len() * m / (m - y) + m + 16);
            for x in 0..m {
                out.extend_from_slice(self.cell(y, x));
                out.push(if x + 1 == m { b'\n' } else { b'\t' });
            }
            out
        });
        let mut out: Vec<u8> = Vec::with_capacity(rows.iter().map(|r| r.len()).sum());
        for r in rows { out.extend_from_slice(&r); }
        out
    }
}

/// A variant on the fast path: where its three sets stand, and its own counts.
struct Counted {
    hom1: u32,
    hom2: u32,
    called: u32,
    /// Every founder has a call.
    complete: bool,
}

/// `r_cell` with fewer counts: the same six integers, then the same arithmetic. `y` and `x`
/// hold the three sets of the two variants (two copies of the first allele, one, none).
fn r_cell_fast(y: &[u64], cy: &Counted, x: &[u64], cx: &Counted, words: usize) -> f64 {
    let (y1, y2) = (&y[..words], &y[2 * words..3 * words]);
    let (x1, x2) = (&x[..words], &x[2 * words..3 * words]);
    // the samples with the same homozygous genotype at both, and with opposite ones: the two
    // sets of each count share no sample
    let (mut same, mut opposite) = (0u32, 0u32);
    for w in 0..words {
        same += ((y1[w] & x1[w]) | (y2[w] & x2[w])).count_ones();
        opposite += ((y1[w] & x2[w]) | (y2[w] & x1[w])).count_ones();
    }
    // the homozygous samples of one variant among those called at the other: all of them
    // when the other has no missing call
    let (mut x1cy, mut x2cy, mut y1cx, mut y2cx) = (cx.hom1, cx.hom2, cy.hom1, cy.hom2);
    let mut non_missing_ct = if cy.complete { cx.called } else { cy.called };
    if !cy.complete || !cx.complete {
        let (yh, xh) = (&y[words..2 * words], &x[words..2 * words]);
        if !cy.complete {
            x1cy = 0;
            x2cy = 0;
            for w in 0..words {
                let called = y1[w] | yh[w] | y2[w];
                x1cy += (x1[w] & called).count_ones();
                x2cy += (x2[w] & called).count_ones();
            }
        }
        if !cx.complete {
            y1cx = 0;
            y2cx = 0;
            for w in 0..words {
                let called = x1[w] | xh[w] | x2[w];
                y1cx += (y1[w] & called).count_ones();
                y2cx += (y2[w] & called).count_ones();
            }
        }
        if !cy.complete && !cx.complete {
            non_missing_ct = 0;
            for w in 0..words { non_missing_ct += ((y1[w] | yh[w] | y2[w]) & (x1[w] | xh[w] | x2[w])).count_ones(); }
        }
    }
    let dp0 = same as i32 - opposite as i32;
    let dp1 = x2cy as i32 - x1cy as i32;
    let dp2 = y2cx as i32 - y1cx as i32;
    let dp3 = -((x1cy + x2cy) as i32);
    let dp4 = -((y1cx + y2cx) as i32);
    r_of_sums(non_missing_ct as i32, dp0, dp1, dp2, dp3, dp4)
}

/// `plink_r_square`, on the fast path unless `run` is plain; then also the cells as texts,
/// when PLINK writes the file.
pub fn plink_r_square_with(panel: Result<&Panel, &Stop>, extract_file: &[u8], out_name: &str, run: Run) -> (LdResult, Option<Triangle>) {
    if run.plain { return (plink_r_square(panel, extract_file, out_name), None); }
    // the steps of plink_r_square
    let (mut log, kept) = match extract_step(panel, extract_file) { Ok(x) => x, Err(r) => return (r, None) };
    let panel = panel.ok().unwrap();
    if panel.founder_ct() < 2 {
        log.push("Warning: Skipping --r since there are less than two founders.".into());
        log.push("(--make-founders may come in handy here.)".into());
        return (LdResult { status: 0, log, ld: None, kept }, None);
    }
    if kept.len() > 400000 {
        log.extend(wordwrap("Error: Gigantic (over 400k loci) --r/--r2 unfiltered, non-distributed\ncomputation.  Rerun with the 'yes-really' modifier if you are SURE you have\nenough hard drive space and want to do this.\n"));
        return (LdResult { status: 5, log, ld: None, kept }, None);
    }
    let m = kept.len();
    let words = panel.words();
    let per = 3 * words;
    let markers: Vec<u32> = kept.iter().map(|&i| i as u32).collect();
    let mut geno = vec![0u64; m * per];
    // a file that cannot be read: the plain path says what follows from that
    if panel.load_genos(&markers, false, &mut geno, run.threads).is_err() { return (plink_r_square(Ok(panel), extract_file, out_name), None); }
    let set = |k: usize| &geno[k * per..(k + 1) * per];
    let founders = panel.founder_ct() as u32;
    let counted: Vec<Counted> = (0..m).map(|k| {
        let g = set(k);
        let count = |c: usize| g[c * words..(c + 1) * words].iter().map(|w| w.count_ones()).sum::<u32>();
        let (hom1, het, hom2) = (count(0), count(1), count(2));
        Counted { hom1, hom2, called: hom1 + het + hom2, complete: hom1 + het + hom2 == founders }
    }).collect();
    // rows in an order that gives every thread long and short ones; the results by row
    let rows = crate::par::map(m, run.threads, &|y| {
        let mut text: Vec<u8> = Vec::with_capacity(10 * (m - y));
        let mut at: Vec<u32> = Vec::with_capacity(m - y + 1);
        for x in y..m {
            at.push(text.len() as u32);
            dtoa_g(r_cell_fast(set(y), &counted[y], set(x), &counted[x], words), &mut text);
        }
        at.push(text.len() as u32);
        (text, at)
    });
    let triangle = Triangle { m, rows };
    let out = triangle.file(run.threads);
    log.extend(format!("{}done.", wordwrap_open(&format!("--r square to {out_name}.ld ... "), 16)).split('\n').map(|s| s.to_string()));
    (LdResult { status: 0, log, ld: Some(out), kept }, Some(triangle))
}
