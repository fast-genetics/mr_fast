// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `plink --bfile B --clump F --clump-p1 P --clump-r2 R --clump-kb K --out O` of PLINK
//! v1.90b7.2. Follows plink_ld.c (`clump_reports`) and plink.c (the reading of the three
//! parameters in `main`, and the order of the steps in `plink()`), for one input file with
//! the columns SNP and P, without the options --clump-verbose, --clump-best,
//! --clump-annotate, --clump-range, --clump-replicate and --clump-allow-overlap.
//!
//! The steps, in PLINK's order: every line of the file is matched to the panel by name and
//! kept as an entry of its variant when p is at most max(p1, p2 = 0.01, 0.05) (the others are
//! only counted if p is at least 0.05); the variants with an entry of p at most p1 are the
//! index candidates, taken by increasing p (ties: by position in the panel); each candidate
//! not yet in a clump becomes an index variant and takes every variant of its window that is
//! not in a clump and has r2 with it above the threshold. r2 is computed from the 3 x 3
//! table of the two variants over the founders called at both (`phase.rs`), with the alleles
//! of a variant exchanged where PLINK exchanges them (`panel::marker_reverse`).
//!
//! `plink_clump` and `clump_reports` are the plain path. `plink_clump_with` and
//! `clump_reports_fast` (the second half of this file) take the same steps and give the same
//! bytes sooner: no list is made for a line of the file, the genotypes are read together and
//! decoded 32 samples at a time (or taken from a `GenoCache` filled once for many runs), and
//! the chromosomes, whose clumps do not depend on each other, are worked on side by side and
//! their lines put back in PLINK's order.
use crate::numfmt::{dtoa_g_wxp3, right, scan_double, scan_doublex};
use crate::panel::{marker_reverse, tokens, Panel, Run, Stop};
use crate::phase::{clump_r2, SMALL_EPSILON};
use crate::rnum::{as_character, encode_real};
use crate::wrap::wordwrap;
use std::collections::HashMap;

/// What a run of `plink --clump` leaves behind.
#[derive(Clone, Debug, PartialEq)]
pub struct ClumpResult {
    /// PLINK's exit status.
    pub status: i32,
    /// The lines of PLINK's log that this port produces: those of the steps it follows
    /// (variants and samples loaded, founders, the count that passes the filters, every
    /// warning and error, the lines of --clump). Lines that depend on the machine, the clock
    /// or a pass over all genotypes of the panel are not produced.
    pub log: Vec<String>,
    /// The bytes of the `.clumped` file, when PLINK writes one.
    pub clumped: Option<Vec<u8>>,
    /// The index variants, in the order of the file (the SNP column).
    pub kept: Vec<String>,
}
impl ClumpResult {
    fn stop(mut log: Vec<String>, stop: Stop) -> ClumpResult {
        log.extend(stop.log);
        ClumpResult { status: stop.status, log, clumped: None, kept: Vec::new() }
    }
}

/// The parameters as PLINK holds them after reading the command line.
#[derive(Clone, Copy, Debug)]
pub struct ClumpParams {
    pub p1: f64,
    pub p2: f64,
    pub r2: f64,
    pub bp_radius: u32,
}

/// The reading of `--clump-kb`, `--clump-p1` and `--clump-r2` in `main()` (PLINK handles its
/// flags in alphabetical order, so that is the order of the errors). The texts are the
/// parameters as they stand on the command line.
// The tests are negated as in the C code, where a parameter that is not a number passes them.
#[allow(clippy::neg_cmp_op_on_partial_ord)]
pub fn parse_params(kb: &str, p1: &str, r2: &str) -> Result<ClumpParams, Stop> {
    for t in [kb, p1, r2] {
        // PLINK takes "-" followed by anything but a digit or a point for the next flag
        let b = t.as_bytes();
        if b.is_empty() || (b[0] == b'-' && b.len() > 1 && !(b[1].is_ascii_digit() || b[1] == b'.')) || b.iter().any(|&c| c <= 32) {
            return Err(Stop { status: -1, log: vec![format!("mr_fast: not ported: the PLINK command line with the parameter '{t}'")] });
        }
    }
    let invalid = |flag: &str, text: &str| Stop::new(5, &format!("Error: Invalid --clump-{flag} parameter '{text}'.\n"));
    let mut dxx = match scan_doublex(kb.as_bytes()) { Some(x) if !(x < 0.001) => x, _ => return Err(invalid("kb", kb)) };
    if dxx.is_nan() { return Err(Stop { status: -1, log: vec!["mr_fast: not ported: --clump-kb nan".into()] }); }
    dxx *= 1000.0;
    let bp_radius = if dxx > 2147483647.0 { 0x7ffffffe } else { (dxx * (1.0 + SMALL_EPSILON) - 1.0) as i32 as u32 };
    let p1v = match scan_doublex(p1.as_bytes()) { Some(x) if !(x <= 0.0) && !(x > 1.0) => x, _ => return Err(invalid("p1", p1)) };
    let r2v = match scan_doublex(r2.as_bytes()) { Some(x) if !(x >= 1.0) => x, _ => return Err(invalid("r2", r2)) };
    Ok(ClumpParams { p1: p1v, p2: 1e-2, r2: r2v, bp_radius })
}

/// `uint32arr_greater_than`: the number of elements of the nondecreasing `arr` below `uii`.
fn greater_than(arr: &[u32], uii: u32) -> usize {
    let mut min_idx: i32 = 0;
    let mut max_idx: i32 = arr.len() as i32 - 1;
    while min_idx < max_idx {
        let mid_idx = ((min_idx as u32 + max_idx as u32) / 2) as i32;
        if uii > arr[mid_idx as usize] { min_idx = mid_idx + 1; } else { max_idx = mid_idx - 1; }
    }
    if uii > arr[min_idx as usize] { (min_idx + 1) as usize } else { min_idx as usize }
}

fn update_clump_histo(pval: f64, histo: &mut [u64; 5]) {
    if pval < 0.001 {
        if pval < 0.0001 { histo[4] += 1; } else { histo[3] += 1; }
    } else if pval < 0.01 {
        histo[2] += 1;
    } else if pval < 0.05 {
        histo[1] += 1;
    } else {
        histo[0] += 1;
    }
}

/// A variant of the panel that the input file names.
struct Touched {
    marker: usize,
    /// The p-values of its lines that were kept, the last line first (PLINK's linked list).
    entries: Vec<f64>,
    /// The number of its lines with p of at least 0.05 that were not kept.
    nsig: u32,
    index: bool,
    clumped: bool,
}

fn and_count(a: &[u64], b: &[u64]) -> u32 { a.iter().zip(b).map(|(x, y)| (x & y).count_ones()).sum() }

/// The lines PLINK logs while it loads the fileset, and the checks it makes before a
/// computation: the common start of `--clump` and `--r`.
pub(crate) fn load_log(panel: &Panel) -> Vec<String> {
    let mut log = vec![panel.bim_line()];
    let (males, females, unknown) = panel.sex_counts();
    let ns = panel.n_samples();
    let people = if ns == 1 { "person" } else { "people" };
    let s = |k: usize| if k == 1 { "" } else { "s" };
    if unknown != 0 { log.push(format!("{ns} {people} ({males} male{}, {females} female{}, {unknown} ambiguous) loaded from .fam.", s(males), s(females))); }
    else { log.push(format!("{ns} {people} ({males} male{}, {females} female{}) loaded from .fam.", s(males), s(females))); }
    log
}
pub(crate) fn founders_line(panel: &Panel) -> Vec<String> {
    let f = panel.founder_ct();
    let nf = panel.n_samples() - f;
    let mut log = Vec::new();
    if panel.pheno_without_sex() {
        log.push("Warning: Ignoring phenotypes of missing-sex samples.  If you don't want those".to_string());
        log.push("phenotypes to be ignored, use the --allow-no-sex flag.".to_string());
    }
    log.extend(wordwrap(&format!("Before main variant filters, {f} founder{} and {nf} nonfounder{} present.\n", if f == 1 { "" } else { "s" }, if nf == 1 { "" } else { "s" })));
    log
}
pub(crate) fn pass_line(marker_ct: usize, panel: &Panel) -> Vec<String> {
    let ns = panel.n_samples();
    wordwrap(&format!("{marker_ct} variant{} and {ns} {} pass filters and QC.\n", if marker_ct == 1 { "" } else { "s" }, if ns == 1 { "person" } else { "people" }))
}
pub(crate) fn not_ported(what: &str) -> Stop { Stop { status: -1, log: vec![format!("mr_fast: not ported: {what}")] } }

/// The whole run: `plink --bfile <panel> --clump <in_name> --clump-p1 <p1> --clump-r2 <r2>
/// --clump-kb <kb> --out <out_name>`, where `input` holds the bytes of the file `in_name` and
/// the three parameters are given as their text on the command line. `panel` is the fileset,
/// or how PLINK stopped when it could not load it. A status of -1 marks a case this port
/// refuses (the log then holds one line starting with "mr_fast: not ported").
pub fn plink_clump(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str) -> ClumpResult {
    plink_clump_ordered(panel, input, in_name, out_name, kb, p1, r2, None)
}

/// [`plink_clump`] with the order of the change `clump-tiny-p` among the index candidates
/// (`ranks`, by the number of a variant in the panel: see `crate::tiny`). Only the order in
/// which the candidates are taken changes; without ranks it is PLINK's.
#[allow(clippy::too_many_arguments)]
pub(crate) fn plink_clump_ordered(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str, ranks: Option<&HashMap<usize, u32>>) -> ClumpResult {
    let params = match parse_params(kb, p1, r2) { Ok(p) => p, Err(stop) => return ClumpResult::stop(Vec::new(), stop) };
    let panel = match panel { Ok(p) => p, Err(stop) => return ClumpResult::stop(Vec::new(), stop.clone()) };
    let mut log = load_log(panel);
    if let Some(stop) = panel.bed_stop() { return ClumpResult::stop(log, stop.clone()); }
    if let Some(what) = panel.not_ported() { return ClumpResult::stop(Vec::new(), not_ported(what)); }
    log.extend(founders_line(panel));
    log.extend(pass_line(panel.len(), panel));
    if panel.unsorted_bp() {
        return ClumpResult::stop(log, Stop::new(5, "Error: --clump requires a sorted .bim.  Retry this command after using\n--make-bed to sort your data.\n"));
    }
    clump_reports_ordered(panel, input, in_name, out_name, &params, log, ranks)
}

/// `clump_reports()`.
pub fn clump_reports(panel: &Panel, input: &[u8], in_name: &str, out_name: &str, params: &ClumpParams, log: Vec<String>) -> ClumpResult {
    clump_reports_ordered(panel, input, in_name, out_name, params, log, None)
}

fn clump_reports_ordered(panel: &Panel, input: &[u8], in_name: &str, out_name: &str, params: &ClumpParams, mut log: Vec<String>, ranks: Option<&HashMap<usize, u32>>) -> ClumpResult {
    let ClumpParams { p1: p1_thresh, p2: p2_thresh, r2: r2_thresh, bp_radius } = *params;
    if panel.founder_ct() == 0 {
        log.extend(wordwrap("Warning: Skipping --clump since there are no founders.  (--make-founders may\ncome in handy here.)\n"));
        return ClumpResult { status: 0, log, clumped: None, kept: Vec::new() };
    }
    let mut load_pthresh = 0.05;
    if p2_thresh > load_pthresh { load_pthresh = p2_thresh; }
    if p1_thresh >= load_pthresh { load_pthresh = p1_thresh * (1.0 + SMALL_EPSILON); }
    // 2. the table of names: they must be unique
    if let Some(d) = panel.first_duplicate() {
        return ClumpResult::stop(log, Stop::new(3, &format!("Error: Duplicate ID '{}'.\n", String::from_utf8_lossy(panel.id(d)))));
    }
    // 3. the file: the header line is the first line that is not blank
    let mut lines = input.split(|&c| c == b'\n');
    if input.last() == Some(&b'\n') || input.is_empty() { lines.next_back(); }
    let mut line_idx = 0usize;
    let header = loop {
        line_idx += 1;
        match lines.next() {
            None => return ClumpResult::stop(log, Stop::new(3, &format!("Error: Empty {in_name}.\n"))),
            Some(line) => { let t = tokens(line); if !t.is_empty() { break t; } }
        }
    };
    let (mut snp_col, mut p_col) = (None, None);
    for (k, t) in header.iter().enumerate() {
        let slot = if *t == b"SNP" { &mut snp_col } else if *t == b"P" { &mut p_col } else { continue };
        if slot.is_some() {
            return ClumpResult::stop(log, Stop::new(3, &format!("Error: Duplicate column header '{}' in {in_name}.\n", String::from_utf8_lossy(t))));
        }
        *slot = Some(k);
    }
    let Some(snp_col) = snp_col else { return ClumpResult::stop(log, Stop::new(3, &format!("Error: No variant ID field found in {in_name}.\n"))) };
    let Some(p_col) = p_col else { return ClumpResult::stop(log, Stop::new(3, &format!("Error: No p-value field found in {in_name}.\n"))) };

    let mut touched: Vec<Touched> = Vec::new();
    let mut where_is: HashMap<usize, usize> = HashMap::new();
    // the top variants that the panel does not have: PLINK puts each at the head of a list
    let mut not_found: Vec<(Vec<u8>, f64)> = Vec::new();
    for line in lines {
        line_idx += 1;
        let t = tokens(line);
        if t.is_empty() { continue; }
        // a line without one of the two fields is skipped, as PLINK 1.07 skipped it
        if t.len() <= snp_col.max(p_col) { continue; }
        let Some(pval) = scan_double(t[p_col]) else { continue };
        if pval < 0.0 {
            return ClumpResult::stop(log, Stop::new(3, &format!("Error: Negative p-value on line {line_idx} of {in_name}.\n")));
        }
        let Some(marker) = panel.find(t[snp_col]) else {
            if pval <= p1_thresh { not_found.push((t[snp_col].to_vec(), pval)); }
            continue;
        };
        if pval > load_pthresh && pval >= 0.05 && pval > 1.0 {
            return ClumpResult::stop(log, Stop::new(3, &format!("Error: p-value > 1 on line {line_idx} of {in_name}.\n")));
        }
        let k = *where_is.entry(marker).or_insert_with(|| {
            touched.push(Touched { marker, entries: Vec::new(), nsig: 0, index: false, clumped: false });
            touched.len() - 1
        });
        if pval > load_pthresh {
            if pval >= 0.05 { touched[k].nsig += 1; }
            continue;
        }
        touched[k].entries.insert(0, pval);
        if pval <= p1_thresh { touched[k].index = true; }
    }
    drop(where_is);
    // PLINK walks the variants of a window in the order of the panel. A variant that the file
    // names only with p between the loading threshold and 0.05 has neither an entry nor a
    // count, and PLINK passes over it.
    touched.retain(|t| !t.entries.is_empty() || t.nsig != 0);
    touched.sort_by_key(|t| t.marker);

    // 4. the index candidates by increasing p; equal p-values by position in the panel
    let mut order: Vec<(f64, usize)> = Vec::new();
    for (k, t) in touched.iter().enumerate() {
        if !t.index { continue; }
        let mut pval = t.entries[0];
        for &e in &t.entries[1..] { if e < pval { pval = e; } }
        if pval.is_nan() {
            return ClumpResult::stop(Vec::new(), not_ported("a variant named on several lines of the --clump file, the last of them with a p-value that is not a number (PLINK reads past the end of its list there)"));
        }
        order.push((pval, k));
    }
    let index_ct = order.len();
    if index_ct == 0 {
        log.push("Warning: No significant --clump results.  Skipping.".into());
        return ClumpResult { status: 0, log, clumped: None, kept: Vec::new() };
    }
    match ranks {
        // the change clump-tiny-p
        Some(ranks) => crate::tiny::sort_candidates(&mut order, &|k| touched[k].marker, ranks),
        None => order.sort_by(|a, b| {
            let cc = a.0 - b.0;
            if cc > 0.0 { std::cmp::Ordering::Greater } else if cc < 0.0 { std::cmp::Ordering::Less } else { touched[a.1].marker.cmp(&touched[b.1].marker) }
        }),
    }

    // the genotypes of every variant named, with the alleles as PLINK has them without
    // --keep-allele-order (PLINK reads them from the file when a window needs them)
    let words = panel.n_samples().div_ceil(64);
    let mut geno: Vec<u64> = vec![0; touched.len() * 3 * words];
    let mut raw = vec![0u8; panel.bytes_per_variant()];
    for (k, t) in touched.iter().enumerate() {
        if panel.read_raw(t.marker, &mut raw).is_err() { return ClumpResult { status: 7, log, clumped: None, kept: Vec::new() }; }
        let mut g = panel.decode(&raw);
        if marker_reverse(&g) { g = g.reversed(); }
        let base = k * 3 * words;
        geno[base..base + words].copy_from_slice(&g.hom1);
        geno[base + words..base + 2 * words].copy_from_slice(&g.het);
        geno[base + 2 * words..base + 3 * words].copy_from_slice(&g.hom2);
    }
    let class = |k: usize, c: usize| &geno[(k * 3 + c) * words..(k * 3 + c + 1) * words];
    // counts[3 i + j]: genotype i of the index variant with genotype j of the other one
    let table = |ivar: usize, k: usize| -> [u32; 9] {
        let mut counts = [0u32; 9];
        for i in 0..3 { for j in 0..3 { counts[3 * i + j] = and_count(class(ivar, i), class(k, j)); } }
        counts
    };

    // 5. the clumps
    let maxsnp = panel.plink_maxsnp();
    let mut out: Vec<u8> = Vec::new();
    out.extend_from_slice(b" CHR    F ");
    right(&mut out, b"SNP", maxsnp);
    out.extend_from_slice(b"         BP        ");
    out.extend_from_slice(b"P    TOTAL   NSIG    S05    S01   S001  S0001");
    out.extend_from_slice(b"    SP2\n");
    let pos = panel.positions();
    let mut final_clump_ct = 0u32;
    let mut kept: Vec<String> = Vec::new();
    for &(pval, ivar) in &order {
        if touched[ivar].clumped { continue; }
        let ivar_marker = touched[ivar].marker;
        let cur_bp = pos[ivar_marker];
        let block = panel.block(ivar_marker);
        let clump_first = if cur_bp < bp_radius { block.start }
            else { block.start + greater_than(&pos[block.start..=ivar_marker], cur_bp - bp_radius) };
        // one less than the first variant beyond the window: the last one inside it
        let clump_last = ivar_marker + greater_than(&pos[ivar_marker..block.end], cur_bp.wrapping_add(bp_radius).wrapping_add(1)) - 1;
        let k_first = touched.partition_point(|t| t.marker < clump_first);
        let k_end = touched.partition_point(|t| t.marker <= clump_last);
        let mut histo = [0u64; 5];
        // the members of the clump with p below p2: (position among the named variants, file number)
        let mut members: Vec<usize> = Vec::new();
        let absorb = |k: usize, touched: &mut Vec<Touched>, histo: &mut [u64; 5], members: &mut Vec<usize>| {
            if touched[k].clumped { return; }
            let Some(cur_r2) = clump_r2(&table(ivar, k)) else { return };
            if cur_r2.abs() > r2_thresh {
                for &dxx in &touched[k].entries {
                    update_clump_histo(dxx, histo);
                    if dxx < p2_thresh { members.push(k); }
                }
                histo[0] += touched[k].nsig as u64;
                touched[k].clumped = true;
            }
        };
        // the variants before the index variant
        for k in k_first..ivar { absorb(k, &mut touched, &mut histo, &mut members); }
        // the other lines of the index variant itself
        let entries = touched[ivar].entries.clone();
        let mut uii = false;
        let mut e = 0;
        if entries[e] != pval {
            uii = true;
            loop {
                let dxx = entries[e];
                update_clump_histo(dxx, &mut histo);
                if dxx < p2_thresh { members.push(ivar); }
                e += 1;
                if entries[e] == pval { break; }
            }
        }
        if e + 1 < entries.len() {
            uii = true;
            for &dxx in &entries[e + 1..] {
                update_clump_histo(dxx, &mut histo);
                if dxx < p2_thresh { members.push(ivar); }
            }
        }
        if (uii || touched[ivar].nsig != 0) && !touched[ivar].clumped {
            histo[0] += touched[ivar].nsig as u64;
            touched[ivar].clumped = true;
        }
        // the variants after it
        for k in ivar + 1..k_end { absorb(k, &mut touched, &mut histo, &mut members); }

        let mut line: Vec<u8> = Vec::new();
        right(&mut line, panel.chrom(ivar_marker).to_string().as_bytes(), 4);
        line.push(b' ');
        right(&mut line, b"1", 4);
        line.push(b' ');
        right(&mut line, panel.id(ivar_marker), maxsnp);
        line.push(b' ');
        right(&mut line, cur_bp.to_string().as_bytes(), 10);
        line.push(b' ');
        dtoa_g_wxp3(pval, 10, &mut line);
        line.push(b' ');
        right(&mut line, histo.iter().sum::<u64>().to_string().as_bytes(), 8);
        line.push(b' ');
        for h in histo { right(&mut line, h.to_string().as_bytes(), 6); line.push(b' '); }
        final_clump_ct += 1;
        kept.push(String::from_utf8_lossy(panel.id(ivar_marker)).into_owned());
        if members.is_empty() {
            line.extend_from_slice(b"NONE\n");
        } else {
            for (n, &k) in members.iter().enumerate() {
                line.extend_from_slice(panel.id(touched[k].marker));
                line.extend_from_slice(b"(1)");
                if n + 1 != members.len() { line.push(b','); }
            }
            line.push(b'\n');
        }
        out.extend_from_slice(&line);
    }
    out.push(b'\n');
    if !not_found.is_empty() {
        // sorted by name, the smallest p of a name kept, then sorted by p. The list is read
        // from its head, so the last line of the file comes first; the C library's sort
        // keeps the order of equal elements.
        not_found.reverse();
        not_found.sort_by(|a, b| a.0.cmp(&b.0));
        let mut uniq: Vec<(Vec<u8>, f64)> = Vec::new();
        for (id, pval) in not_found {
            match uniq.last_mut() {
                Some(last) if last.0 == id => { if last.1 > pval { last.1 = pval; } }
                _ => uniq.push((id, pval)),
            }
        }
        uniq.sort_by(|a, b| { let cc = a.1 - b.1; if cc > 0.0 { std::cmp::Ordering::Greater } else if cc < 0.0 { std::cmp::Ordering::Less } else { std::cmp::Ordering::Equal } });
        for (id, _) in &uniq {
            log.extend(wordwrap(&format!("Warning: '{}' is missing from the main dataset, and is a top variant.\n", String::from_utf8_lossy(id))));
        }
    }
    out.push(b'\n');
    log.push(format!("--clump: {final_clump_ct} clump{} formed from {index_ct} top variant{}.", if final_clump_ct == 1 { "" } else { "s" }, if index_ct == 1 { "" } else { "s" }));
    log.extend(wordwrap(&format!("Results written to {out_name}.clumped .\n")));
    ClumpResult { status: 0, log, clumped: Some(out), kept }
}

// ---- the fast path: the same run, sooner ----

/// A hash for small numbers that are their own best description (the default one of the
/// standard library is made to resist chosen keys, which variant numbers are not).
#[derive(Default)]
pub(crate) struct NumHasher(u64);
impl std::hash::Hasher for NumHasher {
    fn write(&mut self, bytes: &[u8]) { for &b in bytes { self.0 = (self.0 ^ b as u64).wrapping_mul(0x100000001b3); } }
    fn write_u32(&mut self, x: u32) { self.0 = (x as u64 + 1).wrapping_mul(0x9e3779b97f4a7c15); }
    fn finish(&self) -> u64 { self.0 ^ (self.0 >> 29) }
}
type NumMap = HashMap<u32, u32, std::hash::BuildHasherDefault<NumHasher>>;

/// The genotypes of some variants of a panel, read and decoded once for many runs of
/// `--clump` on it, with the alleles as PLINK has them without --keep-allele-order.
pub struct GenoCache {
    per: usize,
    slot: Vec<u32>,
    data: Vec<u64>,
}
impl GenoCache {
    /// The variants `markers` (numbers of the panel, increasing, each once). None when the
    /// `.bed` file could not be read: nothing is cached then, and a run reads for itself.
    pub fn load(panel: &Panel, markers: &[u32], threads: usize) -> Option<GenoCache> {
        let per = 3 * panel.words();
        let mut data = vec![0u64; markers.len() * per];
        panel.load_genos(markers, true, &mut data, threads).ok()?;
        let mut slot = vec![u32::MAX; panel.len()];
        for (k, &m) in markers.iter().enumerate() { slot[m as usize] = k as u32; }
        Some(GenoCache { per, slot, data })
    }
    fn get(&self, marker: u32) -> Option<&[u64]> {
        let k = self.slot[marker as usize];
        if k == u32::MAX { None } else { Some(&self.data[k as usize * self.per..(k as usize + 1) * self.per]) }
    }
}

/// The tokens number `a` and `b` of a line, as `tokens` numbers them; None when the line has
/// fewer tokens than that.
fn two_fields(line: &[u8], a: usize, b: usize) -> Option<(&[u8], &[u8])> {
    let last = a.max(b);
    let (mut fa, mut fb): (&[u8], &[u8]) = (&[], &[]);
    let mut i = 0;
    let mut n = 0;
    loop {
        while i < line.len() && (line[i] == b' ' || line[i] == b'\t') { i += 1; }
        if i >= line.len() || line[i] <= 32 { return None; }
        let s = i;
        while i < line.len() && line[i] > 32 { i += 1; }
        if n == a { fa = &line[s..i]; }
        if n == b { fb = &line[s..i]; }
        if n == last { return Some((fa, fb)); }
        n += 1;
    }
}

/// `plink_clump` on the fast path unless `run` is plain. `cache` may hold genotypes of the
/// panel already.
#[allow(clippy::too_many_arguments)]
pub fn plink_clump_with(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str, run: Run, cache: Option<&GenoCache>) -> ClumpResult {
    if run.plain { return plink_clump(panel, input, in_name, out_name, kb, p1, r2); }
    plink_clump_fast(panel, input, in_name, out_name, kb, p1, r2, run.threads, cache, true, None)
}

/// The fast path of `plink_clump`. Without `whole_log`, the log of a run that writes a
/// `.clumped` file stops before the lines of `--clump` (the warnings of top variants that the
/// panel does not have, and the two closing lines): for a caller that reads the file only.
#[allow(clippy::too_many_arguments)]
pub(crate) fn plink_clump_fast(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str, threads: usize, cache: Option<&GenoCache>, whole_log: bool, ranks: Option<&HashMap<usize, u32>>) -> ClumpResult {
    // the steps of plink_clump
    let params = match parse_params(kb, p1, r2) { Ok(p) => p, Err(stop) => return ClumpResult::stop(Vec::new(), stop) };
    let panel = match panel { Ok(p) => p, Err(stop) => return ClumpResult::stop(Vec::new(), stop.clone()) };
    let mut log = load_log(panel);
    if let Some(stop) = panel.bed_stop() { return ClumpResult::stop(log, stop.clone()); }
    if let Some(what) = panel.not_ported() { return ClumpResult::stop(Vec::new(), not_ported(what)); }
    log.extend(founders_line(panel));
    log.extend(pass_line(panel.len(), panel));
    if panel.unsorted_bp() {
        return ClumpResult::stop(log, Stop::new(5, "Error: --clump requires a sorted .bim.  Retry this command after using\n--make-bed to sort your data.\n"));
    }
    clump_reports_fast(panel, input, in_name, out_name, &params, log, threads, cache, whole_log, ranks)
}

/// A variant of the panel that the input file names, on the fast path: its lines that were
/// kept are counted here and their p-values stand together in one list.
struct Named {
    marker: u32,
    count: u32,
    nsig: u32,
    index: bool,
}

/// What the clumps of one chromosome need.
struct Clumping<'a> {
    panel: &'a Panel,
    params: &'a ClumpParams,
    named: &'a [Named],
    markers: &'a [u32],
    /// The kept p-values of variant k, its last line first: `entries[start[k]..start[k + 1]]`.
    entries: &'a [f64],
    start: &'a [usize],
    geno: &'a [u64],
    words: usize,
    maxsnp: usize,
}

impl Clumping<'_> {
    /// The table of counts of `clump_reports`: genotype i of `ivar` with genotype j of `k`.
    fn table(&self, ivar: usize, k: usize) -> [u32; 9] {
        let w = self.words;
        let a = &self.geno[ivar * 3 * w..(ivar + 1) * 3 * w];
        let b = &self.geno[k * 3 * w..(k + 1) * 3 * w];
        let mut counts = [0u32; 9];
        for x in 0..w {
            let (a0, a1, a2) = (a[x], a[w + x], a[2 * w + x]);
            let (b0, b1, b2) = (b[x], b[w + x], b[2 * w + x]);
            counts[0] += (a0 & b0).count_ones();
            counts[1] += (a0 & b1).count_ones();
            counts[2] += (a0 & b2).count_ones();
            counts[3] += (a1 & b0).count_ones();
            counts[4] += (a1 & b1).count_ones();
            counts[5] += (a1 & b2).count_ones();
            counts[6] += (a2 & b0).count_ones();
            counts[7] += (a2 & b1).count_ones();
            counts[8] += (a2 & b2).count_ones();
        }
        counts
    }

    /// The clumps of one chromosome: `order` holds its index candidates as (place among all
    /// candidates, p, variant), by increasing p; `clumped` the marks of its variants, the
    /// first of which is variant `lo`. Returns the line of each clump with the place of its
    /// index variant. The body is that of the loop of `clump_reports`.
    fn block(&self, order: &[(usize, f64, usize)], lo: usize, clumped: &mut [bool]) -> Vec<(usize, usize, Vec<u8>)> {
        let ClumpParams { p2: p2_thresh, r2: r2_thresh, bp_radius, .. } = *self.params;
        let (panel, named) = (self.panel, self.named);
        let pos = panel.positions();
        let mut lines = Vec::new();
        let mut members: Vec<usize> = Vec::new();
        for &(place, pval, ivar) in order {
            if clumped[ivar - lo] { continue; }
            let ivar_marker = named[ivar].marker as usize;
            let cur_bp = pos[ivar_marker];
            let block = panel.block(ivar_marker);
            let clump_first = if cur_bp < bp_radius { block.start }
                else { block.start + greater_than(&pos[block.start..=ivar_marker], cur_bp - bp_radius) };
            let clump_last = ivar_marker + greater_than(&pos[ivar_marker..block.end], cur_bp.wrapping_add(bp_radius).wrapping_add(1)) - 1;
            let k_first = self.markers.partition_point(|&m| (m as usize) < clump_first);
            let k_end = self.markers.partition_point(|&m| m as usize <= clump_last);
            let mut histo = [0u64; 5];
            members.clear();
            let absorb = |k: usize, clumped: &mut [bool], histo: &mut [u64; 5], members: &mut Vec<usize>| {
                if clumped[k - lo] { return; }
                let Some(cur_r2) = clump_r2(&self.table(ivar, k)) else { return };
                if cur_r2.abs() > r2_thresh {
                    for &dxx in &self.entries[self.start[k]..self.start[k + 1]] {
                        update_clump_histo(dxx, histo);
                        if dxx < p2_thresh { members.push(k); }
                    }
                    histo[0] += named[k].nsig as u64;
                    clumped[k - lo] = true;
                }
            };
            for k in k_first..ivar { absorb(k, clumped, &mut histo, &mut members); }
            let entries = &self.entries[self.start[ivar]..self.start[ivar + 1]];
            let mut uii = false;
            let mut e = 0;
            if entries[e] != pval {
                uii = true;
                loop {
                    let dxx = entries[e];
                    update_clump_histo(dxx, &mut histo);
                    if dxx < p2_thresh { members.push(ivar); }
                    e += 1;
                    if entries[e] == pval { break; }
                }
            }
            if e + 1 < entries.len() {
                uii = true;
                for &dxx in &entries[e + 1..] {
                    update_clump_histo(dxx, &mut histo);
                    if dxx < p2_thresh { members.push(ivar); }
                }
            }
            if (uii || named[ivar].nsig != 0) && !clumped[ivar - lo] {
                histo[0] += named[ivar].nsig as u64;
                clumped[ivar - lo] = true;
            }
            for k in ivar + 1..k_end { absorb(k, clumped, &mut histo, &mut members); }

            let mut line: Vec<u8> = Vec::new();
            right(&mut line, panel.chrom(ivar_marker).to_string().as_bytes(), 4);
            line.push(b' ');
            right(&mut line, b"1", 4);
            line.push(b' ');
            right(&mut line, panel.id(ivar_marker), self.maxsnp);
            line.push(b' ');
            right(&mut line, cur_bp.to_string().as_bytes(), 10);
            line.push(b' ');
            dtoa_g_wxp3(pval, 10, &mut line);
            line.push(b' ');
            right(&mut line, histo.iter().sum::<u64>().to_string().as_bytes(), 8);
            line.push(b' ');
            for h in histo { right(&mut line, h.to_string().as_bytes(), 6); line.push(b' '); }
            if members.is_empty() {
                line.extend_from_slice(b"NONE\n");
            } else {
                for (n, &k) in members.iter().enumerate() {
                    line.extend_from_slice(panel.id(named[k].marker as usize));
                    line.extend_from_slice(b"(1)");
                    if n + 1 != members.len() { line.push(b','); }
                }
                line.push(b'\n');
            }
            lines.push((place, ivar, line));
        }
        lines
    }
}

/// The smallest of the p-values of a variant as `clump_reports` finds it: the first one,
/// unless a later one is below it.
fn entries_min(e: &[f64]) -> f64 {
    let mut pval = e[0];
    for &x in &e[1..] { if x < pval { pval = x; } }
    pval
}

/// `clump_reports` on the fast path: the same steps in the same order up to the clumps, which
/// are formed chromosome by chromosome on `threads` threads. `whole_log`: see `plink_clump_fast`.
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
pub(crate) fn clump_reports_fast(panel: &Panel, input: &[u8], in_name: &str, out_name: &str, params: &ClumpParams, mut log: Vec<String>, threads: usize, cache: Option<&GenoCache>, whole_log: bool, ranks: Option<&HashMap<usize, u32>>) -> ClumpResult {
    let ClumpParams { p1: p1_thresh, p2: p2_thresh, .. } = *params;
    if panel.founder_ct() == 0 {
        log.extend(wordwrap("Warning: Skipping --clump since there are no founders.  (--make-founders may\ncome in handy here.)\n"));
        return ClumpResult { status: 0, log, clumped: None, kept: Vec::new() };
    }
    let mut load_pthresh = 0.05;
    if p2_thresh > load_pthresh { load_pthresh = p2_thresh; }
    if p1_thresh >= load_pthresh { load_pthresh = p1_thresh * (1.0 + SMALL_EPSILON); }
    if let Some(d) = panel.first_duplicate() {
        return ClumpResult::stop(log, Stop::new(3, &format!("Error: Duplicate ID '{}'.\n", String::from_utf8_lossy(panel.id(d)))));
    }
    let log_at_start = log.clone();
    let mut lines = input.split(|&c| c == b'\n');
    if input.last() == Some(&b'\n') || input.is_empty() { lines.next_back(); }
    let mut line_idx = 0usize;
    let header = loop {
        line_idx += 1;
        match lines.next() {
            None => return ClumpResult::stop(log, Stop::new(3, &format!("Error: Empty {in_name}.\n"))),
            Some(line) => { let t = tokens(line); if !t.is_empty() { break t; } }
        }
    };
    let (mut snp_col, mut p_col) = (None, None);
    for (k, t) in header.iter().enumerate() {
        let slot = if *t == b"SNP" { &mut snp_col } else if *t == b"P" { &mut p_col } else { continue };
        if slot.is_some() {
            return ClumpResult::stop(log, Stop::new(3, &format!("Error: Duplicate column header '{}' in {in_name}.\n", String::from_utf8_lossy(t))));
        }
        *slot = Some(k);
    }
    let Some(snp_col) = snp_col else { return ClumpResult::stop(log, Stop::new(3, &format!("Error: No variant ID field found in {in_name}.\n"))) };
    let Some(p_col) = p_col else { return ClumpResult::stop(log, Stop::new(3, &format!("Error: No p-value field found in {in_name}.\n"))) };

    // the variants named, in the order in which the file first names them, and every kept
    // p-value with the variant it belongs to, in the order of the lines
    let mut seen: Vec<Named> = Vec::new();
    let mut where_is: NumMap = NumMap::default();
    let mut kept_lines: Vec<(u32, f64)> = Vec::new();
    let mut not_found: Vec<(Vec<u8>, f64)> = Vec::new();
    for line in lines {
        line_idx += 1;
        let Some((snp, p_text)) = two_fields(line, snp_col, p_col) else { continue };
        let Some(pval) = scan_double(p_text) else { continue };
        if pval < 0.0 {
            return ClumpResult::stop(log, Stop::new(3, &format!("Error: Negative p-value on line {line_idx} of {in_name}.\n")));
        }
        let Some(marker) = panel.find(snp) else {
            if whole_log && pval <= p1_thresh { not_found.push((snp.to_vec(), pval)); }
            continue;
        };
        if pval > load_pthresh && pval >= 0.05 && pval > 1.0 {
            return ClumpResult::stop(log, Stop::new(3, &format!("Error: p-value > 1 on line {line_idx} of {in_name}.\n")));
        }
        let k = *where_is.entry(marker as u32).or_insert_with(|| {
            seen.push(Named { marker: marker as u32, count: 0, nsig: 0, index: false });
            seen.len() as u32 - 1
        });
        let t = &mut seen[k as usize];
        if pval > load_pthresh {
            if pval >= 0.05 { t.nsig += 1; }
            continue;
        }
        kept_lines.push((k, pval));
        t.count += 1;
        if pval <= p1_thresh { t.index = true; }
    }
    drop(where_is);
    // in the order of the panel, without the variants that have neither an entry nor a count
    // (each variant once, so its number and its place in `seen` sort as one number)
    let mut by_marker: Vec<u64> = (0..seen.len()).filter(|&k| seen[k].count != 0 || seen[k].nsig != 0).map(|k| (seen[k].marker as u64) << 32 | k as u64).collect();
    by_marker.sort_unstable();
    let by_marker: Vec<u32> = by_marker.into_iter().map(|x| x as u32).collect();
    let mut new_place = vec![u32::MAX; seen.len()];
    for (new, &old) in by_marker.iter().enumerate() { new_place[old as usize] = new as u32; }
    let named: Vec<Named> = by_marker.iter().map(|&k| { let t = &seen[k as usize]; Named { marker: t.marker, count: t.count, nsig: t.nsig, index: t.index } }).collect();
    drop(seen);
    let n = named.len();
    // the p-values of a variant, the last line first
    let mut start = vec![0usize; n + 1];
    for k in 0..n { start[k + 1] = start[k] + named[k].count as usize; }
    let mut next: Vec<usize> = start[1..].to_vec();
    let mut entries = vec![0.0f64; start[n]];
    for &(old, pval) in &kept_lines {
        let k = new_place[old as usize] as usize;
        next[k] -= 1;
        entries[next[k]] = pval;
    }
    drop(kept_lines);

    // 4. the index candidates by increasing p; equal p-values by position in the panel
    let mut order: Vec<(f64, usize)> = Vec::new();
    for (k, t) in named.iter().enumerate() {
        if !t.index { continue; }
        let pval = entries_min(&entries[start[k]..start[k + 1]]);
        if pval.is_nan() {
            return ClumpResult::stop(Vec::new(), not_ported("a variant named on several lines of the --clump file, the last of them with a p-value that is not a number (PLINK reads past the end of its list there)"));
        }
        order.push((pval, k));
    }
    let index_ct = order.len();
    if index_ct == 0 {
        log.push("Warning: No significant --clump results.  Skipping.".into());
        return ClumpResult { status: 0, log, clumped: None, kept: Vec::new() };
    }
    // clump_reports sorts with the sign of the difference of two p-values, then the place in
    // the panel. The p-values here are numbers from 0 to 1 (a larger one, a negative one and
    // one that is not a number have stopped the run), and for such numbers the order of the
    // values is the order of their bit patterns (0 and -0, which are equal, as one). Every
    // candidate is another variant, so there is one sorted order, and it is found sooner
    // with whole numbers as keys.
    if let Some(ranks) = ranks {
        // the change clump-tiny-p
        crate::tiny::sort_candidates(&mut order, &|k| named[k].marker as usize, ranks);
    } else if order.iter().all(|&(p, _)| (0.0..=1.0).contains(&p)) {
        let mut keys: Vec<(u64, usize)> = order.iter().map(|&(p, k)| ((if p == 0.0 { 0.0f64 } else { p }).to_bits(), k)).collect();
        keys.sort_unstable();
        order = keys.into_iter().map(|(_, k)| (entries_min(&entries[start[k]..start[k + 1]]), k)).collect();
    } else {
        order.sort_by(|a, b| {
            let cc = a.0 - b.0;
            if cc > 0.0 { std::cmp::Ordering::Greater } else if cc < 0.0 { std::cmp::Ordering::Less } else { named[a.1].marker.cmp(&named[b.1].marker) }
        });
    }

    // the genotypes of every variant named: from the cache, the others from the file
    let words = panel.words();
    let per = 3 * words;
    let markers: Vec<u32> = named.iter().map(|t| t.marker).collect();
    let mut geno: Vec<u64> = vec![0; n * per];
    let read = match cache {
        None => panel.load_genos(&markers, true, &mut geno, threads),
        Some(cache) => {
            let mut missing: Vec<usize> = Vec::new();
            for (k, &m) in markers.iter().enumerate() {
                match cache.get(m) { Some(g) => geno[k * per..(k + 1) * per].copy_from_slice(g), None => missing.push(k) }
            }
            if missing.is_empty() { Ok(()) } else {
                let which: Vec<u32> = missing.iter().map(|&k| markers[k]).collect();
                let mut some = vec![0u64; which.len() * per];
                panel.load_genos(&which, true, &mut some, threads).map(|_| {
                    for (j, &k) in missing.iter().enumerate() { geno[k * per..(k + 1) * per].copy_from_slice(&some[j * per..(j + 1) * per]); }
                })
            }
        }
    };
    // a file that cannot be read: the plain path says what follows from that
    if read.is_err() { return clump_reports_ordered(panel, input, in_name, out_name, params, log_at_start, ranks); }


    // 5. the clumps. A clump holds variants of the chromosome of its index variant only, so
    // the chromosomes are independent; within one, the candidates are taken by increasing p.
    let maxsnp = panel.plink_maxsnp();
    let work = Clumping { panel, params, named: &named, markers: &markers, entries: &entries, start: &start, geno: &geno, words, maxsnp };
    let block_of = |k: usize| { let b = panel.block(markers[k] as usize); (b.start, b.end) };
    let mut by_block: Vec<((usize, usize), Vec<(usize, f64, usize)>)> = Vec::new();
    let mut which: HashMap<usize, usize> = HashMap::new();
    for (place, &(pval, ivar)) in order.iter().enumerate() {
        let b = block_of(ivar);
        let j = *which.entry(b.0).or_insert_with(|| { by_block.push((b, Vec::new())); by_block.len() - 1 });
        by_block[j].1.push((place, pval, ivar));
    }
    // the chromosomes with the most candidates first, each with the marks of its variants
    by_block.sort_by(|a, b| b.1.len().cmp(&a.1.len()).then(a.0.cmp(&b.0)));
    let mut clumped = vec![false; n];
    let mut ranges: Vec<(usize, usize, usize)> = by_block.iter().enumerate().map(|(j, (b, _))| {
        (markers.partition_point(|&m| (m as usize) < b.0), markers.partition_point(|&m| (m as usize) < b.1), j)
    }).collect();
    ranges.sort();
    let mut jobs: Vec<std::sync::Mutex<Option<(usize, &mut [bool])>>> = Vec::new();
    jobs.resize_with(by_block.len(), || std::sync::Mutex::new(None));
    let mut rest: &mut [bool] = &mut clumped;
    let mut at = 0;
    for &(lo, hi, j) in &ranges {
        let (_, tail) = rest.split_at_mut(lo - at);
        let (mine, tail) = tail.split_at_mut(hi - lo);
        *jobs[j].lock().unwrap() = Some((lo, mine));
        rest = tail;
        at = hi;
    }
    let mut lines: Vec<(usize, usize, Vec<u8>)> = crate::par::map(by_block.len(), threads, &|j| {
        let (lo, marks) = jobs[j].lock().unwrap().take().unwrap();
        work.block(&by_block[j].1, lo, marks)
    }).into_iter().flatten().collect();
    lines.sort_by_key(|l| l.0);

    let mut out: Vec<u8> = Vec::new();
    out.extend_from_slice(b" CHR    F ");
    right(&mut out, b"SNP", maxsnp);
    out.extend_from_slice(b"         BP        ");
    out.extend_from_slice(b"P    TOTAL   NSIG    S05    S01   S001  S0001");
    out.extend_from_slice(b"    SP2\n");
    let final_clump_ct = lines.len();
    let mut kept: Vec<String> = Vec::with_capacity(lines.len());
    for (_, ivar, line) in &lines {
        kept.push(String::from_utf8_lossy(panel.id(markers[*ivar] as usize)).into_owned());
        out.extend_from_slice(line);
    }
    out.push(b'\n');
    if !not_found.is_empty() {
        not_found.reverse();
        not_found.sort_by(|a, b| a.0.cmp(&b.0));
        let mut uniq: Vec<(Vec<u8>, f64)> = Vec::new();
        for (id, pval) in not_found {
            match uniq.last_mut() {
                Some(last) if last.0 == id => { if last.1 > pval { last.1 = pval; } }
                _ => uniq.push((id, pval)),
            }
        }
        uniq.sort_by(|a, b| { let cc = a.1 - b.1; if cc > 0.0 { std::cmp::Ordering::Greater } else if cc < 0.0 { std::cmp::Ordering::Less } else { std::cmp::Ordering::Equal } });
        for (id, _) in &uniq {
            log.extend(wordwrap(&format!("Warning: '{}' is missing from the main dataset, and is a top variant.\n", String::from_utf8_lossy(id))));
        }
    }
    out.push(b'\n');
    if whole_log {
        log.push(format!("--clump: {final_clump_ct} clump{} formed from {index_ct} top variant{}.", if final_clump_ct == 1 { "" } else { "s" }, if index_ct == 1 { "" } else { "s" }));
        log.extend(wordwrap(&format!("Results written to {out_name}.clumped .\n")));
    }
    ClumpResult { status: 0, log, clumped: Some(out), kept }
}

/// The file `ieugwasr::ld_clump_local` writes for PLINK: `write.table(data.frame(SNP, P),
/// row.names = FALSE, col.names = TRUE, quote = FALSE)`, a p-value with up to 15 significant
/// digits as R writes it.
pub fn clump_input(variants: &[&str], pvalues: &[f64]) -> Vec<u8> {
    let mut out = b"SNP P\n".to_vec();
    for (v, &p) in variants.iter().zip(pvalues) {
        out.extend_from_slice(v.as_bytes());
        out.push(b' ');
        // write.table writes NA for a value that is not a number, missing or not
        out.extend_from_slice(if p.is_nan() { "NA".to_string() } else { encode_real(p, 15) }.as_bytes());
        out.push(b'\n');
    }
    out
}

/// Clumping as `ld_clump_local` asks PLINK for it: the variants with their p-values, the
/// threshold `p1` for index variants, the r2 threshold and the window in kb. The three
/// numbers reach PLINK as R pastes them into the command (15 significant digits). The names
/// of the files in the log are `{in}`.
pub fn clump(panel: &Panel, variants: &[&str], pvalues: &[f64], p1: f64, r2: f64, kb: f64) -> ClumpResult {
    let input = clump_input(variants, pvalues);
    plink_clump(Ok(panel), &input, "{in}", "{in}", &as_character(kb), &as_character(p1), &as_character(r2))
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn positions_below() {
        let pos = [10, 20, 20, 30, 40];
        assert_eq!(greater_than(&pos, 5), 0);
        assert_eq!(greater_than(&pos, 20), 1);
        assert_eq!(greater_than(&pos, 21), 3);
        assert_eq!(greater_than(&pos, 41), 5);
        assert_eq!(greater_than(&pos[..1], 10), 0);
    }
    #[test]
    fn parameters() {
        let p = parse_params("10000", "1", "0.001").unwrap();
        assert_eq!((p.bp_radius, p.p1, p.p2, p.r2), (9999999, 1.0, 0.01, 0.001));
        assert_eq!(parse_params("0.5", "1", "0.1").unwrap().bp_radius, 499);
        assert_eq!(parse_params("1e+07", "1", "0.1").unwrap().bp_radius, 0x7ffffffe);
        assert_eq!(parse_params("10000", "1", "1").unwrap_err().log, vec!["Error: Invalid --clump-r2 parameter '1'."]);
        assert_eq!(parse_params("0", "2", "1").unwrap_err().log, vec!["Error: Invalid --clump-kb parameter '0'."]);
        assert_eq!(parse_params("1", "NA", "0.1").unwrap_err().status, 5);
        assert_eq!(parse_params("1", "1", "-Inf").unwrap_err().status, -1);
    }
    #[test]
    fn the_file_r_writes() {
        assert_eq!(clump_input(&["rs1", "rs2", "rs3"], &[2.80385e-09, 0.5, f64::NAN]), b"SNP P\nrs1 2.80385e-09\nrs2 0.5\nrs3 NA\n".to_vec());
    }
}
