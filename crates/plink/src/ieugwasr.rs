// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `ieugwasr::ld_clump_local`, `ieugwasr::ld_clump` with a local panel, and
//! `ieugwasr::ld_matrix_local` (ieugwasr 1.2.1). Follows ieugwasr's R/ld_clump.R and
//! R/ld_matrix.R: the text they write for PLINK, the PLINK runs (`clump.rs`, `ldmat.rs`), how
//! they read PLINK's files back with `read.table`, and what they return, warn of and stop with.
//!
//! Two texts of the originals cannot be reproduced, because they hold the name of a
//! temporary file or the end of PLINK's log (host, directory, times). In their place stand
//! `{tmp}` and `{log}`, as in the bundled answer key.
//!
//! The functions whose names end in `_run` take a `Run`: plain, they are the functions above
//! them; otherwise they give the same values sooner (the same text for PLINK and the same
//! reading of its files, without a copy of the table per id, the genotypes read once for all
//! ids, and the ids, whose clumpings do not depend on each other, side by side).
use crate::clump::{plink_clump_fast, plink_clump_ordered, ClumpResult, GenoCache};
use crate::panel::Run;
use crate::ldmat::{extract_step, plink_r_square, plink_r_square_with, LdResult};
use crate::panel::{Panel, Stop};
use crate::rnum::{as_character, encode_real, encode_real_to, r_strtod, r_strtod_value, r_strtoi, type_convert, ColType};
use fast_base::{Frame, Outcome, Value};
use mr_fixes::{Fixes, CLUMP_NAMES, CLUMP_SINGLE_VARIANT, CLUMP_TINY_P};
use std::collections::HashMap;

fn not_ported(what: &str) -> String { format!("mr_fast: not ported: {what}") }

/// One column as `write.table(..., quote = FALSE)` writes it.
fn written(v: &Value) -> Option<Vec<String>> {
    Some(match v {
        Value::Str(s, _) => s.iter().map(|x| x.clone().unwrap_or_else(|| "NA".into())).collect(),
        Value::Dbl(x, _) => x.iter().map(|&x| if x.is_nan() { "NA".into() } else { encode_real(x, 15) }).collect(),
        Value::Int(x, _) => x.iter().map(|x| x.map(|i| i.to_string()).unwrap_or_else(|| "NA".into())).collect(),
        Value::Lgl(x, _) => x.iter().map(|x| match x { Some(true) => "TRUE".into(), Some(false) => "FALSE".into(), None => "NA".into() }).collect(),
        _ => return None,
    })
}

/// The rows `keep` of a data frame, as `subset()` and `[` give them.
fn rows(dat: &Frame, keep: &[usize]) -> Frame {
    let pick = |v: &Value| match v {
        Value::Dbl(x, _) => Value::Dbl(keep.iter().map(|&i| x[i]).collect(), None),
        Value::Int(x, _) => Value::Int(keep.iter().map(|&i| x[i]).collect(), None),
        Value::Lgl(x, _) => Value::Lgl(keep.iter().map(|&i| x[i]).collect(), None),
        Value::Str(x, _) => Value::Str(keep.iter().map(|&i| x[i].clone()).collect(), None),
        other => other.clone(),
    };
    Frame {
        cols: dat.cols.iter().map(|(n, v)| (n.clone(), pick(v))).collect(),
        rownames: dat.rownames.as_ref().map(|r| keep.iter().map(|&i| r[i].clone()).collect()),
    }
}

/// The fields of a file as `read.table` splits them with its defaults, line by line. None
/// when the file holds a character that `read.table` treats specially (a quote or `#`).
fn read_table_fields(text: &[u8]) -> Option<Vec<Vec<&[u8]>>> {
    if text.iter().any(|&c| c == b'"' || c == b'\'' || c == b'#' || c >= 0x80) { return None; }
    Some(text.split(|&c| c == b'\n')
        .map(|l| l.split(|&c| c == b' ' || c == b'\t' || c == b'\r').filter(|f| !f.is_empty()).collect::<Vec<_>>())
        .filter(|f| !f.is_empty()).collect())
}

/// The change `clump-names`: the rows whose name is an index variant of PLINK's result, the
/// names being text on both sides. `tokens` are the fields SNP of the `.clumped` file as they
/// are written, `snp` the column `rsid`, `n` the number of rows and `row(j)` the place of row
/// j in the column. A missing name is no variant (it was written as "NA" for PLINK, but it is
/// not the text "NA"). None when the column is neither character nor integer.
///
/// The original reads the file with `read.table(header = TRUE)`, which converts the column
/// when every field reads as a logical value, an integer, a number or a complex number, and
/// turns "NA" into a missing value; `%in%` then compares the names with the converted values
/// written back as text ("007" with "7", "T" with "TRUE", "1e3" with "1000").
fn keep_by_text(tokens: &[&[u8]], snp: Option<&Value>, n: usize, row: &dyn Fn(usize) -> usize) -> Option<Vec<usize>> {
    let set: std::collections::HashSet<&[u8]> = tokens.iter().copied().collect();
    match snp {
        Some(Value::Str(s, _)) => Some((0..n).filter(|&j| s[row(j)].as_deref().is_some_and(|x| set.contains(x.as_bytes()))).collect()),
        Some(Value::Int(x, _)) => Some((0..n).filter(|&j| x[row(j)].is_some_and(|i| set.contains(i.to_string().as_bytes()))).collect()),
        _ => None,
    }
}

/// The message of `clump-names` when the rows kept with names as text (`text`) are not those
/// the original keeps (`original`; an error where the port does not follow the original).
fn names_note(tokens: &[&[u8]], text: &[usize], original: &Result<Vec<usize>, String>) -> Option<String> {
    let read_as = match type_convert(tokens) {
        ColType::Character => "text, with \"NA\" as a missing value",
        ColType::Logical => "logical values",
        ColType::Integer => "integers",
        ColType::Real => "numbers",
        ColType::Complex => "complex numbers",
    };
    match original {
        Ok(original) if original == text => None,
        Ok(original) => {
            let was: std::collections::HashSet<usize> = original.iter().copied().collect();
            let is: std::collections::HashSet<usize> = text.iter().copied().collect();
            Some(format!("mr_fast: {}: the names of PLINK's {} index variants were taken as text, where read.table reads them as {}: {} rows are kept that the original loses, {} rows that it keeps are not ({} kept)",
                         CLUMP_NAMES.name, tokens.len(), read_as, is.difference(&was).count(), was.difference(&is).count(), text.len()))
        }
        Err(_) => Some(format!("mr_fast: {}: the names of PLINK's {} index variants were taken as text, where read.table reads them as {} (what the original keeps then is not ported): {} rows are kept",
                               CLUMP_NAMES.name, tokens.len(), read_as, text.len())),
    }
}

fn failed(status: i32) -> String {
    format!("plink clumping failed (exit status {status}). Check that bfile is the path to the .bed/.bim/.fam files without the extension, and that plink_bin is a working plink 1.9 binary.\nEnd of plink log:{{log}}")
}

/// `ld_clump_local(dat, clump_kb, clump_r2, clump_p, bfile, plink_bin)`: the rows of `dat`
/// whose variant (`rsid`) is an index variant of PLINK's clumping of the p-values (`pval`).
/// `panel` stands for `bfile`: the fileset, or how PLINK stops when it cannot load it.
pub fn ld_clump_local_with(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>) -> (Outcome, Option<ClumpResult>) {
    let (keep, res) = clump_keep(dat, clump_kb, clump_r2, clump_p, panel, Fixes::none(), &mut None, None);
    (match keep { Ok(keep) => Outcome::ok(Value::Frame(rows(dat, &keep))), Err(message) => Outcome::err(message) }, res)
}

/// `ld_clump_local` with the changes `fixes` of the default mode (of them `clump-names` and
/// `clump-tiny-p` are this function's), on the fast path unless `run` is plain. Third come
/// the messages `mr_fast: <name>: ...` of the changes that made this call differ from the
/// original; without changes there is none and the result is that of [`ld_clump_local_run`].
pub fn ld_clump_local_fixes(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>, run: Run, fixes: Fixes) -> (Outcome, Option<ClumpResult>, Vec<String>) {
    ld_clump_local_fixes_texts(dat, clump_kb, clump_r2, clump_p, panel, run, fixes, None)
}

/// [`ld_clump_local_fixes`] with the p-values as they are written in the input: `pval_text[i]`
/// is the text of the p-value of row i of `dat` (None where there is none), for the change
/// `clump-tiny-p`, which orders the p-values that the column `pval` holds as 0 or as a
/// subnormal number by what was written (see `crate::tiny`). The columns `beta` and `se` of
/// `dat`, when it has them, order the rows whose p-value is written as 0. Without texts
/// (None) the change still acts on what the frame holds.
#[allow(clippy::too_many_arguments)]
pub fn ld_clump_local_fixes_texts(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>, run: Run, fixes: Fixes, pval_text: Option<&[Option<String>]>) -> (Outcome, Option<ClumpResult>, Vec<String>) {
    let plan = match panel { Ok(p) if fixes.has(CLUMP_TINY_P) => crate::tiny::plan(dat, None, pval_text, p), _ => None };
    let mut notes = Vec::new();
    let (keep, res) = with_tiny_order(plan.as_ref(), false, &mut notes, &|ranks, note| {
        if run.plain { clump_keep(dat, clump_kb, clump_r2, clump_p, panel, fixes, note, ranks) }
        else { clump_keep_fast(dat, None, clump_kb, clump_r2, clump_p, panel, run.threads, None, true, fixes, note, ranks) }
    });
    (match keep { Ok(keep) => Outcome::ok(Value::Frame(rows(dat, &keep))), Err(message) => Outcome::err(message) }, res, notes)
}

type Kept = (Result<Vec<usize>, String>, Option<ClumpResult>);
/// One clumping with the candidates in a given order (PLINK's own when None).
type OneClumping<'a> = &'a dyn Fn(Option<&HashMap<usize, u32>>, &mut Option<String>) -> Kept;

/// One clumping with the change `clump-tiny-p`. `one(ranks, note)` is the clumping with the
/// candidates in the order `ranks` (PLINK's own when None). When the plan orders the
/// variants as PLINK does, the clumping is run once, as the original's. Otherwise it is run
/// with the plan, and once more without, to say how many index variants are others. The
/// message of the change is added to `notes` (after that of the clumping itself) when the
/// rows kept differ, or when `warning_dropped` says that the original's warning of tied
/// smallest p-values was not given.
fn with_tiny_order(plan: Option<&crate::tiny::Plan>, warning_dropped: bool, notes: &mut Vec<String>, one: OneClumping) -> Kept {
    let mut note = None;
    let line = |plan: &crate::tiny::Plan, others: usize| format!(
        "mr_fast: {}: {} p-values below the smallest double were put in order ({} as written, {} by effect over standard error, {} left as the original ties them); {} index variants are others than the original's{}",
        CLUMP_TINY_P.name, plan.n, plan.as_written, plan.by_z, plan.left, others, if warning_dropped { "; the warning of tied smallest p-values is not given" } else { "" });
    let Some(plan) = plan.filter(|p| p.reorders) else {
        let out = one(None, &mut note);
        notes.extend(note);
        if let (Some(plan), true) = (plan, warning_dropped) { notes.push(line(plan, 0)); }
        return out;
    };
    let out = one(Some(&plan.order), &mut note);
    notes.extend(note);
    let original = one(None, &mut None);
    let others = match (&out.0, &original.0) {
        (Ok(is), Ok(was)) => { let was: std::collections::HashSet<usize> = was.iter().copied().collect(); is.iter().filter(|i| !was.contains(i)).count() }
        _ => 0,
    };
    if out.0 != original.0 || warning_dropped { notes.push(line(plan, others)); }
    out
}

/// The work of `ld_clump_local`: the rows it keeps, or the message it stops with. `note` is
/// set to the message of a change that made the rows differ from the original's.
#[allow(clippy::too_many_arguments)]
fn clump_keep(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>, fixes: Fixes, note: &mut Option<String>, ranks: Option<&HashMap<usize, u32>>) -> (Result<Vec<usize>, String>, Option<ClumpResult>) {
    // data.frame(SNP = dat[["rsid"]], P = dat[["pval"]]), written with a header line
    let n = dat.nrow();
    let (snp, p) = (dat.get("rsid"), dat.get("pval"));
    let lens = (snp.map_or(0, |v| v.len()), p.map_or(0, |v| v.len()));
    if (snp.is_none() || p.is_none()) && lens.0 != lens.1 {
        return (Err(format!("arguments imply differing number of rows: {}, {}", lens.0, lens.1)), None);
    }
    let mut input: Vec<u8> = Vec::new();
    let cols: Vec<(&str, Vec<String>)> = match [("SNP", snp), ("P", p)].into_iter().filter_map(|(h, v)| v.map(|v| written(v).map(|w| (h, w)))).collect::<Option<Vec<_>>>() {
        Some(c) => c,
        None => return (Err(not_ported("a column rsid or pval that is not a vector of numbers, strings or logical values")), None),
    };
    input.extend_from_slice(cols.iter().map(|c| c.0).collect::<Vec<_>>().join(" ").as_bytes());
    input.push(b'\n');
    if !cols.is_empty() {
        for i in 0..n {
            input.extend_from_slice(cols.iter().map(|c| c.1[i].as_str()).collect::<Vec<_>>().join(" ").as_bytes());
            input.push(b'\n');
        }
    }
    let res = plink_clump_ordered(panel, &input, "{in}", "{in}", &as_character(clump_kb), &as_character(clump_p), &as_character(clump_r2), ranks);
    if res.status == -1 { return (Err(res.log.join("\n")), Some(res)); }
    let Some(clumped) = res.clumped.as_deref() else {
        // plink writes no .clumped file if no variants pass clumping, or if it fails
        if res.log.iter().any(|l| l.contains("No significant --clump results")) { return (Ok(Vec::new()), Some(res)); }
        return (Err(failed(res.status)), Some(res));
    };
    // res <- read.table(".clumped", header = TRUE); the column SNP goes through type.convert
    let Some(fields) = read_table_fields(clumped) else {
        return (Err(not_ported("a variant name with a quote, a '#' or a character outside ASCII in the .clumped file (read.table does not read it as it is written)")), Some(res));
    };
    let snp_col = fields[0].iter().position(|f| *f == b"SNP").unwrap();
    let tokens: Vec<&[u8]> = fields[1..].iter().map(|f| f[snp_col]).collect();
    // what the original keeps: the names after read.table's conversion
    let original = || -> Result<Vec<usize>, String> {
        let as_text = |t: &[u8]| String::from_utf8_lossy(t).into_owned();
        // what the names are after the conversion, as text for the comparison; None is NA
        let kept: Vec<Option<String>> = match type_convert(&tokens) {
            ColType::Character => tokens.iter().map(|t| if *t == b"NA" { None } else { Some(as_text(t)) }).collect(),
            ColType::Logical => tokens.iter().map(|t| match *t { b"NA" => None, b"T" | b"TRUE" => Some("TRUE".to_string()), _ => Some("FALSE".to_string()) }).collect(),
            ColType::Integer => tokens.iter().map(|t| if *t == b"NA" { None } else { r_strtoi(t).map(|i| i.to_string()) }).collect(),
            // match() compares the names of `dat` with the numbers as as.character() writes them
            ColType::Real => tokens.iter().map(|t| if *t == b"NA" { None } else { Some(as_character(r_strtod(t, true).0)) }).collect(),
            ColType::Complex => return Err(not_ported("index variants whose names all read as complex numbers (read.table turns them into numbers)")),
        };
        let rsid: Vec<Option<String>> = match snp {
            Some(Value::Str(s, _)) => s.clone(),
            Some(Value::Int(x, _)) => x.iter().map(|x| x.map(|i| i.to_string())).collect(),
            _ => return Err(not_ported("a column rsid that is neither character nor integer")),
        };
        let set: std::collections::HashSet<&Option<String>> = kept.iter().collect();
        Ok((0..n).filter(|&i| set.contains(&rsid[i])).collect())
    };
    if fixes.has(CLUMP_NAMES) {
        // names are text
        let Some(keep) = keep_by_text(&tokens, snp, n, &|j| j) else {
            return (Err(not_ported("a column rsid that is neither character nor integer")), Some(res));
        };
        *note = names_note(&tokens, &keep, &original());
        return (Ok(keep), Some(res));
    }
    (original(), Some(res))
}

/// `ld_clump_local` on an opened panel.
pub fn ld_clump_local(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: &Panel) -> Outcome {
    ld_clump_local_with(dat, clump_kb, clump_r2, clump_p, Ok(panel)).0
}

/// `ld_clump_local` with the path of the fileset, as R gives it; the panel is loaded for this
/// one call.
pub fn ld_clump_local_bfile(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, bfile: &str) -> Outcome {
    let panel = Panel::open(bfile);
    ld_clump_local_with(dat, clump_kb, clump_r2, clump_p, panel.as_ref()).0
}

/// One value of a column as `paste` shows it.
fn shown(v: &Value, i: usize) -> String {
    match v {
        Value::Str(s, _) => s[i].clone().unwrap_or_else(|| "NA".into()),
        Value::Int(x, _) => x[i].map(|k| k.to_string()).unwrap_or_else(|| "NA".into()),
        Value::Dbl(x, _) => as_character(x[i]),
        Value::Lgl(x, _) => match x[i] { Some(true) => "TRUE".into(), Some(false) => "FALSE".into(), None => "NA".into() },
        _ => String::new(),
    }
}

/// `warn_tied_pval()`: the warning when the smallest p-value of an id is shared by several
/// variants and is at most `clump_p`.
fn warn_tied_pval(pval: &Value, clump_p: f64, id: &str) -> Result<Option<String>, ()> {
    let (n, shown_p) = match pval {
        Value::Dbl(x, _) => {
            let ok: Vec<f64> = x.iter().copied().filter(|v| !v.is_nan()).collect();
            if ok.is_empty() { return Ok(None); }
            let p = ok.iter().copied().fold(f64::INFINITY, f64::min);
            let n = ok.iter().filter(|&&v| v == p).count();
            if !(n > 1 && p <= clump_p) { return Ok(None); }
            (n, encode_real(p, 7))
        }
        Value::Int(x, _) => {
            let ok: Vec<i32> = x.iter().flatten().copied().collect();
            if ok.is_empty() { return Ok(None); }
            let p = *ok.iter().min().unwrap();
            let n = ok.iter().filter(|&&v| v == p).count();
            if !(n > 1 && p as f64 <= clump_p) { return Ok(None); }
            (n, p.to_string())
        }
        _ => return Err(()),
    };
    Ok(Some(format!("{n} variants for {id} share the smallest p-value ({shown_p}), e.g. because of numerical underflow or p-values capped by other software. The lead variant among them will be chosen arbitrarily, not by strength of association. If the p-values were capped, e.g. by TwoSampleMR::format_data() (min_pval = 1e-200 by default), consider lowering the cap, e.g. to 1e-300.")))
}

/// `ld_clump(dat, clump_kb, clump_r2, clump_p, bfile = ..., plink_bin = ...)`: clumping within
/// each value of the column `id`, in the order in which the values first appear; an id with
/// one row keeps it without asking PLINK.
pub fn ld_clump(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: &Panel) -> Outcome {
    ld_clump_plain(dat, clump_kb, clump_r2, clump_p, panel, Fixes::none(), &mut Vec::new(), None)
}

/// `ld_clump` with the changes `fixes` of the default mode in every clumping, on the fast
/// path unless `run` is plain. Second come the messages of the changes that made an id
/// differ from the original, each with its id; without changes there is none and the result
/// is that of [`ld_clump_run`].
pub fn ld_clump_fixes(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: &Panel, run: Run, fixes: Fixes) -> (Outcome, Vec<String>) {
    ld_clump_fixes_texts(dat, clump_kb, clump_r2, clump_p, panel, run, fixes, None)
}

/// [`ld_clump_fixes`] with the p-values as they are written in the input, for the change
/// `clump-tiny-p`: `pval_text[i]` is the text of the p-value of row i of `dat`, that is of
/// its column `pval`, or of its column `p` when it has no `pval` (see
/// [`ld_clump_local_fixes_texts`]). The texts are not looked at when the table has neither.
#[allow(clippy::too_many_arguments)]
pub fn ld_clump_fixes_texts(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: &Panel, run: Run, fixes: Fixes, pval_text: Option<&[Option<String>]>) -> (Outcome, Vec<String>) {
    let pval_text = pval_text.filter(|_| dat.get("pval").is_some() || dat.get("p").is_some());
    let mut notes = Vec::new();
    let out = if run.plain { ld_clump_plain(dat, clump_kb, clump_r2, clump_p, panel, fixes, &mut notes, pval_text) }
              else { ld_clump_fast(dat, clump_kb, clump_r2, clump_p, panel, run, fixes, &mut notes, pval_text) };
    (out, notes)
}

/// The warning of `warn_tied_pval` with the change `clump-tiny-p`: it is not given when the
/// smallest p-value is one of those the change puts in order and one row alone then stands
/// first, because the lead variant is then not "chosen arbitrarily". Returns the warning to
/// give, and whether the original's was dropped.
fn tied_warning(warning: Option<String>, plan: Option<&crate::tiny::Plan>) -> (Option<String>, bool) {
    match (warning, plan) {
        (Some(_), Some(p)) if p.smallest_is_tiny && p.top_unique => (None, true),
        (w, _) => (w, false),
    }
}

/// "mr_fast: <name>: <what>" of one id becomes "mr_fast: <name>: id <id>: <what>".
fn note_of_id(note: String, id: &str) -> String {
    match note.match_indices(": ").nth(1) {
        Some((at, _)) => format!("{}: id {}: {}", &note[..at], id, &note[at + 2..]),
        None => note,
    }
}

/// The message of `clump-single-variant` for an id with one row, when clumping it as any
/// other id (`kept`: what `ld_clump_local` gives for the row) does not return the row, which
/// the original keeps without asking PLINK (`if(nrow(x) == 1) { message("Only one SNP for ",
/// ids[i]); res[[i]] <- x }`). `row` is the place of the row in `dat`.
fn single_note(dat: &Frame, row: usize, panel: &Panel, kept: &Result<Vec<usize>, String>, id: &str) -> Option<String> {
    let name = dat.get("rsid").map(|v| shown(v, row)).unwrap_or_else(|| "NA".to_string());
    let what = match kept {
        Ok(k) if !k.is_empty() => return None,
        Ok(_) if panel.find(name.as_bytes()).is_none() => "is not kept: the variant is not in the panel".to_string(),
        Ok(_) => "is not kept: PLINK does not make it an index variant (a p-value above clump_p or missing), or its name does not come back as written".to_string(),
        Err(_) => "stops the call, as a row of an id with several rows does".to_string(),
    };
    Some(format!("mr_fast: {}: id {}: its one row (variant {}) {}. The original keeps a single row without asking PLINK.", CLUMP_SINGLE_VARIANT.name, id, name, what))
}

#[allow(clippy::too_many_arguments)]
fn ld_clump_plain(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: &Panel, fixes: Fixes, notes: &mut Vec<String>, pval_text: Option<&[Option<String>]>) -> Outcome {
    let mut warnings: Vec<String> = Vec::new();
    if dat.get("rsid").is_none() { return Outcome::err("\"rsid\" %in% names(dat) is not TRUE"); }
    let mut dat = dat.clone();
    if dat.get("pval").is_none() {
        if let Some(p) = dat.get("p").cloned() {
            warnings.push("No 'pval' column found in dat object. Using 'p' column.".into());
            dat.push("pval", p);
        } else {
            warnings.push("No 'pval' column found in dat object. Setting p-values for all SNPs to clump_p parameter.".into());
            if dat.nrow() == 0 { return Outcome { warnings, value: Err("replacement has 1 row, data has 0".into()) }; }
            let n = dat.nrow();
            dat.push("pval", Value::dbl(vec![clump_p; n]));
        }
    }
    let Some(id) = dat.get("id").cloned() else {
        return Outcome { warnings, value: Err("mr_fast: not ported: ld_clump without a column id (the original gives every row an id drawn from R's random numbers)".into()) };
    };
    let n = dat.nrow();
    // unique(dat[["id"]]) and the rows of each: a missing id matches no row
    let key = |i: usize| -> Option<String> {
        match &id {
            Value::Str(s, _) => s[i].clone(),
            Value::Int(x, _) => x[i].map(|k| k.to_string()),
            Value::Lgl(x, _) => x[i].map(|k| k.to_string()),
            Value::Dbl(x, _) => if x[i].is_nan() { None } else { Some(format!("{:x}", (if x[i] == 0.0 { 0.0f64 } else { x[i] }).to_bits())) },
            _ => None,
        }
    };
    if !matches!(id, Value::Str(..) | Value::Int(..) | Value::Lgl(..) | Value::Dbl(..)) {
        return Outcome { warnings, value: Err("mr_fast: not ported: a column id that is not a vector".into()) };
    }
    let mut ids: Vec<(Option<String>, Vec<usize>)> = Vec::new();
    let mut where_is: std::collections::HashMap<Option<String>, usize> = std::collections::HashMap::new();
    for i in 0..n {
        let k = key(i);
        let slot = *where_is.entry(k.clone()).or_insert_with(|| { ids.push((k.clone(), Vec::new())); ids.len() - 1 });
        if k.is_some() { ids[slot].1.push(i); }
    }
    if ids.is_empty() { return Outcome { warnings, value: Ok(Value::Frame(Frame::new())) }; }
    let mut keep: Vec<usize> = Vec::new();
    for (k, members) in &ids {
        // an id with one row is kept as it is, unless the change clump-single-variant is on
        let single = members.len() == 1;
        if single && !fixes.has(CLUMP_SINGLE_VARIANT) { keep.push(members[0]); continue; }
        let x = rows(&dat, members);
        let label = match (k, members.first()) { (Some(_), Some(&i)) => shown(&id, i), _ => "NA".to_string() };
        let plan = if fixes.has(CLUMP_TINY_P) { crate::tiny::plan(&dat, Some(members), pval_text, panel) } else { None };
        let dropped = match warn_tied_pval(x.get("pval").unwrap(), clump_p, &label) {
            Ok(w) => { let (w, dropped) = tied_warning(w, plan.as_ref()); warnings.extend(w); dropped }
            Err(()) => return Outcome { warnings, value: Err("mr_fast: not ported: ld_clump with a column pval that is not numeric".into()) },
        };
        let mut said = Vec::new();
        let kept = with_tiny_order(plan.as_ref(), dropped, &mut said, &|ranks, note| clump_keep(&x, clump_kb, clump_r2, clump_p, Ok(panel), fixes, note, ranks)).0;
        notes.extend(said.into_iter().map(|m| note_of_id(m, &label)));
        if single { notes.extend(single_note(&dat, members[0], panel, &kept, &label)); }
        match kept {
            Err(e) => return Outcome { warnings, value: Err(e) },
            Ok(kept) => keep.extend(kept.into_iter().map(|j| members[j])),
        }
    }
    Outcome { warnings, value: Ok(Value::Frame(rows(&dat, &keep))) }
}

// ---- the fast path ----

/// `clump_keep` on the rows `members` of `dat` (all of them when None) without a copy of
/// them: the places, among those rows, of the ones `ld_clump_local` keeps. `whole_log` is
/// false when the caller does not look at the PLINK run that comes back (`plink_clump_fast`).
#[allow(clippy::too_many_arguments)]
fn clump_keep_fast(dat: &Frame, members: Option<&[usize]>, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>, threads: usize, cache: Option<&GenoCache>, whole_log: bool, fixes: Fixes, note: &mut Option<String>, ranks: Option<&HashMap<usize, u32>>) -> (Result<Vec<usize>, String>, Option<ClumpResult>) {
    let n = members.map_or(dat.nrow(), |m| m.len());
    let row = |j: usize| members.map_or(j, |m| m[j]);
    let (snp, p) = (dat.get("rsid"), dat.get("pval"));
    // the lengths of the two columns of the rows taken
    let len = |v: Option<&Value>| v.map_or(0, |v| match (members, v) {
        (Some(m), Value::Dbl(..) | Value::Int(..) | Value::Lgl(..) | Value::Str(..)) => m.len(),
        _ => v.len(),
    });
    let lens = (len(snp), len(p));
    if (snp.is_none() || p.is_none()) && lens.0 != lens.1 {
        return (Err(format!("arguments imply differing number of rows: {}, {}", lens.0, lens.1)), None);
    }
    let cols: Vec<(&str, &Value)> = [("SNP", snp), ("P", p)].into_iter().filter_map(|(h, v)| v.map(|v| (h, v))).collect();
    if cols.iter().any(|(_, v)| !matches!(v, Value::Dbl(..) | Value::Int(..) | Value::Lgl(..) | Value::Str(..))) {
        return (Err(not_ported("a column rsid or pval that is not a vector of numbers, strings or logical values")), None);
    }
    // what written() and write.table give, cell by cell
    let mut input: Vec<u8> = Vec::with_capacity(16 + 32 * n);
    input.extend_from_slice(cols.iter().map(|c| c.0).collect::<Vec<_>>().join(" ").as_bytes());
    input.push(b'\n');
    if !cols.is_empty() {
        let mut scratch = String::new();
        for j in 0..n {
            let i = row(j);
            for (c, (_, v)) in cols.iter().enumerate() {
                if c > 0 { input.push(b' '); }
                match v {
                    Value::Str(s, _) => input.extend_from_slice(s[i].as_deref().unwrap_or("NA").as_bytes()),
                    Value::Dbl(x, _) => if x[i].is_nan() { input.extend_from_slice(b"NA") } else { encode_real_to(x[i], 15, &mut scratch, &mut input) },
                    Value::Int(x, _) => match x[i] { Some(k) => input.extend_from_slice(k.to_string().as_bytes()), None => input.extend_from_slice(b"NA") },
                    Value::Lgl(x, _) => input.extend_from_slice(match x[i] { Some(true) => b"TRUE", Some(false) => b"FALSE", None => b"NA" }),
                    _ => {}
                }
            }
            input.push(b'\n');
        }
    }
    let res = plink_clump_fast(panel, &input, "{in}", "{in}", &as_character(clump_kb), &as_character(clump_p), &as_character(clump_r2), threads, cache, whole_log, ranks);
    if res.status == -1 { return (Err(res.log.join("\n")), Some(res)); }
    let Some(clumped) = res.clumped.as_deref() else {
        if res.log.iter().any(|l| l.contains("No significant --clump results")) { return (Ok(Vec::new()), Some(res)); }
        return (Err(failed(res.status)), Some(res));
    };
    let Some(fields) = read_table_fields(clumped) else {
        return (Err(not_ported("a variant name with a quote, a '#' or a character outside ASCII in the .clumped file (read.table does not read it as it is written)")), Some(res));
    };
    let snp_col = fields[0].iter().position(|f| *f == b"SNP").unwrap();
    let tokens: Vec<&[u8]> = fields[1..].iter().map(|f| f[snp_col]).collect();
    // what the original keeps: the names after read.table's conversion
    let original = || -> Result<Vec<usize>, String> {
        let as_text = |t: &[u8]| String::from_utf8_lossy(t).into_owned();
        let kept: Vec<Option<String>> = match type_convert(&tokens) {
            ColType::Character => tokens.iter().map(|t| if *t == b"NA" { None } else { Some(as_text(t)) }).collect(),
            ColType::Logical => tokens.iter().map(|t| match *t { b"NA" => None, b"T" | b"TRUE" => Some("TRUE".to_string()), _ => Some("FALSE".to_string()) }).collect(),
            ColType::Integer => tokens.iter().map(|t| if *t == b"NA" { None } else { r_strtoi(t).map(|i| i.to_string()) }).collect(),
            ColType::Real => tokens.iter().map(|t| if *t == b"NA" { None } else { Some(as_character(r_strtod(t, true).0)) }).collect(),
            ColType::Complex => return Err(not_ported("index variants whose names all read as complex numbers (read.table turns them into numbers)")),
        };
        let set: std::collections::HashSet<&Option<String>> = kept.iter().collect();
        match snp {
            Some(Value::Str(s, _)) => Ok((0..n).filter(|&j| set.contains(&s[row(j)])).collect()),
            Some(Value::Int(x, _)) => Ok((0..n).filter(|&j| set.contains(&x[row(j)].map(|i| i.to_string()))).collect()),
            _ => Err(not_ported("a column rsid that is neither character nor integer")),
        }
    };
    if fixes.has(CLUMP_NAMES) {
        // names are text
        let Some(keep) = keep_by_text(&tokens, snp, n, &row) else {
            return (Err(not_ported("a column rsid that is neither character nor integer")), Some(res));
        };
        *note = names_note(&tokens, &keep, &original());
        return (Ok(keep), Some(res));
    }
    (original(), Some(res))
}

/// `ld_clump_local_with`, on the fast path unless `run` is plain.
pub fn ld_clump_local_run(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>, run: Run) -> (Outcome, Option<ClumpResult>) {
    if run.plain { return ld_clump_local_with(dat, clump_kb, clump_r2, clump_p, panel); }
    let (keep, res) = clump_keep_fast(dat, None, clump_kb, clump_r2, clump_p, panel, run.threads, None, true, Fixes::none(), &mut None, None);
    (match keep { Ok(keep) => Outcome::ok(Value::Frame(rows(dat, &keep))), Err(message) => Outcome::err(message) }, res)
}

/// `ld_clump`, on the fast path unless `run` is plain: the ids are clumped side by side, and
/// their rows, warnings and the first error are put together in the order of the ids.
pub fn ld_clump_run(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: &Panel, run: Run) -> Outcome {
    if run.plain { return ld_clump(dat, clump_kb, clump_r2, clump_p, panel); }
    ld_clump_fast(dat, clump_kb, clump_r2, clump_p, panel, run, Fixes::none(), &mut Vec::new(), None)
}

#[allow(clippy::too_many_arguments)]
fn ld_clump_fast(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: &Panel, run: Run, fixes: Fixes, notes: &mut Vec<String>, pval_text: Option<&[Option<String>]>) -> Outcome {
    // the steps of ld_clump up to the loop over the ids
    let mut warnings: Vec<String> = Vec::new();
    if dat.get("rsid").is_none() { return Outcome::err("\"rsid\" %in% names(dat) is not TRUE"); }
    let mut with_pval: Option<Frame> = None;
    if dat.get("pval").is_none() {
        let mut d = dat.clone();
        if let Some(p) = d.get("p").cloned() {
            warnings.push("No 'pval' column found in dat object. Using 'p' column.".into());
            d.push("pval", p);
        } else {
            warnings.push("No 'pval' column found in dat object. Setting p-values for all SNPs to clump_p parameter.".into());
            if d.nrow() == 0 { return Outcome { warnings, value: Err("replacement has 1 row, data has 0".into()) }; }
            let n = d.nrow();
            d.push("pval", Value::dbl(vec![clump_p; n]));
        }
        with_pval = Some(d);
    }
    let dat = with_pval.as_ref().unwrap_or(dat);
    let Some(id) = dat.get("id") else {
        return Outcome { warnings, value: Err("mr_fast: not ported: ld_clump without a column id (the original gives every row an id drawn from R's random numbers)".into()) };
    };
    let n = dat.nrow();
    if !matches!(id, Value::Str(..) | Value::Int(..) | Value::Lgl(..) | Value::Dbl(..)) {
        return Outcome { warnings, value: Err("mr_fast: not ported: a column id that is not a vector".into()) };
    }
    // unique(dat[["id"]]) and the rows of each (a missing id matches no row); the ids are
    // told apart as ld_clump tells them apart
    let mut ids: Vec<(bool, Vec<usize>)> = Vec::new();
    {
        let mut slot_of = |slot: Option<&mut usize>, known: bool, i: usize| {
            let j = match slot { Some(s) if *s != usize::MAX => *s, other => { ids.push((known, Vec::new())); if let Some(s) = other { *s = ids.len() - 1; } ids.len() - 1 } };
            if known { ids[j].1.push(i); }
        };
        match id {
            Value::Str(s, _) => {
                let mut where_is: std::collections::HashMap<&str, usize> = std::collections::HashMap::new();
                let mut missing = usize::MAX;
                for (i, x) in s.iter().enumerate() {
                    match x { Some(x) => slot_of(Some(where_is.entry(x.as_str()).or_insert(usize::MAX)), true, i), None => slot_of(Some(&mut missing), false, i) }
                }
            }
            _ => {
                // numbers and logical values by their text (a double by its bits, -0 as 0)
                let key = |i: usize| -> Option<String> {
                    match id {
                        Value::Int(x, _) => x[i].map(|k| k.to_string()),
                        Value::Lgl(x, _) => x[i].map(|k| k.to_string()),
                        Value::Dbl(x, _) => if x[i].is_nan() { None } else { Some(format!("{:x}", (if x[i] == 0.0 { 0.0f64 } else { x[i] }).to_bits())) },
                        _ => None,
                    }
                };
                let mut where_is: std::collections::HashMap<Option<String>, usize> = std::collections::HashMap::new();
                for i in 0..n {
                    let k = key(i);
                    let known = k.is_some();
                    slot_of(Some(where_is.entry(k).or_insert(usize::MAX)), known, i);
                }
            }
        }
    }
    if ids.is_empty() { return Outcome { warnings, value: Ok(Value::Frame(Frame::new())) }; }
    let pval = dat.get("pval").unwrap();
    // an id with one row is kept as it is, unless the change clump-single-variant is on
    let asked = |members: &[usize]| members.len() != 1 || fixes.has(CLUMP_SINGLE_VARIANT);
    let jobs: Vec<usize> = (0..ids.len()).filter(|&k| asked(&ids[k].1)).collect();
    // the genotypes of every variant the runs will name, read once
    let cache = match (dat.get("rsid"), panel.bed_stop().is_none() && panel.not_ported().is_none() && panel.founder_ct() != 0 && !panel.unsorted_bp() && panel.first_duplicate().is_none()) {
        (Some(Value::Str(s, _)), true) if jobs.len() > 1 => {
            let mut wanted = vec![false; panel.len()];
            for &k in &jobs { for &i in &ids[k].1 { if let Some(m) = s[i].as_ref().and_then(|x| panel.find(x.as_bytes())) { wanted[m] = true; } } }
            let markers: Vec<u32> = (0..panel.len()).filter(|&m| wanted[m]).map(|m| m as u32).collect();
            if markers.len() as u64 * panel.words() as u64 * 24 <= 2 << 30 { GenoCache::load(panel, &markers, run.threads) } else { None }
        }
        _ => None,
    };
    let inner = (run.threads / jobs.len().max(1)).max(1);
    let done = crate::par::map(jobs.len(), run.threads, &|j| {
        let (known, members) = &ids[jobs[j]];
        let label = match (known, members.first()) { (true, Some(&i)) => shown(id, i), _ => "NA".to_string() };
        let warning = match pval {
            Value::Dbl(x, _) => warn_tied_pval(&Value::Dbl(members.iter().map(|&i| x[i]).collect(), None), clump_p, &label),
            Value::Int(x, _) => warn_tied_pval(&Value::Int(members.iter().map(|&i| x[i]).collect(), None), clump_p, &label),
            other => warn_tied_pval(other, clump_p, &label),
        };
        let Ok(warning) = warning else { return (Err(()), None, Vec::new()); };
        let plan = if fixes.has(CLUMP_TINY_P) { crate::tiny::plan(dat, Some(members), pval_text, panel) } else { None };
        let (warning, dropped) = tied_warning(warning, plan.as_ref());
        let warning: Result<Option<String>, ()> = Ok(warning);
        let mut said = Vec::new();
        let kept = with_tiny_order(plan.as_ref(), dropped, &mut said, &|ranks, note| clump_keep_fast(dat, Some(members), clump_kb, clump_r2, clump_p, Ok(panel), inner, cache.as_ref(), false, fixes, note, ranks)).0;
        let mut said: Vec<String> = said.into_iter().map(|m| note_of_id(m, &label)).collect();
        if members.len() == 1 { said.extend(single_note(dat, members[0], panel, &kept, &label)); }
        (warning, Some(kept), said)
    });
    let mut done = done.into_iter();
    let mut keep: Vec<usize> = Vec::new();
    for (_, members) in &ids {
        if !asked(members) { keep.push(members[0]); continue; }
        // the messages of the ids up to the one that stops the call, as on the plain path
        let (warning, kept, note) = done.next().unwrap();
        notes.extend(note);
        match (warning, kept) {
            (Ok(Some(w)), kept) => { warnings.push(w); match kept.unwrap() { Err(e) => return Outcome { warnings, value: Err(e) }, Ok(kept) => keep.extend(kept.into_iter().map(|j| members[j])) } }
            (Ok(None), kept) => match kept.unwrap() { Err(e) => return Outcome { warnings, value: Err(e) }, Ok(kept) => keep.extend(kept.into_iter().map(|j| members[j])) },
            (Err(()), _) => return Outcome { warnings, value: Err("mr_fast: not ported: ld_clump with a column pval that is not numeric".into()) },
        }
    }
    Outcome { warnings, value: Ok(Value::Frame(rows(dat, &keep))) }
}

/// What `ld_matrix_local` returns: the matrix (its dimensions are in the value; integer when
/// every cell of PLINK's file reads as an integer, as R makes it), and the names of its rows,
/// which are also those of its columns.
#[derive(Clone, Debug, PartialEq)]
pub struct LdMatrix {
    pub outcome: Outcome,
    pub names: Vec<String>,
    /// The second of the two PLINK runs, when it was reached.
    pub plink: Option<LdResult>,
}

/// `ld_matrix_local(variants, bfile, plink_bin, with_alleles)`: the matrix of r between the
/// variants that the panel has, in the order of the panel, named by variant or by
/// variant_allele1_allele2.
pub fn ld_matrix_local_with(variants: &[&str], with_alleles: bool, panel: Result<&Panel, &Stop>) -> LdMatrix {
    let cannot_open = |ext: &str, plink: Option<LdResult>| LdMatrix {
        outcome: Outcome { warnings: vec![format!("cannot open file '{{tmp}}.{ext}': No such file or directory")], value: Err("cannot open the connection".into()) },
        names: Vec::new(), plink,
    };
    let refused = |what: &str| LdMatrix { outcome: Outcome::err(what.to_string()), names: Vec::new(), plink: None };
    // write.table(data.frame(variants), row.names = FALSE, col.names = FALSE, quote = FALSE)
    let mut file = Vec::new();
    for v in variants { file.extend_from_slice(v.as_bytes()); file.push(b'\n'); }
    // the first run, --make-just-bim: the variants and their alleles, read back with read.table
    let kept = match extract_step(panel, &file) {
        Ok((_, kept)) => kept,
        Err(r) if r.status == -1 => return refused(&r.log.join("\n")),
        Err(_) => return cannot_open("bim", None),
    };
    let panel = panel.ok().unwrap();
    let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    let special = |b: &[u8]| b.iter().any(|&c| c == b'"' || c == b'\'' || c == b'#' || c >= 0x80);
    let mut names = Vec::with_capacity(kept.len());
    for &i in &kept {
        if special(panel.id(i)) || special(panel.allele1(i)) || special(panel.allele2(i)) {
            return refused("mr_fast: not ported: a variant name or allele with a quote, a '#' or a character outside ASCII (read.table does not read it as it is written)");
        }
        names.push(if with_alleles { format!("{}_{}_{}", text(panel.id(i)), text(panel.allele1(i)), text(panel.allele2(i))) } else { text(panel.id(i)) });
    }
    // the second run, --r square
    let res = plink_r_square(Ok(panel), &file, "{in}");
    let Some(ld) = res.ld.as_deref() else { return cannot_open("ld", Some(res)) };
    // read.table(".ld", header = FALSE) and as.matrix: a column of integers stays integer,
    // and the matrix is integer only when every column is
    let fields = read_table_fields(ld).unwrap_or_default();
    let m = fields.len();
    let mut int_cols = true;
    for j in 0..m {
        let col: Vec<&[u8]> = fields.iter().map(|r| r[j]).collect();
        if type_convert(&col) != ColType::Integer { int_cols = false; break; }
    }
    let value = if int_cols {
        Value::Int((0..m).flat_map(|j| fields.iter().map(move |r| r_strtoi(r[j]))).collect(), Some(vec![m, m]))
    } else {
        Value::Dbl((0..m).flat_map(|j| fields.iter().map(move |r| r_strtod(r[j], true).0)).collect(), Some(vec![m, m]))
    };
    LdMatrix { outcome: Outcome::ok(value), names, plink: Some(res) }
}

/// `ld_matrix_local` on an opened panel.
pub fn ld_matrix_local(variants: &[&str], with_alleles: bool, panel: &Panel) -> LdMatrix {
    ld_matrix_local_with(variants, with_alleles, Ok(panel))
}

/// `ld_matrix_local_with`, on the fast path unless `run` is plain: the cells of PLINK's file
/// are read back as `read.table` reads them, each text once for a cell and its mirror image.
pub fn ld_matrix_local_run(variants: &[&str], with_alleles: bool, panel: Result<&Panel, &Stop>, run: Run) -> LdMatrix {
    if run.plain { return ld_matrix_local_with(variants, with_alleles, panel); }
    // the steps of ld_matrix_local_with
    let cannot_open = |ext: &str, plink: Option<LdResult>| LdMatrix {
        outcome: Outcome { warnings: vec![format!("cannot open file '{{tmp}}.{ext}': No such file or directory")], value: Err("cannot open the connection".into()) },
        names: Vec::new(), plink,
    };
    let refused = |what: &str| LdMatrix { outcome: Outcome::err(what.to_string()), names: Vec::new(), plink: None };
    let mut file = Vec::new();
    for v in variants { file.extend_from_slice(v.as_bytes()); file.push(b'\n'); }
    let kept = match extract_step(panel, &file) {
        Ok((_, kept)) => kept,
        Err(r) if r.status == -1 => return refused(&r.log.join("\n")),
        Err(_) => return cannot_open("bim", None),
    };
    let panel = panel.ok().unwrap();
    let text = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
    let special = |b: &[u8]| b.iter().any(|&c| c == b'"' || c == b'\'' || c == b'#' || c >= 0x80);
    let mut names = Vec::with_capacity(kept.len());
    for &i in &kept {
        if special(panel.id(i)) || special(panel.allele1(i)) || special(panel.allele2(i)) {
            return refused("mr_fast: not ported: a variant name or allele with a quote, a '#' or a character outside ASCII (read.table does not read it as it is written)");
        }
        names.push(if with_alleles { format!("{}_{}_{}", text(panel.id(i)), text(panel.allele1(i)), text(panel.allele2(i))) } else { text(panel.id(i)) });
    }
    let (res, triangle) = plink_r_square_with(Ok(panel), &file, "{in}", run);
    // without the cells as texts, the plain path ran: its file is read as the plain path reads it
    let Some(cells) = triangle else {
        let Some(ld) = res.ld.as_deref() else { return cannot_open("ld", Some(res)) };
        let fields = read_table_fields(ld).unwrap_or_default();
        let m = fields.len();
        let mut int_cols = true;
        for j in 0..m {
            let col: Vec<&[u8]> = fields.iter().map(|r| r[j]).collect();
            if type_convert(&col) != ColType::Integer { int_cols = false; break; }
        }
        let value = if int_cols {
            Value::Int((0..m).flat_map(|j| fields.iter().map(move |r| r_strtoi(r[j]))).collect(), Some(vec![m, m]))
        } else {
            Value::Dbl((0..m).flat_map(|j| fields.iter().map(move |r| r_strtod(r[j], true).0)).collect(), Some(vec![m, m]))
        };
        return LdMatrix { outcome: Outcome::ok(value), names, plink: Some(res) };
    };
    // the columns of read.table: integer only when every column is
    let m = cells.len();
    let mut int_cols = true;
    for j in 0..m {
        let col: Vec<&[u8]> = (0..m).map(|i| cells.cell(i, j)).collect();
        if type_convert(&col) != ColType::Integer { int_cols = false; break; }
    }
    let value = if int_cols {
        Value::Int((0..m).flat_map(|j| { let cells = &cells; (0..m).map(move |i| r_strtoi(cells.cell(i, j))) }).collect(), Some(vec![m, m]))
    } else {
        // each text once: row y of `upper` holds the cells (y, y), ..., (y, m - 1)
        let upper = crate::par::map(m, run.threads, &|y| (y..m).map(|x| r_strtod_value(cells.cell(y, x))).collect::<Vec<f64>>());
        let mut v = vec![0.0f64; m * m];
        for j in 0..m { for i in 0..m { v[j * m + i] = if i <= j { upper[i][j - i] } else { upper[j][i - j] }; } }
        Value::Dbl(v, Some(vec![m, m]))
    };
    LdMatrix { outcome: Outcome::ok(value), names, plink: Some(res) }
}
