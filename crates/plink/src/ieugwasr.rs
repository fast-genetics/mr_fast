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
use crate::clump::{plink_clump, ClumpResult};
use crate::ldmat::{extract_step, plink_r_square, LdResult};
use crate::panel::{Panel, Stop};
use crate::rnum::{as_character, encode_real, r_strtod, r_strtoi, type_convert, ColType};
use mr_base::{Frame, Outcome, Value};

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

fn failed(status: i32) -> String {
    format!("plink clumping failed (exit status {status}). Check that bfile is the path to the .bed/.bim/.fam files without the extension, and that plink_bin is a working plink 1.9 binary.\nEnd of plink log:{{log}}")
}

/// `ld_clump_local(dat, clump_kb, clump_r2, clump_p, bfile, plink_bin)`: the rows of `dat`
/// whose variant (`rsid`) is an index variant of PLINK's clumping of the p-values (`pval`).
/// `panel` stands for `bfile`: the fileset, or how PLINK stops when it cannot load it.
pub fn ld_clump_local_with(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>) -> (Outcome, Option<ClumpResult>) {
    let (keep, res) = clump_keep(dat, clump_kb, clump_r2, clump_p, panel);
    (match keep { Ok(keep) => Outcome::ok(Value::Frame(rows(dat, &keep))), Err(message) => Outcome::err(message) }, res)
}

/// The work of `ld_clump_local`: the rows it keeps, or the message it stops with.
fn clump_keep(dat: &Frame, clump_kb: f64, clump_r2: f64, clump_p: f64, panel: Result<&Panel, &Stop>) -> (Result<Vec<usize>, String>, Option<ClumpResult>) {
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
    let res = plink_clump(panel, &input, "{in}", "{in}", &as_character(clump_kb), &as_character(clump_p), &as_character(clump_r2));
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
    let as_text = |t: &[u8]| String::from_utf8_lossy(t).into_owned();
    // what the names are after the conversion, as text for the comparison; None is NA
    let kept: Vec<Option<String>> = match type_convert(&tokens) {
        ColType::Character => tokens.iter().map(|t| if *t == b"NA" { None } else { Some(as_text(t)) }).collect(),
        ColType::Logical => tokens.iter().map(|t| match *t { b"NA" => None, b"T" | b"TRUE" => Some("TRUE".to_string()), _ => Some("FALSE".to_string()) }).collect(),
        ColType::Integer => tokens.iter().map(|t| if *t == b"NA" { None } else { r_strtoi(t).map(|i| i.to_string()) }).collect(),
        // match() compares the names of `dat` with the numbers as as.character() writes them
        ColType::Real => tokens.iter().map(|t| if *t == b"NA" { None } else { Some(as_character(r_strtod(t, true).0)) }).collect(),
        ColType::Complex => return (Err(not_ported("index variants whose names all read as complex numbers (read.table turns them into numbers)")), Some(res)),
    };
    let rsid: Vec<Option<String>> = match snp {
        Some(Value::Str(s, _)) => s.clone(),
        Some(Value::Int(x, _)) => x.iter().map(|x| x.map(|i| i.to_string())).collect(),
        _ => return (Err(not_ported("a column rsid that is neither character nor integer")), Some(res)),
    };
    let set: std::collections::HashSet<&Option<String>> = kept.iter().collect();
    let keep: Vec<usize> = (0..n).filter(|&i| set.contains(&rsid[i])).collect();
    (Ok(keep), Some(res))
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
        if members.len() == 1 { keep.push(members[0]); continue; }
        let x = rows(&dat, members);
        let label = match (k, members.first()) { (Some(_), Some(&i)) => shown(&id, i), _ => "NA".to_string() };
        match warn_tied_pval(x.get("pval").unwrap(), clump_p, &label) {
            Ok(Some(w)) => warnings.push(w),
            Ok(None) => {}
            Err(()) => return Outcome { warnings, value: Err("mr_fast: not ported: ld_clump with a column pval that is not numeric".into()) },
        }
        match clump_keep(&x, clump_kb, clump_r2, clump_p, Ok(panel)).0 {
            Err(e) => return Outcome { warnings, value: Err(e) },
            Ok(kept) => keep.extend(kept.into_iter().map(|j| members[j])),
        }
    }
    Outcome { warnings, value: Ok(Value::Frame(rows(&dat, &keep))) }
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
