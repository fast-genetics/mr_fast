// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `mv_harmonise_data` of TwoSampleMR 0.7.14 (R/multivariable_mr.R), statement by statement:
//! from a table of several exposures and an outcome table to the list `mvdat` that
//! `mv_multiple`, `mv_residual`, `mv_ivw` and `mv_basic` take. `harmonise_data` is in
//! `mr_tsmr::harmonise`. Of R 4.3.3 the statements run through `duplicated.data.frame`
//! (src/library/base/R/duplicated.R), `unique` and `duplicated` (src/main/unique.c), `table`
//! and `factor` (src/library/base/R/table.R, factor.R), `subset.data.frame`
//! (src/library/base/R/frametools.R), `match` and `%in%`, `[.data.frame`; and of tidyr 1.3.1
//! `pivot_wider` (R/pivot-wide.R: `build_wider_spec`, `pivot_wider_spec`), which gives one row
//! per variant in the order of first appearance and one column per exposure id, the ids sorted
//! (`vctrs::vec_sort`: numbers as numbers, text by its bytes in the C locale of the reference
//! platform, a missing id last).
//!
//! No arithmetic is done here: every number of the result is a number of the input, or of what
//! `harmonise_data` returns for the first exposure and the outcome.
//!
//! Not ported (the function stops with a message of its own): numeric (double) variant names or
//! exposure ids, an exposure id of the form `...` or `..1`, effect, standard error or p-value
//! columns that are not numeric (double), and a result without variants.
use crate::MvDat;
use fast_base::{Frame, Value, NA_REAL};
use fast_rstats::linalg::Matrix;
use mr_tsmr::frame_ops::{as_character, dollar, keys, match_first, not_ported, order, own_keys, rank, take, Key};
use mr_tsmr::harmonise::harmonise_data_typed;
use std::collections::{HashMap, HashSet};

/// `f[idx, ]`: the rows, and their names where the table has character row names.
fn rows(f: &Frame, idx: &[usize]) -> Frame {
    Frame {
        cols: f.cols.iter().map(|(n, v)| (n.clone(), take(v, idx))).collect(),
        rownames: f.rownames.as_ref().map(|r| idx.iter().map(|&i| r[i].clone()).collect()),
    }
}

/// The places of the first occurrence of each value (`!duplicated(x)`).
fn first_places<K: std::hash::Hash + Eq>(k: &[K]) -> Vec<usize> {
    let mut seen: HashSet<&K> = HashSet::new();
    (0..k.len()).filter(|&i| seen.insert(&k[i])).collect()
}

/// A column of effects, standard errors or p-values as doubles. A logical column that is
/// missing throughout (what an empty column of a file is read as) is the same in the result
/// as a numeric one; any other type would give a matrix or vector of that type in R.
fn doubles(v: &Value, name: &str) -> Result<Vec<f64>, String> {
    match v {
        Value::Dbl(x, _) => Ok(x.clone()),
        Value::Lgl(x, _) if x.iter().all(|b| b.is_none()) => Ok(vec![NA_REAL; x.len()]),
        _ => Err(not_ported(&format!("a column {name} that is not numeric (double)"))),
    }
}

/// `mv_harmonise_data(exposure_dat, outcome_dat, harmonise_strictness)`: the warnings in their
/// order, and `mvdat` or the message the original stops with. `outcome_pval` is empty where the
/// original returns NULL (an outcome table without `pval.outcome`).
pub fn mv_harmonise_data(exposure_dat: &Frame, outcome_dat: &Frame, harmonise_strictness: i32) -> (Vec<String>, Result<MvDat, String>) {
    let mut warnings = Vec::new();
    let value = run(exposure_dat, outcome_dat, harmonise_strictness, &mut warnings);
    (warnings, value)
}

fn run(exposure_dat: &Frame, outcome_dat: &Frame, harmonise_strictness: i32, warnings: &mut Vec<String>) -> Result<MvDat, String> {
    // stopifnot(all(c(...) %in% names(exposure_dat))): the message is the call, cut by deparse
    let required = ["SNP", "id.exposure", "exposure", "effect_allele.exposure", "beta.exposure", "se.exposure", "pval.exposure"];
    if required.iter().any(|c| exposure_dat.get(c).is_none()) {
        return Err("all(c(\"SNP\", \"id.exposure\", \"exposure\", \"effect_allele.exposure\",  .... is not TRUE".to_string());
    }
    let numeric_name = |v: &Value, what: &str| match v {
        Value::Dbl(x, _) if x.iter().any(|d| !fast_base::is_na(*d)) => Err(not_ported(&format!("numeric (double) {what}"))),
        _ => Ok(()),
    };
    numeric_name(exposure_dat.get("SNP").unwrap(), "variant names (SNP)")?;
    numeric_name(exposure_dat.get("id.exposure").unwrap(), "exposure ids (id.exposure)")?;

    // dup <- duplicated(exposure_dat[, c("SNP", "id.exposure")])
    let pairs: Vec<(Key, Key)> = own_keys(exposure_dat.get("SNP").unwrap())?.into_iter().zip(own_keys(exposure_dat.get("id.exposure").unwrap())?).collect();
    let first = first_places(&pairs);
    let exposure_dat = if first.len() < pairs.len() {
        warnings.push(format!("{} duplicated SNP-exposure rows found in exposure_dat; keeping the first occurrence of each.", pairs.len() - first.len()));
        rows(exposure_dat, &first)
    } else { exposure_dat.clone() };

    // nexp <- length(unique(exposure_dat$id.exposure)): a missing id is an id
    let ids = own_keys(exposure_dat.get("id.exposure").unwrap())?;
    let nexp = first_places(&ids).len();
    if nexp <= 1 { return Err("nexp > 1 is not TRUE".to_string()); }

    // tab <- table(exposure_dat$SNP); keepsnp <- names(tab)[tab == nexp]: a missing name is not counted
    let snp_text = as_character(exposure_dat.get("SNP").unwrap())?;
    let mut count: HashMap<&str, usize> = HashMap::new();
    for s in snp_text.iter().flatten() { *count.entry(s.as_str()).or_insert(0) += 1; }
    let keepsnp: HashSet<&str> = count.iter().filter(|(_, &c)| c == nexp).map(|(s, _)| *s).collect();
    if keepsnp.is_empty() {
        return Err(format!("None of the SNPs in exposure_dat are present for all {nexp} exposures. mv_harmonise_data() only uses SNPs that have an effect for every exposure. Obtain exposure_dat with mv_extract_exposures() or mv_extract_exposures_local(), rather than by combining the output of extract_instruments() for each exposure, or check the overlap of SNPs between the exposures."));
    }
    let nkeep = keepsnp.len();

    // exposure_dat <- subset(exposure_dat, SNP %in% keepsnp). subset() looks for `keepsnp` among
    // the columns of the table first: a column of that name takes the place of the list.
    let kept: Vec<usize> = match exposure_dat.get("keepsnp") {
        Some(column) => {
            let snp = exposure_dat.get("SNP").unwrap();
            let to = rank(snp)?.max(rank(column)?);
            let found = match_first(&keys(snp, to)?, &keys(column, to)?);
            (0..found.len()).filter(|&i| found[i] > 0).collect()
        }
        None => (0..snp_text.len()).filter(|&i| snp_text[i].as_deref().map(|s| keepsnp.contains(s)).unwrap_or(false)).collect(),
    };
    let exposure_dat = rows(&exposure_dat, &kept);

    // subset(exposure_dat, id.exposure == exposure_dat$id.exposure[1]): `exposure_dat` too is
    // looked for among the columns first, and `$` of a column is an error. The subset is an
    // argument of harmonise_data(), which looks at it only after it has checked `action`.
    if exposure_dat.get("exposure_dat").is_some() {
        if !(1..=3).contains(&harmonise_strictness) { return Err("all(action %in% 1:3) is not TRUE".to_string()); }
        return Err("$ operator is invalid for atomic vectors".to_string());
    }
    let ids = own_keys(exposure_dat.get("id.exposure").unwrap())?;
    let first_exposure: Vec<usize> = match ids.first() {
        Some(k) if *k != Key::Na => (0..ids.len()).filter(|&i| ids[i] == *k).collect(),
        _ => Vec::new(),
    };
    let harmonised = harmonise_data_typed(&rows(&exposure_dat, &first_exposure), outcome_dat, &Value::dbl(vec![harmonise_strictness as f64]));
    warnings.extend(harmonised.warnings);
    let dat = match harmonised.value? { Value::Frame(f) => f, _ => unreachable!("harmonise_data returns a data frame") };
    if dat.nrow() == 0 {
        return Err(format!("None of the {nkeep} SNPs present for all exposures were found in outcome_dat. Check that outcome_dat was extracted for these SNPs, e.g. with extract_outcome_data(exposure_dat$SNP, ...)."));
    }
    let mr_keep: Vec<bool> = match dollar(&dat, "mr_keep") {
        Some(Value::Lgl(k, _)) => k.iter().map(|b| *b == Some(true)).collect(),
        _ => return Err(not_ported("a harmonised table without the logical column mr_keep")),
    };
    if !mr_keep.iter().any(|&b| b) {
        let distinct = first_places(&own_keys(dat.get("SNP").ok_or_else(|| not_ported("a harmonised table without SNP"))?)?).len();
        return Err(format!("None of the {distinct} SNPs present for all exposures and in outcome_dat were kept after harmonising the alleles (e.g. palindromic SNPs or SNPs with incompatible alleles can be removed). Check the alleles in exposure_dat and outcome_dat, and see the harmonise_strictness argument."));
    }
    // dat <- subset(dat, mr_keep); dat$SNP <- as.character(dat$SNP)
    let dat = rows(&dat, &(0..mr_keep.len()).filter(|&i| mr_keep[i]).collect::<Vec<_>>());
    let dat_snp = as_character(dat.get("SNP").unwrap())?;

    // tidyr::pivot_wider(exposure_dat, id_cols = "SNP", names_from = "id.exposure", names_sort = TRUE,
    // values_from = ...): the rows are the variants in their order of first appearance, the columns
    // the ids in increasing order, named by as.character() of the id (a missing id is "NA")
    let snp_keys = own_keys(exposure_dat.get("SNP").unwrap())?;
    let wide_rows = first_places(&snp_keys);
    let id_col = exposure_dat.get("id.exposure").unwrap();
    let id_first = first_places(&ids);
    let distinct_ids = take(id_col, &id_first);
    let sorted: Vec<usize> = order(&distinct_ids)?.into_iter().map(|i| id_first[i]).collect();
    let names: Vec<String> = as_character(&take(id_col, &sorted))?.into_iter().map(|s| s.unwrap_or_else(|| "NA".to_string())).collect();
    let dotdot = |s: &str| s == "..." || (s.len() > 2 && s.starts_with("..") && s[2..].bytes().all(|b| b.is_ascii_digit()));
    if names.iter().any(|s| dotdot(s)) { return Err(not_ported("an exposure id of the form ... or ..1")); }
    if first_places(&names).len() < names.len() { return Err("`spec$.name` must be unique.".to_string()); }
    if let Some(p) = names.iter().position(|s| s.is_empty()) {
        return Err(format!("Can't subset columns with `spec$.name`.\nx Subscript `spec$.name` can't contain the empty string.\nx It has an empty string at location {}.", p + 1));
    }
    if let Some(p) = names.iter().position(|s| s == "SNP") {
        return Err(format!("Names must be unique.\nx These names are duplicated:\n  * \"SNP\" at locations 1 and {}.\ni Use argument `names_repair` to specify repair strategy.", p + 2));
    }
    let row_of: HashMap<&Key, usize> = wide_rows.iter().enumerate().map(|(r, &i)| (&snp_keys[i], r)).collect();
    let col_of: HashMap<&Key, usize> = sorted.iter().enumerate().map(|(c, &i)| (&ids[i], c)).collect();
    let (nwide, k) = (wide_rows.len(), sorted.len());
    let wide = |column: &str| -> Result<Vec<f64>, String> {
        let v = doubles(exposure_dat.get(column).unwrap(), column)?;
        let mut m = vec![NA_REAL; nwide * k];                 // a variant without a row for an exposure is NA
        for i in 0..v.len() { m[col_of[&ids[i]] * nwide + row_of[&snp_keys[i]]] = v[i]; }
        Ok(m)
    };
    let beta = wide("beta.exposure")?;
    // exposure_beta <- subset(exposure_beta, SNP %in% dat$SNP): the columns of the wide table are
    // SNP and the ids, and an id `dat` hides the harmonised table
    if names.iter().any(|s| s == "dat") { return Err("$ operator is invalid for atomic vectors".to_string()); }
    let pval = wide("pval.exposure")?;
    let se = wide("se.exposure")?;
    let wide_snp: Vec<Option<String>> = wide_rows.iter().map(|&i| snp_text[kept[i]].clone()).collect();
    // index <- match(exposure_beta$SNP, dat$SNP); dat <- dat[index, ]
    let mut place: HashMap<&Option<String>, usize> = HashMap::new();
    for (i, s) in dat_snp.iter().enumerate() { place.entry(s).or_insert(i); }
    let in_dat: Vec<usize> = (0..nwide).filter(|&r| place.contains_key(&wide_snp[r])).collect();
    let index: Vec<usize> = in_dat.iter().map(|&r| place[&wide_snp[r]]).collect();
    let n = in_dat.len();
    if n == 0 { return Err(not_ported("a result without variants (the names of the harmonised variants differ in type from those of the exposures)")); }
    let dat = rows(&dat, &index);
    let matrix = |m: &[f64]| {
        let mut data = Vec::with_capacity(n * k);
        for c in 0..k { data.extend(in_dat.iter().map(|&r| m[c * nwide + r])); }
        Matrix::new(n, k, data)
    };
    // rownames(exposure_beta) <- dat$SNP
    let snp: Vec<String> = index.iter().map(|&i| dat_snp[i].clone().unwrap_or_else(|| "NA".to_string())).collect();

    // dat$beta.outcome and the like: `$` takes a column whose name begins with the name when no
    // column has the name, and gives NULL when there is none
    let outcome = |name: &str| -> Result<Vec<f64>, String> { match dollar(&dat, name) { Some(v) => doubles(v, name), None => Ok(Vec::new()) } };
    let (outcome_beta, outcome_se, outcome_pval) = (outcome("beta.outcome")?, outcome("se.outcome")?, outcome("pval.outcome")?);
    if outcome_beta.len() != n || outcome_se.len() != n { return Err(not_ported("a harmonised table without beta.outcome or se.outcome")); }

    // expname <- subset(exposure_dat, !duplicated(id.exposure), select = c(id.exposure, exposure))
    let two = |f: &Frame, a: &str, b: &str| -> Result<Frame, String> {
        let (Some(x), Some(y)) = (f.get(a), f.get(b)) else { return Err(format!("object '{}' not found", if f.get(a).is_none() { a } else { b })) };
        let first = first_places(&own_keys(x)?);
        rank(y)?;
        Ok(Frame { cols: vec![(a.to_string(), take(x, &first)), (b.to_string(), take(y, &first))], rownames: f.rownames.as_ref().map(|r| first.iter().map(|&i| r[i].clone()).collect()) })
    };
    let expname = two(&exposure_dat, "id.exposure", "exposure")?;
    let outname = two(outcome_dat, "id.outcome", "outcome")?;
    Ok(MvDat {
        exposure_beta: matrix(&beta), exposure_pval: matrix(&pval), exposure_se: matrix(&se),
        snp: Some(snp), id_exposure: names,
        outcome_beta, outcome_pval, outcome_se, expname, outname,
    })
}

/// `mvdat` as the list the original returns, in the form of the answer key: the eight elements
/// in the original's order, and after each matrix the names of its rows and of its columns
/// (`exposure_beta.rownames`, `exposure_beta.colnames`, ...), which `dump_lines` does not write.
pub fn mvdat_value(d: &MvDat) -> Value {
    let mut out: Vec<(String, Value)> = Vec::new();
    let texts = |v: &[String]| Value::str(v.to_vec());
    for (name, m) in [("exposure_beta", &d.exposure_beta), ("exposure_pval", &d.exposure_pval), ("exposure_se", &d.exposure_se)] {
        out.push((name.to_string(), Value::Dbl(m.data.clone(), Some(vec![m.nrow, m.ncol]))));
        out.push((format!("{name}.rownames"), match &d.snp { Some(s) => texts(s), None => Value::Null }));
        out.push((format!("{name}.colnames"), texts(&d.id_exposure)));
    }
    let n = d.exposure_beta.nrow;
    let vector = |v: &[f64]| if v.is_empty() && n > 0 { Value::Null } else { Value::dbl(v.to_vec()) };
    out.push(("outcome_beta".to_string(), vector(&d.outcome_beta)));
    out.push(("outcome_pval".to_string(), vector(&d.outcome_pval)));
    out.push(("outcome_se".to_string(), vector(&d.outcome_se)));
    out.push(("expname".to_string(), Value::Frame(d.expname.clone())));
    out.push(("outname".to_string(), Value::Frame(d.outname.clone())));
    Value::List(out)
}
