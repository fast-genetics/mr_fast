// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `harmonise_data` of TwoSampleMR 0.7.14, statement for statement: R/harmonise.R
//! (`harmonise_data`, `harmonise_cleanup_variables`, `harmonise`, `harmonise_22`,
//! `harmonise_21`, `harmonise_12`, `harmonise_11`, `recode_indels_22`, `recode_indels_21`,
//! `recode_indels_12`, `flip_alleles`, `check_palindromic`, `check_required_columns`).
//! The data frame operations of R it runs through are in `frame_ops`.
//!
//! The result is the data frame the original returns, every column with its type. The `log`
//! attribute and the messages are not kept; warnings and errors are.
//!
//! The reference platform runs R in the C locale, where `toupper`, `nchar` and `chartr` work
//! on bytes and leave everything outside ASCII alone. So does this.
use crate::frame_ops::{as_character, as_numeric, dollar, drop_col, merge, na_at, order, own_keys, rbind, set_col, take, take_rows, Key};
use crate::mr::{note, Corrected};
use fast_base::{Frame, Outcome, Value};
use mr_fixes::{Fixes, HARMONISE_COLUMN_NAMES, HARMONISE_TEXT_ALLELES};
use std::collections::HashMap;

type Str = Option<String>;

/// `harmonise_data(exposure_dat, outcome_dat, action)` with `action` given as R numbers
/// (doubles), which is what `action = 2` or `action = c(1, 3)` are in R. The column `action`
/// of the result has the type of the argument: see `harmonise_data_typed` for integers.
pub fn harmonise_data(exposure: &Frame, outcome: &Frame, action: &[i32]) -> Outcome {
    harmonise_data_typed(exposure, outcome, &Value::dbl(action.iter().map(|&a| a as f64).collect()))
}

/// The same with `action` as an R vector: `Value::Int` for `action = 2L` or `1:3`,
/// `Value::Dbl` for `action = 2`.
pub fn harmonise_data_typed(exposure: &Frame, outcome: &Frame, action: &Value) -> Outcome {
    harmonise_data_fixes(exposure, outcome, action, Fixes::none()).outcome
}

/// `harmonise_data` with the changes of the default mode that `fixes` holds; with
/// `Fixes::none()` it is `harmonise_data_typed`.
///
/// * `harmonise-column-names`: `harmonise` reads its own columns `remove`, `palindromic` and
///   `ambiguous` after a merge with the input, where an input column of the same name has
///   renamed them (see `harmonise`). With the change it reads its own.
/// * `harmonise-text-alleles`: an allele column that was read as logical values (every allele
///   of the column `T`, or `F`, `TRUE`, `FALSE`) is the text `T` and `F`, not `TRUE` and `FALSE`.
pub fn harmonise_data_fixes(exposure: &Frame, outcome: &Frame, action: &Value, fixes: Fixes) -> Corrected {
    let (mut warnings, mut notes) = (Vec::new(), Vec::new());
    let value = run(exposure, outcome, action, fixes, &mut warnings, &mut notes).map(Value::Frame);
    Corrected { outcome: Outcome { warnings, value }, notes, layout: None }
}

fn check_required_columns(dat: &Frame, kind: &str) -> Result<(), String> {
    let mut required = vec!["SNP".to_string()];
    for p in ["id.", "", "beta.", "se.", "effect_allele.", "other_allele."] { required.push(format!("{p}{kind}")); }
    let missing: Vec<String> = required.into_iter().filter(|c| dat.get(c).is_none()).collect();
    if missing.is_empty() { Ok(()) } else { Err(format!("The following required columns are missing from {kind}: {}", missing.join(", "))) }
}

/// The distinct values of a column in their order of first appearance (0-based places).
fn first_places(k: &[Key]) -> Vec<usize> {
    let mut seen: HashMap<&Key, ()> = HashMap::new();
    (0..k.len()).filter(|&i| seen.insert(&k[i], ()).is_none()).collect()
}

fn run(exposure: &Frame, outcome: &Frame, action: &Value, fixes: Fixes, warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<Frame, String> {
    // stopifnot(all(action %in% 1:3))
    let in_1_3 = match action {
        Value::Int(a, _) => a.iter().all(|x| matches!(x, Some(1..=3))),
        Value::Dbl(a, _) => a.iter().all(|&x| x == 1.0 || x == 2.0 || x == 3.0),
        _ => false,
    };
    if !in_1_3 { return Err("all(action %in% 1:3) is not TRUE".to_string()); }
    check_required_columns(exposure, "exposure")?;
    check_required_columns(outcome, "outcome")?;
    let mut res = merge(outcome, exposure, "SNP", warnings)?;
    let id_places = match dollar(&res, "id.outcome") { Some(v) => first_places(&own_keys(v)?), None => Vec::new() };
    let ncombinations = id_places.len();
    let action = if action.len() == 1 {
        take(action, &vec![0; ncombinations])
    } else if action.len() != ncombinations {
        return Err("Action argument must be of length 1 (where the same action will be used for all outcomes), or number of unique id.outcome values (where each outcome will use a different action value)".to_string());
    } else { action.clone() };

    harmonise_cleanup_variables(&mut res, fixes, warnings, notes)?;
    if res.nrow() == 0 { return Ok(res); }

    // d <- data.frame(id.outcome = unique(res.tab$id.outcome), action = action); merge by id.outcome
    let mut d = Frame::new();
    if let Some(v) = dollar(&res, "id.outcome") { d.push("id.outcome", take(v, &id_places)); }
    d.push("action", action);
    let res = merge(&res, &d, "id.outcome", warnings)?;

    // combs: the pairs of id.exposure and id.outcome in their order of first appearance
    let ide = own_keys(res.get("id.exposure").ok_or("object 'id.exposure' not found")?)?;
    let ido = own_keys(res.get("id.outcome").ok_or("object 'id.outcome' not found")?)?;
    let pairs: Vec<(Key, Key)> = ide.iter().cloned().zip(ido.iter().cloned()).collect();
    let mut seen: HashMap<&(Key, Key), ()> = HashMap::new();
    let combs: Vec<usize> = (0..pairs.len()).filter(|&i| seen.insert(&pairs[i], ()).is_none()).collect();

    let mr_cols = ["beta.exposure", "beta.outcome", "se.exposure", "se.outcome"];
    let mut fix_tab: Vec<Frame> = Vec::new();
    for &c in &combs {
        // subset(): a row whose id is NA is in no pair
        let rows: Vec<usize> = if pairs[c].0 == Key::Na || pairs[c].1 == Key::Na { Vec::new() } else { (0..pairs.len()).filter(|&i| pairs[i] == pairs[c]).collect() };
        let x = take_rows(&res, &rows);
        // x$action[1]: NULL when the name is ambiguous (an input column called action)
        let act: Option<Option<f64>> = dollar(&x, "action").map(|v| match v {
            Value::Dbl(a, _) => a.first().copied().filter(|a| !a.is_nan()),
            Value::Int(a, _) => a.first().copied().flatten().map(|a| a as f64),
            _ => None,
        });
        let mut own: Vec<String> = Vec::new();
        let harmonised = harmonise(x, 0.08, act, fixes, warnings, &mut own);
        if !own.is_empty() {
            let id = |k: &Key| match k { Key::Na => "NA".to_string(), Key::S(s) => s.clone(), Key::I(i) => i.to_string(), Key::D(d) => f64::from_bits(*d).to_string() };
            let pair = format!(" (id.exposure {}, id.outcome {})", id(&pairs[c].0), id(&pairs[c].1));
            notes.extend(own.into_iter().map(|n| n + &pair));
        }
        let mut x = harmonised?;
        if mr_cols.iter().any(|c| x.get(c).is_none()) { return Err("undefined columns selected".to_string()); }
        let n = x.nrow();
        let incomplete: Vec<bool> = (0..n).map(|i| mr_cols.iter().any(|c| na_at(x.get(c).unwrap(), i))).collect();
        match x.cols.iter_mut().find(|(c, _)| c == "mr_keep") {
            Some((_, Value::Lgl(k, _))) => for i in 0..n { if incomplete[i] { k[i] = Some(false); } },
            _ => unreachable!(),
        }
        // the log sums x$proxy.outcome when there is such a column
        if let Some(Value::Str(..)) = dollar(&x, "proxy.outcome") { return Err("invalid 'type' (character) of argument".to_string()); }
        fix_tab.push(x);
    }
    let mut fix_tab = rbind(&fix_tab)?;
    if fix_tab.get("samplesize.outcome").is_none() {
        let n = fix_tab.nrow();
        set_col(&mut fix_tab, "samplesize.outcome", Value::Lgl(vec![None; n], None))?;
    }
    Ok(fix_tab)
}

fn upper(s: Vec<Str>) -> Vec<Str> { s.into_iter().map(|x| x.map(|x| x.to_ascii_uppercase())).collect() }

fn harmonise_cleanup_variables(res: &mut Frame, fixes: Fixes, warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<(), String> {
    let coercion = "NAs introduced by coercion";
    for name in ["beta.exposure", "beta.outcome", "eaf.exposure"] {
        let mut warned = false;
        let v = match dollar(res, name) { Some(v) => as_numeric(v, &mut warned)?, None => Vec::new() };
        if warned { warnings.push(coercion.to_string()); }
        set_col(res, name, Value::dbl(v))?;
    }
    // eaf.outcome: "NR" and "NR " are missing values
    let eaf = match dollar(res, "eaf.outcome") {
        Some(Value::Str(s, _)) => Value::Str(s.iter().map(|x| match x.as_deref() { Some("NR") | Some("NR ") => None, _ => x.clone() }).collect(), None),
        Some(v) => v.clone(),
        None => Value::Null,
    };
    let mut warned = false;
    let v = as_numeric(&eaf, &mut warned)?;
    if eaf == Value::Null { set_col(res, "eaf.outcome", Value::Lgl(Vec::new(), None))?; }
    if warned { warnings.push(coercion.to_string()); }
    set_col(res, "eaf.outcome", Value::dbl(v))?;

    for name in ["effect_allele.exposure", "other_allele.exposure", "effect_allele.outcome", "other_allele.outcome"] {
        let v = match dollar(res, name) {
            // toupper(as.character(TRUE)) is "TRUE"; the allele that was read is T
            Some(Value::Lgl(b, _)) if fixes.has(HARMONISE_TEXT_ALLELES) && b.iter().any(|x| x.is_some()) => {
                notes.push(note(HARMONISE_TEXT_ALLELES, &format!("the column {name} was read as logical values and is taken as the alleles T and F; the original harmonises the words TRUE and FALSE")));
                b.iter().map(|x| x.map(|x| if x { "T" } else { "F" }.to_string())).collect()
            }
            Some(v) => upper(as_character(v)?),
            None => Vec::new(),
        };
        set_col(res, name, Value::Str(v, None))?;
    }
    if let Some((_, Value::Str(s, _))) = res.cols.iter_mut().find(|(c, _)| c == "other_allele.outcome") {
        for x in s.iter_mut() { if x.as_deref() == Some("") { *x = None; } }
    }
    Ok(())
}

fn check_palindromic(a1: &str, a2: &str) -> bool {
    (a1 == "T" && a2 == "A") || (a1 == "A" && a2 == "T") || (a1 == "G" && a2 == "C") || (a1 == "C" && a2 == "G")
}

/// chartr("ACGTacgt", "TGCAtgca", x)
fn flip_alleles(x: &str) -> String {
    x.chars().map(|c| match c { 'A' => 'T', 'C' => 'G', 'G' => 'C', 'T' => 'A', 'a' => 't', 'c' => 'g', 'g' => 'c', 't' => 'a', o => o }).collect()
}

/// `x * -1` and `1 - x`. A missing value stays the missing value it was.
fn negate(x: f64) -> f64 { if x.is_nan() { x } else { x * -1.0 } }
fn one_minus(x: f64) -> f64 { if x.is_nan() { x } else { 1.0 - x } }
fn half_if_na(x: f64) -> f64 { if x.is_nan() { 0.5 } else { x } }

/// One row of the data frame the `harmonise_xx` functions return.
struct Row {
    place: usize,
    a1: String, a2: Str, b1: String, b2: Str,
    beta_a: f64, beta_b: f64, f_a: f64, f_b: f64,
    remove: bool, palindromic: bool, ambiguous: bool,
}

fn recode_indels_22(a1: &mut String, a2: &mut String, b1: &mut String, b2: &mut String) -> bool {
    let (nca1, nca2, ncb1, ncb2) = (a1.len(), a2.len(), b1.len(), b2.len());
    if nca1 > nca2 && b1 == "I" && b2 == "D" { *b1 = a1.clone(); *b2 = a2.clone(); }
    if nca1 < nca2 && b1 == "I" && b2 == "D" { *b1 = a2.clone(); *b2 = a1.clone(); }
    if nca1 > nca2 && b1 == "D" && b2 == "I" { *b1 = a2.clone(); *b2 = a1.clone(); }
    if nca1 < nca2 && b1 == "D" && b2 == "I" { *b1 = a1.clone(); *b2 = a2.clone(); }
    if ncb1 > ncb2 && a1 == "I" && a2 == "D" { *a1 = b1.clone(); *a2 = b2.clone(); }
    if ncb1 < ncb2 && a1 == "I" && a2 == "D" { *a2 = b1.clone(); *a1 = b2.clone(); }
    if ncb1 > ncb2 && a1 == "D" && a2 == "I" { *a2 = b1.clone(); *a1 = b2.clone(); }
    if ncb1 < ncb2 && a1 == "D" && a2 == "I" { *a1 = b1.clone(); *a2 = b2.clone(); }
    let mut keep = true;
    if nca1 > 1 && nca1 == nca2 && (b1 == "D" || b1 == "I") { keep = false; }
    if ncb1 > 1 && ncb1 == ncb2 && (a1 == "D" || a1 == "I") { keep = false; }
    if a1 == a2 { keep = false; }
    if b1 == b2 { keep = false; }
    keep
}

fn recode_indels_21(a1: &str, a2: &str, b1: &mut String, b2: &mut Str) -> bool {
    let (nca1, nca2) = (a1.len(), a2.len());
    if nca1 > nca2 && b1 == "I" { *b1 = a1.to_string(); *b2 = Some(a2.to_string()); }
    if nca1 < nca2 && b1 == "I" { *b1 = a2.to_string(); *b2 = Some(a1.to_string()); }
    if nca1 > nca2 && b1 == "D" { *b1 = a2.to_string(); *b2 = Some(a1.to_string()); }
    if nca1 < nca2 && b1 == "D" { *b1 = a1.to_string(); *b2 = Some(a2.to_string()); }
    let mut keep = true;
    if a1 == "I" && a2 == "D" { keep = false; }
    if a1 == "D" && a2 == "I" { keep = false; }
    if nca1 > 1 && nca1 == nca2 && (b1 == "D" || b1 == "I") { keep = false; }
    if a1 == a2 { keep = false; }
    keep
}

fn recode_indels_12(a1: &mut String, a2: &mut Str, b1: &str, b2: &str) -> bool {
    let (ncb1, ncb2) = (b1.len(), b2.len());
    if ncb1 > ncb2 && a1 == "I" { *a1 = b1.to_string(); *a2 = Some(b2.to_string()); }
    if ncb1 < ncb2 && a1 == "I" { *a2 = Some(b1.to_string()); *a1 = b2.to_string(); }
    if ncb1 > ncb2 && a1 == "D" { *a2 = Some(b1.to_string()); *a1 = b2.to_string(); }
    if ncb1 < ncb2 && a1 == "D" { *a1 = b1.to_string(); *a2 = Some(b2.to_string()); }
    let mut keep = true;
    if b1 == "I" && b2 == "D" { keep = false; }
    if b1 == "D" && b2 == "I" { keep = false; }
    if ncb1 > 1 && ncb1 == ncb2 && (a1 == "D" || a1 == "I") { keep = false; }
    if b1 == b2 { keep = false; }
    keep
}

/// The statements of `harmonise_22` are element by element, so they are run here for one
/// variant, in their order.
#[allow(clippy::too_many_arguments)]
fn harmonise_22(place: usize, mut a1: String, mut a2: String, mut b1: String, mut b2: String, beta_a: f64, mut beta_b: f64, f_a: f64, mut f_b: f64, tolerance: f64, action: f64) -> Row {
    let indel = a1.len() > 1 || a2.len() > 1 || a1 == "D" || a1 == "I";
    let keep = if indel { recode_indels_22(&mut a1, &mut a2, &mut b1, &mut b2) } else { true };
    // if B's alleles are the wrong way round then swap
    if a1 == b2 && a2 == b1 { std::mem::swap(&mut b1, &mut b2); beta_b = negate(beta_b); f_b = one_minus(f_b); }
    let status1 = a1 == b1 && a2 == b2;
    let palindromic = check_palindromic(&a1, &a2);
    // if not palindromic and the alleles do not match then try flipping
    if !palindromic && !status1 { b1 = flip_alleles(&b1); b2 = flip_alleles(&b2); }
    // and swapping (the original tests every variant here, not only those just flipped)
    if a1 == b2 && a2 == b1 { std::mem::swap(&mut b1, &mut b2); beta_b = negate(beta_b); f_b = one_minus(f_b); }
    let status1 = a1 == b1 && a2 == b2;
    let mut remove = !status1;
    if indel && !keep { remove = true; }
    let (minf, maxf) = (0.5 - tolerance, 0.5 + tolerance);
    let (tf_a, tf_b) = (half_if_na(f_a), half_if_na(f_b));
    let ambiguous_a = tf_a > minf && tf_a < maxf;
    let ambiguous_b = tf_b > minf && tf_b < maxf;
    if action == 2.0 {
        let status2 = ((tf_a < 0.5 && tf_b > 0.5) || (tf_a > 0.5 && tf_b < 0.5)) && palindromic;
        if status2 && !remove { beta_b = negate(beta_b); f_b = one_minus(f_b); }
    }
    Row { place, a1, a2: Some(a2), b1, b2: Some(b2), beta_a, beta_b, f_a, f_b, remove, palindromic, ambiguous: (ambiguous_a || ambiguous_b) && palindromic }
}

#[allow(clippy::too_many_arguments)]
fn harmonise_21(place: usize, a1: String, a2: String, mut b1: String, beta_a: f64, mut beta_b: f64, f_a: f64, mut f_b: f64, tolerance: f64) -> Row {
    let mut b2: Str = None;
    let mut ambiguous = false;
    let palindromic = check_palindromic(&a1, &a2);
    let mut remove = palindromic;
    let indel = a1.len() > 1 || a2.len() > 1 || a1 == "D" || a1 == "I";
    if indel && !recode_indels_21(&a1, &a2, &mut b1, &mut b2) { remove = true; }
    let status1 = a1 == b1;
    let (minf, maxf) = (0.5 - tolerance, 0.5 + tolerance);
    let (tf_a, tf_b) = (half_if_na(f_a), half_if_na(f_b));
    let freq_similar1 = (tf_a < minf && tf_b < minf) || (tf_a > maxf && tf_b > maxf);
    if status1 && !freq_similar1 { ambiguous = true; }
    if status1 { b2 = Some(a2.clone()); }
    let to_swap = a2 == b1;
    let freq_similar2 = (tf_a < minf && tf_b > maxf) || (tf_a > maxf && tf_b < minf);
    if to_swap && !freq_similar2 { ambiguous = true; }
    if to_swap { b2 = Some(b1.clone()); b1 = a1.clone(); beta_b = negate(beta_b); f_b = one_minus(f_b); }
    let to_flip = a1 != b1 && a2 != b1;
    if to_flip { ambiguous = true; b1 = flip_alleles(&b1); }
    if a1 == b1 { b2 = Some(a2.clone()); }
    if a2 == b1 { b2 = Some(b1.clone()); b1 = a1.clone(); beta_b = negate(beta_b); f_b = one_minus(f_b); }
    Row { place, a1, a2: Some(a2), b1, b2, beta_a, beta_b, f_a, f_b, remove, palindromic, ambiguous: ambiguous || palindromic }
}

#[allow(clippy::too_many_arguments)]
fn harmonise_12(place: usize, mut a1: String, mut b1: String, mut b2: String, mut beta_a: f64, mut beta_b: f64, mut f_a: f64, mut f_b: f64, tolerance: f64) -> Row {
    let mut a2: Str = None;
    let mut ambiguous = false;
    let palindromic = check_palindromic(&b1, &b2);
    let mut remove = palindromic;
    let indel = b1.len() > 1 || b2.len() > 1 || b1 == "D" || b1 == "I";
    if indel && !recode_indels_12(&mut a1, &mut a2, &b1, &b2) { remove = true; }
    let status1 = a1 == b1;
    let (minf, maxf) = (0.5 - tolerance, 0.5 + tolerance);
    let (tf_a, tf_b) = (half_if_na(f_a), half_if_na(f_b));
    let freq_similar1 = (tf_a < minf && tf_b < minf) || (tf_a > maxf && tf_b > maxf);
    if status1 && !freq_similar1 { ambiguous = true; }
    if status1 { a2 = Some(b2.clone()); }
    let to_swap = a1 == b2;
    let freq_similar2 = (tf_a < minf && tf_b > maxf) || (tf_a > maxf && tf_b < minf);
    if to_swap && !freq_similar2 { ambiguous = true; }
    if to_swap { a2 = Some(a1.clone()); a1 = b1.clone(); beta_a = negate(beta_a); f_a = one_minus(f_a); }
    let to_flip = a1 != b1 && a1 != b2;
    if to_flip { ambiguous = true; a1 = flip_alleles(&a1); }
    if a1 == b1 { a2 = Some(b2.clone()); }
    if b2 == a1 { b2 = b1.clone(); b1 = a1.clone(); beta_b = negate(beta_b); f_b = one_minus(f_b); }
    Row { place, a1, a2, b1, b2: Some(b2), beta_a, beta_b, f_a, f_b, remove, palindromic, ambiguous: ambiguous || palindromic }
}

fn harmonise_11(place: usize, a1: String, b1: String, beta_a: f64, beta_b: f64, f_a: f64, f_b: f64, tolerance: f64) -> Row {
    let status1 = a1 == b1;
    let (minf, maxf) = (0.5 - tolerance, 0.5 + tolerance);
    let (tf_a, tf_b) = (half_if_na(f_a), half_if_na(f_b));
    let freq_similar1 = (tf_a < minf && tf_b < minf) || (tf_a > maxf && tf_b > maxf);
    Row { place, a1, a2: None, b1, b2: None, beta_a, beta_b, f_a, f_b, remove: !status1, palindromic: false, ambiguous: status1 && !freq_similar1 }
}

fn strs(f: &Frame, name: &str) -> Vec<Str> { match f.get(name) { Some(Value::Str(s, _)) => s.clone(), _ => unreachable!("{name} is a character column after the cleanup") } }
fn dbls(f: &Frame, name: &str) -> Vec<f64> { match f.get(name) { Some(Value::Dbl(s, _)) => s.clone(), _ => unreachable!("{name} is a numeric column after the cleanup") } }
fn flags(d: &Frame, name: &str) -> Option<Vec<bool>> {
    match dollar(d, name) { Some(Value::Lgl(v, _)) => Some(v.iter().map(|x| *x == Some(true)).collect()), _ => None }
}

/// `harmonise(dat, tolerance, action)`. `action` is None when `x$action` is NULL in the
/// original, Some(None) when it is NA.
///
/// `harmonise-column-names`: the original builds a table `d` with the columns `remove`,
/// `palindromic` and `ambiguous`, merges it with the rest of the input (`merge(d, dat, by =
/// "SNP")`) and then reads `d$remove`, `d$palindromic`, `d$ambiguous`. When the input has a
/// column of one of these names, the merge has renamed the function's own to `remove.x`, and
/// `d$remove` is NULL (two columns begin with `remove`), so that no variant is left out for
/// it. With the change the function's own column is read, under the name the merge gave it.
fn harmonise(mut dat: Frame, tolerance: f64, action: Option<Option<f64>>, fixes: Fixes, warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<Frame, String> {
    let n = dat.nrow();
    let snp_col = dat.get("SNP").unwrap().clone();
    set_col(&mut dat, "orig_SNP", snp_col.clone())?;
    // SNP_index := seq_len(.N), by = "SNP"
    let snp_keys = own_keys(&snp_col)?;
    let mut count: HashMap<&Key, i32> = HashMap::new();
    let snp_index: Vec<i32> = snp_keys.iter().map(|k| { let c = count.entry(k).or_insert(0); *c += 1; *c }).collect();
    // `:=` keeps the type of a column SNP_index that is already there (an input column)
    let was_double = matches!(dat.get("SNP_index"), Some(Value::Dbl(..)));
    let index_col = match dat.get("SNP_index") {
        Some(Value::Lgl(..)) => {
            // one warning for each SNP that occurs more than once, in their order of first appearance
            let mut group: Vec<&Key> = Vec::new();
            for k in &snp_keys { if !group.contains(&k) { group.push(k); } }
            for (g, k) in group.iter().enumerate() {
                if count[*k] > 1 { warnings.push(format!("Group {} column 'SNP_index': 2 (type 'integer') at RHS position 2 taken as TRUE when assigning to type 'logical'", g + 1)); }
            }
            Value::lgl(vec![true; n])
        }
        Some(Value::Dbl(..)) => Value::int(snp_index.clone()),      // made numeric below, after the names are pasted
        Some(Value::Str(..)) => Value::str(snp_index.iter().map(|i| i.to_string()).collect::<Vec<_>>()),
        _ => Value::int(snp_index.clone()),
    };
    set_col(&mut dat, "SNP_index", index_col)?;
    // paste0(dat$SNP, "_", dat$SNP_index): a missing name is pasted as NA
    let index_text = as_character(dat.get("SNP_index").unwrap())?;
    let snp: Vec<String> = as_character(&snp_col)?.into_iter().zip(index_text).map(|(s, i)| format!("{}_{}", s.unwrap_or_else(|| "NA".to_string()), i.unwrap())).collect();
    set_col(&mut dat, "SNP", Value::str(snp.clone()))?;
    if was_double { set_col(&mut dat, "SNP_index", Value::dbl(snp_index.iter().map(|&i| i as f64).collect()))?; }
    let (a1, a2) = (strs(&dat, "effect_allele.exposure"), strs(&dat, "other_allele.exposure"));
    let (b1, b2) = (strs(&dat, "effect_allele.outcome"), strs(&dat, "other_allele.outcome"));
    let (beta_a, beta_b) = (dbls(&dat, "beta.exposure"), dbls(&dat, "beta.outcome"));
    let (f_a, f_b) = (dbls(&dat, "eaf.exposure"), dbls(&dat, "eaf.outcome"));
    for c in ["effect_allele.exposure", "other_allele.exposure", "effect_allele.outcome", "other_allele.outcome", "beta.exposure", "beta.outcome", "eaf.exposure", "eaf.outcome"] { drop_col(&mut dat, c); }

    let class = |i: usize| -> Option<u8> {
        if a1[i].is_none() || b1[i].is_none() { return None; }
        Some(match (a2[i].is_some(), b2[i].is_some()) { (true, true) => 22, (true, false) => 21, (false, true) => 12, (false, false) => 11 })
    };
    let any22 = (0..n).any(|i| class(i) == Some(22));
    let none = (0..n).all(|i| class(i).is_none());
    // harmonise_22 is the only one that looks at action
    let act = match action {
        Some(Some(a)) => a,
        None if any22 || !none => return Err("argument is of length zero".to_string()),
        Some(None) if any22 || !none => return Err("missing value where TRUE/FALSE needed".to_string()),
        _ => 0.0,
    };
    // with no variant in any of the four the original stops when it puts the log together
    if none { return Err("arguments imply differing number of rows: 1, 0".to_string()); }

    // d <- rbind(d21, d22, d12, d11)
    let mut rows: Vec<Row> = Vec::new();
    for want in [21u8, 22, 12, 11] {
        for i in (0..n).filter(|&i| class(i) == Some(want)) {
            let (x1, y1) = (a1[i].clone().unwrap(), b1[i].clone().unwrap());
            rows.push(match want {
                22 => harmonise_22(i, x1, a2[i].clone().unwrap(), y1, b2[i].clone().unwrap(), beta_a[i], beta_b[i], f_a[i], f_b[i], tolerance, act),
                21 => harmonise_21(i, x1, a2[i].clone().unwrap(), y1, beta_a[i], beta_b[i], f_a[i], f_b[i], tolerance),
                12 => harmonise_12(i, x1, y1, b2[i].clone().unwrap(), beta_a[i], beta_b[i], f_a[i], f_b[i], tolerance),
                _ => harmonise_11(i, x1, y1, beta_a[i], beta_b[i], f_a[i], f_b[i], tolerance),
            });
        }
    }
    // the other alleles are a logical column (all NA) when no variant has two alleles on either side
    let only11 = (0..n).all(|i| matches!(class(i), None | Some(11)));
    let other = |v: Vec<Str>| if only11 { Value::Lgl(vec![None; v.len()], None) } else { Value::Str(v, None) };
    let mut d = Frame::new();
    d.push("SNP", Value::str(rows.iter().map(|r| snp[r.place].clone()).collect::<Vec<_>>()));
    d.push("effect_allele.exposure", Value::str(rows.iter().map(|r| r.a1.clone()).collect::<Vec<_>>()));
    d.push("other_allele.exposure", other(rows.iter().map(|r| r.a2.clone()).collect()));
    d.push("effect_allele.outcome", Value::str(rows.iter().map(|r| r.b1.clone()).collect::<Vec<_>>()));
    d.push("other_allele.outcome", other(rows.iter().map(|r| r.b2.clone()).collect()));
    d.push("beta.exposure", Value::dbl(rows.iter().map(|r| r.beta_a).collect()));
    d.push("beta.outcome", Value::dbl(rows.iter().map(|r| r.beta_b).collect()));
    d.push("eaf.exposure", Value::dbl(rows.iter().map(|r| r.f_a).collect()));
    d.push("eaf.outcome", Value::dbl(rows.iter().map(|r| r.f_b).collect()));
    d.push("remove", Value::lgl(rows.iter().map(|r| r.remove).collect()));
    d.push("palindromic", Value::lgl(rows.iter().map(|r| r.palindromic).collect()));
    d.push("ambiguous", Value::lgl(rows.iter().map(|r| r.ambiguous).collect()));

    // the names of the three that the input holds too: the merge gives the function's own `.x`
    let taken: Vec<&str> = ["remove", "palindromic", "ambiguous"].into_iter().filter(|c| dat.get(c).is_some()).collect();
    let mut d = merge(&d, &dat, "SNP", warnings)?;
    let orig = d.get("orig_SNP").unwrap().clone();
    set_col(&mut d, "SNP", orig)?;
    drop_col(&mut d, "orig_SNP");
    // d <- d[order(d$id.outcome), ]
    let ord = match dollar(&d, "id.outcome") { Some(v) => order(v)?, None => Vec::new() };
    let mut d = take_rows(&d, &ord);
    let m = d.nrow();
    // d$remove and the like are NULL when an input column of that name made the name ambiguous;
    // the condition then has length 0 and nothing is set
    let keep = |own: bool| -> Result<Vec<bool>, String> {
        let flag = |name: &str| if own && taken.contains(&name) { flags(&d, &format!("{name}.x")) } else { flags(&d, name) };
        let (remove, palindromic, ambiguous) = (flag("remove"), flag("palindromic"), flag("ambiguous"));
        let mut mr_keep = vec![true; m];
        let mut unset = |parts: &[&Option<Vec<bool>>]| {
            if parts.iter().all(|p| p.is_some()) { for i in 0..m { if parts.iter().any(|p| p.as_ref().unwrap()[i]) { mr_keep[i] = false; } } }
        };
        if act == 3.0 {
            unset(&[&palindromic, &remove, &ambiguous]);
            // any(d$ambiguous & !d$palindromic) with d$palindromic NULL
            if palindromic.is_none() { return Err("invalid argument type".to_string()); }
        }
        if act == 2.0 { unset(&[&remove, &ambiguous]); }
        if act == 1.0 { unset(&[&remove]); }
        Ok(mr_keep)
    };
    let mr_keep = if fixes.has(HARMONISE_COLUMN_NAMES) && !taken.is_empty() {
        let (with, without) = (keep(true)?, keep(false));
        let names = taken.join(", ");
        match without {
            Ok(k) if k == with => {}
            Ok(k) => notes.push(note(HARMONISE_COLUMN_NAMES, &format!("the input has a column named {names}; {} variant(s) that the original keeps for that reason are not kept", (0..m).filter(|&i| k[i] && !with[i]).count()))),
            Err(e) => notes.push(note(HARMONISE_COLUMN_NAMES, &format!("the input has a column named {names}; the original stops here ({e})"))),
        }
        with
    } else { keep(false)? };
    set_col(&mut d, "mr_keep", Value::lgl(mr_keep))?;
    Ok(d)
}
