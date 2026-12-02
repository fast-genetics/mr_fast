// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! TwoSampleMR's multivariable functions `mv_multiple`, `mv_residual`, `mv_ivw` and `mv_basic`
//! on the list `mvdat` that `mv_harmonise_data` builds. Follows TwoSampleMR 0.7.14,
//! R/multivariable_mr.R, statement by statement, and of R 4.3.3 what these statements run
//! through besides `lm` and `summary.lm` (which are in `mr_rstats`):
//! src/library/stats/src/model.c (`modelframe`: the check of variable lengths),
//! src/library/stats/R/nafns.R (`na.omit.data.frame`, which stops on a matrix without columns),
//! src/main/subassign.c (`VectorAssign`, `MatrixAssign`: missing values in a subscript, and the
//! recycling of a replacement), src/main/array.c (`DropDims`: which names a dropped matrix
//! keeps), src/library/base/R/dataframe.R (`data.frame`, `as.data.frame.vector`,
//! `[.data.frame`), src/main/unique.c (`make.unique`), src/library/base/R/merge.R
//! (`merge.data.frame`) and src/main/util.c (`do_merge`, `isort_with_index`).
//!
//! The four functions return what the originals return, in the form of the answer key: the
//! table `result`, `marginal_outcome` where the original has it, and for `mv_ivw` and
//! `mv_basic` the data and the labels of the plots they always make. `plots = TRUE` of
//! `mv_multiple` and `mv_residual` is not ported.
//!
//! `mv_harmonise_data` itself, which builds the list from an exposure table and an outcome
//! table, is in `harmonise`.
//!
//! The default mode (step 7): `mv_multiple_fixes`, `mv_residual_fixes`, `mv_ivw_fixes` and
//! `mv_basic_fixes` take the set of changes and return, beside what the original returns, the
//! messages `mr_fast: <name>: ...` of the changes that altered this call. With `Fixes::none()`
//! they are the functions above, bit for bit. The changes are described in `Switches`.
use mr_base::{Frame, Outcome, Value, NA_REAL};
use mr_fixes::{Fix, Fixes};
use mr_plink::rnum;
use mr_rlib::nmath::pnorm;
use mr_rstats::linalg::Matrix;
use mr_rstats::stats::{lm, summary_lm, Lm, SummaryLm};

pub mod harmonise;
pub use harmonise::{mv_harmonise_data, mvdat_value};

/// The list `mvdat` of `mv_harmonise_data`.
#[derive(Clone, Debug)]
pub struct MvDat {
    /// One row per variant, one column per exposure.
    pub exposure_beta: Matrix,
    pub exposure_pval: Matrix,
    pub exposure_se: Matrix,
    /// The row names of the three matrices (the variants), if they have any.
    pub snp: Option<Vec<String>>,
    /// The column names of the three matrices (`id.exposure`).
    pub id_exposure: Vec<String>,
    pub outcome_beta: Vec<f64>,
    pub outcome_pval: Vec<f64>,
    pub outcome_se: Vec<f64>,
    /// The columns `id.exposure` and `exposure`, one row per exposure.
    pub expname: Frame,
    /// The columns `id.outcome` and `outcome`.
    pub outname: Frame,
}

fn not_ported(what: &str) -> String { format!("mr_fast: not ported: {what}") }

impl MvDat {
    /// What the port asks of `mvdat` beyond what the originals ask: the shape that
    /// `mv_harmonise_data` gives it.
    fn check(&self) -> Result<(), String> {
        let (n, k) = (self.exposure_beta.nrow, self.exposure_beta.ncol);
        if n == 0 || k == 0 { return Err(not_ported("mvdat without variants or without exposures")); }
        let same = |m: &Matrix| m.nrow == n && m.ncol == k;
        if !same(&self.exposure_pval) || !same(&self.exposure_se) { return Err(not_ported("mvdat whose exposure matrices differ in size")); }
        if self.id_exposure.len() != k || self.snp.as_ref().map(|s| s.len() != n).unwrap_or(false) { return Err(not_ported("mvdat whose matrix names do not fit the matrices")); }
        if self.outcome_beta.len() != n || self.outcome_se.len() != n { return Err(not_ported("mvdat whose outcome vectors do not have one value per variant")); }
        let names = |f: &Frame, want: [&str; 2]| f.cols.len() == 2 && f.cols[0].0 == want[0] && f.cols[1].0 == want[1] && f.cols[0].1.len() == f.cols[1].1.len()
            && f.cols.iter().all(|(_, v)| matches!(v, Value::Str(_, None) | Value::Int(_, None) | Value::Dbl(_, None) | Value::Lgl(_, None)));
        if !names(&self.expname, ["id.exposure", "exposure"]) { return Err(not_ported("mvdat$expname that is not the two columns id.exposure and exposure")); }
        if !names(&self.outname, ["id.outcome", "outcome"]) { return Err(not_ported("mvdat$outname that is not the two columns id.outcome and outcome")); }
        Ok(())
    }
}

// ---- the changes of the default mode ----

/// A change that is judged to be an error of the original and has no name in `mr_fixes` yet:
/// a missing effect on an exposure stops the four functions in the statements that prepare the
/// data of a plot, also when no plot was asked for (`mv_multiple` and `mv_residual` with
/// `plots = FALSE`, where the prepared data is never used). `None`: the change is off in every
/// set; map it to its `Fix` here once it has one (proposed name: `mv-plot-missing-effect`).
pub const MV_PLOT_MISSING_EFFECT: Option<Fix> = Some(mr_fixes::MV_PLOT_MISSING_EFFECT);
/// The name the messages of that change carry until it has a `Fix`.
pub const MV_PLOT_MISSING_EFFECT_NAME: &str = "mv-plot-missing-effect";

/// The changes of the default mode that the four functions know, one switch each.
#[derive(Clone, Copy, PartialEq, Eq, Debug, Default)]
pub struct Switches {
    /// `mv-aliased`: the estimate of an exposure is looked up by the exposure, not by its place
    /// in the table of estimated coefficients; an exposure that the regression could not
    /// estimate has NA for b, se and pval.
    pub aliased: bool,
    /// `mv-residual-alignment` (`mv_residual`, `mv_basic`): the residuals of the first
    /// regression go to the variants they belong to; a variant that the regression left out
    /// for a missing value has NA.
    pub residual_alignment: bool,
    /// `MV_PLOT_MISSING_EFFECT`: a missing effect on an exposure does not stop the function
    /// where the data of the plot is prepared.
    pub plot_missing_effect: bool,
}

impl Switches {
    /// The exact mode.
    pub const fn none() -> Switches { Switches { aliased: false, residual_alignment: false, plot_missing_effect: false } }
    /// The switches of a set of changes.
    pub fn of(fixes: Fixes) -> Switches {
        Switches {
            aliased: fixes.has(mr_fixes::MV_ALIASED),
            residual_alignment: fixes.has(mr_fixes::MV_RESIDUAL_ALIGNMENT),
            plot_missing_effect: MV_PLOT_MISSING_EFFECT.map(|f| fixes.has(f)).unwrap_or(false),
        }
    }
}

/// What a function of the default mode returns: what the original returns (or, where a change
/// applied, what it would return without its error), and one message per place where a change
/// altered what the exact mode gives for this call. The messages are not among the warnings.
#[derive(Clone, Debug)]
pub struct Corrected {
    pub outcome: Outcome,
    /// `mr_fast: <name>: <what was done>`, in the order of the exposures.
    pub changes: Vec<String>,
}

// ---- pieces of R that the four functions run through ----

/// `x < threshold` for a column of p-values: NA where either is missing.
fn below(p: &[f64], threshold: f64) -> Vec<Option<bool>> {
    p.iter().map(|&v| if v.is_nan() || threshold.is_nan() { None } else { Some(v < threshold) }).collect()
}
/// A logical subscript as the places it selects: a row for TRUE, a missing place for NA.
fn places(index: &[Option<bool>]) -> Vec<Option<usize>> {
    index.iter().enumerate().filter_map(|(r, v)| match v { Some(true) => Some(Some(r)), Some(false) => None, None => Some(None) }).collect()
}
/// `sum(index)`: an integer, NA when a value is missing.
fn sum_lgl(index: &[Option<bool>]) -> Option<i32> {
    if index.iter().any(|v| v.is_none()) { None } else { Some(index.iter().filter(|v| **v == Some(true)).count() as i32) }
}
/// `x[index]`: NA at a missing place.
fn pick(x: &[f64], rows: &[Option<usize>]) -> Vec<f64> { rows.iter().map(|r| r.map(|r| x[r]).unwrap_or(NA_REAL)).collect() }
/// `m[index, cols, drop = FALSE]`.
fn pick_rows(m: &Matrix, rows: &[Option<usize>], cols: &[usize]) -> Matrix {
    let mut data = Vec::with_capacity(rows.len() * cols.len());
    for &j in cols { data.extend(pick(m.col(j), rows)); }
    Matrix::new(rows.len(), cols.len(), data)
}

/// A variable on the right of a formula: a vector, or a matrix (which may have no column).
enum Var { Vector(Vec<f64>), Matrix(Matrix) }

/// `lm(y ~ x)` or `lm(y ~ 0 + x)`, with what `model.frame` does before the fit: it stops when
/// the variable does not have one value (or row) per value of the response, with the text of
/// the variable in the message, and its `na.omit` stops on a matrix without columns, where it
/// loops over the columns `1:0`.
fn lm_r(y: &[f64], x: Var, label: &str, weights: Option<&[f64]>, intercept: bool) -> Result<Lm, String> {
    let rows = match &x { Var::Vector(v) => v.len(), Var::Matrix(m) => m.nrow };
    if rows != y.len() { return Err(format!("variable lengths differ (found for '{label}')")); }
    let x = match x {
        Var::Matrix(m) => { if m.ncol == 0 { return Err("subscript out of bounds".to_string()); } m }
        Var::Vector(v) => Matrix::col_vector(&v),
    };
    lm(&x, y, weights, intercept)
}
/// `summary(lm)`, keeping its warning.
fn summary(fit: &Lm, warnings: &mut Vec<String>) -> Result<SummaryLm, String> {
    let s = summary_lm(fit)?;
    warnings.extend(s.warnings);
    Ok(s.value)
}
/// `mod$coef[row, 1]` and `mod$coef[row, 2]` (row counted from 0). The table has one row per
/// estimated coefficient only, so a row can be absent, and a present row can be the
/// coefficient of another variable than the one the original means.
fn coef(m: &SummaryLm, row: usize) -> Result<(f64, f64), String> {
    if row >= m.coefficients.nrow { return Err("subscript out of bounds".to_string()); }
    Ok((m.coefficients.get(row, 0), m.coefficients.get(row, 1)))
}
/// The estimate and standard error of the coefficient of column `column` of the design matrix
/// (counted from 0, the intercept first when there is one). The original reads row `column` of
/// the table of `summary.lm` (`coef`). With the change `mv-aliased` the row is looked up by the
/// column it belongs to (`coef_index`), and a column without a row (aliased) is NA. `name`
/// gives the id of the exposure of a design column, for the message.
fn coef_of(m: &SummaryLm, column: usize, sw: Switches, name: &dyn Fn(usize) -> String, changes: &mut Vec<String>) -> Result<(f64, f64), String> {
    if !sw.aliased { return coef(m, column); }
    let own = m.coef_index.iter().position(|&c| c == column);
    // what the original reads: the row at the place of the column, if the table has it
    let read = m.coef_index.get(column).copied();
    let original = match read {
        Some(c) if c == column => None,
        Some(c) => Some(format!("the original reports the estimate of {} in its place", name(c))),
        None => Some("the original stops (subscript out of bounds)".to_string()),
    };
    match own {
        Some(row) => {
            if let Some(o) = original { changes.push(format!("mr_fast: mv-aliased: exposure {}: its own estimate is reported; {o}", name(column))); }
            Ok((m.coefficients.get(row, 0), m.coefficients.get(row, 1)))
        }
        None => {
            changes.push(format!("mr_fast: mv-aliased: exposure {}: the regression cannot estimate it (it is aliased: without variation among the variants used, or a combination of the other exposures), b, se and pval are NA; {}",
                name(column), original.expect("an aliased column has no row of its own")));
            Ok((NA_REAL, NA_REAL))
        }
    }
}
/// `2 * stats::pnorm(abs(b) / se, lower.tail = FALSE)`.
fn pval_of(b: f64, se: f64) -> f64 { 2.0 * pnorm(b.abs() / se, 0.0, 1.0, false, false) }

/// `m[rows, col] <- value` of `MatrixAssign`: a missing place is refused unless the value has
/// length one, the number of places must be a multiple of the length of the value, and the
/// value is recycled.
fn assign_column(m: &mut Matrix, rows: &[Option<usize>], col: usize, value: &[f64]) -> Result<(), String> {
    let (n, ny) = (rows.len(), value.len());
    if ny > 1 && rows.iter().any(|r| r.is_none()) { return Err("NAs are not allowed in subscripted assignments".to_string()); }
    if n > 0 && ny == 0 { return Err("replacement has length zero".to_string()); }
    if n > 0 && n % ny != 0 { return Err("number of items to replace is not a multiple of replacement length".to_string()); }
    let mut k = 0;
    for r in rows {
        let Some(r) = *r else { continue };
        m.set(r, col, value[k]);
        k = (k + 1) % ny;
    }
    Ok(())
}

/// `marginal_outcome[rows, col] <- lm(...)$res`. The original assigns the residuals as they
/// come: `lm` leaves out the rows with a missing value, so the residuals can be fewer than the
/// places, and are then recycled over them (or the assignment stops). With the change
/// `mv-residual-alignment` each residual goes to the variant it was computed for, and a variant
/// that was left out has NA. A missing place among `rows` (a missing p-value) is left to the
/// original's statement in both modes.
fn assign_residuals(m: &mut Matrix, rows: &[Option<usize>], col: usize, fit: &Lm, sw: Switches, id: &str, changes: &mut Vec<String>) -> Result<(), String> {
    let (n, ny) = (rows.len(), fit.residuals.len());
    if !sw.residual_alignment || ny == n || ny + fit.na_action.len() != n || rows.iter().any(|r| r.is_none()) {
        return assign_column(m, rows, col, &fit.residuals);
    }
    let mut k = 0;
    for (j, r) in rows.iter().enumerate() {
        let r = r.expect("no missing place");
        if fit.na_action.contains(&j) { m.set(r, col, NA_REAL); } else { m.set(r, col, fit.residuals[k]); k += 1; }
    }
    let original = if ny == 0 { "the original stops (replacement has length zero)".to_string() }
        else if n % ny != 0 { "the original stops (number of items to replace is not a multiple of replacement length)".to_string() }
        else { format!("the original recycles the {ny} residuals over the {n} variants, so that variants get the residuals of other variants") };
    changes.push(format!("mr_fast: mv-residual-alignment: exposure {id}: {} of {n} variants have a missing value in the regression of the outcome on the other exposures and get the residual NA, the others keep their own residual; {original}", n - ny));
    Ok(())
}

/// The data frame `d` of the scatter plot, which the originals make whether or not they plot:
/// `flip <- sign(d$exposure) == -1; d$outcome[flip] <- d$outcome[flip] * -1;
/// d$exposure <- abs(d$exposure)`. The assignment stops when an effect on the exposure is
/// missing, unless it would assign a single value. Returns the columns outcome and exposure.
///
/// With the change `MV_PLOT_MISSING_EFFECT` the assignment does not stop: a variant without an
/// effect on the exposure is not flipped (its exposure is missing in `d`, so no plot shows it).
fn scatter(outcome: &[f64], exposure: &[f64], sw: Switches, id: &str, changes: &mut Vec<String>) -> Result<(Vec<f64>, Vec<f64>), String> {
    let flip: Vec<Option<bool>> = exposure.iter().map(|&e| if e.is_nan() { None } else { Some(e < 0.0) }).collect();
    let selected = flip.iter().filter(|f| **f != Some(false)).count();
    if selected > 1 && flip.iter().any(|f| f.is_none()) {
        if !sw.plot_missing_effect { return Err("NAs are not allowed in subscripted assignments".to_string()); }
        changes.push(format!("mr_fast: {MV_PLOT_MISSING_EFFECT_NAME}: exposure {id}: {} variants have no effect on it; the original stops where it prepares the data of the plot (NAs are not allowed in subscripted assignments)", flip.iter().filter(|f| f.is_none()).count()));
    }
    let out: Vec<f64> = outcome.iter().zip(&flip).map(|(&o, f)| if *f == Some(true) { o * -1.0 } else { o }).collect();
    Ok((out, exposure.iter().map(|e| e.abs()).collect()))
}

/// `make.unique(names)`: a name seen before gets `.1`, `.2`, ... , the first that is not in use.
fn make_unique(names: &[String]) -> Vec<String> {
    use std::collections::{HashMap, HashSet};
    let n = names.len();
    let mut used: HashSet<String> = HashSet::new();
    let mut first: HashMap<&str, usize> = HashMap::new();
    let mut cnts = vec![1usize; n];
    let mut ans = names.to_vec();
    let dup: Vec<Option<usize>> = names.iter().enumerate().map(|(i, s)| {
        let f = *first.entry(s.as_str()).or_insert(i);
        used.insert(s.clone());
        if f == i { None } else { Some(f) }
    }).collect();
    for i in 1..n {
        let Some(dp) = dup[i] else { continue };
        let mut cnt = cnts[dp];
        let mut new = String::new();
        while cnt < n {
            new = format!("{}.{}", names[i], cnt);
            if !used.contains(&new) { break; }
            cnt += 1;
        }
        used.insert(new.clone());
        ans[i] = new;
        cnts[dp] = cnt + 1;
    }
    ans
}

impl MvDat {
    /// The row names of `data.frame(outcome = ..., exposure = beta.exposure[, i])`: the names of
    /// the variants when the column of the matrix keeps them (a matrix of one row loses them
    /// when it is dropped to a single value, having names in both dimensions) and they are not
    /// duplicated nor all empty; otherwise the automatic 1, 2, ...
    fn row_names(&self) -> Option<&Vec<String>> {
        let s = self.snp.as_ref()?;
        if s.len() <= 1 { return None; }
        let mut seen = std::collections::HashSet::new();
        if s.iter().any(|x| !seen.insert(x.as_str())) || s.iter().all(|x| x.is_empty()) { return None; }
        Some(s)
    }
    /// `d[index, ]` as the plot keeps it in `$data`. A row at a missing place is a row of
    /// missing values called "NA" ("NA.1", ... from the second), and the automatic row names
    /// then become text, which the answer key shows.
    fn plot_data(&self, outcome: &[f64], exposure: &[f64], index: &[Option<bool>]) -> Frame {
        let rows = places(index);
        let ina = rows.iter().any(|r| r.is_none());
        let rownames = match self.row_names() {
            Some(s) => {
                let mut dup = rows.iter().filter(|r| r.is_none()).count() > 1;
                if !dup { dup = rows.iter().any(|r| r.map(|r| s[r] == "NA").unwrap_or(false)); }
                let names: Vec<String> = rows.iter().map(|r| r.map(|r| s[r].clone()).unwrap_or_else(|| "NA".to_string())).collect();
                Some(if dup { make_unique(&names) } else { names })
            }
            None if ina => {
                let dup = rows.iter().filter(|r| r.is_none()).count() > 1;
                let names: Vec<String> = rows.iter().map(|r| r.map(|r| (r + 1).to_string()).unwrap_or_else(|| "NA".to_string())).collect();
                Some(if dup { make_unique(&names) } else { names })
            }
            None => None,
        };
        Frame { cols: vec![("outcome".to_string(), Value::dbl(pick(outcome, &rows))), ("exposure".to_string(), Value::dbl(pick(exposure, &rows)))], rownames }
    }
    /// What the answer key holds of one plot: its data, its (empty) theme and its labels.
    /// `nom2[i]`, the name of the exposure, is looked up by the id of the column.
    fn plot(&self, i: usize, outcome: &[f64], exposure: &[f64], index: &[Option<bool>]) -> Value {
        let ids = as_character(&self.expname.cols[0].1);
        let nom2 = match ids.iter().position(|v| v.as_deref() == Some(self.id_exposure[i].as_str())) {
            Some(r) => as_character(&self.expname.cols[1].1)[r].clone().unwrap_or_else(|| "NA".to_string()),
            None => "NA".to_string(),
        };
        let one = |s: &str| Value::str(vec![s.to_string()]);
        Value::List(vec![
            ("data".to_string(), Value::Frame(self.plot_data(outcome, exposure, index))),
            ("theme".to_string(), Value::List(Vec::new())),
            ("labels".to_string(), Value::List(vec![
                ("x".to_string(), one(&format!("SNP effect on {nom2}"))),
                ("y".to_string(), one("Marginal SNP effect on outcome")),
                ("intercept".to_string(), one("intercept")),
                ("slope".to_string(), one("slope")),
            ])),
        ])
    }
}

// ---- vectors of any type: as.character, x[i], sort.list ----

fn as_character(v: &Value) -> Vec<Option<String>> {
    match v {
        Value::Str(x, _) => x.clone(),
        Value::Int(x, _) => x.iter().map(|v| v.map(|i| i.to_string())).collect(),
        Value::Lgl(x, _) => x.iter().map(|v| v.map(|b| if b { "TRUE".to_string() } else { "FALSE".to_string() })).collect(),
        Value::Dbl(x, _) => x.iter().map(|&v| if mr_base::is_na(v) { None } else { Some(rnum::as_character(v)) }).collect(),
        _ => Vec::new(),
    }
}
fn take(v: &Value, idx: &[usize]) -> Value {
    match v {
        Value::Str(x, _) => Value::Str(idx.iter().map(|&i| x[i].clone()).collect(), None),
        Value::Int(x, _) => Value::Int(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Lgl(x, _) => Value::Lgl(idx.iter().map(|&i| x[i]).collect(), None),
        Value::Dbl(x, _) => Value::Dbl(idx.iter().map(|&i| x[i]).collect(), None),
        other => other.clone(),
    }
}
/// `sort.list(v)`: increasing, missing values last, equal values in their order of appearance;
/// text by its bytes (the C locale, in which the answer key was made).
fn sort_list(v: &Value) -> Vec<usize> {
    use std::cmp::Ordering;
    fn opt<T, F: Fn(&T, &T) -> Ordering>(a: &Option<T>, b: &Option<T>, f: F) -> Ordering {
        match (a, b) { (None, None) => Ordering::Equal, (None, _) => Ordering::Greater, (_, None) => Ordering::Less, (Some(a), Some(b)) => f(a, b) }
    }
    let mut idx: Vec<usize> = (0..v.len()).collect();
    match v {
        Value::Str(x, _) => idx.sort_by(|&a, &b| opt(&x[a], &x[b], |p, q| p.as_bytes().cmp(q.as_bytes()))),
        Value::Int(x, _) => idx.sort_by(|&a, &b| opt(&x[a], &x[b], |p, q| p.cmp(q))),
        Value::Lgl(x, _) => idx.sort_by(|&a, &b| opt(&x[a], &x[b], |p, q| p.cmp(q))),
        Value::Dbl(x, _) => idx.sort_by(|&a, &b| {
            let o = |i: usize| if x[i].is_nan() { None } else { Some(x[i]) };
            opt(&o(a), &o(b), |p, q| p.partial_cmp(q).unwrap())
        }),
        _ => {}
    }
    idx
}

/// `isort_with_index` of src/main/util.c: a shell sort of `x` that carries `indx` along. It is
/// not stable, and the order it leaves equal values in decides the order of merged rows.
fn isort_with_index(x: &mut [i32], indx: &mut [usize]) {
    let n = x.len();
    let mut h = 1usize;
    while h <= n / 9 { h = 3 * h + 1; }
    while h > 0 {
        for i in h..n {
            let (v, iv) = (x[i], indx[i]);
            let mut j = i;
            while j >= h && x[j - h] > v { x[j] = x[j - h]; indx[j] = indx[j - h]; j -= h; }
            x[j] = v; indx[j] = iv;
        }
        h /= 3;
    }
}
/// `.Internal(merge(xinds, yinds, FALSE, FALSE))`: the pairs of rows (from 0) with the same key.
fn do_merge(xinds: &[i32], yinds: &[i32]) -> (Vec<usize>, Vec<usize>) {
    let (nx, ny) = (xinds.len(), yinds.len());
    let (mut xi, mut yi) = (xinds.to_vec(), yinds.to_vec());
    let (mut ix, mut iy): (Vec<usize>, Vec<usize>) = ((0..nx).collect(), (0..ny).collect());
    isort_with_index(&mut xi, &mut ix);
    isort_with_index(&mut yi, &mut iy);
    let mut i = xi.iter().position(|&v| v > 0).unwrap_or(nx);
    let mut j = yi.iter().position(|&v| v > 0).unwrap_or(ny);
    let (mut ansx, mut ansy) = (Vec::new(), Vec::new());
    while i < nx {
        let tmp = xi[i];
        let mut nnx = i;
        while nnx < nx && xi[nnx] == tmp { nnx += 1; }
        while j < ny && yi[j] < tmp { j += 1; }
        let mut nny = j;
        while nny < ny && yi[nny] == tmp { nny += 1; }
        for i0 in i..nnx { for j0 in j..nny { ansx.push(ix[i0]); ansy.push(iy[j0]); } }
        i = nnx; j = nny;
    }
    (ansx, ansy)
}

impl MvDat {
    /// The end of the four functions:
    /// `result <- data.frame(id.exposure = nom, id.outcome = mvdat$outname$id.outcome,
    /// outcome = mvdat$outname$outcome, nsnp, b, se, pval); merge(mvdat$expname, result)`.
    /// `data.frame` recycles its shorter columns when their length divides the longest. The
    /// merge is on `id.exposure`: an exposure that is not in `expname` is lost, and the rows
    /// come back in the order of the id as `expname` holds it.
    fn result(&self, nsnp: &[Option<i32>], b: &[f64], se: &[f64], pval: &[f64]) -> Result<Frame, String> {
        let k = self.id_exposure.len();
        let (out_id, out_name) = (&self.outname.cols[0].1, &self.outname.cols[1].1);
        let m = out_id.len();
        let nr = k.max(m);
        for len in [k, m] {
            if len < nr && !(len > 0 && nr % len == 0) {
                return Err(format!("arguments imply differing number of rows: {k}, {m}"));
            }
        }
        let rep = |len: usize| -> Vec<usize> { (0..nr).map(|r| r % len).collect() };
        let (rk, rm) = (rep(k), rep(m));
        let nom: Vec<Option<String>> = rk.iter().map(|&r| Some(self.id_exposure[r].clone())).collect();
        let y: Vec<(String, Value)> = vec![
            ("id.outcome".to_string(), take(out_id, &rm)),
            ("outcome".to_string(), take(out_name, &rm)),
            ("nsnp".to_string(), Value::Int(rk.iter().map(|&r| nsnp[r]).collect(), None)),
            ("b".to_string(), Value::dbl(rk.iter().map(|&r| b[r]).collect())),
            ("se".to_string(), Value::dbl(rk.iter().map(|&r| se[r]).collect())),
            ("pval".to_string(), Value::dbl(rk.iter().map(|&r| pval[r]).collect())),
        ];
        // merge.data.frame with one key: the keys of x that are in y, numbered by their first
        // place among themselves, then the pairs, then the rows sorted by the key of x
        let bx_value = &self.expname.cols[0].1;
        let bx = as_character(bx_value);
        let first = |keys: &[Option<String>], v: &Option<String>| -> Option<usize> { v.as_ref().and_then(|v| keys.iter().position(|k| k.as_ref() == Some(v))) };
        let bxy: Vec<Option<String>> = bx.iter().filter(|v| first(&nom, v).is_some()).cloned().collect();
        let xinds: Vec<i32> = bx.iter().map(|v| first(&bxy, v).map(|p| p as i32 + 1).unwrap_or(0)).collect();
        let yinds: Vec<i32> = nom.iter().map(|v| first(&bxy, v).map(|p| p as i32 + 1).unwrap_or(0)).collect();
        let (mut xi, mut yi) = if !bx.is_empty() && !nom.is_empty() { do_merge(&xinds, &yinds) } else { (Vec::new(), Vec::new()) };
        let o = sort_list(&take(bx_value, &xi));
        xi = o.iter().map(|&p| xi[p]).collect();
        yi = o.iter().map(|&p| yi[p]).collect();
        let mut res = Frame::new();
        for (name, v) in &self.expname.cols { res.push(name.clone(), take(v, &xi)); }
        for (name, v) in &y { res.push(name.clone(), take(v, &yi)); }
        Ok(res)
    }
}

fn matrix_value(m: &Matrix) -> Value { Value::Dbl(m.data.clone(), Some(vec![m.nrow, m.ncol])) }
fn corrected_of(f: impl FnOnce(&mut Vec<String>, &mut Vec<String>) -> Result<Value, String>) -> Corrected {
    let (mut warnings, mut changes) = (Vec::new(), Vec::new());
    let value = f(&mut warnings, &mut changes);
    Corrected { outcome: Outcome { warnings, value }, changes }
}
/// A call with changes: its messages are kept only when the call gives something else than the
/// exact mode gives (a change can apply at one exposure of a call that then stops at another
/// exposure with the error it stops with anyway).
fn settled(sw: Switches, run: impl Fn(Switches) -> Corrected) -> Corrected {
    let mut c = run(sw);
    if !c.changes.is_empty() && run(Switches::none()).outcome.lines("") == c.outcome.lines("") { c.changes.clear(); }
    c
}
const MISSING_CONDITION: &str = "missing value where TRUE/FALSE needed";

// ---- the four functions ----

/// `mv_multiple(mvdat, intercept, instrument_specific, pval_threshold, plots = FALSE)`: the
/// outcome regressed on all exposures at once, weighted by 1 / outcome_se^2. Returns
/// `list(result = )`.
pub fn mv_multiple(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64) -> Outcome {
    mv_multiple_switches(mvdat, intercept, instrument_specific, pval_threshold, Switches::none()).outcome
}
/// `mv_multiple` with the changes of the set (`mv-aliased`).
pub fn mv_multiple_fixes(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64, fixes: Fixes) -> Corrected {
    mv_multiple_switches(mvdat, intercept, instrument_specific, pval_threshold, Switches::of(fixes))
}
/// `mv_multiple` with each change switched on or off.
pub fn mv_multiple_switches(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64, sw: Switches) -> Corrected {
    settled(sw, |sw| mv_multiple_run(mvdat, intercept, instrument_specific, pval_threshold, sw))
}
fn mv_multiple_run(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64, sw: Switches) -> Corrected {
    corrected_of(|warnings, changes| {
        mvdat.check()?;
        let (n, nexp) = (mvdat.exposure_beta.nrow, mvdat.exposure_beta.ncol);
        let w: Vec<f64> = mvdat.outcome_se.iter().map(|&s| 1.0 / (s * s)).collect();
        let all: Vec<usize> = (0..nexp).collect();
        let name = |column: usize| mvdat.id_exposure[column - intercept as usize].clone();
        let (mut effs, mut se, mut pval, mut nsnp) = (vec![0.0; nexp], vec![0.0; nexp], vec![0.0; nexp], vec![Some(0); nexp]);
        for i in 0..nexp {
            let index = if instrument_specific { below(mvdat.exposure_pval.col(i), pval_threshold) } else { vec![Some(true); n] };
            let rows = places(&index);
            let fit = lm_r(&pick(&mvdat.outcome_beta, &rows), Var::Matrix(pick_rows(&mvdat.exposure_beta, &rows, &all)), "beta.exposure[index, , drop = FALSE]", Some(&pick(&w, &rows)), intercept)?;
            let m = summary(&fit, warnings)?;
            let total = sum_lgl(&index);
            let too_few = if instrument_specific {
                match total { None => return Err(MISSING_CONDITION.to_string()), Some(s) => s as usize <= nexp + intercept as usize }
            } else { false };
            (effs[i], se[i]) = if too_few { (NA_REAL, NA_REAL) } else { coef_of(&m, intercept as usize + i, sw, &name, changes)? };
            pval[i] = pval_of(effs[i], se[i]);
            nsnp[i] = total;
            // the data of the plot is not used (plots = TRUE is not ported): with the change it is
            // not prepared, so that it cannot stop the call
            if !sw.plot_missing_effect { scatter(&mvdat.outcome_beta, mvdat.exposure_beta.col(i), sw, &mvdat.id_exposure[i], changes)?; }
            else if scatter(&mvdat.outcome_beta, mvdat.exposure_beta.col(i), Switches::none(), "", &mut Vec::new()).is_err() {
                changes.push(unused_plot_message(mvdat, i));
            }
        }
        let result = mvdat.result(&nsnp, &effs, &se, &pval)?;
        Ok(Value::List(vec![("result".to_string(), Value::Frame(result))]))
    })
}

/// The message of `MV_PLOT_MISSING_EFFECT` where the data of the plot is not used at all.
fn unused_plot_message(mvdat: &MvDat, i: usize) -> String {
    let missing = mvdat.exposure_beta.col(i).iter().filter(|e| e.is_nan()).count();
    format!("mr_fast: {MV_PLOT_MISSING_EFFECT_NAME}: exposure {}: {missing} variants have no effect on it; the original stops where it prepares the data of a plot that was not asked for (NAs are not allowed in subscripted assignments)", mvdat.id_exposure[i])
}

/// `mv_residual(mvdat, intercept, instrument_specific, pval_threshold, plots = FALSE)`: for
/// each exposure, the outcome is regressed on the other exposures, and the residuals on this
/// exposure. Returns `list(result = , marginal_outcome = )`.
pub fn mv_residual(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64) -> Outcome {
    mv_residual_switches(mvdat, intercept, instrument_specific, pval_threshold, Switches::none()).outcome
}
/// `mv_residual` with the changes of the set (`mv-aliased`, `mv-residual-alignment`).
pub fn mv_residual_fixes(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64, fixes: Fixes) -> Corrected {
    mv_residual_switches(mvdat, intercept, instrument_specific, pval_threshold, Switches::of(fixes))
}
/// `mv_residual` with each change switched on or off.
pub fn mv_residual_switches(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64, sw: Switches) -> Corrected {
    settled(sw, |sw| mv_residual_run(mvdat, intercept, instrument_specific, pval_threshold, sw))
}
fn mv_residual_run(mvdat: &MvDat, intercept: bool, instrument_specific: bool, pval_threshold: f64, sw: Switches) -> Corrected {
    corrected_of(|warnings, changes| {
        mvdat.check()?;
        let (n, nexp) = (mvdat.exposure_beta.nrow, mvdat.exposure_beta.ncol);
        let (mut effs, mut se, mut pval, mut nsnp) = (vec![0.0; nexp], vec![0.0; nexp], vec![0.0; nexp], vec![Some(0); nexp]);
        let mut marginal = Matrix::zeros(n, nexp);
        for i in 0..nexp {
            let id = &mvdat.id_exposure[i];
            let index = if instrument_specific { below(mvdat.exposure_pval.col(i), pval_threshold) } else { vec![Some(true); n] };
            let rows = places(&index);
            let others: Vec<usize> = (0..nexp).filter(|&j| j != i).collect();
            let first = lm_r(&pick(&mvdat.outcome_beta, &rows), Var::Matrix(pick_rows(&mvdat.exposure_beta, &rows, &others)), "beta.exposure[index, -c(i), drop = FALSE]", None, intercept)?;
            assign_residuals(&mut marginal, &rows, i, &first, sw, id, changes)?;
            let second = lm_r(&pick(marginal.col(i), &rows), Var::Vector(pick(mvdat.exposure_beta.col(i), &rows)), "beta.exposure[index, i]", None, intercept)?;
            let m = summary(&second, warnings)?;
            let total = sum_lgl(&index);
            let enough = match total { None => return Err(MISSING_CONDITION.to_string()), Some(s) => s as usize > nexp + intercept as usize };
            (effs[i], se[i]) = if enough { coef_of(&m, intercept as usize, sw, &|_| id.clone(), changes)? } else { (NA_REAL, NA_REAL) };
            pval[i] = pval_of(effs[i], se[i]);
            nsnp[i] = total;
            if !sw.plot_missing_effect { scatter(marginal.col(i), mvdat.exposure_beta.col(i), sw, id, changes)?; }
            else if scatter(marginal.col(i), mvdat.exposure_beta.col(i), Switches::none(), "", &mut Vec::new()).is_err() {
                changes.push(unused_plot_message(mvdat, i));
            }
        }
        let result = mvdat.result(&nsnp, &effs, &se, &pval)?;
        Ok(Value::List(vec![("result".to_string(), Value::Frame(result)), ("marginal_outcome".to_string(), matrix_value(&marginal))]))
    })
}

/// `mv_basic(mvdat, pval_threshold)`: as `mv_residual` with an intercept, the first regression
/// on all variants and the second on those below the threshold for this exposure. Returns
/// `list(result = , marginal_outcome = , plots = )`.
pub fn mv_basic(mvdat: &MvDat, pval_threshold: f64) -> Outcome {
    mv_basic_switches(mvdat, pval_threshold, Switches::none()).outcome
}
/// `mv_basic` with the changes of the set (`mv-aliased`, `mv-residual-alignment`).
pub fn mv_basic_fixes(mvdat: &MvDat, pval_threshold: f64, fixes: Fixes) -> Corrected {
    mv_basic_switches(mvdat, pval_threshold, Switches::of(fixes))
}
/// `mv_basic` with each change switched on or off.
pub fn mv_basic_switches(mvdat: &MvDat, pval_threshold: f64, sw: Switches) -> Corrected {
    settled(sw, |sw| mv_basic_run(mvdat, pval_threshold, sw))
}
fn mv_basic_run(mvdat: &MvDat, pval_threshold: f64, sw: Switches) -> Corrected {
    corrected_of(|warnings, changes| {
        mvdat.check()?;
        let (n, nexp) = (mvdat.exposure_beta.nrow, mvdat.exposure_beta.ncol);
        let (mut effs, mut se, mut pval, mut nsnp) = (vec![0.0; nexp], vec![0.0; nexp], vec![0.0; nexp], vec![Some(0); nexp]);
        let mut marginal = Matrix::zeros(n, nexp);
        let mut plots = Vec::new();
        let every: Vec<Option<usize>> = (0..n).map(Some).collect();
        for i in 0..nexp {
            let id = &mvdat.id_exposure[i];
            let index = below(mvdat.exposure_pval.col(i), pval_threshold);
            let rows = places(&index);
            // beta.exposure[, -c(i)] without drop = FALSE: one column left is a vector, one row
            // is a vector of the other exposures, and no column left stays a matrix without
            // columns unless there is one row
            let others: Vec<usize> = (0..nexp).filter(|&j| j != i).collect();
            let x = if others.len() == 1 { Var::Vector(mvdat.exposure_beta.col(others[0]).to_vec()) }
                else if n == 1 { Var::Vector(others.iter().map(|&j| mvdat.exposure_beta.get(0, j)).collect()) }
                else { Var::Matrix(pick_rows(&mvdat.exposure_beta, &every, &others)) };
            let first = lm_r(&mvdat.outcome_beta, x, "beta.exposure[, -c(i)]", None, true)?;
            assign_residuals(&mut marginal, &every, i, &first, sw, id, changes)?;
            let second = lm_r(&pick(marginal.col(i), &rows), Var::Vector(pick(mvdat.exposure_beta.col(i), &rows)), "beta.exposure[index, i]", None, true)?;
            let m = summary(&second, warnings)?;
            (effs[i], se[i]) = coef_of(&m, 1, sw, &|_| id.clone(), changes)?;
            pval[i] = pval_of(effs[i], se[i]);
            nsnp[i] = sum_lgl(&index);
            let (o, e) = scatter(marginal.col(i), mvdat.exposure_beta.col(i), sw, id, changes)?;
            plots.push(((i + 1).to_string(), mvdat.plot(i, &o, &e, &index)));
        }
        let result = mvdat.result(&nsnp, &effs, &se, &pval)?;
        Ok(Value::List(vec![("result".to_string(), Value::Frame(result)), ("marginal_outcome".to_string(), matrix_value(&marginal)), ("plots".to_string(), Value::List(plots))]))
    })
}

/// `mv_ivw(mvdat, pval_threshold)`: as `mv_multiple` without intercept, on the variants below
/// the threshold for each exposure in turn. Returns `list(result = , plots = )`.
pub fn mv_ivw(mvdat: &MvDat, pval_threshold: f64) -> Outcome {
    mv_ivw_switches(mvdat, pval_threshold, Switches::none()).outcome
}
/// `mv_ivw` with the changes of the set (`mv-aliased`).
pub fn mv_ivw_fixes(mvdat: &MvDat, pval_threshold: f64, fixes: Fixes) -> Corrected {
    mv_ivw_switches(mvdat, pval_threshold, Switches::of(fixes))
}
/// `mv_ivw` with each change switched on or off.
pub fn mv_ivw_switches(mvdat: &MvDat, pval_threshold: f64, sw: Switches) -> Corrected {
    settled(sw, |sw| mv_ivw_run(mvdat, pval_threshold, sw))
}
fn mv_ivw_run(mvdat: &MvDat, pval_threshold: f64, sw: Switches) -> Corrected {
    corrected_of(|warnings, changes| {
        mvdat.check()?;
        let nexp = mvdat.exposure_beta.ncol;
        let w: Vec<f64> = mvdat.outcome_se.iter().map(|&s| 1.0 / (s * s)).collect();
        let all: Vec<usize> = (0..nexp).collect();
        let name = |column: usize| mvdat.id_exposure[column].clone();
        let (mut effs, mut se, mut pval, mut nsnp) = (vec![0.0; nexp], vec![0.0; nexp], vec![0.0; nexp], vec![Some(0); nexp]);
        let mut plots = Vec::new();
        for i in 0..nexp {
            let index = below(mvdat.exposure_pval.col(i), pval_threshold);
            let rows = places(&index);
            // beta.exposure[index, ] without drop = FALSE: with one exposure it is a vector, and
            // with one variant selected it is a vector of the exposures
            let x = if nexp == 1 { Var::Vector(pick(mvdat.exposure_beta.col(0), &rows)) }
                else if rows.len() == 1 { Var::Vector(pick_rows(&mvdat.exposure_beta, &rows, &all).data) }
                else { Var::Matrix(pick_rows(&mvdat.exposure_beta, &rows, &all)) };
            let fit = lm_r(&pick(&mvdat.outcome_beta, &rows), x, "beta.exposure[index, ]", Some(&pick(&w, &rows)), false)?;
            let m = summary(&fit, warnings)?;
            (effs[i], se[i]) = coef_of(&m, i, sw, &name, changes)?;
            pval[i] = pval_of(effs[i], se[i]);
            nsnp[i] = sum_lgl(&index);
            let (o, e) = scatter(&mvdat.outcome_beta, mvdat.exposure_beta.col(i), sw, &mvdat.id_exposure[i], changes)?;
            plots.push(((i + 1).to_string(), mvdat.plot(i, &o, &e, &index)));
        }
        let result = mvdat.result(&nsnp, &effs, &se, &pval)?;
        Ok(Value::List(vec![("result".to_string(), Value::Frame(result)), ("plots".to_string(), Value::List(plots))]))
    })
}
