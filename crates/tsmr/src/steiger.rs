// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The Steiger tests of the causal direction. Follows TwoSampleMR 0.7.14, R/steiger.R
//! (`mr_steiger`, `directionality_test`, the tests on its arguments in
//! `steiger_sensitivity`), R/steiger_filtering.R (`steiger_filtering`,
//! `steiger_filtering_internal`), R/add_rsq.r (`add_rsq`, `add_rsq_one`, `get_r_from_pn`,
//! `get_p_from_r2n`, `get_r_from_bsen`, `get_r_from_lor`, `get_population_allele_frequency`,
//! `effective_n`, `compareNA`), and psych 2.4.1, R/r.test.R (the test of the difference
//! between two independent correlations).
use fast_libm::Glibc;
use crate::frame_ops::{self, not_ported, Key};
use crate::mr::{as_double, note, pairs, Corrected};
use crate::ops::{self, abs, add, div, mul, neg, sq, sub, NA};
use fast_base::f80::F80;
use fast_base::{Frame, Outcome, Value};
use mr_fixes::{Fixes, STEIGER_ALIGNMENT, STEIGER_KEPT_VARIANTS, STEIGER_OUTCOME_R, STEIGER_P_ZERO, STEIGER_R_FROM_BETA};
use fast_rlib::nmath;
use fast_rstats::stats::{self, OptimControl};

const NOT_TRUE_OR_FALSE: &str = "missing value where TRUE/FALSE needed";

/// `get_p_from_r2n(r2, n)`.
pub fn get_p_from_r2n(r2: f64, n: f64) -> f64 {
    let fval = div(mul(r2, sub(n, 2.0)), sub(1.0, r2));
    nmath::pf(fval, 1.0, sub(n, 1.0), false, false)
}

/// `get_r_from_pn(p, n)`: the correlation of a variant with a trait from its p-value and the
/// sample size. `p` and `n` have the same length, or `n` has one element.
pub fn get_r_from_pn(p: &[f64], n: &[f64], warnings: &mut Vec<String>) -> Result<Vec<f64>, String> {
    let n: Vec<f64> = if p.len() > 1 && n.len() == 1 { vec![n[0]; p.len()] } else { n.to_vec() };
    if p.is_empty() || n.is_empty() { return Ok(Vec::new()); }
    let len = p.len().max(n.len());
    let (pa, na) = (|i: usize| p[i % p.len()], |i: usize| n[i % n.len()]);
    // Fval <- qf(p, 1, n - 1, lower.tail = FALSE); R2 <- Fval / (n - 2 + Fval)
    let fval: Vec<f64> = (0..len).map(|i| nmath::qf(pa(i), 1.0, sub(na(i), 1.0), false, false)).collect();
    let mut r2: Vec<f64> = (0..len).map(|i| div(fval[i], add(sub(na(i), 2.0), fval[i]))).collect();
    for i in 0..len {
        if fval[i].is_finite() { continue; }
        if i >= p.len() { return Err(NOT_TRUE_OR_FALSE.to_string()); }
        let pv = p[i];
        if pv.is_nan() { return Err(NOT_TRUE_OR_FALSE.to_string()); }
        if pv == 0.0 {
            r2[i] = NA;
            warnings.push("P-value of 0 cannot be converted to R value".to_string());
        } else {
            // optim(0.001, optim.get_p_from_rn, sample_size = n, pvalue = p)$par, warnings suppressed
            let ni = if i < n.len() { n[i] } else { NA };
            let target = neg(pv.glibc_log10());
            let f = |x: &[f64]| -> f64 { abs(sub(neg(get_p_from_r2n(x[0], ni).glibc_log10()), target)) };
            let opt = stats::optim_nelder_mead(&[0.001], f, &OptimControl::new(1), false);
            r2[i] = opt.value?.par[0];
        }
    }
    Ok(ops::sqrt_vec(&r2, warnings))
}

/// `get_r_from_bsen(b, se, n)`.
pub fn get_r_from_bsen(b: &[f64], se: &[f64], n: &[f64], warnings: &mut Vec<String>) -> Vec<f64> {
    let r2: Vec<f64> = (0..b.len()).map(|i| { let f = sq(div(b[i], se[i])); div(f, add(sub(n[i], 2.0), f)) }).collect();
    let r = ops::sqrt_vec(&r2, warnings);
    (0..b.len()).map(|i| mul(r[i], ops::sign(b[i]))).collect()
}

/// `effective_n(ncase, ncontrol)`.
pub fn effective_n(ncase: f64, ncontrol: f64) -> f64 { div(2.0, add(div(1.0, ncase), div(1.0, ncontrol))) }

/// `get_population_allele_frequency(af, prop, odds_ratio, prevalence)`.
fn get_population_allele_frequency(af: &[f64], prop: &[f64], odds_ratio: &[f64], prevalence: &[f64]) -> Result<Vec<f64>, String> {
    let n = odds_ratio.len();
    if af.len() != n { return Err("length(af) == length(odds_ratio) is not TRUE".to_string()); }
    if prop.len() != n { return Err("length(prop) == length(odds_ratio) is not TRUE".to_string()); }
    let eps = 1e-15;
    let tol = -1e-7;
    let mut z = vec![0.0f64; n];
    for i in 0..n {
        let a = sub(odds_ratio[i], 1.0);
        let b = sub(mul(add(af[i], prop[i]), sub(1.0, odds_ratio[i])), 1.0);
        let c = mul(mul(odds_ratio[i], af[i]), prop[i]);
        if a.is_nan() { return Err("NAs are not allowed in subscripted assignments".to_string()); }
        if abs(a) < eps {
            z[i] = div(neg(c), b);
        } else {
            let d = ops::pmax(0.0, sub(sq(b), mul(mul(4.0, a), c)));
            let sqrt_d = if d.is_nan() { d } else { d.sqrt() };
            let two_a = mul(2.0, a);
            let z_pos = div(add(neg(b), sqrt_d), two_a);
            let z_neg = div(sub(neg(b), sqrt_d), two_a);
            // valid_pos: the four cells of the table are not negative
            let cells = [z_pos, sub(prop[i], z_pos), sub(af[i], z_pos), sub(sub(add(1.0, z_pos), af[i]), prop[i])];
            // `&` of comparisons: FALSE wins over NA
            let any_false = cells.iter().any(|&v| !v.is_nan() && !(v >= tol));
            let any_na = cells.iter().any(|v| v.is_nan());
            z[i] = if any_false { z_neg } else if any_na { NA } else { z_pos };
        }
    }
    Ok((0..n).map(|i| {
        let prev = prevalence[i % prevalence.len()];
        let af_controls = div(sub(af[i], z[i]), sub(1.0, prop[i]));
        let af_cases = div(z[i], prop[i]);
        add(mul(af_controls, sub(1.0, prev)), mul(af_cases, prev))
    }).collect())
}

/// `get_r_from_lor(lor, af, ncase, ncontrol, prevalence, model = "logit", correction = FALSE)`:
/// the correlation of a variant with a binary trait from its log odds ratio. `ncase`,
/// `ncontrol` and `prevalence` have one element or as many as `lor`.
pub fn get_r_from_lor(lor: &[f64], af: &[f64], ncase: &[f64], ncontrol: &[f64], prevalence: &[f64], model: &str, correction: bool, warnings: &mut Vec<String>) -> Result<Vec<f64>, String> {
    let n = lor.len();
    if af.len() != n { return Err("length(lor) == length(af) is not TRUE".to_string()); }
    if !(ncase.len() == 1 || ncase.len() == n) { return Err("length(ncase) == 1 | length(ncase) == length(lor) is not TRUE".to_string()); }
    if !(ncontrol.len() == 1 || ncontrol.len() == n) { return Err("length(ncontrol) == 1 | length(ncontrol) == length(lor) is not TRUE".to_string()); }
    if !(prevalence.len() == 1 || prevalence.len() == n) { return Err("length(prevalence) == 1 | length(prevalence) == length(lor) is not TRUE".to_string()); }
    let ve = match model {
        "logit" => std::f64::consts::PI * std::f64::consts::PI / 3.0,
        "probit" => 1.0,
        _ => return Err("Model must be probit or logit".to_string()),
    };
    if n == 0 { return Ok(Vec::new()); }
    let prop: Vec<f64> = (0..n).map(|i| { let (a, b) = (ncase[i % ncase.len()], ncontrol[i % ncontrol.len()]); div(a, add(a, b)) }).collect();
    let or: Vec<f64> = lor.iter().map(|&v| if v.is_nan() { v } else { v.glibc_exp() }).collect();
    let popaf = get_population_allele_frequency(af, &prop, &or, prevalence)?;
    let r: Vec<f64> = (0..n).map(|i| {
        let vg = mul(mul(sq(lor[i]), popaf[i]), sub(1.0, popaf[i]));
        let r = div(vg, add(vg, ve));
        if correction { div(r, 0.58) } else { r }
    }).collect();
    let s = ops::sqrt_vec(&r, warnings);
    Ok((0..n).map(|i| mul(s[i], ops::sign(lor[i]))).collect())
}

/// `psych::r.test(n, r12, r34, n2 = n2)$z` for vectors (recycled): the test of the difference
/// between two independent correlations, with the warnings of `log` and `sqrt`.
fn r_test_z(n: &[f64], n2: &[f64], r12: &[f64], r34: &[f64], warnings: &mut Vec<String>) -> Vec<f64> {
    if n.is_empty() || n2.is_empty() || r12.is_empty() || r34.is_empty() { return Vec::new(); }
    let fz = |r: &[f64], warnings: &mut Vec<String>| -> Vec<f64> {
        let mut nan = false;
        let v: Vec<f64> = r.iter().map(|&r| mul(0.5, ops::log(div(add(1.0, r), sub(1.0, r)), &mut nan))).collect();
        if nan { warnings.push(ops::WARN_NANS.to_string()); }
        v
    };
    let xy = fz(r12, warnings);
    let xz = fz(r34, warnings);
    let ln = n.len().max(n2.len());
    let se = ops::sqrt_vec(&(0..ln).map(|i| add(div(1.0, sub(n[i % n.len()], 3.0)), div(1.0, sub(n2[i % n2.len()], 3.0)))).collect::<Vec<f64>>(), warnings);
    let ld = xy.len().max(xz.len());
    (0..ld.max(ln)).map(|i| abs(div(sub(xy[i % xy.len()], xz[i % xz.len()]), se[i % ln]))).collect()
}
/// pnorm(-abs(z)) * 2
fn two_sided(z: f64) -> f64 { mul(nmath::pnorm(neg(abs(z)), 0.0, 1.0, true, false), 2.0) }

/// `mean(x)` of a column: of doubles in two passes, of integers and logicals in one.
fn mean_col(v: &Value) -> Result<f64, String> {
    let ints = |x: Vec<Option<i32>>| -> f64 {
        let mut s = F80::ZERO;
        for i in &x { match i { Some(i) => s = s.add(F80::from_f64(*i as f64)), None => return NA } }
        s.div(F80::from_f64(x.len() as f64)).to_f64()
    };
    match v {
        Value::Dbl(x, _) => Ok(stats::mean(x)),
        Value::Int(x, _) => Ok(ints(x.clone())),
        Value::Lgl(x, _) => Ok(ints(x.iter().map(|b| b.map(|b| b as i32)).collect())),
        _ => Err(not_ported("a sample size that is not numeric")),
    }
}

/// What `directionality_test` reads of the list `mr_steiger` returns.
#[derive(Clone, Debug, PartialEq)]
pub struct Steiger {
    pub r2_exp: f64,
    pub r2_out: f64,
    pub correct_causal_direction: bool,
    pub steiger_test: f64,
}

/// `x[index] <- value` for a logical index: the value is recycled, with R's warning when the
/// lengths do not fit and R's error when there is nothing to put.
fn replace_where(x: &mut [f64], index: &[bool], value: &[f64], warnings: &mut Vec<String>) -> Result<(), String> {
    let places: Vec<usize> = (0..x.len()).filter(|&i| index[i]).collect();
    if places.is_empty() { return Ok(()); }
    if value.is_empty() { return Err("replacement has length zero".to_string()); }
    for (k, &i) in places.iter().enumerate() { x[i] = value[k % value.len()]; }
    if places.len() % value.len() != 0 { warnings.push("number of items to replace is not a multiple of replacement length".to_string()); }
    Ok(())
}

/// `mr_steiger(p_exp, p_out, n_exp, n_out, r_exp, r_out)` with `r_xxo = r_yyo = 1`. The
/// sample sizes are given as the columns they are, because `mean` depends on their type.
pub fn mr_steiger(p_exp: &[f64], p_out: &[f64], n_exp: &Value, n_out: &Value, r_exp: &[f64], r_out: &[f64], warnings: &mut Vec<String>) -> Result<Steiger, String> {
    mr_steiger_fixes(p_exp, p_out, n_exp, n_out, r_exp, r_out, Fixes::none(), warnings, &mut Vec::new())
}

/// The variants whose r goes into the exposure's sum and into the outcome's, and the
/// exposure's r between the two. The original's two lines are
///
/// ```text
/// r_exp <- sqrt(sum((r_exp[!is.na(r_exp) | is.na(r_out)])^2))
/// r_out <- sqrt(sum((r_out[!is.na(r_exp) | is.na(r_out)])^2))
/// ```
///
/// `same_mask` (`steiger-outcome-r`): the second line reads the `r_exp` of the variants, not
/// the one number the first line has just put in its place. `drop_missing_out`
/// (`steiger-p-zero`): the condition reads `!is.na(r_exp) & !is.na(r_out)`, so that a variant
/// without an r for the outcome is left out as one without an r for the exposure is.
fn steiger_sums(r_exp: &[f64], r_out: &[f64], same_mask: bool, drop_missing_out: bool) -> (Vec<usize>, f64, Vec<usize>) {
    let mask = |e_na: bool, o_na: bool| if drop_missing_out { !e_na && !o_na } else { !e_na || o_na };
    let first: Vec<usize> = (0..r_exp.len()).filter(|&i| mask(r_exp[i].is_nan(), r_out[i].is_nan())).collect();
    // a sum of squares is never negative: this sqrt does not warn
    let re = ops::sqrt1(stats::sum(&first.iter().map(|&i| sq(r_exp[i])).collect::<Vec<f64>>(), false), &mut Vec::new());
    let second: Vec<usize> = (0..r_out.len()).filter(|&i| mask(if same_mask { r_exp[i].is_nan() } else { re.is_nan() }, r_out[i].is_nan())).collect();
    (first, re, second)
}

/// `mr_steiger` with the changes of the default mode that `fixes` holds; with
/// `Fixes::none()` it is the original. A change that altered the result (its value, its
/// error or its warnings: the call is made again without that change to know) says so in
/// `notes`.
///
/// * `steiger-alignment`: `r[ir] <- get_r_from_pn(p[ir & !ip], n[ir & !ip])` puts the values
///   computed for the variants that have a p-value and a sample size into all the variants
///   without r. With the change they go to the variants they were computed for, and a
///   variant that has neither keeps no r.
/// * `steiger-outcome-r` and `steiger-p-zero`: see `steiger_sums`.
pub fn mr_steiger_fixes(p_exp: &[f64], p_out: &[f64], n_exp: &Value, n_out: &Value, r_exp: &[f64], r_out: &[f64], fixes: Fixes, warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<Steiger, String> {
    let run = |fixes: Fixes| { let mut w = Vec::new(); let (value, seen) = steiger_with(p_exp, p_out, n_exp, n_out, r_exp, r_out, fixes, &mut w); (value, w, seen) };
    let bits = |v: &Result<Steiger, String>| v.clone().map(|s| (s.r2_exp.to_bits(), s.r2_out.to_bits(), s.correct_causal_direction, s.steiger_test.to_bits()));
    let (value, w, seen) = run(fixes);
    for fix in [STEIGER_OUTCOME_R, STEIGER_P_ZERO, STEIGER_ALIGNMENT] {
        if !fixes.has(fix) { continue; }
        let (other, other_w, _) = run(fixes.without(fix));
        if bits(&other) == bits(&value) && other_w == w { continue; }
        let stops = |v: &Result<Steiger, String>| match v { Err(m) => format!("stops here ({m})"), Ok(_) => "gives another result".to_string() };
        notes.push(note(fix, &if fix == STEIGER_OUTCOME_R {
            format!("{} variant(s) without an r for the exposure are left out of the outcome's sum as they are of the exposure's; the original counts them for the outcome only", seen.only_out)
        } else if fix == STEIGER_P_ZERO {
            format!("{} variant(s) without an r for the outcome (a p-value of 0, or no p-value or sample size) are left out of both sums; the original {}{}", seen.no_r_out, stops(&other),
                if seen.left == 0 { "; no variant is left, and both snp_r2 are 0" } else { "" })
        } else {
            format!("{} variant(s) without r have no p-value or no sample size and keep no r, and the r computed from p and n stay with their own variants; the original {}", seen.no_p_or_n, stops(&other))
        }));
    }
    warnings.extend(w);
    value
}

/// What `steiger_with` met, for the notes.
#[derive(Default)]
struct Seen {
    /// Variants without r and without a p-value or a sample size, exposure and outcome together.
    no_p_or_n: usize,
    /// Variants whose r for the outcome is missing after it was computed.
    no_r_out: usize,
    /// Variants in the outcome's sum of the original that are not in the exposure's.
    only_out: usize,
    /// Variants in the outcome's sum.
    left: usize,
}

fn steiger_with(p_exp: &[f64], p_out: &[f64], n_exp: &Value, n_out: &Value, r_exp: &[f64], r_out: &[f64], fixes: Fixes, warnings: &mut Vec<String>) -> (Result<Steiger, String>, Seen) {
    let mut seen = Seen::default();
    let value = (|| {
        let (ne, no) = (as_double(n_exp, "samplesize.exposure")?, as_double(n_out, "samplesize.outcome")?);
        let mut r_exp: Vec<f64> = r_exp.iter().map(|&v| abs(v)).collect();
        let mut r_out: Vec<f64> = r_out.iter().map(|&v| abs(v)).collect();
        let aligned = fixes.has(STEIGER_ALIGNMENT);
        let mut fill = |r: &mut Vec<f64>, p: &[f64], n: &[f64], warnings: &mut Vec<String>| -> Result<(), String> {
            let ir: Vec<bool> = r.iter().map(|v| v.is_nan()).collect();
            if !ir.iter().any(|&b| b) { return Ok(()); }
            let sel: Vec<usize> = (0..r.len()).filter(|&i| ir[i] && !(p[i].is_nan() || n[i].is_nan())).collect();
            seen.no_p_or_n += ir.iter().filter(|&&b| b).count() - sel.len();
            let pv: Vec<f64> = sel.iter().map(|&i| p[i]).collect();
            let nv: Vec<f64> = sel.iter().map(|&i| n[i]).collect();
            let got = get_r_from_pn(&pv, &nv, warnings)?;
            if !aligned { return replace_where(r, &ir, &got, warnings); }
            for (k, &i) in sel.iter().enumerate() { r[i] = got[k]; }
            Ok(())
        };
        fill(&mut r_exp, p_exp, &ne, warnings)?;
        fill(&mut r_out, p_out, &no, warnings)?;

        // r_exp <- sqrt(sum((r_exp[!is.na(r_exp) | is.na(r_out)])^2)), then the same line for r_out
        // with the r_exp it has just replaced by one number
        let (first, _, second) = steiger_sums(&r_exp, &r_out, fixes.has(STEIGER_OUTCOME_R), fixes.has(STEIGER_P_ZERO));
        seen.no_r_out = r_out.iter().filter(|v| v.is_nan()).count();
        seen.left = second.len();
        seen.only_out = steiger_sums(&r_exp, &r_out, false, fixes.has(STEIGER_P_ZERO)).2.iter().filter(|i| !second.contains(i)).count();
        let sel: Vec<f64> = first.iter().map(|&i| sq(r_exp[i])).collect();
        let re = ops::sqrt1(stats::sum(&sel, false), warnings);
        let sel: Vec<f64> = second.iter().map(|&i| sq(r_out[i])).collect();
        let ro = ops::sqrt1(stats::sum(&sel, false), warnings);

        let re_adj = ops::sqrt1(div(sq(re), sq(1.0)), warnings);
        let ro_adj = ops::sqrt1(div(sq(ro), sq(1.0)), warnings);

        // steiger_sensitivity(r_exp, r_out): `if (rgy_o > rgx_o)`, then seq(rgx_o, 1, length.out = 50)
        if re.is_nan() || ro.is_nan() { return Err(NOT_TRUE_OR_FALSE.to_string()); }
        if !re.is_finite() || !ro.is_finite() { return Err("'from' must be a finite number".to_string()); }

        let (mn, mn2) = (mean_col(n_exp)?, mean_col(n_out)?);
        let z = r_test_z(&[mn], &[mn2], &[re], &[ro], warnings);
        let _ = r_test_z(&[mn], &[mn2], &[re_adj], &[ro_adj], warnings);
        Ok(Steiger { r2_exp: sq(re), r2_out: sq(ro), correct_causal_direction: re > ro, steiger_test: two_sided(z[0]) })
    })();
    (value, seen)
}

/// `directionality_test(dat)`.
pub fn directionality_test(dat: &Frame) -> Outcome { directionality_test_fixes(dat, Fixes::none()).outcome }

/// `directionality_test(dat)` with the changes of the default mode that `fixes` holds
/// (`steiger-outcome-r`, `steiger-p-zero`, `steiger-alignment`: see `mr_steiger_fixes`;
/// `steiger-r-from-beta`: see `r_from_beta`). The notes end with the pair they are about.
///
/// `steiger-kept-variants`: the original takes every row of a pair (`x <- dat[dat$id.exposure
/// == ... & dat$id.outcome == ..., ]`), `mr()` the rows with `mr_keep` (`x <- x1[x1$mr_keep]`),
/// so the test of direction is on other variants than the estimate it goes with. With the
/// change each pair runs on its rows with `mr_keep` TRUE; a pair without one has no row in
/// the result, as it has none in `mr()`'s; the pairs keep their order. A table without a
/// logical column `mr_keep` is run as in the original. This is a decision, not the
/// correction of a slip.
pub fn directionality_test_fixes(dat: &Frame, fixes: Fixes) -> Corrected {
    let (mut warnings, mut notes) = (Vec::new(), Vec::new());
    let value = directionality_inner(dat, fixes, &mut warnings, &mut notes);
    Corrected { outcome: Outcome { warnings, value }, notes, layout: None }
}
/// `steiger-r-from-beta`. `mr_steiger` computes an r that is not given from the p-value:
/// `get_r_from_pn` has `Fval <- qf(p, 1, n - 1, lower.tail = FALSE); R2 <- Fval / (n - 2 +
/// Fval)`. `get_r_from_bsen`, which `steiger_filtering` uses since 2021, has the same R2 with
/// `Fval <- (b / se)^2`. The two agree only as far as the table's p-value is the p-value of
/// its beta and se, and a p-value of 0 holds no F statistic at all. This is a choice of
/// method, the one the package made for `steiger_filtering` and not for this function.
///
/// For the variants of one trait whose r is not given, `r` gets `get_r_from_bsen(beta, se,
/// n)` where beta, se and n are finite, se is above 0 and the r is a finite number. It is
/// then an r that is given: `mr_steiger` does not compute it from p. Its sign is that of
/// beta; `mr_steiger` takes `abs()` first. The rule is per variant: a variant for which it
/// cannot be done keeps the original's way. Returns how many variants got an r, and how many
/// without a given r did not.
fn r_from_beta(r: &mut [f64], n: &[f64], beta: Option<&[f64]>, se: Option<&[f64]>) -> (usize, usize) {
    let missing = r.iter().filter(|v| v.is_nan()).count();
    let (Some(beta), Some(se)) = (beta, se) else { return (0, missing) };
    let mut filled = 0;
    for i in 0..r.len() {
        if !(r[i].is_nan() && beta[i].is_finite() && se[i].is_finite() && se[i] > 0.0 && n[i].is_finite()) { continue; }
        let got = get_r_from_bsen(&[beta[i]], &[se[i]], &[n[i]], &mut Vec::new())[0];
        if got.is_finite() { r[i] = got; filled += 1; }
    }
    (filled, missing - filled)
}

fn directionality_inner(dat: &Frame, fixes: Fixes, warnings: &mut Vec<String>, notes: &mut Vec<String>) -> Result<Value, String> {
    let has = |c: &str| dat.get(c).is_some();
    let need = ["pval.exposure", "pval.outcome", "samplesize.exposure", "samplesize.outcome"];
    if !(has("r.exposure") && has("r.outcome")) && !need.iter().all(|c| has(c)) { return Ok(Value::Null); }
    if !need.iter().all(|c| has(c)) { return Err(not_ported("directionality_test with r.exposure and r.outcome but without the p-values and sample sizes")); }
    let ps = pairs(dat)?;
    if ps.iter().any(|p| p.na_id) { return Err(not_ported("a missing id.exposure or id.outcome")); }
    // x$r.exposure: `$` on a data frame matches a name by its beginning
    let col = |name: &str| -> Result<Vec<f64>, String> {
        match frame_ops::dollar(dat, name) { Some(v) => as_double(v, name), None => Ok(vec![NA; dat.nrow()]) }
    };
    let (p_exp, p_out) = (col("pval.exposure")?, col("pval.outcome")?);
    let (r_exp, r_out) = (if has("r.exposure") { col("r.exposure")? } else { vec![NA; dat.nrow()] }, if has("r.outcome") { col("r.outcome")? } else { vec![NA; dat.nrow()] });
    let (n_exp, n_out) = (dat.get("samplesize.exposure").unwrap(), dat.get("samplesize.outcome").unwrap());
    let text = |name: &str| dat.get(name).cloned().ok_or_else(|| not_ported(&format!("a table without the column {name}")));
    // steiger-r-from-beta reads the effects, their standard errors and the sample sizes as numbers
    let from_beta = fixes.has(STEIGER_R_FROM_BETA);
    let number = |name: &str| -> Option<Vec<f64>> { if from_beta { dat.get(name).and_then(|v| as_double(v, name).ok()) } else { None } };
    let (b_exp, b_out, se_exp, se_out) = (number("beta.exposure"), number("beta.outcome"), number("se.exposure"), number("se.outcome"));
    let (size_exp, size_out) = (number("samplesize.exposure"), number("samplesize.outcome"));
    // steiger-kept-variants: the rows `mr()` uses, `x <- x1[x1$mr_keep]`. Without a logical
    // column mr_keep the rows are those of the original.
    let keep: Option<&Vec<Option<bool>>> = match dat.get("mr_keep") { Some(Value::Lgl(k, _)) if fixes.has(STEIGER_KEPT_VARIANTS) => Some(k), _ => None };
    let bits = |v: &Result<Steiger, String>| v.clone().map(|s| (s.r2_exp.to_bits(), s.r2_out.to_bits(), s.correct_causal_direction, s.steiger_test.to_bits()));
    // one pair on the given rows: its result, its warnings and the notes of the other changes
    let run = |rows: &[usize]| -> (Result<Steiger, String>, Vec<String>, Vec<String>) {
        let pick = |v: &[f64]| -> Vec<f64> { rows.iter().map(|&i| v[i]).collect() };
        let mut own: Vec<String> = Vec::new();
        let (pe, po, mut re, mut ro) = (pick(&p_exp), pick(&p_out), pick(&r_exp), pick(&r_out));
        let (ne, no) = (frame_ops::take(n_exp, rows), frame_ops::take(n_out, rows));
        let mut filled = None;
        if let (true, Some(se_n), Some(so_n)) = (from_beta, &size_exp, &size_out) {
            let part = |v: &Option<Vec<f64>>| v.as_ref().map(|v| pick(v));
            let k_exp = r_from_beta(&mut re, &pick(se_n), part(&b_exp).as_deref(), part(&se_exp).as_deref());
            let k_out = r_from_beta(&mut ro, &pick(so_n), part(&b_out).as_deref(), part(&se_out).as_deref());
            if k_exp.0 + k_out.0 > 0 { filled = Some((k_exp, k_out)); }
        }
        let mut w = Vec::new();
        let mut later: Vec<String> = Vec::new();
        let b = mr_steiger_fixes(&pe, &po, &ne, &no, &re, &ro, fixes, &mut w, &mut later);
        if let Some((k_exp, k_out)) = filled {
            // the note is given where the pair comes out otherwise than without this change
            let mut other_w = Vec::new();
            let other = mr_steiger_fixes(&pe, &po, &ne, &no, &pick(&r_exp), &pick(&r_out), fixes, &mut other_w, &mut Vec::new());
            if bits(&other) != bits(&b) || other_w != w {
                own.push(note(STEIGER_R_FROM_BETA, &format!("{} variant(s) at the exposure and {} at the outcome get their r from beta, se and sample size, where the original takes it from the p-value; {} and {} without usable beta, se and sample size keep the p-value's way", k_exp.0, k_out.0, k_exp.1, k_out.1)));
            }
        }
        own.extend(later);
        (b, w, own)
    };
    let mut frames: Vec<Frame> = Vec::new();
    for p in &ps {
        let used: Vec<usize> = match keep { Some(k) => p.rows.iter().copied().filter(|&i| k[i] == Some(true)).collect(), None => p.rows.clone() };
        let mut own: Vec<String> = Vec::new();
        // a pair without a kept row has no row in the result, as in `mr()`
        let done = if used.is_empty() { None } else { Some(run(&used)) };
        if used.len() < p.rows.len() {
            // the note is given where the pair comes out otherwise than on all its rows
            let (other, other_w, _) = run(&p.rows);
            let same = matches!(&done, Some((b, w, _)) if bits(b) == bits(&other) && *w == other_w);
            if !same {
                own.push(note(STEIGER_KEPT_VARIANTS, &format!("{} of {} rows of the pair are not used by mr() and are left out{}", p.rows.len() - used.len(), p.rows.len(),
                    if used.is_empty() { "; the pair has no row in the result" } else { "" })));
            }
        }
        let b = match done {
            Some((b, w, later)) => { own.extend(later); warnings.extend(w); Some(b) }
            None => None,
        };
        if !own.is_empty() {
            let id = |name: &str| -> String { dat.get(name).and_then(|v| frame_ops::as_character(&frame_ops::take(v, &[p.first])).ok()).and_then(|v| v.into_iter().next().flatten()).unwrap_or_else(|| "NA".to_string()) };
            let pair = format!(" (id.exposure {}, id.outcome {})", id("id.exposure"), id("id.outcome"));
            notes.extend(own.into_iter().map(|n| n + &pair));
        }
        let Some(b) = b else { continue };
        let first = used[0];
        let b = b?;
        let mut f = Frame::new();
        f.push("id.exposure", frame_ops::take(&text("id.exposure")?, &[p.first]));
        f.push("id.outcome", frame_ops::take(&text("id.outcome")?, &[p.first]));
        f.push("exposure", frame_ops::take(&text("exposure")?, &[first]));
        f.push("outcome", frame_ops::take(&text("outcome")?, &[first]));
        f.push("snp_r2.exposure", Value::dbl(vec![b.r2_exp]));
        f.push("snp_r2.outcome", Value::dbl(vec![b.r2_out]));
        f.push("correct_causal_direction", Value::lgl(vec![b.correct_causal_direction]));
        f.push("steiger_pval", Value::dbl(vec![b.steiger_test]));
        frames.push(f);
    }
    Ok(Value::Frame(frame_ops::rbind(&frames)?))
}

// ---- steiger_filtering ----------------------------------------------------------------------

fn n_unique(v: Option<&Value>) -> Result<usize, String> {
    match v {
        None => Ok(0),
        Some(v) => Ok(frame_ops::own_keys(v)?.into_iter().collect::<std::collections::HashSet<Key>>().len()),
    }
}
fn wrong_rows(len: usize, n: usize) -> String { format!("replacement has {} {}, data has {}", len, if len == 1 { "row" } else { "rows" }, n) }
/// A column as doubles, or None where the table has none (R's NULL).
fn opt_num(f: &Frame, name: &str) -> Result<Option<Vec<f64>>, String> {
    match f.get(name) { Some(v) => as_double(v, name).map(Some), None => Ok(None) }
}

/// `add_rsq_one(dat, what)`.
fn add_rsq_one(dat: &mut Frame, what: &str, warnings: &mut Vec<String>) -> Result<(), String> {
    let n = dat.nrow();
    let c = |stem: &str| format!("{stem}.{what}");
    if dat.get(&c("units")).is_none() { dat.push(c("units"), Value::Lgl(vec![None; n], None)); }
    if n_unique(dat.get(what))? != 1 { return Err("length(unique(dat[[what]])) == 1 is not TRUE".to_string()); }
    if n_unique(dat.get(&c("units")))? != 1 { return Err("length(unique(dat[[paste0(\"units.\", what)]])) == 1 is not TRUE".to_string()); }
    if dat.get(&c("rsq")).is_some() { return Ok(()); }

    // dat$pval[dat$pval < 1e-300] <- 1e-300
    match opt_num(dat, &c("pval"))? {
        None => return Err(wrong_rows(0, n)),
        Some(mut p) => {
            for v in p.iter_mut() { if *v < 1e-300 { *v = 1e-300; } }
            frame_ops::set_col(dat, &c("pval"), Value::dbl(p))?;
        }
    }
    let units: Vec<Option<String>> = match dat.get(&c("units")).unwrap() {
        Value::Str(s, _) => s.clone(),
        Value::Lgl(s, _) if s.iter().all(|x| x.is_none()) => vec![None; n],
        _ => return Err(not_ported("units that are not character strings")),
    };
    let set_part = |dat: &mut Frame, name: &str, ind: &[bool], vals: &[f64], start: Option<Vec<f64>>| -> Result<(), String> {
        // x[ind] <- vals on a column that may not exist yet (NULL grows to the last TRUE)
        let mut x = match start { Some(x) => x, None => vec![NA; ind.iter().rposition(|&b| b).map(|i| i + 1).unwrap_or(0)] };
        let places: Vec<usize> = (0..ind.len()).filter(|&i| ind[i]).collect();
        if !places.is_empty() && vals.is_empty() { return Err("replacement has length zero".to_string()); }
        for (k, &i) in places.iter().enumerate() { x[i] = vals[k % vals.len()]; }
        if x.len() != dat.nrow() { return Err(wrong_rows(x.len(), dat.nrow())); }
        frame_ops::set_col(dat, name, Value::dbl(x))
    };
    let na_of = |v: &Option<Vec<f64>>, i: usize| v.as_ref().map(|v| v[i].is_nan());
    if units[0].as_deref() == Some("log odds") {
        if dat.get(&c("prevalence")).is_none() {
            dat.push(c("prevalence"), Value::dbl(vec![0.1; n]));
            warnings.push(format!("Assuming {what} prevalence of 0.1. Alternatively, add prevalence.{what} column and re-run."));
        }
        let cols = [opt_num(dat, &c("beta"))?, opt_num(dat, &c("eaf"))?, opt_num(dat, &c("ncase"))?, opt_num(dat, &c("ncontrol"))?, opt_num(dat, &c("prevalence"))?];
        frame_ops::set_col(dat, &c("rsq"), Value::Lgl(vec![None; n], None))?;
        // a column that is absent makes the index empty
        if cols.iter().any(|v| v.is_none()) { return Ok(()); }
        let ind: Vec<bool> = (0..n).map(|i| cols.iter().all(|v| na_of(v, i) == Some(false))).collect();
        if ind.iter().any(|&b| b) {
            let sel = |v: &Option<Vec<f64>>| -> Vec<f64> { (0..n).filter(|&i| ind[i]).map(|i| v.as_ref().unwrap()[i]).collect() };
            let (ncase, ncontrol) = (sel(&cols[2]), sel(&cols[3]));
            // the prevalence is given whole, not the rows of the index
            let r = get_r_from_lor(&sel(&cols[0]), &sel(&cols[1]), &ncase, &ncontrol, cols[4].as_ref().unwrap(), "logit", false, warnings)?;
            let rsq: Vec<f64> = r.iter().map(|&v| sq(v)).collect();
            set_part(dat, &c("rsq"), &ind, &rsq, Some(vec![NA; n]))?;
            let eff: Vec<f64> = (0..ncase.len()).map(|i| effective_n(ncase[i], ncontrol[i])).collect();
            let start = opt_num(dat, &c("effective_n"))?;
            set_part(dat, &c("effective_n"), &ind, &eff, start)?;
        }
    } else if units.iter().all(|u| u.as_deref().map(|s| s.contains("SD")).unwrap_or(false))
        && !opt_num(dat, &c("eaf"))?.map(|v| v.iter().any(|x| x.is_nan())).unwrap_or(false) {
        let (beta, eaf) = (opt_num(dat, &c("beta"))?, opt_num(dat, &c("eaf"))?);
        let (beta, eaf) = match (beta, eaf) { (Some(b), Some(e)) => (b, e), _ => return Err(wrong_rows(0, n)) };
        // 2 * beta^2 * eaf * (1 - eaf)
        let rsq: Vec<f64> = (0..n).map(|i| mul(mul(mul(2.0, sq(beta[i])), eaf[i]), sub(1.0, eaf[i]))).collect();
        frame_ops::set_col(dat, &c("rsq"), Value::dbl(rsq))?;
        if let Some(v) = dat.get(&c("samplesize")).cloned() { frame_ops::set_col(dat, &c("effective_n"), v)?; }
    } else {
        let (pval, size) = (opt_num(dat, &c("pval"))?, opt_num(dat, &c("samplesize"))?);
        frame_ops::set_col(dat, &c("rsq"), Value::Lgl(vec![None; n], None))?;
        let size = match size { Some(s) => s, None => return Ok(()) };
        let pval = pval.unwrap();
        let ind: Vec<bool> = (0..n).map(|i| !pval[i].is_nan() && !size[i].is_nan()).collect();
        if ind.iter().any(|&b| b) {
            let (beta, se) = (opt_num(dat, &c("beta"))?, opt_num(dat, &c("se"))?);
            let (beta, se) = match (beta, se) { (Some(b), Some(s)) => (b, s), _ => return Err("replacement has length zero".to_string()) };
            let sel = |v: &[f64]| -> Vec<f64> { (0..n).filter(|&i| ind[i]).map(|i| v[i]).collect() };
            let r = get_r_from_bsen(&sel(&beta), &sel(&se), &sel(&size), warnings);
            let rsq: Vec<f64> = r.iter().map(|&v| sq(v)).collect();
            set_part(dat, &c("rsq"), &ind, &rsq, Some(vec![NA; n]))?;
            let v = dat.get(&c("samplesize")).cloned().unwrap();
            frame_ops::set_col(dat, &c("effective_n"), v)?;
        }
    }
    Ok(())
}

/// `add_rsq(dat)`: `add_rsq_one` on the rows of each exposure, then of each outcome.
pub fn add_rsq(dat: &Frame, warnings: &mut Vec<String>) -> Result<Frame, String> {
    let mut dat = dat.clone();
    for what in ["exposure", "outcome"] {
        let id = format!("id.{what}");
        let Some(col) = dat.get(&id) else { continue };
        let keys = frame_ops::own_keys(col)?;
        if keys.iter().any(|k| *k == Key::Na) { return Err(not_ported("a missing id.exposure or id.outcome")); }
        let mut ids: Vec<&Key> = Vec::new();
        for k in &keys { if !ids.contains(&k) { ids.push(k); } }
        let mut parts: Vec<Frame> = Vec::new();
        for id in ids {
            let rows: Vec<usize> = (0..keys.len()).filter(|&i| keys[i] == *id).collect();
            let mut part = frame_ops::take_rows(&dat, &rows);
            add_rsq_one(&mut part, what, warnings)?;
            parts.push(part);
        }
        dat = frame_ops::rbind(&parts)?;
    }
    Ok(dat)
}

/// `steiger_filtering_internal(dat)`.
fn steiger_filtering_internal(dat: &Frame, warnings: &mut Vec<String>) -> Result<Frame, String> {
    let mut dat = dat.clone();
    let n = dat.nrow();
    for c in ["units.outcome", "units.exposure"] {
        if dat.get(c).is_none() { dat.push(c, Value::Lgl(vec![None; n], None)); }
    }
    for c in ["exposure", "outcome", "units.exposure", "units.outcome"] {
        if n_unique(frame_ops::dollar(&dat, c))? != 1 { return Err(format!("length(unique(dat${c})) == 1 is not TRUE")); }
    }
    let mut dat = add_rsq(&dat, warnings)?;
    let n = dat.nrow();
    let sqrt_of = |name: &str, warnings: &mut Vec<String>| -> Result<Vec<f64>, String> {
        Ok(ops::sqrt_vec(&as_double(dat.get(name).expect("add_rsq makes the column"), name)?, warnings))
    };
    let (rsq_exp, rsq_out) = (opt_num(&dat, "rsq.exposure")?.unwrap_or_default(), opt_num(&dat, "rsq.outcome")?.unwrap_or_default());
    // the arguments of r.test are evaluated when it first uses them: r12, r34, then n and n2
    let r12 = sqrt_of("rsq.exposure", warnings)?;
    let r34 = sqrt_of("rsq.outcome", warnings)?;
    let (n1, n2) = (opt_num(&dat, "effective_n.exposure")?, opt_num(&dat, "effective_n.outcome")?);
    // r.test: a NULL n2 takes n; a NULL n leaves nothing
    let z = match (&n1, &n2) {
        (None, _) => Vec::new(),
        (Some(a), None) => r_test_z(a, a, &r12, &r34, warnings),
        (Some(a), Some(b)) => r_test_z(a, b, &r12, &r34, warnings),
    };
    let dir: Vec<Option<bool>> = (0..n).map(|i| if rsq_exp[i].is_nan() || rsq_out[i].is_nan() { None } else { Some(rsq_exp[i] > rsq_out[i]) }).collect();
    frame_ops::set_col(&mut dat, "steiger_dir", Value::Lgl(dir, None))?;
    if z.len() != n { return Err(wrong_rows(z.len(), n)); }
    frame_ops::set_col(&mut dat, "steiger_pval", Value::dbl(z.iter().map(|&v| two_sided(v)).collect()))?;
    Ok(dat)
}

/// `steiger_filtering(dat)`: for every variant of every pair the variance it explains in
/// the exposure and in the outcome, and the test of their difference.
pub fn steiger_filtering(dat: &Frame) -> Outcome {
    let mut warnings = Vec::new();
    let value = (|| {
        let ps = pairs(dat)?;
        if ps.iter().any(|p| p.na_id) { return Err(not_ported("a missing id.exposure or id.outcome")); }
        let mut frames: Vec<Frame> = Vec::new();
        for p in &ps { frames.push(steiger_filtering_internal(&frame_ops::take_rows(dat, &p.rows), &mut warnings)?); }
        Ok(Value::Frame(frame_ops::rbind(&frames)?))
    })();
    Outcome { warnings, value }
}
