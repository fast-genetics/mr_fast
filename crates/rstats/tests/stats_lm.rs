// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! lm, summary.lm and predict.lm against R (fixtures/stats_lm_*.txt, made by
//! fixtures/stats_gen_lm.R).
mod stats_fixture;
use mr_rstats::linalg::Matrix;
use mr_rstats::stats;
use stats_fixture::{run, Case, Out};

fn design(c: &Case) -> Matrix {
    match c.arg_usize("p") { Some(p) => { let v = c.vec("x"); Matrix::new(v.len() / p, p, v.to_vec()) } None => c.mat("x") }
}
fn opt(out: &mut Out, name: &str, v: Option<&[f64]>) {
    match v { Some(v) => out.dbl(name, v), None => out.raw(format!("{name} NULL")) }
}

#[test]
fn lm_matches_r() {
    for name in ["stats_lm_1", "stats_lm_2", "stats_lm_3"] { run(name, &|c, out| {
        let x = design(c);
        let w = if c.has("w") { Some(c.vec("w")) } else { None };
        let fit = stats::lm(&x, c.vec("y"), w, c.flag("intercept"));
        let fit = match fit { Ok(f) => f, Err(e) => { out.err(&e); return true; } };
        match c.func.as_str() {
            "lm" => {
                out.dbl("coefficients", &fit.coefficients);
                out.dbl("residuals", &fit.residuals);
                out.dbl("fitted", &fit.fitted_values);
                opt(out, "effects", fit.effects.as_deref());
                opt(out, "weights", fit.weights.as_deref());
                out.int("rank", &[fit.rank as i64]);
                out.int("df.residual", &[fit.df_residual as i64]);
                match &fit.qr {
                    Some(q) => {
                        out.mat("qr", &q.qr);
                        out.dbl("qraux", &q.qraux);
                        out.int("pivot", &q.pivot.iter().map(|&j| j as i64 + 1).collect::<Vec<_>>());
                    }
                    None => { out.raw("qr NULL".into()); out.raw("qraux NULL".into()); out.raw("pivot NULL".into()); }
                }
                if fit.na_action.is_empty() { out.raw("na.action NULL".into()); }
                else { out.int("na.action", &fit.na_action.iter().map(|&j| j as i64 + 1).collect::<Vec<_>>()); }
            }
            "summary" => match stats::summary_lm(&fit) {
                Err(e) => out.err(&e),
                Ok(s) => {
                    out.warns(&s.warnings);
                    let s = s.value;
                    out.dbl("residuals", &s.residuals);
                    out.mat("coefficients", &s.coefficients);
                    out.int("rows", &s.coef_index.iter().map(|&j| j as i64 + 1).collect::<Vec<_>>());
                    out.lgl("aliased", &s.aliased);
                    out.num("sigma", s.sigma);
                    out.int("df", &s.df.iter().map(|&v| v as i64).collect::<Vec<_>>());
                    out.num("r.squared", s.r_squared);
                    out.num("adj.r.squared", s.adj_r_squared);
                    opt(out, "fstatistic", s.fstatistic.as_ref().map(|f| &f[..]));
                    out.mat("cov.unscaled", &s.cov_unscaled);
                    opt(out, "weights", s.weights.as_deref());
                }
            },
            "predict" => match stats::predict_lm(&fit, &match c.arg_usize("p") { Some(p) if c.inputs["newx"].dims.is_none() => { let v = c.vec("newx"); Matrix::new(v.len() / p, p, v.to_vec()) } _ => c.mat("newx") }) {
                Err(e) => out.err(&e),
                Ok(p) => {
                    out.warns(&p.warnings);
                    out.dbl("fit", &p.value.fit);
                    if p.value.non_estim.is_empty() { out.raw("nonestim NULL".into()); }
                    else { out.int("nonestim", &p.value.non_estim.iter().map(|&j| j as i64 + 1).collect::<Vec<_>>()); }
                }
            },
            _ => return false,
        }
        true
    }); }
}

/// `lm_one_pass` against `lm`: on made-up data with and without missing
/// values in the response, the regressors and the weights, the two give the same fit (every
/// field, compared through its text and the bits of its numbers) or the same error.
#[test]
fn lm_one_pass_is_lm() {
    use std::cell::Cell;
    let compared = Cell::new(0usize);
    let same = |x: &Matrix, y: &[f64], w: Option<&[f64]>, intercept: bool| {
        let (a, b) = (stats::lm(x, y, w, intercept), stats::lm_one_pass(x, y, w, intercept));
        match (&a, &b) {
            (Ok(a), Ok(b)) => {
                assert_eq!(format!("{a:?}"), format!("{b:?}"));
                let bits = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<u64>>();
                assert_eq!(bits(&a.coefficients), bits(&b.coefficients));
                assert_eq!(bits(&a.residuals), bits(&b.residuals));
                assert_eq!(bits(&a.fitted_values), bits(&b.fitted_values));
                assert_eq!(a.na_action, b.na_action);
            }
            (Err(a), Err(b)) => assert_eq!(a, b),
            _ => panic!("one stops and the other does not"),
        }
        compared.set(compared.get() + 1);
    };
    // a small generator of its own, so that the data are the same everywhere
    let mut state = 12345u64;
    let mut next = || { state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407); ((state >> 11) as f64) / (1u64 << 53) as f64 };
    for n in [1usize, 2, 5, 40, 300] {
        for round in 0..6 {
            let mut x: Vec<f64> = (0..2 * n).map(|_| next() - 0.5).collect();
            let mut y: Vec<f64> = (0..n).map(|i| 0.3 * x[i] + 0.1 * next()).collect();
            let mut w: Vec<f64> = (0..n).map(|_| 0.5 + next()).collect();
            if round >= 2 { for i in 0..n { if next() < 0.1 { y[i] = f64::NAN; } if next() < 0.1 { x[i] = f64::NAN; } if next() < 0.1 { x[n + i] = mr_base::NA_REAL; } if next() < 0.1 { w[i] = f64::NAN; } } }
            if round == 5 { w[0] = 0.0; y[n - 1] = f64::INFINITY; }
            for intercept in [false, true] {
                same(&Matrix::new(n, 2, x.clone()), &y, Some(&w), intercept);
                same(&Matrix::new(n, 2, x.clone()), &y, None, intercept);
                same(&Matrix::col_vector(&x[..n]), &y, Some(&w), intercept);
            }
        }
    }
    eprintln!("lm_one_pass against lm: {} regressions identical", compared.get());
    assert_eq!(compared.get(), 180);
}
