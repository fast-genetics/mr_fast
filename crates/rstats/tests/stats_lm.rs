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
