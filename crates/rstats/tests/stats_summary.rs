// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The summaries against R (fixtures/stats_summary_*.txt, made by fixtures/stats_gen_summary.R).
mod stats_fixture;
use mr_rstats::stats::{self, Use, Warned};
use stats_fixture::{run, Out};

fn use_of(s: &str) -> Use {
    match s {
        "all.obs" => Use::AllObs,
        "complete.obs" => Use::CompleteObs,
        "pairwise.complete.obs" => Use::PairwiseCompleteObs,
        "everything" => Use::Everything,
        "na.or.complete" => Use::NaOrComplete,
        _ => panic!("use {s}"),
    }
}
fn warned(out: &mut Out, w: Warned<f64>) { out.warns(&w.warnings); out.num("value", w.value); }
fn res(out: &mut Out, r: Result<f64, String>) { match r { Ok(v) => out.num("value", v), Err(e) => out.err(&e) } }
fn resv(out: &mut Out, r: Result<Vec<f64>, String>) { match r { Ok(v) => out.dbl("value", &v), Err(e) => out.err(&e) } }

#[test]
fn summaries_match_r() {
    for name in ["stats_summary_1", "stats_summary_2"] { run(name, &|c, out| {
        let narm = c.flag("na.rm");
        let dec = c.flag("decreasing");
        match c.func.as_str() {
            "sum" => out.num("value", stats::sum(c.vec("x"), narm)),
            "mean" => out.num("value", if narm { stats::mean_na_rm(c.vec("x")) } else { stats::mean(c.vec("x")) }),
            "max" => warned(out, stats::max(c.vec("x"), narm)),
            "min" => warned(out, stats::min(c.vec("x"), narm)),
            "range" => { let r = stats::range(c.vec("x"), narm); out.warns(&r.warnings); out.dbl("value", &r.value); }
            "var" => out.num("value", stats::var(c.vec("x"), narm)),
            "sd" => out.num("value", stats::sd(c.vec("x"), narm)),
            "median" => out.num("value", stats::median(c.vec("x"), narm)),
            "mad" => out.num("value", stats::mad(c.vec("x"), narm)),
            "quantile" => resv(out, stats::quantile7(c.vec("x"), &[0.0, 0.25, 0.5, 0.75, 1.0], narm)),
            "quantile9" => resv(out, stats::quantile7(c.vec("x"), &[0.0, 0.1, 0.25, 1.0 / 3.0, 0.5, 0.9, 0.99, 1.0], narm)),
            "quantile21" => resv(out, stats::quantile7(c.vec("x"), &(0..=20).map(|i| i as f64 / 20.0).collect::<Vec<_>>(), narm)),
            "IQR" => res(out, stats::iqr(c.vec("x"), narm)),
            "cumsum" => out.dbl("value", &stats::cumsum(c.vec("x"))),
            "which.max" => out.int("value", &stats::which_max(c.vec("x")).map(|i| i as i64 + 1).into_iter().collect::<Vec<_>>()),
            "which.min" => out.int("value", &stats::which_min(c.vec("x")).map(|i| i as i64 + 1).into_iter().collect::<Vec<_>>()),
            "order" => out.int("value", &stats::order(c.vec("x"), dec).iter().map(|&i| i as i64 + 1).collect::<Vec<_>>()),
            "sort" => out.dbl("value", &stats::sort(c.vec("x"), dec)),
            "cov" => res(out, stats::cov(c.vec("x"), c.vec("y"), use_of(c.arg("use").unwrap()))),
            "cor" => match stats::cor(c.vec("x"), c.vec("y"), use_of(c.arg("use").unwrap())) {
                Ok(w) => warned(out, w),
                Err(e) => out.err(&e),
            },
            "weighted.mean" => res(out, stats::weighted_mean(c.vec("x"), c.vec("y"), narm)),
            "covm1" | "covm2" => {
                let y = if c.func == "covm2" { Some(c.mat("y")) } else { None };
                match stats::cov_matrix(&c.mat("x"), y.as_ref(), use_of(c.arg("use").unwrap())) {
                    Ok(m) => out.mat("value", &m),
                    Err(e) => out.err(&e),
                }
            }
            "corm1" | "corm2" => {
                let y = if c.func == "corm2" { Some(c.mat("y")) } else { None };
                match stats::cor_matrix(&c.mat("x"), y.as_ref(), use_of(c.arg("use").unwrap())) {
                    Ok(w) => { out.warns(&w.warnings); out.mat("value", &w.value); }
                    Err(e) => out.err(&e),
                }
            }
            "rowSums" => out.dbl("value", &stats::row_sums(&c.mat("x"), narm)),
            "colSums" => out.dbl("value", &stats::col_sums(&c.mat("x"), narm)),
            "rowMeans" => out.dbl("value", &stats::row_means(&c.mat("x"), narm)),
            "colMeans" => out.dbl("value", &stats::col_means(&c.mat("x"), narm)),
            _ => return false,
        }
        true
    }); }
}
