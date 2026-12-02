// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! optim (Nelder-Mead) against R (fixtures/stats_optim.txt, made by
//! fixtures/stats_gen_optim.R). The objective functions repeat those of the R script,
//! operation for operation.
mod stats_fixture;
use mr_rstats::stats::{self, sum, OptimControl};
use stats_fixture::{run, Out};

fn sq(a: f64) -> f64 { a * a }
fn objective(name: &str, x: &[f64]) -> f64 {
    match name {
        "rosenbrock" => 100.0 * sq(x[1] - x[0] * x[0]) + sq(1.0 - x[0]),
        "sphere" => sum(&x.iter().map(|&v| v * v).collect::<Vec<_>>(), false),
        "quad3" => sq(x[0] - 1.0) + 2.0 * sq(x[1] + 0.5) + 3.0 * sq(x[2] - 0.25) + x[0] * x[1] - 0.5 * x[1] * x[2],
        "absdev" => { let c = [0.3, -1.2, 2.5]; sum(&x.iter().enumerate().map(|(i, &v)| (v - c[i]).abs()).collect::<Vec<_>>(), false) }
        "powell" => sq(x[0] + 10.0 * x[1]) + 5.0 * sq(x[2] - x[3]) + sq(sq(x[1] - 2.0 * x[2])) + 10.0 * sq(sq(x[0] - x[3])),
        "beale" => sq(1.5 - x[0] + x[0] * x[1]) + sq(2.25 - x[0] + x[0] * x[1] * x[1]) + sq(2.625 - x[0] + x[0] * x[1] * x[1] * x[1]),
        "booth" => sq(x[0] + 2.0 * x[1] - 7.0) + sq(2.0 * x[0] + x[1] - 5.0),
        "himmelblau" => sq(x[0] * x[0] + x[1] - 11.0) + sq(x[0] + x[1] * x[1] - 7.0),
        "parabola" => sq(x[0] - 0.7) + 0.1,
        "wall" => if x[0] < 0.0 { f64::NAN } else { sq(x[0] - 0.25) + sq(x[1] - 1.0) + x[0] * x[1] },
        "flat" => 3.5,
        "steps" => sq(x[0].floor()) + sq((x[1] * 2.0).floor()) + 1.0,
        "expsum" => x[0].exp() + (-x[0]).exp() + (0.5 * x[1]).exp() + (-0.25 * x[1]).exp() + x[0] * x[1] * 0.1,
        "logcos" => (1.0 + x[0] * x[0]).ln() + (1.0 - x[1].cos()) + 0.01 * x[1] * x[1],
        "negpeak" => -1.0 / (1.0 + sq(x[0] - 0.5) + 2.0 * sq(x[1] + 0.25)),
        "tiny" => 2f64.powi(-600) * (sq(x[0] - 1.0) + sq(x[1] - 2.0)),
        "huge" => 2f64.powi(600) * (sq(x[0] - 1.0) + sq(x[1] - 2.0)) + 2f64.powi(640),
        "infwall" => if x[0] * x[0] + x[1] * x[1] > 4.0 { f64::INFINITY } else { sq(x[0] - 1.9) + sq(x[1] - 1.0) },
        _ => panic!("objective {name}"),
    }
}
fn put(out: &mut Out, r: stats::Warned<Result<stats::Optim, String>>, hessian: bool) {
    out.warns(&r.warnings);
    match r.value {
        Err(e) => out.err(&e),
        Ok(o) => {
            out.dbl("par", &o.par);
            out.num("value", o.value);
            out.raw(format!("counts {} NA", o.counts));
            out.int("convergence", &[o.convergence as i64]);
            match (&o.hessian, hessian) { (Some(h), _) => out.mat("hessian", h), _ => out.raw("hessian NULL".into()) }
        }
    }
}

#[test]
fn optim_matches_r() {
    run("stats_optim", &|c, out| {
        match c.func.as_str() {
            "optim" => {
                let par = c.vec("par");
                let mut con = OptimControl::new(par.len());
                if let Some(m) = c.arg("maxit") { con.maxit = m.parse().unwrap(); }
                if let Some(v) = c.arg_f64("fnscale") { con.fnscale = v; }
                if let Some(v) = c.arg_f64("reltol") { con.reltol = v; }
                if let Some(v) = c.arg_f64("abstol") { con.abstol = v; }
                if c.has("parscale") { con.parscale = c.vec("parscale").to_vec(); }
                if c.has("ndeps") { con.ndeps = c.vec("ndeps").to_vec(); }
                let name = c.arg("obj").unwrap();
                let hessian = c.flag("hessian");
                put(out, stats::optim_nelder_mead(par, |x| objective(name, x), &con, hessian), hessian);
            }
            "ml" => {
                // mr_two_sample_ml of TwoSampleMR/R/mr.R
                let (b_exp, b_out, se_exp, se_out) = (c.vec("b_exp"), c.vec("b_out"), c.vec("se_exp"), c.vec("se_out"));
                let n = b_exp.len();
                let loglik = |p: &[f64]| {
                    0.5 * sum(&(0..n).map(|i| sq(b_exp[i] - p[i]) / sq(se_exp[i])).collect::<Vec<_>>(), false)
                        + 0.5 * sum(&(0..n).map(|i| sq(b_out[i] - p[n] * p[i]) / sq(se_out[i])).collect::<Vec<_>>(), false)
                };
                let mut start = b_exp.to_vec();
                start.push(sum(&(0..n).map(|i| b_exp[i] * b_out[i] / sq(se_out[i])).collect::<Vec<_>>(), false)
                    / sum(&(0..n).map(|i| sq(b_exp[i]) / sq(se_out[i])).collect::<Vec<_>>(), false));
                let mut con = OptimControl::new(n + 1);
                con.maxit = 25000;
                put(out, stats::optim_nelder_mead(&start, loglik, &con, true), true);
            }
            _ => return false,
        }
        true
    });
}

/// Every bit of what optim returned.
fn bits(r: &stats::Warned<Result<stats::Optim, String>>) -> String {
    let b = |v: &[f64]| v.iter().map(|x| format!("{:016x}", x.to_bits())).collect::<Vec<_>>().join(" ");
    match &r.value {
        Err(e) => format!("{:?} error {e}", r.warnings),
        Ok(o) => format!("{:?} par {} value {} counts {} convergence {} hessian {:?}", r.warnings, b(&o.par), b(&[o.value]), o.counts, o.convergence, o.hessian.as_ref().map(|h| b(&h.data))),
    }
}

/// The entry point with the wide centroid against the one that follows the C source loop for
/// loop: the objectives of the fixture from several starts, and sums of squares in 1 to 40
/// dimensions (the simplex of more than 8 coordinates takes the wide loop, the rest of the
/// coordinates the narrow one), with shrink steps, stops at maxit and values that are not
/// finite; and the same with the coordinates shared out among threads.
#[test]
fn wide_centroid_is_the_same() {
    let mut state = 0x2545_F491_4F6C_DD1Du64;
    let mut unif = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; (state >> 11) as f64 / (1u64 << 53) as f64 };
    let mut calls = 0;
    for (name, dim) in [("rosenbrock", 2), ("sphere", 5), ("quad3", 3), ("absdev", 3), ("powell", 4), ("beale", 2), ("wall", 2), ("steps", 2), ("infwall", 2), ("flat", 2), ("parabola", 1)] {
        for _ in 0..6 {
            let par: Vec<f64> = (0..dim).map(|_| 4.0 * unif() - 2.0).collect();
            let con = OptimControl::new(dim);
            let a = stats::optim_nelder_mead(&par, |x| objective(name, x), &con, true);
            let b = stats::optim_nelder_mead_wide(&par, |x| objective(name, x), &con, true, None);
            assert_eq!(bits(&a), bits(&b), "{name} from {par:?}");
            calls += 1;
        }
    }
    for dim in [1usize, 7, 8, 9, 15, 16, 17, 23, 33, 40] {
        for (round, maxit) in [500, 3000, 20000].into_iter().enumerate() {
            let centre: Vec<f64> = (0..dim).map(|_| unif() - 0.5).collect();
            let scale: Vec<f64> = (0..dim).map(|_| 0.01 + unif()).collect();
            let par: Vec<f64> = (0..dim).map(|i| if round == 1 && i % 3 == 0 { 0.0 } else { unif() - 0.5 }).collect();
            let obj = |x: &[f64]| {
                let s = sum(&(0..dim).map(|i| sq(x[i] - centre[i]) / scale[i]).collect::<Vec<_>>(), false);
                if round == 2 && x[0] > 0.45 { f64::INFINITY } else { s + 0.1 * (x[0] * x[dim - 1]) }
            };
            let mut con = OptimControl::new(dim);
            con.maxit = maxit;
            let a = stats::optim_nelder_mead(&par, obj, &con, false);
            let b = stats::optim_nelder_mead_wide(&par, obj, &con, false, None);
            assert_eq!(bits(&a), bits(&b), "{dim} dimensions, maxit {maxit}");
            // on threads, of which a changing number is free
            let asked = std::sync::atomic::AtomicUsize::new(0);
            let now = || { let k = asked.fetch_add(1, std::sync::atomic::Ordering::Relaxed); [3, 1, 2, 4, 9, 0][(k / 3 + round) % 6] };
            for max in [2, 4] {
                let c = stats::optim_nelder_mead_wide(&par, obj, &con, false, Some(&stats::Threads { max, now: &now, from: 2 }));
                assert_eq!(bits(&a), bits(&c), "{dim} dimensions, maxit {maxit}, {max} threads");
            }
            calls += 1;
        }
    }
    assert_eq!(calls, 96);
}
