// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The linear algebra routines against R (fixtures/linalg_*.txt, made by fixtures/linalg_gen.R).
mod stats_fixture;
use mr_rstats::linalg::{self, Matrix};
use stats_fixture::{run, Case, Out};

fn square(c: &Case, k: &str) -> Matrix {
    match c.arg_usize("n") { Some(n) => { let v = c.vec(k); Matrix::new(n, v.len() / n, v.to_vec()) } None => c.mat(k) }
}
fn put(out: &mut Out, r: Result<Matrix, String>) {
    match r { Ok(m) => out.mat("value", &m), Err(e) => out.err(&e) }
}

#[test]
fn linalg_matches_r() {
    for name in ["linalg_prod", "linalg_solve"] { run(name, &|c, out| {
        match c.func.as_str() {
            "matprod" => put(out, linalg::matprod(&c.mat("x"), &c.mat("y"))),
            "crossprod" => put(out, linalg::crossprod(&c.mat("x"), Some(&c.mat("y")))),
            "crossprod1" => put(out, linalg::crossprod(&c.mat("x"), None)),
            "t" => out.mat("value", &c.mat("x").t()),
            "diag" => out.dbl("value", &c.mat("x").diag()),
            "solve" => put(out, linalg::solve(&square(c, "a"), &square(c, "b"))),
            "solve1" => {
                let mut a = square(c, "a");
                if c.arg("scale").is_some() { for v in a.data.iter_mut() { *v *= f64::from_bits(((1023 - 300) as u64) << 52); } }
                match c.arg_f64("tol") {
                    Some(tol) => put(out, linalg::solve::solve_tol(&a, &Matrix::identity(a.nrow), tol)),
                    None => put(out, linalg::solve_inverse(&a)),
                }
            }
            "eigen1" => match linalg::eigen_symmetric_1x1(&c.mat("a")) {
                Ok(e) => { out.dbl("values", &e.values); out.mat("vectors", &e.vectors); }
                Err(e) => out.err(&e),
            },
            _ => return false,
        }
        true
    }); }
}
