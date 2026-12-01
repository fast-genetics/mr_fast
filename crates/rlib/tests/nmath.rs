// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! The distribution functions against R 4.3.3, bit for bit. The fixtures
//! `fixtures/nmath_<function>.tsv` are made by `fixtures/make_nmath_fixtures.R`: on each line
//! the arguments (doubles as their 64 bits in hexadecimal, logicals as T or F) and R's result.
//! A result that is a number must have the same bits; NA must be NA and NaN must be NaN (the
//! sign and payload of a NaN are not compared, as the answer key of mr_fast does not hold them).
//! Set MR_RLIB_FIXTURES to a directory to run a larger set made by the same script.

use mr_base::is_na;
use mr_rlib::nmath::*;
use std::path::PathBuf;

fn dir() -> PathBuf {
    match std::env::var("MR_RLIB_FIXTURES") {
        Ok(d) => PathBuf::from(d),
        Err(_) => PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures"),
    }
}

#[derive(Clone, Copy)]
struct A<'a>(&'a str);
impl A<'_> {
    fn f(self) -> f64 { f64::from_bits(u64::from_str_radix(self.0, 16).expect("a double as 16 hexadecimal digits")) }
    fn b(self) -> bool {
        match self.0 { "T" => true, "F" => false, o => panic!("not a logical: {o}") }
    }
}

fn same(expected: f64, got: f64) -> bool {
    if expected.is_nan() { got.is_nan() && is_na(expected) == is_na(got) } else { expected.to_bits() == got.to_bits() }
}

/// Runs `f` on the arguments of every line of the fixture and compares with the last column.
fn check(name: &str, f: impl Fn(&[A]) -> f64) {
    let path = dir().join(format!("nmath_{name}.tsv"));
    let text = std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("{}: {e}", path.display()));
    let (mut n, mut bad) = (0usize, 0usize);
    for line in text.lines() {
        let cells: Vec<A> = line.split('\t').map(A).collect();
        let (args, exp) = cells.split_at(cells.len() - 1);
        let exp = exp[0].f();
        let got = f(args);
        n += 1;
        if !same(exp, got) {
            bad += 1;
            if bad <= 5 {
                let shown: Vec<String> = args.iter().map(|a| if a.0.len() == 16 { format!("{:e}", a.f()) } else { a.0.to_string() }).collect();
                eprintln!("{name}({}): R {:e} [{:016x}], port {:e} [{:016x}]", shown.join(", "), exp, exp.to_bits(), got, got.to_bits());
            }
        }
    }
    eprintln!("{name}: {} identical, {bad} different", n - bad);
    assert!(n > 0, "{name}: empty fixture");
    assert_eq!(bad, 0, "{name}: {bad} of {n} values differ from R");
}

#[test] fn pnorm_() { check("pnorm", |a| pnorm(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn dnorm_() { check("dnorm", |a| dnorm(a[0].f(), a[1].f(), a[2].f(), a[3].b())); }
#[test] fn qnorm_() { check("qnorm", |a| qnorm(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn pt_() { check("pt", |a| pt(a[0].f(), a[1].f(), a[2].b(), a[3].b())); }
#[test] fn pchisq_() { check("pchisq", |a| pchisq(a[0].f(), a[1].f(), a[2].b(), a[3].b())); }
#[test] fn pgamma_() { check("pgamma", |a| pgamma(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn dgamma_() { check("dgamma", |a| dgamma(a[0].f(), a[1].f(), a[2].f(), a[3].b())); }
#[test] fn pbeta_() { check("pbeta", |a| pbeta(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn pf_() { check("pf", |a| pf(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn dbinom_() { check("dbinom", |a| dbinom(a[0].f(), a[1].f(), a[2].f(), a[3].b())); }
#[test] fn pbinom_() { check("pbinom", |a| pbinom(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn dpois_() { check("dpois", |a| dpois(a[0].f(), a[1].f(), a[2].b())); }
#[test] fn gammafn_() { check("gammafn", |a| gammafn(a[0].f())); }
#[test] fn lgammafn_() { check("lgammafn", |a| lgammafn(a[0].f())); }
#[test] fn beta_() { check("beta", |a| beta(a[0].f(), a[1].f())); }
#[test] fn lbeta_() { check("lbeta", |a| lbeta(a[0].f(), a[1].f())); }
#[test] fn qgamma_() { check("qgamma", |a| qgamma(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn qchisq_() { check("qchisq", |a| qchisq(a[0].f(), a[1].f(), a[2].b(), a[3].b())); }
#[test] fn qbeta_() { check("qbeta", |a| qbeta(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn qf_() { check("qf", |a| qf(a[0].f(), a[1].f(), a[2].f(), a[3].b(), a[4].b())); }
#[test] fn r_pow_() { check("r_pow", |a| r_pow_op(a[0].f(), a[1].f())); }

/// `x ^ y` at the level of R: NA and NaN are settled before R_pow, like for the functions above.
fn r_pow_op(x: f64, y: f64) -> f64 { r_pow(x, y) }

#[test]
fn binom_test_() {
    use tests_stat::binom_test;
    let text = std::fs::read_to_string(dir().join("nmath_binom_test.tsv")).unwrap();
    let (mut n, mut bad) = (0, 0);
    for line in text.lines() {
        let c: Vec<&str> = line.split('\t').collect();
        let got = binom_test(A(c[0]).f(), A(c[1]).f(), A(c[2]).f());
        n += 1;
        let ok = match (&got, c[3]) {
            (Err(m), "ERROR") => m == c[4],
            (Ok(b), e) if e != "ERROR" => same(A(c[3]).f(), b.p_value) && same(A(c[4]).f(), b.estimate),
            _ => false,
        };
        if !ok {
            bad += 1;
            if bad <= 5 { eprintln!("binom.test({}, {}, {}): R {:?}, port {:?}", A(c[0]).f(), A(c[1]).f(), A(c[2]).f(), &c[3..], got); }
        }
    }
    eprintln!("binom_test: {} identical, {bad} different", n - bad);
    assert!(n > 0);
    assert_eq!(bad, 0);
}

#[test]
fn r_test_() {
    use tests_stat::{fisherz, fisherz2r, r_test_independent};
    let text = std::fs::read_to_string(dir().join("nmath_r_test.tsv")).unwrap();
    let (mut n, mut bad) = (0, 0);
    for line in text.lines() {
        let c: Vec<&str> = line.split('\t').collect();
        let v: Vec<f64> = c[1..].iter().map(|s| A(s).f()).collect();
        n += 1;
        let ok = match c[0] {
            "n2" => { let (z, p) = r_test_independent(v[0], v[2], v[3], Some(v[1]), true); same(v[4], z) && same(v[5], p) }
            "one" => { let (z, p) = r_test_independent(v[0], v[2], v[3], None, false); same(v[4], z) && same(v[5], p) }
            "fisherz" => same(v[1], fisherz(v[0])) && same(v[2], fisherz2r(v[0] * 30. - 15.)),
            o => panic!("unknown line {o}"),
        };
        if !ok {
            bad += 1;
            if bad <= 5 { eprintln!("r.test {}: {:?}", c[0], v); }
        }
    }
    eprintln!("r_test: {} identical, {bad} different", n - bad);
    assert!(n > 0);
    assert_eq!(bad, 0);
}

/// Functions that R code cannot call but libR exports, from `fixtures/nmath_internal.tsv`
/// (made by `fixtures/make_nmath_internal_fixtures.R` through a compiled C file).
#[test]
fn internal_() {
    let text = std::fs::read_to_string(dir().join("nmath_internal.tsv")).unwrap();
    let mut counts: std::collections::BTreeMap<String, (usize, usize)> = Default::default();
    for line in text.lines() {
        let c: Vec<&str> = line.split('\t').collect();
        let f = |i: usize| A(c[i]).f();
        let int = |i: usize| c[i].parse::<i32>().unwrap();
        let lg = |i: usize| c[i] == "1";
        let ok = match c[0] {
            "pow_di" => same(f(3), r_pow_di(f(1), int(2))),
            "log1pmx" => same(f(2), log1pmx(f(1))),
            "lgamma1p" => same(f(2), lgamma1p(f(1))),
            "logspace_add" => same(f(3), logspace_add(f(1), f(2))),
            "logspace_sub" => same(f(3), logspace_sub(f(1), f(2))),
            "fmax2" => same(f(3), fmax2(f(1), f(2))),
            "fmin2" => same(f(3), fmin2(f(1), f(2))),
            "pnorm_both" => { let (cum, ccum) = pnorm_both(f(1), 2, lg(2)); same(f(3), cum) && same(f(4), ccum) }
            "dpois_raw" => same(f(4), dpois_raw(f(1), f(2), lg(3))),
            "dbinom_raw" => same(f(5), dbinom_raw(f(1), f(2), f(3), 1. - f(3), lg(4))),
            o => panic!("unknown line {o}"),
        };
        let e = counts.entry(c[0].to_string()).or_default();
        e.0 += 1;
        if !ok {
            e.1 += 1;
            if e.1 <= 3 { eprintln!("differs: {}", line); }
        }
    }
    let mut bad = 0;
    for (name, (n, b)) in &counts {
        eprintln!("{name}: {} identical, {b} different", n - b);
        bad += b;
    }
    assert!(!counts.is_empty());
    assert_eq!(bad, 0);
}
