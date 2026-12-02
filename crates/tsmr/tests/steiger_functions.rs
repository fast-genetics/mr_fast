// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! `get_r_from_lor` and `get_r_from_pn` called directly, against values of TwoSampleMR 0.7.14
//! on the pinned platform (the answer key reaches `get_r_from_pn` only through
//! `directionality_test`, and does not reach `get_r_from_lor`). The values were printed with
//! `sprintf("%a", ...)` from:
//!   set.seed(1); lor <- rnorm(6, 0, 0.3); af <- runif(6, 0.05, 0.95)
//!   get_r_from_lor(c(lor, 0, 1e-17), c(af, 0.3, 0.2), c(1000, 500, 20, 3000, 100, 800, 5, 5), 2000, 0.1)
//!   get_r_from_lor(lor, af, 1000, c(1000, 500, 20, 3000, 100, 800), c(0.01, 0.5, 0.2, 0.3, 0.9, 0.05), model = "probit", correction = TRUE)
//!   get_r_from_pn(c(1e-5, 0.5, 1e-300, 1e-320, 1, 3e-310, 1e-100), c(1000, 50, 30000, 30000, 100, 400000, 20))
//!   get_r_from_pn(c(1e-5, 0.5), 1000)
use fast_base::hex;
use mr_tsmr::steiger::{get_r_from_lor, get_r_from_pn};

/// A double from its C99 hexadecimal text.
fn h(s: &str) -> f64 {
    let (neg, s) = match s.strip_prefix('-') { Some(r) => (true, r), None => (false, s) };
    let (man, exp) = s.strip_prefix("0x").unwrap().split_once('p').unwrap();
    let (int, frac) = man.split_once('.').unwrap_or((man, ""));
    let mut m = u64::from_str_radix(int, 16).unwrap() as f64;
    for (k, c) in frac.chars().enumerate() { m += c.to_digit(16).unwrap() as f64 / 16f64.powi(k as i32 + 1); }
    let v = m * 2f64.powi(exp.parse().unwrap());
    if neg { -v } else { v }
}
fn hexes(v: &[f64]) -> Vec<String> { v.iter().map(|&x| hex(x)).collect() }

const LOR: [&str; 6] = ["-0x1.80e4aa2705df5p-3", "0x1.c35263aff5ed4p-5", "-0x1.00b48212489afp-2", "0x1.ea11fcb7bdfdcp-2", "0x1.94e62eb1e10ap-4", "-0x1.f81884b940d2fp-3"];
const AF: [&str; 6] = ["0x1.562e1cdap-1", "0x1.9530a2f7fffffp-2", "0x1.7c57ca0533333p-1", "0x1.fde12edffffffp-2", "0x1.644752e4ccccdp-1", "0x1.e2ab9aa6p-1"];

#[test]
fn r_from_log_odds_ratio() {
    let mut lor: Vec<f64> = LOR.iter().map(|s| h(s)).collect();
    let mut af: Vec<f64> = AF.iter().map(|s| h(s)).collect();
    let mut w = Vec::new();
    let r = get_r_from_lor(&lor, &af, &[1000.0], &[1000.0, 500.0, 20.0, 3000.0, 100.0, 800.0], &[0.01, 0.5, 0.2, 0.3, 0.9, 0.05], "probit", true, &mut w).unwrap();
    assert_eq!(hexes(&r), ["-0x1.d23fa7c2bac8p-4", "0x1.216736302e595p-5", "-0x1.16a910e7f01b5p-3", "0x1.38e768e41d57p-2", "0x1.e8c12202e1844p-5", "-0x1.21eddee8a90e9p-4"]);
    lor.extend([0.0, 1e-17]);
    af.extend([0.3, 0.2]);
    let r = get_r_from_lor(&lor, &af, &[1000.0, 500.0, 20.0, 3000.0, 100.0, 800.0, 5.0, 5.0], &[2000.0], &[0.1], "logit", false, &mut w).unwrap();
    assert_eq!(hexes(&r), ["-0x1.8c181b17bdd3cp-5", "0x1.e65e4293535f7p-7", "-0x1.f0c593bfa64d2p-5", "0x1.09dd76e2f8fbp-3", "0x1.9a3f72723b5eap-6", "-0x1.f95f23ca24a5dp-6", "0x0p+0", "0x1.45727793a933fp-59"]);
    assert!(w.is_empty());
    assert_eq!(get_r_from_lor(&lor[..2], &af[..2], &[100.0], &[200.0], &[0.1, 0.1, 0.1], "logit", false, &mut w),
               Err("length(prevalence) == 1 | length(prevalence) == length(lor) is not TRUE".to_string()));
}

#[test]
fn r_from_p_value_and_sample_size() {
    let mut w = Vec::new();
    let r = get_r_from_pn(&[1e-5, 0.5, 1e-300, 1e-320, 1.0, 3e-310, 1e-100], &[1000.0, 50.0, 30000.0, 30000.0, 100.0, 400000.0, 20.0], &mut w).unwrap();
    assert_eq!(hexes(&r), ["0x1.1d087851f24b5p-3", "0x1.8fd2ebcae0aefp-4", "0x1.b1516f767e3e7p-3", "0x1.bf41bcb27acaap-3", "0x0p+0", "0x1.e744acbf9da1fp-5", "0x1.ffffffffdae0dp-1"]);
    let r = get_r_from_pn(&[1e-5, 0.5], &[1000.0], &mut w).unwrap();
    assert_eq!(hexes(&r), ["0x1.1d087851f24b5p-3", "0x1.5ddb18be5adep-6"]);
    assert!(w.is_empty());
    let r = get_r_from_pn(&[0.0], &[1000.0], &mut w).unwrap();
    assert_eq!(hexes(&r), ["NA"]);
    assert_eq!(w, ["P-value of 0 cannot be converted to R value"]);
}
