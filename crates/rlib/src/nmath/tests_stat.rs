// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! Two tests the originals call: `stats::binom.test` (src/library/stats/R/binom.test.R of
//! R 4.3.3; the two-sided p-value and the estimate, which is what `TwoSampleMR::mr_sign` reads)
//! and `psych::r.test` (psych 2.4.x, R/r.test.R; the branch for two independent correlations,
//! which is the one `TwoSampleMR::mr_steiger` and `steiger_filtering` reach by giving n, n2, r12
//! and r34).

use super::{dbinom, pbinom, pnorm};

/// What of `binom.test(x, n, p)` is reproduced.
#[derive(Clone, Debug, PartialEq)]
pub struct BinomTest {
    /// `$statistic`: the number of successes (rounded)
    pub statistic: f64,
    /// `$parameter`: the number of trials (rounded)
    pub parameter: f64,
    /// `$p.value` of the two-sided test
    pub p_value: f64,
    /// `$estimate` = x / n
    pub estimate: f64,
}

/// `binom.test(x, n, p)` with `alternative = "two.sided"`: Err holds R's error message.
/// The confidence interval is not computed.
pub fn binom_test(x: f64, n: f64, p: f64) -> Result<BinomTest, String> {
    let xr = x.round_ties_even();
    if x.is_nan() || x < 0. || (x - xr).abs() > 1e-7 {
        return Err("'x' must be nonnegative and integer".into());
    }
    let x = xr;
    let nr = n.round_ties_even();
    if n.is_nan() || n < 1. || (n - nr).abs() > 1e-7 || x > nr {
        return Err("'n' must be a positive integer >= 'x'".into());
    }
    let n = nr;
    if p.is_nan() || p < 0. || p > 1. {
        return Err("'p' must be a single number between 0 and 1".into());
    }
    let pval = if p == 0. {
        if x == 0. { 1. } else { 0. }
    } else if p == 1. {
        if x == n { 1. } else { 0. }
    } else {
        // the sum of the probabilities of the outcomes that are no more likely than x, with a
        // little fuzz, done from the two tails
        let rel_err = 1. + 1e-7;
        let d = dbinom(x, n, p, false);
        let m = n * p;
        if x == m {
            1.
        } else if x < m {
            let mut y = 0f64;
            let mut i = m.ceil();
            while i <= n {
                if dbinom(i, n, p, false) <= d * rel_err { y += 1.; }
                i += 1.;
            }
            pbinom(x, n, p, true, false) + pbinom(n - y, n, p, false, false)
        } else {
            let mut y = 0f64;
            let mut i = 0f64;
            while i <= m.floor() {
                if dbinom(i, n, p, false) <= d * rel_err { y += 1.; }
                i += 1.;
            }
            pbinom(y - 1., n, p, true, false) + pbinom(x - 1., n, p, false, false)
        }
    };
    Ok(BinomTest { statistic: x, parameter: n, p_value: pval, estimate: x / n })
}

/// psych::fisherz(rho) = 0.5 * log((1 + rho)/(1 - rho)).
pub fn fisherz(rho: f64) -> f64 { 0.5 * ((1. + rho) / (1. - rho)).ln() }

/// psych::fisherz2r(z) = (exp(2z) - 1)/(1 + exp(2z)).
pub fn fisherz2r(z: f64) -> f64 { ((2. * z).exp() - 1.) / (1. + (2. * z).exp()) }

/// `psych::r.test(n, r12, r34, n2 = n2)`: the test of the difference between two independent
/// correlations. Returns (`$z`, `$p`); `n2 = None` stands for the default (n2 = n), and
/// `twotailed` is R's default TRUE when true.
pub fn r_test_independent(n: f64, r12: f64, r34: f64, n2: Option<f64>, twotailed: bool) -> (f64, f64) {
    let xy_z = 0.5 * ((1. + r12) / (1. - r12)).ln();
    let xz_z = 0.5 * ((1. + r34) / (1. - r34)).ln();
    let n2 = n2.unwrap_or(n);
    let se_diff_r = (1. / (n - 3.) + 1. / (n2 - 3.)).sqrt();
    let diff = xy_z - xz_z;
    let z = (diff / se_diff_r).abs();
    let mut p = 1. - pnorm(z, 0., 1., true, false);
    if twotailed { p = 2. * p; }
    (z, p)
}
