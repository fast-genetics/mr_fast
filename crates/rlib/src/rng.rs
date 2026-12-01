// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! R's random numbers in the default configuration of R >= 3.6: the Mersenne Twister with
//! `set.seed`'s scrambling, normal deviates by inversion, and `sample` by rejection sampling.
//! Follows src/main/RNG.c (RNG_Init, FixupSeeds, MT_genrand, unif_rand, R_unif_index, rbits),
//! src/nmath/snorm.c (norm_rand, case INVERSION), rnorm.c, runif.c, src/main/random.c
//! (do_sample), src/main/unique.c (do_sample2), src/library/base/R/sample.R and
//! src/library/stats/src/random.c (random2: recycling of the parameters) of R 4.3.3.
//!
//! The state is a value of type [`Rng`]; nothing is global. To reproduce an R session, make one
//! `Rng` where R calls `set.seed` and draw from it in the order R draws.

use crate::nmath::qnorm;
use mr_base::NA_REAL;
use std::collections::HashSet;

const N: usize = 624;
const M: usize = 397;
const MATRIX_A: u32 = 0x9908b0df;
const UPPER_MASK: u32 = 0x80000000;
const LOWER_MASK: u32 = 0x7fffffff;
/// 1/(2^32 - 1)
const I2_32M1: f64 = 2.328306437080797e-10;
const INT_MAX: f64 = 2147483647.;

/// The warning of rnorm, runif when a parameter is invalid and a NaN results.
pub const WARN_NAS: &str = "NAs produced";

/// The state of R's Mersenne Twister: the 624 words and the position in them
/// (`.Random.seed[3:626]` and `.Random.seed[2]`).
#[derive(Clone, Debug)]
pub struct Rng {
    mt: [u32; N],
    mti: usize,
}

impl Rng {
    /// `set.seed(seed)`.
    pub fn set_seed(seed: i32) -> Rng {
        let mut seed = seed as u32;
        // the initial scrambling
        for _ in 0..50 {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
        }
        // i_seed[0] (the position) takes a value too, and FixupSeeds then sets it to 624
        seed = seed.wrapping_mul(69069).wrapping_add(1);
        let mut mt = [0u32; N];
        for w in mt.iter_mut() {
            seed = seed.wrapping_mul(69069).wrapping_add(1);
            *w = seed;
        }
        // R draws a seed from the clock if all 624 words are zero. No 32-bit seed gives that.
        Rng { mt, mti: N }
    }

    /// MT_genrand: the next 32 bits, as a double in [0, 1).
    fn mt_genrand(&mut self) -> f64 {
        const MAG01: [u32; 2] = [0x0, MATRIX_A];
        if self.mti >= N {
            let mt = &mut self.mt;
            let mut y;
            let mut kk = 0;
            while kk < N - M {
                y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M] ^ (y >> 1) ^ MAG01[(y & 0x1) as usize];
                kk += 1;
            }
            while kk < N - 1 {
                y = (mt[kk] & UPPER_MASK) | (mt[kk + 1] & LOWER_MASK);
                mt[kk] = mt[kk + M - N] ^ (y >> 1) ^ MAG01[(y & 0x1) as usize];
                kk += 1;
            }
            y = (mt[N - 1] & UPPER_MASK) | (mt[0] & LOWER_MASK);
            mt[N - 1] = mt[M - 1] ^ (y >> 1) ^ MAG01[(y & 0x1) as usize];
            self.mti = 0;
        }
        let mut y = self.mt[self.mti];
        self.mti += 1;
        y ^= y >> 11;
        y ^= (y << 7) & 0x9d2c5680;
        y ^= (y << 15) & 0xefc60000;
        y ^= y >> 18;
        y as f64 * 2.3283064365386963e-10
    }

    /// unif_rand(): a uniform number in (0, 1); 0 and 1 are never returned (fixup).
    pub fn unif_rand(&mut self) -> f64 {
        let x = self.mt_genrand();
        if x <= 0.0 { return 0.5 * I2_32M1; }
        if (1.0 - x) <= 0.0 { return 1.0 - 0.5 * I2_32M1; }
        x
    }

    /// norm_rand(): a standard normal deviate by inversion, from two uniform numbers.
    pub fn norm_rand(&mut self) -> f64 {
        const BIG: f64 = 134217728.; // 2^27
        let mut u1 = self.unif_rand();
        u1 = ((BIG * u1) as i32) as f64 + self.unif_rand();
        qnorm(u1 / BIG, 0.0, 1.0, true, false)
    }

    /// The C function rnorm(mu, sigma): one deviate. No number is drawn when sigma is 0 or mu
    /// is infinite, or when NaN is returned.
    pub fn rnorm1(&mut self, mu: f64, sigma: f64) -> f64 {
        if mu.is_nan() || !sigma.is_finite() || sigma < 0. { return f64::NAN; }
        if sigma == 0. || !mu.is_finite() { mu } else { mu + sigma * self.norm_rand() }
    }

    /// The C function runif(a, b): one deviate.
    pub fn runif1(&mut self, a: f64, b: f64) -> f64 {
        if !a.is_finite() || !b.is_finite() || b < a { return f64::NAN; }
        if a == b {
            a
        } else {
            let u = loop {
                let u = self.unif_rand();
                if !(u <= 0. || u >= 1.) { break u; }
            };
            a + (b - a) * u
        }
    }

    /// `rnorm(n, mean, sd)`: mean and sd are recycled. If one of them is empty every value is NA.
    /// R warns with [`WARN_NAS`] when a value of the result is NaN (or all are NA).
    pub fn rnorm(&mut self, n: usize, mean: &[f64], sd: &[f64]) -> Vec<f64> {
        if mean.is_empty() || sd.is_empty() { return vec![NA_REAL; n]; }
        (0..n).map(|i| self.rnorm1(mean[i % mean.len()], sd[i % sd.len()])).collect()
    }

    /// `runif(n, min, max)`: min and max are recycled, as in [`Rng::rnorm`].
    pub fn runif(&mut self, n: usize, min: &[f64], max: &[f64]) -> Vec<f64> {
        if min.is_empty() || max.is_empty() { return vec![NA_REAL; n]; }
        (0..n).map(|i| self.runif1(min[i % min.len()], max[i % max.len()])).collect()
    }

    /// rbits(bits): a random non-negative integer below 2^bits, in chunks of 16 bits.
    fn rbits(&mut self, bits: i32) -> f64 {
        let mut v: u64 = 0;
        let mut n = 0;
        while n <= bits {
            let v1 = (self.unif_rand() * 65536.).floor() as i32;
            v = v.wrapping_mul(65536).wrapping_add(v1 as u64);
            n += 16;
        }
        (v & ((1u64 << bits) - 1)) as f64
    }

    /// R_unif_index(dn): a uniform integer in 0 .. dn-1, by rejection sampling ("Rejection").
    pub fn unif_index(&mut self, dn: f64) -> f64 {
        if dn <= 0. { return 0.0; }
        let bits = dn.log2().ceil() as i32;
        loop {
            let dv = self.rbits(bits);
            if !(dn <= dv) { return dv; }
        }
    }

    /// `sample.int(n, size, replace)` without probabilities: `size` values of 1 .. n. As in R,
    /// the algorithm with a hash table (do_sample2) is used when n > 1e7, replace is false and
    /// size <= n/2; it draws differently from the other one.
    pub fn sample_int(&mut self, n: f64, size: usize, replace: bool) -> Result<Vec<f64>, String> {
        let dn = n;
        let k = size;
        let use_hash = n > 1e7 && !replace && (size as f64) <= n / 2.;
        if !dn.is_finite() || dn < 0. || dn > 4.5e15 || (k > 0 && dn == 0.) {
            return Err("invalid first argument".into());
        }
        if use_hash {
            // do_sample2: draw again, at most 100 times, while the value was drawn before
            let mut seen: HashSet<u64> = HashSet::with_capacity(k);
            let mut ans = Vec::with_capacity(k);
            for _ in 0..k {
                let mut v = 0.;
                for _ in 0..100 {
                    v = self.unif_index(dn) + 1.;
                    if dn <= INT_MAX { v = (v as i32) as f64; }
                    if seen.insert(v.to_bits()) { break; }
                }
                ans.push(v);
            }
            return Ok(ans);
        }
        if !replace && (k as f64) > dn {
            return Err("cannot take a sample larger than the population when 'replace = FALSE'".into());
        }
        let mut y = Vec::with_capacity(k);
        if dn > INT_MAX || (k as f64) > INT_MAX {
            if replace {
                for _ in 0..k { y.push(self.unif_index(dn) + 1.); }
            } else {
                let mut n = dn as usize;
                let mut x: Vec<f64> = (0..n).map(|i| i as f64).collect();
                for _ in 0..k {
                    let j = self.unif_index(n as f64) as usize;
                    y.push(x[j] + 1.);
                    n -= 1;
                    x[j] = x[n];
                }
            }
        } else {
            let mut n = dn as i32;
            if replace || k < 2 {
                for _ in 0..k { y.push(((self.unif_index(n as f64) + 1.) as i32) as f64); }
            } else {
                let mut x: Vec<i32> = (0..n).collect();
                for _ in 0..k {
                    let j = self.unif_index(n as f64) as i32 as usize;
                    y.push((x[j] + 1) as f64);
                    n -= 1;
                    x[j] = x[n as usize];
                }
            }
        }
        Ok(y)
    }

    /// `sample(x, size, replace)` for a numeric vector x, with `size = None` for a missing size.
    /// As in R, a vector of one number x >= 1 is not sampled from: the result is a sample of
    /// 1 .. x (`sample(7)` and `sample(c(7))` are the same call).
    pub fn sample(&mut self, x: &[f64], size: Option<usize>, replace: bool) -> Result<Vec<f64>, String> {
        if x.len() == 1 && x[0].is_finite() && x[0] >= 1. {
            // a missing size is x itself, cut to an integer (asVecSize)
            let size = size.unwrap_or(x[0] as usize);
            self.sample_int(x[0], size, replace)
        } else {
            let size = size.unwrap_or(x.len());
            let idx = self.sample_int(x.len() as f64, size, replace)?;
            Ok(idx.iter().map(|&i| x[i as usize - 1]).collect())
        }
    }
}
