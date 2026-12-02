// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! density, bw.nrd0, fft and approx against R (fixtures/stats_density.txt and stats_fft.txt, made by
//! fixtures/stats_gen_density.R).
mod stats_fixture;
use mr_rstats::stats::{self, Bandwidth};
use stats_fixture::{parse_hex, run};

#[test]
fn density_matches_r() {
    for name in ["stats_density", "stats_fft"] { run(name, &|c, out| {
        match c.func.as_str() {
            "density" => {
                let bw = match c.arg("bw").unwrap() { "nrd0" => Bandwidth::Nrd0, s => Bandwidth::Value(parse_hex(s)) };
                let w = if c.has("w") { Some(c.vec("w")) } else { None };
                let d = stats::density(c.vec("x"), bw, w, c.arg_usize("n").unwrap(), c.arg_f64("cut").unwrap());
                out.warns(&d.warnings);
                match d.value {
                    Err(e) => out.err(&e),
                    Ok(d) => { out.dbl("x", &d.x); out.dbl("y", &d.y); out.num("bw", d.bw); out.int("n", &[d.n as i64]); }
                }
            }
            "bw.nrd0" => match stats::bw_nrd0(c.vec("x")) { Ok(v) => out.num("value", v), Err(e) => out.err(&e) },
            "fft" => match stats::fft::fft(c.vec("re"), c.vec("im"), c.flag("inverse")) {
                Ok((re, im)) => { out.dbl("re", &re); out.dbl("im", &im); }
                Err(e) => out.err(&e),
            },
            "seq" => out.dbl("value", &stats::density::seq_len_out(c.arg_f64("from").unwrap(), c.arg_f64("to").unwrap(), c.arg_usize("n").unwrap())),
            "approx" => {
                let w = stats::approx(c.vec("x"), c.vec("y"), c.vec("xout"));
                out.warns(&w.warnings);
                match w.value { Ok(v) => out.dbl("value", &v), Err(e) => out.err(&e) }
            }
            _ => return false,
        }
        true
    }); }
}

/// `density_again` against `density`: every bit of the points and of the estimate, the
/// warnings and the error, with one set of buffers through all the calls; on ordinary input
/// and on input where `density` warns or stops (values and weights that are missing,
/// infinite or negative, weights that do not sum to 1, a bandwidth of zero, points so far
/// from zero that the grid collapses, a single point, equal points).
#[test]
fn density_again_is_density() {
    let mut state = 0x9E37_79B9_7F4A_7C15u64;
    let mut unif = || { state ^= state << 13; state ^= state >> 7; state ^= state << 17; (state >> 11) as f64 / (1u64 << 53) as f64 };
    let mut work = stats::DensityWork::default();
    let (mut ok, mut warned, mut stopped) = (0, 0, 0);
    for round in 0..3000 {
        let n = 1 + (unif() * 40.0) as usize;
        let centre = [0.0, 0.3, -5.0, 1e3, 1e7, -3e9, 1e15][round % 7];
        let spread = [1.0, 0.01, 1e-6, 1e-9, 30.0][round % 5];
        let mut x: Vec<f64> = (0..n).map(|_| centre + spread * (unif() - 0.5)).collect();
        let mut w: Vec<f64> = (0..n).map(|_| 0.1 + unif()).collect();
        let total: f64 = w.iter().sum();
        for v in w.iter_mut() { *v /= total; }
        let mut bw = [0.3, 1e-8, 0.05, 1e-3, 7.0][(round + round / 5) % 5] * spread.max(1e-8);
        match round % 23 {
            3 => x[n / 2] = f64::NAN,
            5 => x[0] = f64::INFINITY,
            7 => w[0] = f64::NAN,
            9 => w[n - 1] = -w[n - 1],
            11 => for v in w.iter_mut() { *v *= 1.001; },
            13 => bw = 0.0,
            15 => bw = f64::INFINITY,
            17 => for v in x.iter_mut() { *v = centre; },
            19 => { w.pop(); }
            20 => x[0] = f64::MAX,
            21 => bw = 1e300,
            22 => for v in w.iter_mut() { *v = 0.0; },
            _ => {}
        }
        let want = stats::density(&x, Bandwidth::Value(bw), Some(&w), 512, 3.0);
        let got = stats::density_again(&x, bw, &w, &mut work);
        assert_eq!(want.warnings, got.warnings, "round {round}");
        match (&want.value, &got.value) {
            (Ok(d), Ok(())) => {
                let b = |v: &[f64]| v.iter().map(|x| x.to_bits()).collect::<Vec<_>>();
                assert_eq!(b(&d.x), b(&work.x), "round {round}: x");
                assert_eq!(b(&d.y), b(&work.y), "round {round}: y");
                if want.warnings.is_empty() { ok += 1; } else { warned += 1; }
            }
            (Err(a), Err(b)) => { assert_eq!(a, b, "round {round}"); stopped += 1; }
            _ => panic!("round {round}: {:?} against {:?}", want.value.as_ref().map(|_| ()), got.value),
        }
    }
    assert!(ok > 1000 && warned > 100 && stopped > 300, "{ok} without a word, {warned} warned, {stopped} stopped");
}
