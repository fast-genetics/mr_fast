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
