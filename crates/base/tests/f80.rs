// SPDX-License-Identifier: GPL-3.0-only
//! The portable 80-bit arithmetic against values computed by the x87 unit (validation/f80/gen.c).
use mr_base::f80::F80;
fn same(a: f64, b: u64) -> bool { a.to_bits() == b || (a.is_nan() && f64::from_bits(b).is_nan()) }
#[test]
fn f80_matches_x87() {
    let path = std::env::var("F80_FIXTURE").unwrap_or_else(|_| concat!(env!("CARGO_MANIFEST_DIR"), "/tests/f80_fixture.tsv").to_string());
    let text = std::fs::read_to_string(path).unwrap();
    let mut bad = 0;
    for (n, line) in text.lines().enumerate() {
        let v: Vec<u64> = line.split('\t').map(|h| u64::from_str_radix(h, 16).unwrap()).collect();
        let f = |i: usize| F80::from_f64(f64::from_bits(v[i]));
        let (a, b, c, d) = (f(0), f(1), f(2), f(3));
        let abs_a = F80::from_f64(f64::from_bits(v[0]).abs());
        let got = [a.add(b), a.sub(b), a.mul(b), a.div(b), abs_a.sqrt(), a.mul(b).add(c).div(d), F80::ZERO.add(a).add(b).add(c).add(d)];
        for (j, g) in got.iter().enumerate() {
            if !same(g.to_f64(), v[4 + j]) {
                bad += 1;
                if bad <= 10 { eprintln!("line {} op {}: got {:016x} want {:016x}  ({line})", n + 1, j, g.to_f64().to_bits(), v[4 + j]); }
            }
        }
    }
    assert_eq!(bad, 0, "{bad} results differ");
}
