// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! PLINK 1.9 `--clump` is in plink_fast (`fast_plink_ld::clump`), where this file's code
//! went. Here: the calls of it that this crate makes, with the lines that refuse a case
//! under mr_fast's name, and the file and the parameters as R hands them to PLINK.
use crate::panel::{Panel, Run, Stop};
use crate::rnum::{as_character, encode_real};
use std::collections::HashMap;

pub use fast_plink_ld::clump::{clump_reports, parse_params, ClumpParams, ClumpResult, GenoCache};

/// A line of plink_fast that refuses a case, under the name this program gives it.
pub(crate) fn own_lines(log: &mut [String]) {
    for l in log.iter_mut() {
        if let Some(rest) = l.strip_prefix("plink_fast: not ported") { *l = format!("mr_fast: not ported{rest}"); }
    }
}
fn own(mut r: ClumpResult) -> ClumpResult { own_lines(&mut r.log); r }

/// `fast_plink_ld::plink_clump`.
pub fn plink_clump(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str) -> ClumpResult {
    own(fast_plink_ld::clump::plink_clump(panel, input, in_name, out_name, kb, p1, r2))
}
/// `fast_plink_ld::clump::plink_clump_ordered`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn plink_clump_ordered(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str, ranks: Option<&HashMap<usize, u32>>) -> ClumpResult {
    own(fast_plink_ld::clump::plink_clump_ordered(panel, input, in_name, out_name, kb, p1, r2, ranks))
}
/// `fast_plink_ld::plink_clump_with`.
#[allow(clippy::too_many_arguments)]
pub fn plink_clump_with(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str, run: Run, cache: Option<&GenoCache>) -> ClumpResult {
    own(fast_plink_ld::clump::plink_clump_with(panel, input, in_name, out_name, kb, p1, r2, run, cache))
}
/// `fast_plink_ld::clump::plink_clump_fast`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn plink_clump_fast(panel: Result<&Panel, &Stop>, input: &[u8], in_name: &str, out_name: &str, kb: &str, p1: &str, r2: &str, threads: usize, cache: Option<&GenoCache>, whole_log: bool, ranks: Option<&HashMap<usize, u32>>) -> ClumpResult {
    own(fast_plink_ld::clump::plink_clump_fast(panel, input, in_name, out_name, kb, p1, r2, threads, cache, whole_log, ranks))
}
/// The file `ieugwasr::ld_clump_local` writes for PLINK: `write.table(data.frame(SNP, P),
/// row.names = FALSE, col.names = TRUE, quote = FALSE)`, a p-value with up to 15 significant
/// digits as R writes it.
pub fn clump_input(variants: &[&str], pvalues: &[f64]) -> Vec<u8> {
    let mut out = b"SNP P\n".to_vec();
    for (v, &p) in variants.iter().zip(pvalues) {
        out.extend_from_slice(v.as_bytes());
        out.push(b' ');
        // write.table writes NA for a value that is not a number, missing or not
        out.extend_from_slice(if p.is_nan() { "NA".to_string() } else { encode_real(p, 15) }.as_bytes());
        out.push(b'\n');
    }
    out
}

/// Clumping as `ld_clump_local` asks PLINK for it: the variants with their p-values, the
/// threshold `p1` for index variants, the r2 threshold and the window in kb. The three
/// numbers reach PLINK as R pastes them into the command (15 significant digits). The names
/// of the files in the log are `{in}`.
pub fn clump(panel: &Panel, variants: &[&str], pvalues: &[f64], p1: f64, r2: f64, kb: f64) -> ClumpResult {
    let input = clump_input(variants, pvalues);
    plink_clump(Ok(panel), &input, "{in}", "{in}", &as_character(kb), &as_character(p1), &as_character(r2))
}


#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn the_file_r_writes() {
        assert_eq!(clump_input(&["rs1", "rs2", "rs3"], &[2.80385e-09, 0.5, f64::NAN]), b"SNP P\nrs1 2.80385e-09\nrs2 0.5\nrs3 NA\n".to_vec());
    }
    #[test]
    fn a_refusal_carries_this_name() {
        let r = plink_clump(Err(&Stop { status: 0, log: Vec::new() }), b"", "i", "o", "10000", "1", "-Inf");
        assert_eq!(r.status, -1);
        assert!(r.log[0].starts_with("mr_fast: not ported: "), "{:?}", r.log);
    }
}
