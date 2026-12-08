// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! PLINK 1.9 `--r square` is in plink_fast (`fast_plink_ld::ldmat`), where this file's code
//! went. Here: the calls of it, with the lines that refuse a case under mr_fast's name.
use crate::clump::own_lines;
use crate::panel::{Panel, Run, Stop};

pub use fast_plink_ld::ldmat::{extract, LdResult, Triangle};

fn own(mut r: LdResult) -> LdResult { own_lines(&mut r.log); r }

/// `fast_plink_ld::ldmat::extract_step`.
pub(crate) fn extract_step(panel: Result<&Panel, &Stop>, extract_file: &[u8]) -> Result<(Vec<String>, Vec<usize>), LdResult> {
    fast_plink_ld::ldmat::extract_step(panel, extract_file).map_err(own)
}
/// `fast_plink_ld::plink_r_square`.
pub fn plink_r_square(panel: Result<&Panel, &Stop>, extract_file: &[u8], out_name: &str) -> LdResult {
    own(fast_plink_ld::ldmat::plink_r_square(panel, extract_file, out_name))
}
/// `fast_plink_ld::ld_matrix`.
pub fn ld_matrix(panel: &Panel, ids: &[&str]) -> LdResult { own(fast_plink_ld::ldmat::ld_matrix(panel, ids)) }
/// `fast_plink_ld::plink_r_square_with`.
pub fn plink_r_square_with(panel: Result<&Panel, &Stop>, extract_file: &[u8], out_name: &str, run: Run) -> (LdResult, Option<Triangle>) {
    let (r, t) = fast_plink_ld::ldmat::plink_r_square_with(panel, extract_file, out_name, run);
    (own(r), t)
}
