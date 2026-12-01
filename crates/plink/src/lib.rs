// SPDX-License-Identifier: GPL-3.0-only
// Part of mr_fast (https://github.com/fast-genetics/mr_fast). See LICENSE.
//! PLINK 1.9 `--clump` and `--r square` on a PLINK 1 binary fileset, and the functions of the R
//! package ieugwasr that run them (`ld_clump_local`, `ld_clump`, `ld_matrix_local`), with the
//! same bytes in PLINK's files and the same values in R. Neither PLINK nor R is needed.
//!
//! * `panel`: the fileset (`Panel::open`).
//! * `clump`: `plink --clump` (`clump`, `plink_clump`), `phase`: its r2 of two variants.
//! * `ldmat`: `plink --extract --r square --keep-allele-order` (`ld_matrix`, `plink_r_square`).
//! * `ieugwasr`: the R functions.
//! * `numfmt`, `wrap`: PLINK's numbers and log lines; `rnum`, `powl10`: R's numbers.
pub mod clump;
pub mod ieugwasr;
pub mod ldmat;
pub mod numfmt;
pub mod panel;
pub mod phase;
mod powl10;
pub mod rnum;
pub mod wrap;

pub use clump::{clump, plink_clump, ClumpResult};
pub use ieugwasr::{ld_clump, ld_clump_local, ld_clump_local_bfile, ld_clump_local_with, ld_matrix_local, ld_matrix_local_with, LdMatrix};
pub use ldmat::{ld_matrix, plink_r_square, LdResult};
pub use panel::{Panel, Stop};
