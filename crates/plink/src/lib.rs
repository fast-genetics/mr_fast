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
//!
//! Every computation has a plain path, which follows the originals step by step on one
//! thread, and a fast path that gives the same bytes sooner; a `Run` chooses (`Panel::open_with`,
//! `plink_clump_with`, `plink_r_square_with`, `ld_clump_run`, `ld_clump_local_run`,
//! `ld_matrix_local_run`). The fast path is tested against the plain one (`tests/fast.rs`).
//!
//! What is refused with a message that starts with "mr_fast: not ported" (a PLINK status of
//! -1), instead of being computed some other way:
//! * a panel with a variant on X, Y, XY or MT, with a `#CHROM` header line in its `.bim` file,
//!   or whose `.bed` file is not variant-major: PLINK's rules for these are not ported;
//! * a `--clump` file in which a variant has several lines and the last of them has a
//!   p-value that reads as "nan" (PLINK itself reads past the end of a list there);
//! * a parameter that PLINK's command line would take for a flag ("-Inf"), `--clump-kb nan`;
//! * in R: index variants whose names all read as complex numbers, names or alleles with a
//!   quote, a `#` or a character outside ASCII (`read.table` does not return them as
//!   written), `ld_clump` without a column `id` (the original draws one from R's random
//!   numbers) or with a `pval` column that is not numeric.
pub mod clump;
pub mod ieugwasr;
pub mod ldmat;
mod powl10;
pub mod rnum;
pub mod tiny;

// PLINK's own layer (the panel reader, its numbers and log lines, --clump, --r square) is in
// plink_fast.
pub use fast_plink_ld::{numfmt, panel, phase, wrap};
use fast_plink_ld::par;

pub use clump::{clump, plink_clump, plink_clump_with, ClumpResult, GenoCache};
pub use ieugwasr::{ld_clump, ld_clump_fixes, ld_clump_fixes_texts, ld_clump_local, ld_clump_local_bfile, ld_clump_local_fixes, ld_clump_local_fixes_texts, ld_clump_local_run, ld_clump_local_with, ld_clump_run, ld_matrix_local, ld_matrix_local_run, ld_matrix_local_with, LdMatrix};
pub use ldmat::{ld_matrix, plink_r_square, plink_r_square_with, LdResult, Triangle};
pub use panel::{Panel, Run, Stop};
