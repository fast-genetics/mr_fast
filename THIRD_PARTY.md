# Third-party work this program is built on

mr_fast is distributed under the GNU General Public License, version 3 only (see `LICENSE`).
Its parts follow the code of other projects operation for operation. This file lists, per
part, the files that were followed. The notices of the projects are at the end.

## fast_core v0.14.0 and plink_fast v0.3.0 (GPL-3.0-or-later, the fast-genetics organisation)

The foundations of this program are the shared library
[fast_core](https://github.com/fast-genetics/fast_core), pinned by its tag: `fast_base` (R's
values, 80-bit arithmetic, the answer-key harness), `fast_libm` (glibc 2.39's maths
functions), `fast_rlib` (R's random numbers and `src/nmath`), `fast_rstats` (R's statistics,
`lm`, `density`, `optim`, the reference BLAS and LAPACK) and `fast_plink` (a PLINK 1 fileset
as PLINK 1.9 loads it). They were written in this repository and moved there at commit
`15666e7`; `fast_plink` has since moved on to
[plink_fast](https://github.com/fast-genetics/plink_fast), unchanged. The files of R, glibc, PLINK, the reference BLAS and LAPACK, psych and musl that
they follow are listed in the library's own `THIRD_PARTY.md`.

## TwoSampleMR 0.7.14 (MIT, the MRC Integrative Epidemiology Unit)

* `crates/tsmr/src/harmonise.rs`: `R/harmonise.R`.
* `crates/tsmr/src/mr.rs`, `mr_mode.rs`, `sensitivity.rs`, `steiger.rs`: `R/mr.R`, `R/mr_mode.R`,
  `R/mr-grip.R`, `R/heterogeneity.R`, `R/singlesnp.R`, `R/leaveoneout.R`, `R/steiger.R`,
  `R/steiger_filtering.R`, `R/add_rsq.r`.

* `crates/mv/src/lib.rs`: `R/multivariable_mr.R` (`mv_multiple`, `mv_residual`, `mv_basic`, `mv_ivw`).
* `crates/mv/src/harmonise.rs`: `R/multivariable_mr.R` (`mv_harmonise_data`).
* `crates/presso/src/wrapper.rs`: `R/other_formats.R` (`run_mr_presso`).

## MRPRESSO 1.0 (GPL-3, Marie Verbanck)

* `crates/presso/src/presso.rs`: `R/mr_presso.R`.

## R 4.3.3 (GPL-2 or later, the R Core Team and contributors)

* `crates/tsmr/src/frame_ops.rs`: `src/library/base/R/merge.R`, `src/main/util.c` (`do_merge`,
  `isort_with_index`, `R_strtod5`, `isBlankString`), `src/main/coerce.c` (`RealFromString`),
  `src/library/base/R/sort.R`.
* `crates/mv/src/lib.rs`: `src/library/stats/src/model.c` (`modelframe`),
  `src/library/stats/R/nafns.R`, `src/main/subassign.c`, `src/main/array.c` (`DropDims`),
  `src/library/base/R/dataframe.R`, `src/main/unique.c` (`make.unique`),
  `src/library/base/R/merge.R`.
* `crates/tsmr/src/ops.rs` and the messages reproduced in `crates/tsmr/src/`:
  `src/main/arithmetic.c` (`real_binary`, `math1`, `R_log`), `src/main/summary.c` (`do_pmin`),
  `src/main/subscript.c`, `subassign.c`, `src/main/apply.c`, `src/library/base/R/dataframe.R`,
  `stop.R`.

* `crates/plink/src/rnum.rs`: `src/main/format.c` (`scientific`, `formatReal`),
  `src/main/printutils.c` (`EncodeReal0`, `EncodeRealDrop0`, `StringFromReal`),
  `src/main/util.c` (`R_strtod5`), `src/main/scan.c` (`Strtoi`); the rules of `type.convert`
  were written from R's behaviour.

## PLINK 1.9, v1.90b7.2 (GPL-3, Shaun Purcell and Christopher Chang)

* `fast_plink_ld` of [plink_fast](https://github.com/fast-genetics/plink_fast) (`clump.rs`, `phase.rs`, `ldmat.rs`, written in
  `crates/plink/src/` here and moved there unchanged at its 0.2.0; the panel reader, PLINK's numbers and
  its log lines are in `fast_plink` of plink_fast):
  `plink_ld.c` (`clump_reports`, `update_clump_histo`, `em_phase_hethet`,
  `em_phase_hethet_nobase`, `calc_lnlike`, `ld_report`, `ld_report_matrix`, `ld_block_thread`,
  `ld_process_load2`, `ld_dot_prod_batch`, `ld_matrix_emitn`), `plink_common.c` and `.h`
  (`cubic_real_roots`, `dtoa_g` and its relatives, `wordwrap`, `get_chrom_code_raw`,
  `chrom_error`, `populate_id_htable`, `scan_double`, `scan_doublex`, `scan_int_abs_bounded`,
  `eval_affection`, `double_cmp_deref_tiebreak`, `uint32arr_greater_than`), `plink_data.c`
  (`load_bim`, `load_fam`), `plink_filter.c` (`calc_freqs_and_hwe`,
  `extract_exclude_flag_norange`, `extract_exclude_process_token`), `plink_misc.c`
  (`calc_plink_maxsnp`), `plink.c` (the reading of the clumping options, the order of steps,
  the checks of the `.bed` file, `calc_marker_reverse_bin`).

## ieugwasr 1.2.1 (MIT, the MRC Integrative Epidemiology Unit)

* `crates/plink/src/ieugwasr.rs`: `R/ld_clump.R`, `R/ld_matrix.R`.

## glibc 2.39 (LGPL-2.1 or later)

* `crates/plink/src/powl10.rs` is a table of the values `powl(10, k)` returns on the pinned
  platform (R uses them when it writes small numbers); no code of glibc is followed.


## psych 2.4.1 (GPL-2 or later, William Revelle)

* `crates/tsmr/src/steiger.rs`: `R/r.test.R` (the branch for two independent correlations),
  `fisherz`, `fisherz2r`; the same in `fast_rlib` of fast_core.

## tidyr 1.3.1 (MIT, Posit Software, PBC)

* `crates/mv/src/harmonise.rs` reproduces the order of rows and columns and four error
  messages of `pivot_wider` (`R/pivot-wide.R`); no code is copied.

## data.table 1.14.10 (MPL-2.0)

* `crates/cli/src/tables.rs` gives a column the type `fread` gives it; the rules were taken
  from running it, no code is copied. The same holds for `rbindlist` in
  `crates/tsmr/src/frame_ops.rs`.

# Notices

## TwoSampleMR 0.7.14

> # MIT License
>
> Copyright (c) 2019 Gibran Hemani
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all
> copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
> IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
> FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
> LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
> OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
> SOFTWARE.

## ieugwasr 1.2.1

> # MIT License
>
> Copyright (c) 2019 Gibran Hemani
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in all
> copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
> IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
> FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
> LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
> OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
> SOFTWARE.

## MRPRESSO 1.0

MRPRESSO, by Marie Verbanck, is distributed under the GNU General Public License, version 3
(its `DESCRIPTION` says `License: GPL-3`). Source of the version followed:
https://github.com/rondolab/MR-PRESSO (the package states version 1.0). The text of the
licence is this repository's `LICENSE`.

## PLINK 1.9, v1.90b7.2

PLINK 1.9, by Shaun Purcell and Christopher Chang, is distributed under the GNU General Public
License, version 3 or (at the user's option) any later version, as its source files say. Source
of the version followed: https://github.com/chrchang/plink-ng (directory `1.9`). The text of
the licence is this repository's `LICENSE`.

## R 4.3.3, psych 2.4.1, glibc 2.39

Followed through fast_core, whose `THIRD_PARTY.md` holds their notices. R and psych are
distributed under the GNU General Public License, version 2 or later, glibc under the GNU
Lesser General Public License, version 2.1 or later; this program uses them under version 3
of the GNU General Public License.
