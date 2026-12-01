# Third-party work this program is built on

mr_fast is distributed under the GNU General Public License, version 3 only (see `LICENSE`).
Its parts follow the code of other projects operation for operation. This file lists, per
part, the files that were followed. It is filled in as the port is written; the full notices
of each project are added before the first release.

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
* `crates/rlib/src/rng.rs`: `src/main/RNG.c`, `src/main/random.c` (`do_sample`),
  `src/main/unique.c` (`do_sample2`), `src/library/base/R/sample.R`,
  `src/library/stats/src/random.c`, `src/nmath/snorm.c`, `rnorm.c`, `runif.c`.
* `crates/rlib/src/nmath/`: `src/main/arithmetic.c` (`R_pow`, `R_pow_di`) and, of `src/nmath`,
  `pnorm.c`, `qnorm.c`, `dnorm.c`, `pt.c`, `pbeta.c`, `toms708.c`, `pf.c`, `pbinom.c`,
  `dbinom.c`, `dpois.c`, `bd0.c`, `stirlerr.c`, `gamma.c`, `lgamma.c`, `lgammacor.c`,
  `chebyshev.c`, `lbeta.c`, `beta.c`, `cospi.c`, `pgamma.c`, `pchisq.c`, `dgamma.c`, `qgamma.c`,
  `qchisq.c`, `qbeta.c`, `qf.c`, `fmax2.c`, `fmin2.c`, `dpq.h`, `nmath.h`;
  `src/library/stats/R/binom.test.R`. Several of these carry notices of their own:
  `toms708.c` is ACM TOMS 708 (Didonato and Morris); `pgamma.c` and `bd0.c` are in part
  copyright Morten Welinder; `bd0.c`, `dbinom.c`, `dpois.c` and `stirlerr.c` Catherine Loader;
  `qnorm.c` is algorithm AS 241 (Wichura); `pnorm.c` follows Cody; `qgamma.c` AS 91 and
  AS 239; `qbeta.c` AS 109.

* `crates/rstats/src/stats/`: `src/main/summary.c`, `cum.c`, `sort.c`, `qsort-body.c`, `seq.c`;
  `src/appl/dqrdc2.f`, `dqrls.f`, `dqrsl.f`, `dqrutl.f`, `optim.c`; `src/nmath/dnorm.c`;
  `src/library/stats/src/cov.c`, `lm.c`, `massdist.c`, `fft.c`, `fourier.c`, `approx.c`,
  `optim.c`; `src/library/stats/R/cor.R`, `sd.R`, `median.R`, `mad.R`, `quantile.R`,
  `weighted.mean.R`, `lm.R`, `density.R`, `bandwidths.R`, `approx.R`, `optim.R`;
  `src/library/base/R/mean.R`, `range.R`, `sort.R`. `fft.c` is R's translation of
  Singleton's mixed-radix FFT, `qsort-body.c` Singleton's CACM algorithm 347, and the
  Nelder-Mead routine is from J. C. Nash.
* `crates/rstats/src/linalg/`: `src/main/array.c` (`matprod`), `src/modules/lapack/Lapack.c`
  (`La_solve`, `La_chol2inv`), `src/library/base/R/solve.R`, `diag.R`, `qr.R`, `chol.R`,
  `eigen.R`.
* `crates/plink/src/rnum.rs`: `src/main/format.c` (`scientific`, `formatReal`),
  `src/main/printutils.c` (`EncodeReal0`, `EncodeRealDrop0`, `StringFromReal`),
  `src/main/util.c` (`R_strtod5`), `src/main/scan.c` (`Strtoi`); the rules of `type.convert`
  were written from R's behaviour.

## PLINK 1.9, v1.90b7.2 (GPL-3, Shaun Purcell and Christopher Chang)

* `crates/plink/src/` (`panel.rs`, `clump.rs`, `phase.rs`, `ldmat.rs`, `numfmt.rs`, `wrap.rs`):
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

## Reference BLAS and LAPACK (modified BSD; University of Tennessee, University of California Berkeley, University of Colorado Denver, NAG Ltd.)

* `crates/rstats/src/linalg/blas.rs`, `lapack.rs`: of the BLAS `ddot`, `daxpy`, `dscal`,
  `dnrm2`, `dasum`, `idamax`, `dgemv`, `dgemm`, `dsyrk`, `dtrsm`, `dtrsv`, `dtrmv`; of LAPACK
  `dgesv`, `dgetrf`, `dgetrf2`, `dgetrs`, `dlaswp`, `dlange`, `dgecon`, `dlacn2`, `dlatrs`,
  `drscl`, `dlabad`, `dpotri`, `dtrtri`, `dtrti2`, `dlauum`, `dlauu2`, `dlamch`. Read in R's
  bundled copy (LAPACK 3.11.0) and checked against the installed 3.12.0.

## psych 2.4.1 (GPL-2 or later, William Revelle)

* `crates/rlib/src/nmath/tests_stat.rs` and `crates/tsmr/src/steiger.rs`: `R/r.test.R` (the branch for two independent
  correlations), `fisherz`, `fisherz2r`.

## tidyr 1.3.1 (MIT, Posit Software, PBC)

* `crates/mv/src/harmonise.rs` reproduces the order of rows and columns and four error
  messages of `pivot_wider` (`R/pivot-wide.R`); no code is copied.

## data.table 1.14.10 (MPL-2.0)

* `crates/cli/src/tables.rs` gives a column the type `fread` gives it; the rules were taken
  from running it, no code is copied. The same holds for `rbindlist` in
  `crates/tsmr/src/frame_ops.rs`.

## musl (MIT)

* `ldexp` in `crates/rlib/src/nmath/mod.rs` follows the steps of musl's `scalbn`.
