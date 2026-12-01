# Third-party work this program is built on

mr_fast is distributed under the GNU General Public License, version 3 only (see `LICENSE`).
Its parts follow the code of other projects operation for operation. This file lists, per
part, the files that were followed. It is filled in as the port is written; the full notices
of each project are added before the first release.

## TwoSampleMR 0.7.14 (MIT, the MRC Integrative Epidemiology Unit)

* `crates/tsmr/src/harmonise.rs`: `R/harmonise.R`.

## R 4.3.3 (GPL-2 or later, the R Core Team and contributors)

* `crates/tsmr/src/frame_ops.rs`: `src/library/base/R/merge.R`, `src/main/util.c` (`do_merge`,
  `isort_with_index`, `R_strtod5`, `isBlankString`), `src/main/coerce.c` (`RealFromString`),
  `src/library/base/R/sort.R`.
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

## psych 2.4.1 (GPL-2 or later, William Revelle)

* `crates/rlib/src/nmath/tests_stat.rs`: `R/r.test.R` (the branch for two independent
  correlations), `fisherz`, `fisherz2r`.

## musl (MIT)

* `ldexp` in `crates/rlib/src/nmath/mod.rs` follows the steps of musl's `scalbn`.
