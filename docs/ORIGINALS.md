# The originals: what is pinned, and what "reproduced" means

Step 3 of the [`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
Measured on 1 December 2026.

## Pinned

| Original | Version | Commit | Licence |
|---|---|---|---|
| [TwoSampleMR](https://github.com/MRCIEU/TwoSampleMR) | 0.7.14 | `c08ab8a67b457d8ab87dcb7f6d33d8c8452e4cc6` | MIT |
| [MRPRESSO](https://github.com/rondolab/MR-PRESSO) | 1.0 | `3e3c92d7eda6dce0d1d66077373ec0f7ff4f7e87` | GPL-3 |
| [ieugwasr](https://github.com/MRCIEU/ieugwasr) (`ld_clump_local`) | 1.2.1 | `ce5d0c07c40f1f9cdafff40bb6a644a3913c9ad6` | MIT |
| PLINK 1.9 (`--clump`) | v1.90b7.2 64-bit (11 Dec 2023), the Ubuntu 24.04 package `plink1.9` | | GPL-3 |

Platform: Ubuntu 24.04, x86-64, glibc 2.39, R 4.3.3 (the distribution's `r-base-core`) with
the reference BLAS and LAPACK 3.12.0. `container/original/Dockerfile` and
`container/original/mr_originals.def` describe this installation, for whoever wants to run
the originals. They are recipes: no image of the originals is built or published here, and
the recipes themselves have not been built (the key was made on an installation of the same
packages and versions).

## Do the originals reproduce their own output?

`validation/selfcheck/originals.R` runs every computation in scope on synthetic data with
fixed seeds and writes each number returned with all its bits (556 lines of results:
17 methods of `mr()` at 1 to 200 instruments, heterogeneity, pleiotropy, single-SNP,
leave-one-out, Steiger, harmonisation with its three actions, the multivariable functions,
MR-PRESSO at 6, 20 and 50 instruments). `compare.py` gives the size of the differences
between two such files.

| Comparison | Result |
|---|---|
| Same seed, run twice, reference BLAS | identical |
| Reference BLAS against OpenBLAS 0.3.26, one thread | 132 of 556 lines differ, largest relative difference 4.6e-13 |
| OpenBLAS with one thread against four threads | 1 line differs, in the last bit |
| PLINK `--clump`, run twice | identical |
| PLINK `--clump`, 1 thread against 4 threads | identical |

No count, index or simulation-based p-value changed between the BLAS libraries in this
test; the differences are in the last digits of estimates, standard errors and p-values.
The largest is in a p-value of 1e-148.

**So identity is asked on R with its reference BLAS**, as for `susie_fast`: the exact mode
of `mr_fast` must give every number with the same bits as the pinned originals on that
platform, for the same seed. Against an R linked to OpenBLAS or MKL the last digits can
differ by the amount the original differs from itself.

A second machine and another version of R are not part of the method and were not run.

## Where the originals draw random numbers

`mr()` does not set a seed. It loops over the exposure-outcome pairs in their order of
first appearance in the data, and inside a pair over the methods in the order of the
method list, and every random method takes its numbers from R's one global stream. The
result of a pair therefore depends on the seed set before `mr()`, on which pairs came
before it, and on the list of methods. To reproduce `set.seed(s); mr(dat)` the port has to
consume the stream in that order. The number of draws of a call follows from its data (not from its size alone: see the end
of this file), so the stream can be laid out first and the pairs then computed in parallel.

| Function | Draws |
|---|---|
| `mr_weighted_median` | `rnorm`, 2 x nboot x instruments (exposure matrix, then outcome matrix), for the standard error |
| `mr_penalised_weighted_median` | `rnorm`, 4 x nboot x instruments: it runs `mr_weighted_median` with its bootstrap inside, then its own |
| `mr_egger_regression_bootstrap` | `rnorm`, 2 x nboot x instruments |
| `mr_simple_mode`, `mr_weighted_mode` and their NOME variants | `rnorm`, 2 x nboot x instruments, per call |
| `mr_presso` | per simulation `rnorm` for the exposure, then one `rnorm` per instrument for the outcome; in the distortion test `sample()` of the non-outliers. It has its own `seed` argument |
| IVW, MR-Egger, Wald ratio, simple median, maximum likelihood, sign test, `mr_uwr`, `mr_grip`, heterogeneity, pleiotropy, Steiger, harmonisation, multivariable | none |

`nboot` is 1000 by default. `rnorm` in R's default configuration is inversion and takes
two uniform numbers per normal.

## What of R has to be reproduced

* The generator: Mersenne Twister with `set.seed`'s scrambling, `unif_rand`, `norm_rand`
  by inversion, and `sample()` with rejection sampling (the default since R 3.6).
* `stats::density` with weights and a given bandwidth (binning, the fast Fourier
  transform, the interpolation onto 512 points), which the mode estimators call for every
  bootstrap replicate.
* `lm` and `summary.lm` (the Householder QR of LINPACK's `dqrdc2`), `cov`, `var`, `sd`,
  `mad`, `mean` with R's long double accumulation.
* `pnorm`, `pt`, `pchisq`, `qnorm` of R's own maths library.
* `optim` (Nelder-Mead) for `mr_two_sample_ml` and for the r-squared from a p-value in
  the Steiger test.
* `eigen` in MR-PRESSO (LAPACK), which for one exposure is of a 1 x 1 matrix.

## Observations for later steps

* Every mode method calls the same internal function, which computes all five mode
  estimators and their bootstraps and returns one. The default `mr()` does this work twice
  per pair, and four fifths of each call is discarded. The draws must be consumed all the
  same, but the discarded density estimates need not be computed: a speed-up that keeps
  the result (step 6).
* MR-PRESSO fits one regression per instrument per simulation with `lm`, and inverts a
  1 x 1 matrix through an eigendecomposition.
* `mr_raps` and `mr_ivw_radial` are in TwoSampleMR's method list but call the packages
  mr.raps and RadialMR. They are out of scope; `mr_fast` will stop with a message if
  asked for them.
* The `mr_rucker` family (bootstrap, jackknife) is not in the method list of `mr()` and is
  not in scope.
* MR-PRESSO with more than one exposure is not what TwoSampleMR's wrapper runs; proposed
  out of scope for the first version.

## What the originals do on unusual input (found while building the answer key)

Candidates for the default mode (step 7 of the skill; what became of each is in
`docs/MR_FAST_NOTES.md`). The exact mode reproduces each of
them. Which errors are reported to the originals' maintainers is in
`docs/MR_FAST_NOTES.md`, "What is reported to the originals' maintainers".

* **One pair stops all pairs.** `mr()` on a table of many pairs stops with an error, and
  returns nothing, when a single pair has a standard error of 0 (`NA/NaN/Inf in 'x'`) or
  effects so small that a weight overflows (`'weights' must all be finite`).
* **Multivariable functions and collinear exposures.** With two identical exposures, or
  more exposures than instruments, `mv_multiple`, `mv_residual`, `mv_ivw` and `mv_basic`
  stop with `subscript out of bounds` (the regression drops a coefficient, and the code
  reads the row that is no longer there). With missing values in the effects they stop
  with messages about subscripts.
* **`mr_singlesnp` with `mr_meta_fixed` or `mr_meta_random`** needs the package meta, and
  `mr_raps` the package mr.raps: both are outside the scope, and `mr_fast` will stop with a
  message of its own.
* **`steiger_filtering` without sample sizes** stops with `replacement has 0 rows`, where
  `directionality_test` returns nothing with a message.
* **R's parsers.** Neither `as.numeric` nor `data.table::fread` always returns the double
  nearest to a decimal text: about one six-digit number in 6,000 came out one bit off in
  one or the other. A pipeline that reads its tables with `fread` therefore computes on
  slightly different numbers than one that parses exactly. The bundled key avoids such
  values; whether `mr_fast` offers `fread`'s parsing as an option, as `susie_fast` does, is
  open.
* **PLINK `--clump`** refuses `--clump-r2 1` and any p-value above 1 or below 0, and
  `ld_clump_local` then reports that the panel or the binary may be wrong.
* Warnings are frequent and uninformative on tables with missing values (`no non-missing
  arguments to max; returning -Inf`, more than a thousand times in the bundled cases).
* **A p-value of 0 at the outcome stops the Steiger test.** `directionality_test()` stops with
  `missing value where TRUE/FALSE needed` (in `mr_steiger`) when an instrument has an outcome
  p-value of 0, which large GWAS tables contain where the p-value is below the smallest
  double. In the public campaign this happened in 9 of 90 pairs, exactly those with such an
  instrument. A p-value of 0 at the exposure only gives the warning `P-value of 0 cannot be
  converted to R value` (34 pairs) and a result.
* **MR-PRESSO warns on every pair of the public campaign** that the outlier test is unstable,
  because 1,000 simulations (its default) are fewer than instruments / 0.05.
* **One such instrument stops the Steiger test of every pair of the call.** In the campaign
  with gene expression as exposures, `directionality_test()` on a table of some hundred pairs
  returned nothing in 3 of 220 calls, each time because of an outcome p-value of 0.

## Found while writing the exact port

All reproduced by the exact mode. Which of them the default mode corrects, and which were
looked at and left, is in `docs/MR_FAST_NOTES.md`.

Harmonisation (`harmonise_data`):

* Rows do not come back in the order of the input: within a pair they are sorted by the bytes
  of the variant name with a suffix (`rs10` before `rs1`), and pairs follow a merge whose
  internal sort is not stable. The reference R runs in the C locale; in a UTF-8 locale R
  orders names by collation and can return another order.
* `eaf.exposure` and `eaf.outcome` are not among the required columns, but without either the
  call stops (`replacement has 0 rows, data has N`).
* A pair in which no variant has both effect alleles, or a row whose `id.exposure` or
  `id.outcome` is missing, stops the whole call (`arguments imply differing number of rows: 1, 0`).
* An input column named `remove`, `palindromic` or `ambiguous` keeps every variant
  (`mr_keep` TRUE), through partial matching of `$`; columns named `action`, `SNP_index`,
  `mr_keep`, `proxy.outcome`, or `id.exposure`/`id.outcome`/`se.*` present in both tables,
  give errors or silently different results.
* A missing variant name in both tables is matched as if it were a name.
* An empty `other_allele.outcome` is a missing value, an empty `other_allele.exposure` is an
  allele. `"NR"` is a missing value in `eaf.outcome` only.
* Allele columns that read as logical (all `T`/`F`/`TRUE`/`FALSE`) are harmonised as the
  strings "TRUE"/"FALSE", and strand flipping turns "FALSE" into "FTLSE".
* In `harmonise_22` the second swap is applied to every variant, not only to those just flipped.
* With no overlapping variant the result has other columns, in another order.
* The type of `action` (integer or double) passes into the result.

R itself:

* `gamma.c` tests `2*y == (int)2*y`, where the cast applies to the 2 only: always true.
* `lower.tail` and `log.p` are not vectorised: only their first element is used.
* Which of NA and NaN an operation returns depends on the order of the operands and on how R
  was compiled (`NA + NaN` is NA, `NaN + NA` is NaN, and the reverse for `^`).
* `sample(x)` with `x` a single number of at least 1 samples from `1:x`. MR-PRESSO calls
  `sample(setdiff(1:nrow(data), refOutlier))`, so with one variant left that is not an outlier
  it draws from all variants up to that one.
* `rnorm` draws nothing when the standard deviation is 0 or the mean is not finite, so the
  position in the random stream depends on the data.
* `binom.test` has no cap on its two-sided p-value, the sum of two tail probabilities. No input
  was found on which the sum exceeds 1 (280,000 calls tried in step 7), so nothing follows from it.

Clumping and the LD matrix (PLINK 1.9, `ieugwasr`):

* `ld_clump_local` loses index variants whose names look like numbers. When every index name
  in PLINK's result reads as an integer, a number or a logical value, `read.table` converts
  the column, and names such as "007", "1e3", "T" or "NA" no longer match the input.
* `ld_clump` keeps an id that has a single row without asking PLINK, even when the variant is
  not in the panel; and one id that fails stops the whole call.
* `ld_matrix_local` returns an integer matrix when every cell reads as an integer (one
  variant, or identical variants).
* `write.table` writes a p-value of NaN as "NA", and PLINK then skips the line.
* PLINK's checks of p-values are uneven: a negative one stops it on any line, one above 1
  only for a variant that is in the panel. `--clump-r2 1` is refused; a negative r2 is
  accepted and clumps everything.
* PLINK can crash: a variant on several lines of the `--clump` file, the last with p "nan" and
  another at or below the threshold, makes it read past its list. The port refuses this input.
* The window is kb x 1000 - 1 base pairs to each side.
* `--r square` is another r than the one of `--clump`: a Pearson correlation of allele counts
  over the founders called at both variants, against a maximum-likelihood estimate from
  haplotype frequencies that depends on which allele is the rarer.
* R's and the C library's number formatting are not exact: R's table of powers of ten is
  double-rounded from 1e23, and `powl(10, k)` of glibc is not correctly rounded for 77 of the
  exponents from -400 to 400, so `write.table` sometimes misses the 15th digit. `read.table`
  did not return the nearest double for 209 of a million texts.

Not ported in clumping and the LD matrix (the port stops with a message): panels with variants
on X, Y, XY or MT; options of `--clump` other than the three `ieugwasr` uses; names or alleles
with a quote, `#` or a non-ASCII character; `ld_clump` without an `id` column.

R's statistics and linear algebra:

* `%*%` and `crossprod` leave the BLAS for a plain loop not only when a matrix has NaN or Inf,
  but also when two adjacent finite entries sum to infinity.
* The result of `solve` and of triangular operations on signed zeros and NaN depends on which
  BLAS R is linked to: the system's reference BLAS skips zero multipliers, R's own bundled
  copy has those tests removed. The port follows the system's, as the pinned platform does.
* `summary.lm` lists coefficients in pivot order with aliased ones dropped, not in the order
  of the formula.
* `lm` with all weights zero returns empty residuals and NA coefficients.
* `density` on data far from 0 with a small bandwidth warns `collapsing to unique 'x' values`
  and may then stop.
* `optim` with `maxit` of 0 or less returns memory that was never written (refused by the port).
* `sum` returns Inf whenever the long double total exceeds the largest double, even where
  rounding would give the largest double.

Not ported in this layer (the port stops with a message): `eigen` beyond 1 x 1, `summary.lm`
with more than 64 coefficients.

MR-PRESSO (`mr_presso`, `run_mr_presso`):

* Distortion test: the regressions of its null distribution use the first n - k entries of the
  k outliers followed by the random draws, that is the outliers themselves and only n - 2k
  random variants that are not outliers. With half or more of the variants outliers, every
  replicate is the same regression and no draw is used. Looked at again in step 7: this is the
  design of the paper as far as it could be read (the outliers are substituted by n - 2k
  variants drawn with replacement, the total fixed at n - k), not an error. Both modes keep it.
  The paper's paragraph was read through excerpts and should be read once in full.
* It draws a full permutation to keep one element, each time: (n - k)^2 draws per replicate.
  With one variant left that is not an outlier it samples from all variants up to it.
* A variant with an exposure effect of 0 gets an outcome effect of 0 and stays in the analysis.
* The p-values of the outlier test are always text; the global and distortion p-values are
  text only when they are 0 ("<0.001").
* When the global test is not significant, the outlier and distortion tests are absent from
  the result without a message; `DISTORTIONtest` without `OUTLIERtest` is ignored.
* A variable named `mod_noOutliers` in the user's R session changes the result.
* A standard error of 0 at the outcome stops with `infinite or missing values in 'x'`.
* `NbDistribution` that is not whole (100.5) runs 100 replicates and divides by 100.5.
* `SignifThreshold` is only checked against 1; a negative one is accepted.
* `run_mr_presso` selects rows by the names of exposure and outcome but loops over their ids,
  so two ids with one name are pooled and run twice; one pair with fewer than four variants
  stops the whole call; no seed can be given.

Not ported: `mr_presso` with several exposures (the port stops with a message).

Kept from the original's result but computed once: the leave-one-out regressions of
`getRandomData` do not depend on the random draws, and the original repeats them in every
replicate.

Multivariable functions (`mv_multiple`, `mv_residual`, `mv_ivw`, `mv_basic`):

* A wrong coefficient is reported without an error. The functions read row i of the
  coefficient table of `summary.lm`, which lists estimated coefficients only. When an exposure
  is aliased (all zero, constant with an intercept, collinear with others), the exposures
  after it get the estimate of another exposure, and only the last ones stop with
  `subscript out of bounds`.
* With one exposure, `mv_residual` and `mv_basic` always stop (`subscript out of bounds`).
* A missing exposure effect stops all four functions, in the code that prepares a plot, even
  with `plots = FALSE` (`NAs are not allowed in subscripted assignments`).
* `mv_residual` and `mv_basic` with a missing value in a regression row: the residuals are
  shorter than the column they go into; when the lengths happen to divide, they are recycled
  silently into the wrong variants.
* No variant below the threshold for one exposure stops the whole call, for the other
  exposures too.
* `mv_residual` asks for more variants than its second regression needs and returns NA where
  an estimate exists.
* An `outcome_se` of 0 stops the call; a missing or infinite one silently drops the variant.
* The result is ordered by exposure id as text ("x10" before "x2"); an exposure missing from
  `expname` disappears from it without a message.
* The p-value is from the normal distribution, although the standard error is that of a
  regression with few degrees of freedom.

Not ported: `plots = TRUE`, and the extraction functions that call the OpenGWAS API.

`mr()`, its methods, the sensitivity analyses and the Steiger tests:

* `mr_penalised_weighted_median` draws 4 x nboot x instruments normal numbers, not 2: it runs
  `mr_weighted_median` with its bootstrap inside.
* The number of draws of a pair does not follow from its size alone: `rnorm` draws nothing for
  a variant whose standard error is 0 or not finite or whose effect is not finite, and the
  mode methods drop variants with a zero or missing effect before they draw.
* `mr()` drops `mr_wald_ratio` for a pair with more than one variant only when the method list
  has more than one entry. When no pair has a kept variant the result has no columns.
* `nsnp`, the degrees of freedom of the Egger regression and `Q_df` count rows that `lm` dropped
  for a missing value.
* A missing value among the kept rows silences several methods: `mr_two_sample_ml` and the
  weighted and penalised medians return NA (the latter with 1 + nboot warnings per call); the
  simple median still returns an estimate.
* `mr_two_sample_ml` can return a standard error and p-value of NaN (negative diagonal of the
  inverse Hessian).
* A `beta.exposure` of 0 makes the weights of `mr_grip` infinite and stops the whole `mr()` call.
  With all exposure effects 0, `mr_ivw` and its variants stop with `subscript out of bounds`.
* `mr_egger_regression_bootstrap`: the p-value is the share of replicates of the other sign,
  so it can be exactly 0.
* `mr_heterogeneity` stops (`values must be length 1 ...`) for any method without a Q, and for
  `mr_ivw` when fewer than two of the kept rows are complete.
* `mr_steiger`: the line that sums the outcome's r uses the exposure's r after it was replaced
  by one number. `r.test` is called twice. Values are misaligned (recycled onto the wrong
  variants, with a warning) when a variant without r also lacks a p-value or a sample size.
* `steiger_filtering` changes its input in the output: p-values below 1e-300 come back as
  1e-300. It computes r from beta, se and n, where `directionality_test` computes it from p.
* `mr_leaveoneout` with one or two variants returns only the row "All".

Not ported (the port stops with a message): `mr_ivw_radial`, `mr_raps`, `mr_meta_fixed`,
`mr_meta_random` (the last three stop in the original too, on the pinned platform, for want of
their packages), `nboot = 0`, a vector `phi`.

`mv_harmonise_data`, what it relies on without checking:

* Only the first exposure is harmonised with the outcome, and `harmonise_data` never changes
  an effect on an exposure, so every exposure keeps the allele it has in the input. For the
  documented input, the output of `mv_extract_exposures()`, that is right: there every
  exposure is already on the alleles of the first. A table put together by hand with exposures
  on different alleles gives wrong effects without a message. Not an error of the function
  (looked at in step 7); both modes keep it.
* One outcome in the outcome table. With several, the values of a variant come from the
  outcome whose id sorts first, mixed with others where that one lacks the variant, and the
  results are labelled with all of them.
* No duplicated variant in the outcome table (the first harmonised row wins) and no missing
  value in an exposure other than the first (it stays in the matrix, and the four functions
  then stop).
* The columns of the matrices are sorted by exposure id (text by bytes: "x10" before "x9"),
  while the table of exposure names is in the order of the rows.
* An exposure id `dat`, `SNP`, an empty one, or an exposure column named `keepsnp` or
  `exposure_dat` stops the call or changes its result, through names that collide with the
  function's own variables.
* An outcome table without `pval.outcome` gives no p-values and no message.

Not ported in `mv_harmonise_data` (the port stops with a message): a numeric `SNP` or
`id.exposure`, effect columns that are integer or logical, one strictness per outcome.
