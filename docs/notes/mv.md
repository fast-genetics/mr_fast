# The multivariable functions: what the default mode changes

`mv_multiple`, `mv_residual`, `mv_ivw` and `mv_basic` of TwoSampleMR 0.7.14
(`R/multivariable_mr.R`). With `--exact` every one of them returns what the original returns,
errors included. The default mode differs in the changes below. Each has a name, can be
switched off alone, and writes a message `mr_fast: <name>: ...` for every exposure of a call
whose result it altered. A call whose result is the same as in the exact mode has no message.

How often each change mattered is counted on three sets of calls:

* the bundled answer key: 350 calls (308 of the cases `mv_*`, and the 42 calls of the cases
  `mvh_*` that run a function on what `mv_harmonise_data` returned);
* the differential fixture of `crates/mv/tests/fixtures`: 336 calls on 12 random inputs;
* six further files of the same generator (`make_differential.R`, 2,400 random inputs, 67,200
  calls), which are not in the repository.

The random inputs were made to reach the corners of the functions (missing values, exposures
without instruments, collinear exposures, few variants). Their rates say nothing about how
often a change matters on real data. The public campaigns hold no multivariable call.

### mv-aliased

**Upstream:** not reported: needs input the original's own route does not produce: an
exposure whose effects are constant, or an exact combination of the other exposures'
effects, on the instruments (estimated effects of real traits are not). An exposure is given
the estimate of another exposure, without an
error or a warning (in the example with the other sign). The functions still read the
coefficient by position on the default branch (`mv_ivw`, `R/multivariable_mr.R` line 850 at
`dc7c503`).

**What the original does.** All four functions fit a regression and read the estimate of
exposure `i` from row `i` of the coefficient table of `summary.lm`:

```r
# mv_multiple
effs[i] <- mod$coef[as.numeric(intercept) + i, 1]
se[i] <- mod$coef[as.numeric(intercept) + i, 2]
# mv_ivw
effs[i] <- mod$coef[i, 1]
se[i] <- mod$coef[i, 2]
# mv_residual
effs[i] <- mod$coef[as.numeric(intercept) + 1, 1]
# mv_basic
effs[i] <- mod$coef[2, 1]
```

That table has one row per coefficient that was estimated. A coefficient that `lm` could not
estimate (R calls it aliased: the exposure has no variation among the variants used, or it is
a combination of the other exposures) has no row. Every row after it moves up by one. So the
exposures after an aliased one get the estimate of the next exposure, without an error and
without a warning, and only the last exposures stop with `subscript out of bounds`.

In `mv_multiple` without `instrument_specific` every exposure is read from the same
regression, so the last exposure always stops and the user sees an error. The silent case
needs a regression per exposure: `mv_multiple` with `instrument_specific = TRUE`, and
`mv_ivw`, fit the regression of exposure `i` on the instruments of exposure `i`. When an
exposure is aliased among the instruments of one exposure but not among those of the last,
the call ends without an error and the table holds the estimate of another exposure.

**What mr_fast does by default.** The estimate of an exposure is the row of that exposure. An
exposure that the regression could not estimate has NA for `b`, `se` and `pval`. No call
stops for this reason.

**Example.** Three exposures A, B, C and twelve variants. Variants 1 to 4 are the instruments
of A, 5 to 8 of B, 9 to 12 of C. The outcome is `0.5 A - 0.3 B + 0.2 C` exactly, so the right
answers are 0.5, -0.3 and 0.2. A has an effect of exactly 0 at the four instruments of B.

| variant | A | B | C |
|---|---|---|---|
| rs1 to rs4 | 0.20, -0.10, 0.30, 0.15 | 0.01, 0.03, -0.02, 0.02 | 0.02, -0.01, 0.01, 0.03 |
| rs5 to rs8 | 0, 0, 0, 0 | 0.25, -0.20, 0.10, 0.30 | 0.03, 0.01, -0.02, 0.02 |
| rs9 to rs12 | 0.02, -0.01, 0.03, 0.01 | -0.02, 0.01, 0.02, 0.03 | 0.20, 0.30, -0.10, 0.25 |

On the instruments of B the regression has two rows, B and C, because A cannot be estimated:

```
       Estimate
B          -0.3
C           0.2
```

The original reads row 2 for B, which is the row of C:

| exposure | right | TwoSampleMR `mv_ivw(mvdat)` and `mr_fast --exact` | `mr_fast` |
|---|---|---|---|
| A | 0.5 | 0.5 | 0.5 |
| B | -0.3 | **0.2** | -0.3 |
| C | 0.2 | 0.2 | 0.2 |

The original reports a positive effect of B where the effect is negative. It gives no error
and no warning about it. `mv_multiple(mvdat, instrument_specific = TRUE)` gives the same
table. `mr_fast` writes:
`mr_fast: mv-aliased: exposure B: its own estimate is reported; the original reports the estimate of C in its place`.

Second example: B is twice A at every variant. `mv_multiple(mvdat)` of the original stops
with `subscript out of bounds`. `mr_fast` returns A and C as the regression without B gives
them, bit for bit, and NA for B.

**How often.** With this change alone:

| set | calls | differ | the original stops, now a result | the original stops, now another stop | the original reported the estimate of another exposure |
|---|---|---|---|---|---|
| bundled key | 350 | 40 | 40 | 0 | 0 |
| differential fixture | 336 | 44 | 41 | 1 | 2 |
| further random inputs | 67,200 | 8,654 | 8,294 | 342 | 18 |

The 20 calls with a wrong coefficient and no error are 19 of `mv_multiple` with
`instrument_specific = TRUE` and one of `mv_ivw`. In 17 of them the original reported the
estimate of another exposure for an exposure that could not be estimated (now NA). In 5 it
reported the estimate of another exposure for an exposure that could be estimated (now its
own estimate; 2 calls have both). The two estimates of such an exposure have nothing to do
with each other: the largest difference, relative to the larger of the two, is 1.74, which
means the other sign. Every other number of these calls is the same bit for bit. The calls that now stop for another reason stop on something the
change does not touch (an exposure without a variant below the threshold, a missing value, a
table `expname` that does not fit).

### mv-residual-alignment

**Upstream:** not reported: needs input the original's own route does not produce: a missing
effect in the table; `mv_extract_exposures()`, `mv_extract_exposures_local()` and
`mv_harmonise_data()` keep only variants with every effect (`mr_keep`). Residuals are
recycled onto other variants and a result is returned
without a message. Unchanged on the default branch (`R/multivariable_mr.R` line 583 at
`dc7c503`).

**What the original does.** `mv_residual` and `mv_basic` regress the outcome on the other
exposures and store the residuals:

```r
marginal_outcome[, i] <- stats::lm(beta.outcome ~ 0 + beta.exposure[, -c(i), drop = FALSE])$res
```

`lm` leaves out a variant with a missing value, so there are fewer residuals than variants.
R then refuses the assignment (`number of items to replace is not a multiple of replacement
length`), unless the number of variants is a multiple of the number of residuals. In that
case it repeats the residuals over the variants, and variants get the residuals of other
variants. The second regression runs on them and a result is returned without a message.

**What mr_fast does by default.** Each residual stays with its variant. A variant that the
first regression left out has the residual NA, in `marginal_outcome` too, and the second
regression leaves it out. A missing p-value in the subscript (`marginal_outcome[index, i]`)
is not part of this change: the call stops there in both modes.

**Example.** Two exposures, six variants, no effect on the outcome known for variants 2, 4, 6:

| variant | A | B | outcome |
|---|---|---|---|
| rs1 | 0.20 | 0.01 | 0.11 |
| rs2 | 0.11 | 0.25 | NA |
| rs3 | -0.10 | 0.13 | -0.07 |
| rs4 | 0.07 | -0.20 | NA |
| rs5 | 0.30 | -0.12 | 0.12 |
| rs6 | -0.25 | 0.10 | NA |

`mv_residual(mvdat)` of the original computes three residuals for A (0.117, 0.023, 0.034,
for rs1, rs3, rs5) and stores them as 0.117, 0.023, 0.034, 0.117, 0.023, 0.034: rs2 has the
residual of rs3. Its result for A is b = 0.1317 (se 0.1569). `mr_fast` stores 0.117, NA,
0.023, NA, 0.034, NA and returns b = 0.2248 (se 0.1726), which is what the original returns
when the three variants without outcome are taken out of the input. `nsnp` stays 6 in both:
the original counts the variants selected, not those used.

**How often.** With this change alone:

| set | calls | differ | the original stops, now a result | now another stop | the original returned a result from misplaced residuals, now another result | the same, now a stop |
|---|---|---|---|---|---|---|
| bundled key | 350 | 14 | 0 | 14 | 0 | 0 |
| differential fixture | 336 | 24 | 23 | 1 | 0 | 0 |
| further random inputs | 67,200 | 3,281 | 1,308 | 1,939 | 30 | 4 |

The 14 calls of the bundled key have a missing effect on an exposure: with this change alone
they pass the assignment and stop at the next statement that cannot take a missing value
(see the next section). In the 30 calls with another result, 204 numbers are NA on one side
only, and numbers differ by up to their whole size: the original's were computed from
residuals of other variants. In 4 calls the original returned such a result and the default
mode stops: no variant, or too few, has a residual of its own (`0 (non-NA) cases`, or
`subscript out of bounds` when `mv-aliased` is switched off; with both changes one call
stops).

### mv-plot-missing-effect

**Upstream:** not reported: a stop, not a silent wrong result.

`mv-residual-alignment` depends on this change for the most common input.

**What the original does.** All four functions prepare the data of a scatter plot for every
exposure, whether or not a plot was asked for:

```r
d <- data.frame(outcome = beta.outcome, exposure = beta.exposure[, i])
flip <- sign(d$exposure) == -1
d$outcome[flip] <- d$outcome[flip] * -1
d$exposure <- abs(d$exposure)
if (plots) {
```

With a missing effect on the exposure, `flip` has a missing value and the assignment stops
(`NAs are not allowed in subscripted assignments`). `mv_multiple` and `mv_residual` stop
there with `plots = FALSE`, where `d` is never used. `mv_harmonise_data` can return such a
list: it leaves a missing effect of any exposure but the first in the matrix.

**What the change does.** `mv_multiple` and `mv_residual` do not prepare the data (`mr_fast`
makes no plots). In `mv_ivw` and `mv_basic`, which return the data of their plots, a variant
without an effect on the exposure is not flipped; its exposure is missing in the data, so no
plot shows it. The regressions leave the variant out, as `lm` does everywhere else.

**Example.** The table of the last example with outcomes 0.11, 0.02, -0.07, 0.05, 0.12,
-0.09 and no effect of B at rs2. `mv_multiple(mvdat)` of the original stops. With the change
it returns A: 0.4055 (se 0.0713), B: -0.0802 (se 0.1138), which is what the original returns
without rs2 (`nsnp` is 6, not 5). `mv_residual` and `mv_basic` on this input need this
change and `mv-residual-alignment` together: with one of them, the call stops at the
statement the other corrects.

**How often.** Alone: bundled key 18 of 350 calls differ (16 return a result where the
original stops, 2 stop at the assignment of the residuals). Differential fixture: none.
Further random inputs: 2,290 of 67,200 (1,314 a result, 976 another stop). With all three
changes: bundled key 72 calls differ and all 72 return a result where the original stops;
further random inputs 14,220 differ (13,465 a result where the original stops, 703 another
stop, 51 another result, 1 result that is now a stop).

## What was looked at and is not changed

### mv-harmonise-exposures (`mv_harmonise_data`)

`mv_harmonise_data` harmonises the outcome with the first exposure only:

```r
dat <- harmonise_data(
  subset(exposure_dat, id.exposure == exposure_dat$id.exposure[1]),
  outcome_dat,
  action = harmonise_strictness
)
```

and takes the effects of every exposure from `exposure_dat` as they are. `harmonise_data`
never changes an effect on the exposure; it turns the outcome to the alleles of the
exposure. So after the call the outcome refers to the effect allele of the first exposure,
and each other exposure to whatever allele it had in the input.

This is right for the input the function is documented for (`@param exposure_dat Output
from mv_extract_exposures()`). `mv_extract_exposures` and `mv_extract_exposures_local`
harmonise every other exposure with the first (`d <- harmonise_data(d1, d2, action =
harmonise_strictness)`, "Harmonise against the first id"), drop what fails, and return all
exposures on the alleles of the first. Then the outcome and every exposure are on the same
allele.

It is wrong when the table was put together by hand from exposures on different alleles.
Example (two exposures, the second reported for the other allele at rs2):

| variant | x1 allele, effect | x2 allele, effect | outcome allele, effect |
|---|---|---|---|
| rs2 in the input | T, 0.2 | C, -0.22 | C, -0.6 |
| rs2 in `mvdat` | 0.2 | -0.22 | 0.6 |

The effect of x2 at rs2 should be 0.22 for T. The original gives no message. The same input
with x2 already on T gives 0.22.

No change is made. The function does what its documentation says for the input it names,
and its own error message sends users with other tables to `mv_extract_exposures()`. A
correction would have to do what `mv_extract_exposures_local` does (harmonise the other
exposures with the first, with a rule for palindromic variants, for missing other alleles
and frequencies, and for variants that fail for one exposure), on a table for which
`mv_harmonise_data` asks neither `other_allele.exposure` nor `eaf.exposure`. That is a
second method, not the repair of a slip. `mr_fast mv --harmonise` therefore needs, as the
original, an exposure table whose exposures are on the same alleles.

### Other behaviour that stays in both modes

* With one exposure `mv_residual` and `mv_basic` stop (`subscript out of bounds`): their
  first regression has no regressor. `mv_harmonise_data` refuses one exposure
  (`stopifnot(nexp > 1)`), so the functions are not meant for it.
* `mv_residual` returns NA unless the exposure has more variants than there are exposures
  (plus one with an intercept), although its second regression has one regressor. The two
  regressions together estimate that many coefficients, and `mv_multiple` has the same test
  for its one regression. This is a choice of the authors.
* An exposure that is in the matrices and not in `expname` is not in the result, because the
  result is merged with `expname`. `mv_harmonise_data` always lists every exposure.
* The p-value is from the normal distribution, with the standard error of a regression. This
  is the convention of the package for every method.
* The rows of the result are in the order of the exposure id as text.
* An exposure without a variant below the threshold, a missing p-value, a standard error of
  0 at the outcome, and `mv_ivw` with exactly one variant below the threshold stop the whole
  call, in both modes.
