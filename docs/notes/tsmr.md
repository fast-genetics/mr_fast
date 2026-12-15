# Changes of the default mode in TwoSampleMR's univariable functions

These are the changes of `mr_fast`'s default mode in the Steiger test of direction
(`directionality_test`) and in `harmonise_data()`. `mr()`, its methods and the sensitivity
analyses have none. `--exact` turns all of them off, and each can be
turned off alone. The original is TwoSampleMR 0.7.14. Where a change altered a result, the run
says so in a line `mr_fast: <name>: <what was done>`, kept apart from the original's warnings.

The counts are against the exact mode, one change on at a time, on three sets of calls: the
bundled answer key (`tests/golden`), the public campaign of GWAS pairs (90 pairs), and the
public campaign with gene expression as exposures (220 calls, 40,221 pairs). The tests are in
`crates/tsmr/tests/fixes.rs`; the examples below were also run through the original
(`crates/tsmr/tests/fixes_reference.R`).

### steiger-outcome-r

**Upstream:** reported: MRCIEU/TwoSampleMR#710 (15 December 2026). Wrong `snp_r2.outcome` and `steiger_pval` without a warning that names
the problem, with the default call of `directionality_test`; in 33 of 90 public pairs. The
line is unchanged on TwoSampleMR's default branch (`R/steiger.R` line 124 at `dc7c503`).

What the original does. `mr_steiger` (R/steiger.R) adds up the squared correlations of the
variants with the exposure, and then with the outcome:

```r
r_exp <- sqrt(sum((r_exp[!is.na(r_exp) | is.na(r_out)])^2))
r_out <- sqrt(sum((r_out[!is.na(r_exp) | is.na(r_out)])^2))
```

The first line replaces the vector `r_exp` by one number. The second line then tests that one
number where it means to test the variants: `!is.na(r_exp)` is TRUE for every variant, and
every variant goes into the outcome's sum. A variant without an r for the exposure (its
p-value at the exposure is 0, which gives the warning `P-value of 0 cannot be converted to R
value`) is so left out of the exposure's sum and counted in the outcome's. Two outputs depend
on it: `snp_r2.outcome` is too large, and with it `correct_causal_direction` and
`steiger_pval` are those of a comparison of unequal sets of variants.

What mr_fast does by default. The second line reads the r of the variants as they were before
the first line. A variant left out of the exposure's sum is left out of the outcome's.

Example. Four variants, sample sizes 30,000 (exposure) and 50,000 (outcome), no r given.

| variant | pval.exposure | pval.outcome |
|---|---|---|
| rs1 | 1e-12 | 0.03 |
| rs2 | 0 | 1e-4 |
| rs3 | 2e-10 | 0.2 |
| rs4 | 5e-8 | 0.01 |

| | snp_r2.exposure | snp_r2.outcome | steiger_pval |
|---|---|---|---|
| original | 0.00403175 | 0.000562434 | 4.815e-08 |
| mr_fast | 0.00403175 | 0.00025973 | 8.085e-11 |
| original, table without rs2 | 0.00403175 | 0.00025973 | 8.085e-11 |

How often it mattered. Bundled key: 2 of 19 calls of `directionality_test`, the largest
relative difference of a number 0.39. GWAS campaign: 33 of 90 pairs, all with an
exposure p-value of 0 and none of those the original stops on; `snp_r2.outcome` is lower by up to
21 %, no direction changed, and `steiger_pval` is 0 before and after. Gene expression
campaign: 0 of 220 calls.

### steiger-p-zero

**Upstream:** not reported: a stop, not a silent wrong result. The report of
`steiger-outcome-r` concerns the same condition and can mention it.

What the original does. A p-value of 0 gives no r (`get_r_from_pn`, R/add_rsq.r):

```r
if (p[index[i]] == 0) {
  R2[index[i]] <- NA
  warning("P-value of 0 cannot be converted to R value")
}
```

At the exposure the variant is then left out by the first of the two lines quoted above
(`!is.na(r_exp)`), and the test gives a result. At the outcome the same condition, `|
is.na(r_out)`, takes the variant in: both sums hold a missing value, and the next statement,
`if (rgy_o > rgx_o)` in `steiger_sensitivity`, stops with `missing value where TRUE/FALSE
needed`. `directionality_test` runs all pairs of a table in one call, so one such variant
stops them all. A condition on missing values before a sum can only be there to leave the
variants out that have none; as written it keeps the ones without an r for the outcome.

What mr_fast does by default. The condition reads `!is.na(r_exp) & !is.na(r_out)`: a variant
without an r for the outcome is left out of both sums, as one without an r for the exposure
is. The warning stays. With `steiger-outcome-r` this makes both sums run over the variants
that have both correlations.

Example. The table above with `pval.exposure` of rs2 3e-9 and `pval.outcome` of rs3 0.

| | snp_r2.exposure | snp_r2.outcome | steiger_pval |
|---|---|---|---|
| original | stops: missing value where TRUE/FALSE needed | | |
| mr_fast | 0.00385587 | 0.000529585 | 8.239e-08 |
| original, table without rs3 | 0.00385587 | 0.000529585 | 8.239e-08 |

When no variant is left (a pair of one variant with an outcome p-value of 0), both sums are
empty: `snp_r2.exposure` and `snp_r2.outcome` are 0, the direction is FALSE and
`steiger_pval` is 1. The original gives the same 0 to an exposure whose only variant has a
p-value of 0. The note says that no variant is left.

How often it mattered. Bundled key: 0 of 19 calls. GWAS campaign: 9 of 90 pairs, all those
the original stops on; each gives a result, with 1 to 5 of 67 to 863 variants left out. Gene
expression campaign: 3 of 220 calls, each of some hundred pairs of which one has such a
variant; the original returns nothing for the call, mr_fast returns every pair. In 2 of the
3, the pair in question has one variant and gets the row with 0, 0, FALSE and 1.

### steiger-alignment

**Upstream:** not reported: needs input the original's own route does not produce: a table
with r given for some variants and computed for others, and a variant with neither r nor
p-value or sample size (`add_rsq()` fills r for every variant). Values of one variant are
given to another, with no warning when the numbers divide. Unchanged on the default branch (`R/steiger.R` line 117 at `dc7c503`).

What the original does. `mr_steiger` computes the r that is not given from the p-value and
the sample size:

```r
ir_exp <- is.na(r_exp)
ip_exp <- is.na(p_exp) | is.na(n_exp)
if (any(ir_exp)) {
  r_exp[ir_exp] <- get_r_from_pn(p_exp[ir_exp & !ip_exp], n_exp[ir_exp & !ip_exp])
}
```

(and the same for the outcome). The values are computed for the variants that have a p-value
and a sample size, and put into all the variants without r. When one of those has no p-value
or no sample size, the values are too few and R recycles them: every variant after it gets
the r of another variant. R warns when the numbers do not divide (`number of items to replace
is not a multiple of replacement length`) and says nothing when they do; with no value at all
it stops (`replacement has length zero`).

What mr_fast does by default. The values go to the variants they were computed for
(`r_exp[ir_exp & !ip_exp] <- ...`). A variant with neither keeps no r and is left out as the
two changes above leave out a variant without r. The mean of the sample sizes, which the test
also uses, is still taken over all variants of the pair as in the original: when a sample
size is missing, `steiger_pval` is missing.

Example. The table above with `pval.exposure` of rs2 3e-9, and r given for two variants:
`r.exposure` 0.05, NA, NA, 0.03, `r.outcome` 0.01, 0.02, 0.005, 0.012, and no
`pval.exposure` for rs3. The r of rs2 from its p-value is 0.0342375. The original gives the
same r to rs3, without a warning.

| | snp_r2.exposure | snp_r2.outcome | steiger_pval |
|---|---|---|---|
| original | 0.00574441 | 0.000669 | 7.113e-12 |
| mr_fast | 0.00457221 | 0.000644 | 6.742e-09 |
| original, table without rs3 | 0.00457221 | 0.000644 | 6.742e-09 |

How often it mattered. Bundled key: 1 of 19 calls (a variant without a sample size at the
outcome: the original returns a result from recycled values with a warning; with this change
alone the call stops as the original stops for a variant without an r for the outcome, and
with `steiger-p-zero` it gives a result). Public campaigns: 0 of 90 and 0 of 220 calls.

### steiger-r-from-beta

**Upstream:** not reported: a choice of method.

This one is not the correction of a slip. It is a choice of method: the one the authors of
the package made for `steiger_filtering` in 2021 and did not make for `directionality_test`.
With it, the Steiger figures of the default mode differ from the original's for every pair
that has effects and standard errors, which is every pair of a harmonised table.

What the original does. `mr_steiger` (R/steiger.R), which `directionality_test` calls,
computes an r that is not given from the p-value and the sample size, with `get_r_from_pn`
(R/add_rsq.r):

```r
Fval <- suppressWarnings(stats::qf(p, 1, n - 1, lower.tail = FALSE))
R2 <- Fval / (n - 2 + Fval)
...
if (p[index[i]] == 0) {
  R2[index[i]] <- NA
  warning("P-value of 0 cannot be converted to R value")
}
```

`steiger_filtering` asks the same question variant by variant and has the F statistic from
the effect itself, with `get_r_from_bsen`, since the commit a9303567 of 2021 ("catching edge
cases when sample size is missing"), which replaced `get_r_from_pn` there:

```r
Fval <- (b / se)^2
R2 <- Fval / (n - 2 + Fval)
return(sqrt(R2) * sign(b))
```

The two are the same formula on two F statistics. They agree as far as the table's p-value
is the p-value of its beta and se. Where it is 0 (an association too strong for a double),
the p-value holds no F statistic at all, and the strongest instruments have no r.

What mr_fast does by default. In `directionality_test`, for the exposure and for the outcome
separately, every variant whose r is not given in `r.exposure` or `r.outcome` gets
`get_r_from_bsen(beta, se, samplesize)`, when the three are finite, se is above 0 and the r
is a finite number. The rule is per variant. A variant for which it cannot be done keeps the
original's way: its r from its p-value, with the warning where that is 0, and then the three
changes above. An r that is given stays. The sign of the r reaches nothing: `mr_steiger`
takes `abs()` of every r first. `mr_steiger` reads the p-values nowhere else: the volumes of
the sensitivity analysis and the test of the two correlations use the two sums and the mean
sample sizes only.

Can one sum mix the two routes? Yes, though not in the public tables. `harmonise_data` keeps
a row whose beta or se is missing, with `mr_keep` FALSE, and `directionality_test` takes all
rows of a pair, whatever `mr_keep` says. Such a row, one with se 0, or one without a sample
size keeps the p-value's way. In the two public campaigns no variant does (0 of 36,936 and 0
of 54,781 at either trait); in the bundled key 5 variants in 2 of the synthetic cases do.

Binary traits. Neither mode knows about them. `directionality_test` does not look at units;
it says in a message that it assumes quantitative traits and that r should be given
(`get_r_from_lor()`) for binary ones. So for a binary outcome without `r.outcome` the
original takes r from p and n as if the trait were quantitative, and the default mode takes
it from the log odds ratio, its standard error and n as if it were: the same assumption, two
F statistics. An `r.outcome` that the user gives is used by both. `steiger_filtering` is
another matter and is the original's in both modes; `add_rsq_one` does, per trait:

* a column `rsq.exposure` (or `rsq.outcome`) that is there is kept, and nothing is computed;
* otherwise p-values below 1e-300 are set to 1e-300 in the table, and then
* units `log odds` (the first row decides): `get_r_from_lor(beta, eaf, ncase, ncontrol,
  prevalence)^2` for the rows where all five are there, with a prevalence of 0.1 and a
  warning when there is no such column; the effective sample size from cases and controls;
* units that all contain `SD`, and no missing eaf: `2 * beta^2 * eaf * (1 - eaf)`;
* anything else: `get_r_from_bsen(beta, se, samplesize)^2` for the rows that have a p-value
  and a sample size.

The log odds route is not added to `directionality_test`: it would be a further method.

Example. The four variants of the example of `steiger-outcome-r` (the p-value of rs2 at the
exposure is 0), with beta 0.07, 0.2, 0.06, 0.05 and se 0.01, 0.004, 0.01, 0.01 at the
exposure, and beta 0.011, 0.02, 0.006, 0.013 and se 0.005 at the outcome.

| | snp_r2.exposure | snp_r2.outcome | steiger_pval | warning |
|---|---|---|---|---|
| original | 0.004032 | 0.000562 | 4.81e-08 | P-value of 0 cannot be converted to R value |
| mr_fast | 0.080590 | 0.000581 | 2.34e-294 | none |
| original, r.exposure and r.outcome given from `get_r_from_bsen` | 0.080590 | 0.000581 | 2.34e-294 | none |

The last row is the original itself (R, TwoSampleMR 0.7.14) on the table with the two r
columns computed in R; the default mode equals it bit for bit, and the p-values in the table
then do not matter.

Why the two routes differ in real tables. Over the distinct variants of the public pairs
with a p-value between 1e-300 and 1e-8, r squared from p against r squared from beta and se:

| tables | variants | median relative difference | 99 % below | largest | from p the larger |
|---|---|---|---|---|---|
| GWAS campaign | 5,798 | 4.2 % | 23 % | 42 % | 5,110 |
| gene expression campaign | 6,166 | 0.23 % | 19 % | 45 % | 3,630 |

Three things can separate them. `qf(p, 1, n - 1)` takes n - 1 degrees of freedom, where the
test that made the p-value had its own. The p-values are stored with few digits (two in the
GWAS tables). And in the GWAS tables the p-value is mostly stronger than beta and se give (F
32.9 from p against 24.3 from beta and se in one variant), more than rounding or the degrees
of freedom at these sample sizes can explain: the table's p-value seems to come from another
statistic than its beta and se. Which of the three accounts for how much was not measured.
For weaker p-values the relative differences of the (tiny) r squared are much larger: a
p-value of 1 gives an r of 0 whatever the effect.

How often it mattered, against the exact mode. Alone and with the three other Steiger changes
the figures are the same on the public campaigns, because with an r for every variant the
three others have nothing left to do there (no note of theirs in any pair).

* GWAS campaign: 90 of 90 pairs. The 9 pairs the original stops on give a result. In the
  other 81, `snp_r2.exposure` changes by a factor of 0.990 in the median (5 % point and least
  0.967, 95 % point and most 1.198: the pairs that regain variants with a p-value of 0), and
  `snp_r2.outcome` by 0.980 (5 % point 0.948, 95 % point 0.997, least 0.926, most 1.002). No
  direction changes. `steiger_pval` has other bits in 15 pairs and is 0 before and after in
  the others; none crosses 0.05 (none is at or above it in either mode).
* Gene expression campaign: 40,221 of 40,221 pairs. The 3 calls the original stops on return
  every pair. `snp_r2.exposure` changes by a factor of 1.0019 in the median (5 % point and
  least 1.0011, 95 % point 1.0050, most 1.0070). `snp_r2.outcome`, which here is that of one
  or a few variants with weak p-values, changes by a factor of 0.986 in the median, 0.377 at
  the 5 % point and 2.64 at the 95 % point, and from 0 to without bound at the extremes (an
  outcome p-value of 1 gives 0 in the original). No direction changes (all are TRUE in both
  modes), and no `steiger_pval` crosses 0.05; it has other bits in 39,808 pairs and is
  missing (a summed r squared above 1) in 220 pairs before and 230 after.
* Bundled key: 17 of 19 calls of `directionality_test` (the two others return NULL or have
  every r given). Its tables are synthetic and their p-values were not made from their
  effects, so the figures move by large factors. Discrete differences: in the table of 300
  strong variants `snp_r2.exposure` comes out above 1 and `steiger_pval` is NaN where it was
  0; in the case with a variant without a sample size at the outcome, this change alone stops
  with `replacement has length zero` (the original's stop for a table in which the only
  variant without r has no sample size), and with `steiger-alignment` and `steiger-p-zero`
  the variant is left out and the pair has a result.

With this change on, the three other Steiger changes act only where a variant keeps the
p-value's way: in no pair of the public campaigns, and in one case of the bundled key
(`steiger-alignment` and `steiger-p-zero`, once each; `steiger-outcome-r` never). Their
counts in the sections above are those of each change alone.

### steiger-kept-variants

**Upstream:** not reported: a choice of method.

This one is a decision too, not the correction of a slip: the test of direction is to be
about the variants of the estimate it accompanies.

What the original does. The two functions take their rows differently. `mr()` (R/mr.R) uses
the rows that harmonisation kept:

```r
x1 <- dat_dt[id.exposure == exp_id & id.outcome == out_id]
x <- x1[x1$mr_keep]

if (nrow(x) == 0) {
  message("No SNPs available for MR analysis of '", exp_id, "' on '", out_id, "'")
  return(NULL)
}
```

`directionality_test` (R/steiger.R) uses every row of the pair and never reads `mr_keep`:

```r
x <- dat[dat$id.exposure == combos$id.exposure[i] & dat$id.outcome == combos$id.outcome[i], ]
```

So the sums of the Steiger test hold the variants that `harmonise_data` set aside: those
whose alleles do not fit, the palindromic ones it could not orient, and rows without an
effect or a standard error. `steiger_filtering` does not read `mr_keep` either: it returns
every row of the table with its own columns added (unchanged in both modes).

What mr_fast does by default. `directionality_test` runs each pair on its rows with
`mr_keep` TRUE (a missing `mr_keep` is not TRUE, as in `mr()`). The methods of `mr()` drop
missing values on their own after that; nothing else selects rows. A pair without a kept row
has no row in the result, as it has none in the result of `mr()`; when no pair has one, the
result is the empty table the original returns for a table without rows. The pairs keep the
order of their first rows, as in `mr()`. A table without a column `mr_keep`, or with one
that is not logical, is run on all its rows as in the original (`mr()` itself returns nothing
for the first and stops on the second).

Example. The four variants of the example of `steiger-outcome-r` with the p-value of rs2 at
the exposure 3e-9, and `mr_keep` FALSE for rs2 (r from the p-values, this change alone):

| | snp_r2.exposure | snp_r2.outcome | steiger_pval |
|---|---|---|---|
| original | 0.00520396 | 0.000562434 | 2.994e-11 |
| mr_fast | 0.00403175 | 0.00025973 | 8.085e-11 |
| original, `directionality_test(dat[dat$mr_keep, ])` | 0.00403175 | 0.00025973 | 8.085e-11 |

How often it mattered. Alone against the exact mode, and with the four other Steiger changes
against those four:

* GWAS campaign: 81 of 90 pairs have rows that are not kept, 955 of 36,936 rows, all of them
  palindromic variants with frequencies near one half. Alone, 72 pairs are altered (the 9
  others stop in the original with or without these rows): `snp_r2.exposure` changes by a
  factor of 0.973 in the median (0.960 to 0.986), `snp_r2.outcome` by 0.982 (5 % point 0.948,
  95 % point 0.995, least 0.935, most 0.999). With the other changes, all 81: 0.973 (0.962 to
  0.986) and 0.983 (0.946, 0.995, 0.934, 0.999). No direction changes, no `steiger_pval`
  crosses 0.05 (other bits in 11 and 12 pairs), no pair stops or stops no longer.
* Gene expression campaign: 1,722 of 40,221 pairs have such rows, 1,772 of 54,781 rows: 1,652
  palindromic with frequencies near one half and 120 whose alleles do not fit. 1,070 pairs
  have no kept row and no row in the result any more (`mr()` has no estimate for them
  either). In the other 652, which have few variants, `snp_r2.exposure` changes by a factor
  of 0.496 in the median (5 % point 0.178, 95 % point 0.925, least 0.101, most 0.947) and
  `snp_r2.outcome` by 0.612 (0.014, 0.996, 0, 1.000); with the other changes 0.496 and
  0.605. No direction changes and no `steiger_pval` crosses 0.05; it has other bits in 602
  pairs, and is missing (a summed r squared above 1) in 80 pairs before and 40 after.
* Bundled key: 2 of 19 calls of `directionality_test` (one with three rows not kept, one
  with no kept row, whose result is the empty table).

### harmonise-column-names

**Upstream:** not reported: needs input the original's own route does not produce: a column
named `remove`, `palindromic` or `ambiguous` in a table given to `harmonise_data()`;
`format_data()` and the extraction functions drop such columns. Every variant is kept, also
those whose alleles do not fit, without a warning, when an input table has one. Unchanged on the default
branch (`R/harmonise.R` line 747 at `dc7c503`).

What the original does. `harmonise` (R/harmonise.R) builds a table with its own columns
`remove`, `palindromic` and `ambiguous`, merges it with the other columns of the input, and
reads them back:

```r
d <- merge(d, dat, by = "SNP", all.x = TRUE)
...
if (action == 3) {
  d$mr_keep[d$palindromic | d$remove | d$ambiguous] <- FALSE
  ...
}
if (action == 2) {
  d$mr_keep[d$remove | d$ambiguous] <- FALSE
```

When the exposure table or the outcome table has a column of one of these names, the merge
renames the function's own column to `remove.x` and the input's to `remove.y`. `d$remove` then
finds two columns that begin with `remove` and is NULL, the condition is empty, and no
variant is left out: every variant has `mr_keep` TRUE, those with alleles that do not fit
included. With `palindromic` and action 3 the call stops (`invalid argument type`). A column
of that name in both tables does no harm (the first merge renames both).

What mr_fast does by default. It reads the function's own column under the name the merge
gave it. `mr_keep` is what it is without the input column. The columns of the result are the
original's, `remove.x` and `remove.y` included.

Example. Four variants; the alleles of rs2 do not fit (A/G against A/C), rs3 is a palindrome
with frequencies near one half, rs4 a palindrome (C/G) with clear frequencies. The exposure
table has a column `remove` (any content). `mr_keep` of rs1
to rs4:

| action | without the column | original with the column | mr_fast with the column |
|---|---|---|---|
| 1 | TRUE FALSE TRUE TRUE | TRUE TRUE TRUE TRUE | TRUE FALSE TRUE TRUE |
| 2 | TRUE FALSE FALSE TRUE | TRUE TRUE TRUE TRUE | TRUE FALSE FALSE TRUE |
| 3 | TRUE FALSE FALSE FALSE | TRUE TRUE TRUE TRUE | TRUE FALSE FALSE FALSE |

How often it mattered. Never in the answer keys: 0 of 44 calls of the bundled key, 0 of 90
and 0 of 220 calls of the public campaigns. No table there has such a column.

Other names that collide in `harmonise_data`, and what this change does about them: nothing.
`action` (the function's own column, lost in the same way; the call stops with `argument is
of length zero`), `SNP_index` (the function overwrites the input's column and keeps its
type), `mr_keep`, `proxy.outcome` (a column that is text stops the call) and `id.exposure`,
`id.outcome` or `se.*` in both tables (the first merge renames them and the call stops) are
as in the original in both modes.

### harmonise-text-alleles

**Upstream:** not reported: the cause is the reader. `read.table` turns a column of T into
logical values; TwoSampleMR's own readers keep it as text.

What the original does. `harmonise_cleanup_variables` (R/harmonise.R) makes the alleles upper
case:

```r
res.tab$effect_allele.exposure <- toupper(res.tab$effect_allele.exposure)
```

A column in which every allele is T is logical after `read.table` or `read.csv` (and a
column of the words TRUE or FALSE after any reader). `toupper(TRUE)` is the text "TRUE". The
function then harmonises the word: it is no allele of the other table, the strand of the
other table is "flipped" (`chartr("ACGTacgt", "TGCAtgca", ...)`, which turns "FALSE" into
"FTLSE"), and the variant is not kept.

What mr_fast does by default. An allele column of logical values is the text T and F. A
column of missing values only is left as it is.

Example. Three variants with effect allele T at the exposure (read as logical) and other
alleles C, G, C; at the outcome T/C, G/T (the other allele) and A/G (the other strand).

| | effect_allele.exposure | effect_allele.outcome | beta.outcome | mr_keep |
|---|---|---|---|---|
| original | TRUE TRUE TRUE | A C T | 0.01 0.02 0.03 | FALSE FALSE FALSE |
| mr_fast | T T T | T T T | 0.01 -0.02 0.03 | TRUE TRUE TRUE |
| original, column given as text | T T T | T T T | 0.01 -0.02 0.03 | TRUE TRUE TRUE |

How often it mattered. Never in the answer keys: 0 of 44, 0 of 90 and 0 of 220 calls. The
tables of the keys are read as `data.table::fread` reads them, which keeps a column of T as
text.

## What was looked at and is not changed

`mr_sign` returns the two-sided p-value of R's `binom.test`, whose code adds the probabilities
of two tails (`pbinom(x, n, p) + pbinom(n - y, n, p, lower.tail = FALSE)`) and has no cap at 1,
in R 4.3.3 and in the development version alike. No input was found on which the sum is above
1: the two tails never overlap, and where they are the whole distribution the two rounded
numbers added to exactly 1 each time. Tried: every split of 6 to 400 variants through
`mr_sign` (80,580 calls), and in R 79,980 calls with 6 to 20,000 variants and the count next
to one half, 1,612 calls with up to 40 million variants, and 120,000 calls with other
probabilities than one half.
