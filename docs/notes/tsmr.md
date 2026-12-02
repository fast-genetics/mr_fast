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

What the original does. `get_r_from_pn` (R/add_rsq.r) turns a p-value and a sample size into
an F statistic and that into r squared, and gives up where the p-value is 0:

```r
Fval <- suppressWarnings(stats::qf(p, 1, n - 1, lower.tail = FALSE))
R2 <- Fval / (n - 2 + Fval)
...
if (p[index[i]] == 0) {
  R2[index[i]] <- NA
  warning("P-value of 0 cannot be converted to R value")
}
```

A p-value of 0 is what a table holds for an association too strong for a double. These
variants, the strongest instruments, have no r and drop out of the sums (out of the
exposure's in the original; out of both with `steiger-outcome-r` and `steiger-p-zero`). The
same package has the F statistic from the effect itself, in `get_r_from_bsen`, which
`steiger_filtering` uses:

```r
Fval <- (b / se)^2
R2 <- Fval / (n - 2 + Fval)
return(sqrt(R2) * sign(b))
```

What mr_fast does by default. In `directionality_test`, for the exposure and for the outcome
separately, a variant whose p-value is exactly 0 and whose r is not given gets
`get_r_from_bsen(beta, se, samplesize)`, when the three are finite and se is above 0. The
warning is then not given for it. Everything else is the original's: a p-value above 0,
however small, goes through `get_r_from_pn` (and through its `optim` where `qf` returns no finite number); an r in
`r.exposure` or `r.outcome` stays; a variant with a p-value of 0 and no usable beta, se or
sample size has no r and is left out as before. The sign of the r reaches nothing:
`mr_steiger` takes `abs()` of every r first. `mr_steiger` reads the p-values nowhere else: the
sensitivity volumes and the test of the two correlations use the two sums and the mean sample
sizes only.

Example. The four variants of the example of `steiger-outcome-r` (the p-value of rs2 at the
exposure is 0), with beta 0.2 and se 0.004 for rs2 at the exposure: F is 2500 and r is
0.277359.

| | snp_r2.exposure | snp_r2.outcome | steiger_pval | warning |
|---|---|---|---|---|
| original | 0.004032 | 0.000562 | 4.81e-08 | P-value of 0 cannot be converted to R value |
| mr_fast without this change | 0.004032 | 0.000260 | 8.09e-11 | the same |
| mr_fast | 0.080960 | 0.000562 | 9.69e-297 | none |

A test gives the variant a p-value and an effect that hold the same F statistic to the bit:
the row with the p-value of 0 and this change is then the row the original computes from that
p-value, bit for bit.

How close the two routes are where both exist. They are the same formula on two F statistics,
and they agree as far as the table's p-value is the p-value of its beta and se. In the public
tables it often is not. Over the distinct variants of the pairs with a p-value between 1e-300
and 1e-8, r squared from p against r squared from beta and se:

| tables | variants | median relative difference | 99 % below | largest | from p the larger |
|---|---|---|---|---|---|
| GWAS campaign | 5,798 | 4.2 % | 23 % | 42 % | 5,110 |
| gene expression campaign | 6,166 | 0.23 % | 19 % | 45 % | 3,630 |

Three things can separate them. `qf(p, 1, n - 1)` takes n - 1 degrees of freedom, where the
test that made the p-value had its own. The p-values are stored with few digits (two in the
GWAS tables). And in the GWAS tables the p-value is mostly stronger than beta and se give (F
32.9 from p against 24.3 from beta and se in one variant), more than rounding or the degrees
of freedom at these sample sizes can explain: the table's p-value seems to come from another
statistic than its beta and se. Which of the three accounts for how much was not measured. So in such tables a variant whose r comes from beta and se is counted
somewhat lower than its neighbours whose r comes from p. For weaker p-values the relative
differences of the (tiny) r squared are much larger.

How often it mattered. Bundled key: 2 of 19 calls of `directionality_test`; in one, a
synthetic table of 300 strong variants, `snp_r2.exposure` goes from 0.94 to 1.016, and above
1 the original's test has no p-value (`NaNs produced`, `steiger_pval` NaN where it was 0).
GWAS campaign, this change alone: 43 of 90 pairs, 162 variants at the exposure and 11 at the
outcome get an r; the 9 pairs the original stops on give a result; in the 34 others
`snp_r2.exposure` is higher by a factor of up to 1.26, `snp_r2.outcome` is the same, no
direction changes and `steiger_pval` is 0 before and after. With the three other Steiger
changes on, against those three: the same 43 pairs, `snp_r2.exposure` higher by up to 1.26
and `snp_r2.outcome` by up to 2.01 (the variants come back into both sums), no direction
changes, `steiger_pval` is 0 before and after in 41 and has other bits in 2. Gene expression
campaign: 3 of 40,221 pairs, one variant each at the outcome; the 3 calls the original stops
on return every pair. With the three other changes on, the two pairs of one variant that had
no variant left (0, 0, FALSE, 1) now have their variant, and their direction is TRUE.

### harmonise-column-names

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
