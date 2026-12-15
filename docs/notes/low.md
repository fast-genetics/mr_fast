# The changes of the default mode in MR-PRESSO and in clumping

Five changes. Each has a name, can be switched off alone, and is off in the exact mode. When a
change made a call differ from the original, a message `mr_fast: <name>: ...` says so.

### presso-sample-one

**Upstream:** not reported: it changes no result.

**What the original does.** MR-PRESSO 1.0, `R/mr_presso.R`, function `getRandomBias` inside
`mr_presso` (the distortion test):

```r
indices <- c(refOutlier, replicate(nrow(data)-length(refOutlier), sample(setdiff(1:nrow(data), refOutlier))[1]))
```

`setdiff(1:nrow(data), refOutlier)` are the variants that are not outliers, and `sample(...)[1]`
is meant to draw one of them. When a single variant is left, `sample()` is given one number
`v`, and R's `sample(v)` then permutes `1:v` (R's help page of `sample` warns of this and gives
`x[sample.int(length(x))]` as the safe form). So the original draws among the variants 1 to `v`,
outliers included, and takes `v` or more numbers from the random stream where one would do.

**What mr_fast does by default.** The one variant is drawn, as `x[sample.int(length(x))]` draws
it: one number of the random stream per draw (R takes one number for `sample.int(1)`).

**What this changes.** Not the result of the call. With one variant left there are `n - 1`
outliers, the regression of a replicate uses the first `n - (n - 1) = 1` entry of
`c(refOutlier, draw)`, and that is the first outlier: the draw is never among the rows of the
regression. Only the random stream is left in another state. That matters for what is drawn
next from the same stream: the later pairs of `run_mr_presso`, which sets no seed and runs all
pairs on one stream. With a seed per pair nothing changes at all.

**Example.** Six variants, exposure effect 1 and standard errors 0.01 (outcome) and 0.001
(exposure) for all, outcome effects 1, -1, 0.5, -0.5, 0.06, 0.3. The fifth lies on the estimate
from the five others (their mean, 0.06) and is no outlier; the five others are outliers. With `SignifThreshold = 0.05`,
`NbDistribution = 50`, `seed = 11`:

| | original | mr_fast by default |
|---|---|---|
| result of `mr_presso` | outliers 1 2 3 4 6, distortion p-value 1 | the same, bit for bit |
| numbers taken from the stream by the distortion test | 50 permutations of 1 to 5 | 50 numbers |
| `runif(1)` after the call | 0.7039737 | 0.4549346 |

The second column is also what R gives when the line of the original is replaced by the safe
form (checked with R 4.3.3 on this example: the same result and the same next number). With
the variant that is no outlier in the first row, both columns are the same: `sample(1)` is a
permutation of `1:1`.

The message: `mr_fast: presso-sample-one: the one variant that is not an outlier (row 5) was
drawn in the distortion test. The result is the original's, the random stream is left in another
state.`

**How often it mattered.** Bundled answer key (71 calls): never. Public campaigns: 72 calls on
pairs of traits, never; 80 calls with gene expression as exposure, once (a gene with four
variants, three of them outliers), with the same result as the original.

### presso-corrected-estimate

**Upstream:** reported: rondolab/MR-PRESSO#35 (15 December 2026), with the case of the
workspace object below. The outlier-corrected estimate is NA, and the warning says no outlier
was found, when the outlier test found outliers and the distortion test was not asked (its
default). Unchanged on MR-PRESSO's default branch (`R/mr_presso.R` line 133 at `3e3c92d`).

**What the original does.** MR-PRESSO 1.0, `R/mr_presso.R`, `mr_presso`. The regression without
the outliers is fitted only inside the distortion test (step 4):

```r
if(DISTORTIONtest & OUTLIERtest){
	...
	refOutlier <- which(OutlierTest$Pvalue <= SignifThreshold)
	if(length(refOutlier) > 0){
		if(length(refOutlier) < nrow(data)){
			...
			mod_noOutliers <- lm(as.formula(paste0(BetaOutcome, " ~ -1 + ", paste(BetaExposure, collapse=" + "))), weights = Weights, data = data[-refOutlier, ])
```

and step 5 takes the existence of that object for "outliers were identified":

```r
if(exists("mod_noOutliers")){
	OutlierCorrectedMR <- cbind.data.frame(BetaExposure, "Outlier-corrected", summary(mod_noOutliers)$coefficients, row.names = NULL)
} else {
  warning("No outlier were identified, therefore the results for the outlier-corrected MR are set to NA")
```

So with `OUTLIERtest = TRUE` and `DISTORTIONtest = FALSE` the row "Outlier-corrected" is NA
even when the outlier test found outliers, and the warning says that it found none.

`exists()` also looks past the function, into the session's global environment. An object
named `mod_noOutliers` there (left, for example, by running the function's code line by line)
is taken as the regression without the outliers: on the example below, after
`mod_noOutliers <- lm(dist ~ -1 + speed, data = cars)`, the row "Outlier-corrected" is that
object's coefficient (2.909132), without a warning, and on data without outliers as well.
Found while preparing the report (15 December 2026) and reported in the same issue. mr_fast
has no R session, so this case does not arise in it, in either mode.

**What mr_fast does by default.** When the outlier test was run, found outliers, and not every
variant is an outlier, the row "Outlier-corrected" is the regression without the outliers,
whether or not the distortion test was asked. It is the same call of `lm` on the same rows as
with `DISTORTIONtest = TRUE`, so the row has the same bits, and the warning is not given.
Nothing else changes: the global test, the outlier test and the random stream are the
original's. When every variant is an outlier there is no row to fit on: the row stays NA with
the original's warning, as it is in the original with the distortion test.

**Example.** Ten variants, exposure effect 1 and standard errors 0.01 (outcome) and 0.001
(exposure) for all, outcome effects 0.5, -0.4, 0.06, 0.055, 0.07, 0.06, 0.07, 0.05, 0.06, 0.065.
`OUTLIERtest = TRUE`, `DISTORTIONtest = FALSE`, `SignifThreshold = 0.05`, `NbDistribution = 400`,
`seed = 1`. The outlier test gives "<0.025" for the first two variants and 1 for the others.

| row "Outlier-corrected" | original | mr_fast by default |
|---|---|---|
| Causal Estimate | NA | 0.06125 |
| Sd | NA | 0.002455 |
| T-stat | NA | 24.95 |
| P-value | NA | 4.24e-08 |
| warning | No outlier were identified, ... | none |

The second column is what the original gives for this table with `DISTORTIONtest = TRUE`
(checked with MRPRESSO in R 4.3.3, bit for bit). 0.06125 is the mean of the eight others.

The message: `mr_fast: presso-corrected-estimate: 2 outliers were found and the distortion test
was not asked. The outlier-corrected estimate is the regression without them, where the original
gives NA.`

**How often it mattered.** Bundled answer key (71 calls): 2, the two calls with the outlier
test and without the distortion test on tables with outliers; in both the NA row became the
row of the call with the distortion test. Public campaigns: never, because every call asks for
both tests (as `run_mr_presso` always does). Asked without the distortion test, the same
tables give the corrected row in 72 of 72 pairs of traits and in 6 of 80 calls with gene
expression as exposure (all those with outliers), each time with the bits of the original
with the distortion test.

### clump-names

**Upstream:** not reported: needs input the original's own route does not produce: every
index variant of a call named so that it reads as a number (`007`, `12`, `1e3`, `T`) or
`NA`; OpenGWAS and the reference panels name variants by rs number. Index variants whose
names read as numbers are lost, and a variant
PLINK clumped away can be returned in their place, without a message. Unchanged on
ieugwasr's default branch (`R/ld_clump.R` line 194 at `ce5d0c0`).

**What the original does.** ieugwasr 1.2.1, `R/ld_clump.R`, function `ld_clump_local`:

```r
res <- read.table(paste(fn, ".clumped", sep=""), header=TRUE)
...
return(subset(dat, dat[["rsid"]] %in% res[["SNP"]]))
```

`read.table` guesses the type of every column of PLINK's result. When every index variant has
a name that reads as an integer, a number, a logical value or a complex number, the column
`SNP` is converted, and `%in%` then compares the names of the table with the converted values
written back as text: "007" with "7", "1e3" with "1000", "T" with "TRUE". A variant named "NA"
becomes a missing value in any case. The rows of these index variants are lost. Two other
things follow. A row whose name converts to the same value as an index variant is kept in its
place, even when PLINK had clumped it away. And a row without a name is written as "NA" for
PLINK and is returned as if it were the variant named "NA".

**What mr_fast does by default.** Names are text. A row is kept when its name, as written, is
the name of an index variant in PLINK's file. A row without a name is no variant. PLINK's own
run and file are untouched.

**Example.** The panel of the tests has variants named "007", "00", "0", "T", "TRUE", "1e3",
"12", "NA" and "rsA" (`crates/plink/tests/fixtures/odd_panel`). `ld_clump_local` with
`clump_kb = 10000`, `clump_p = 1`:

| table (names, in order of p-value) | r2 | PLINK's index variants | original returns | mr_fast by default |
|---|---|---|---|---|
| 007 | 0.99 | 007 | nothing | 007 |
| T, TRUE | 0.99 | T, TRUE | TRUE | T, TRUE |
| 1e3, 12 | 0.99 | 1e3, 12 | 12 | 1e3, 12 |
| NA, rsA | 0.99 | NA, rsA | rsA | NA, rsA |
| 00, 0 | 0.001 | 00 | 0 | 00 |
| (no name), rsA | 0.99 | NA, rsA | (no name), rsA | rsA |

The column of the original was checked with ieugwasr and PLINK 1.9 on these tables. In the
fifth line the original returns the variant that was clumped away and loses the index variant.

The message: `mr_fast: clump-names: the names of PLINK's 1 index variants were taken as text,
where read.table reads them as integers: 1 rows are kept that the original loses, 0 rows that it
keeps are not (1 kept)`. With `ld_clump` the message names the id.

**How often it mattered.** Bundled answer key (45 calls of `ld_clump_local`) and the 13 calls
of `ld_clump` in the tests: never. Public campaigns: 10 traits (839,756 rows, 4,104 kept) and
4,564 genes (709,545 rows, 6,706 kept): never. All their names are rs numbers with the letters
"rs", which `read.table` leaves as text. It matters for panels whose variants are named by a
bare number, and for an id whose index variants all have such names. In the 12 calls of the
tests on the panel with odd names it changed 11 and kept 27 rows that the original loses.

Index variants whose names all read as complex numbers ("1i", "2+3i") are refused in the exact
mode (not ported). By default they are kept as text like the others.

### clump-single-variant

**Upstream:** not reported: a choice of method.

**What the original does.** ieugwasr 1.2.1, `R/ld_clump.R`, function `ld_clump`, in the loop
over the ids:

```r
x <- subset(dat, dat[["id"]] == ids[i])
if(nrow(x) == 1)
{
	message("Only one SNP for ", ids[i])
	res[[i]] <- x
} else {
	warn_tied_pval(x[["pval"]], clump_p, ids[i])
	...
	res[[i]] <- ld_clump_local(x, clump_kb=clump_kb, clump_r2=clump_r2, clump_p=clump_p, bfile=bfile, plink_bin=plink_bin, ...)
```

An id with one row keeps that row without a run of PLINK. An id with several rows goes through
`ld_clump_local`, which returns only the rows of PLINK's index variants. So the same variant
is treated in two ways. In an id with several rows it is dropped when the panel does not have
it, when its p-value is above `clump_p`, or when its p-value is missing (written as "NA", a
line PLINK passes over). When PLINK finds no index variant at all, `ld_clump_local` returns no
row for the id, with the message "Removing all N variants: none had a p-value below clump_p
and were present in the LD reference panel", and `ld_clump` goes on to the next id. In an id
with one row the variant is kept in all three cases.

**What mr_fast does by default.** An id with one row is clumped as any other id: its row goes
through the same call and is kept only when PLINK makes it an index variant. All that holds
for an id with several rows then holds for it. A negative p-value, or a p-value above 1 for a
variant of the panel, stops PLINK, `ld_clump_local` and with it the whole call, as it does for
an id with several rows in the original. `warn_tied_pval` is asked too and has nothing to say
about one row.

**Example.** On the panel of the bundled key, `clump_kb = 250`, `clump_r2 = 0.1`,
`clump_p = 0.01`, five ids:

| id | rows (variant, p-value) | original keeps | mr_fast by default keeps |
|---|---|---|---|
| in_panel | rs10011, 1e-6 | rs10011 | rs10011 |
| not_in_panel | rs_nowhere, 1e-9 | rs_nowhere | nothing |
| above_clump_p | rs20001, 0.5 | rs20001 | nothing |
| missing_p | rs220001, NA | rs220001 | nothing |
| two_rows | rs220051, 1e-7; rs220201, 1e-8 | both | both |

The last column is what the original itself returns when each id with one row is given a
second row that PLINK cannot use (a variant of no panel): that is how the tests check it.

The message: `mr_fast: clump-single-variant: id not_in_panel: its one row (variant rs_nowhere)
is not kept: the variant is not in the panel. The original keeps a single row without asking
PLINK.`

**How often it mattered.** Bundled answer key: never (its 45 calls are of `ld_clump_local`,
which takes no ids). The 13 calls of `ld_clump` in the tests: 10 lose one or two rows, 12 rows
in all (an id whose one variant is not in the panel, and one above `clump_p`). Public
campaigns: the ten traits, never. The table of 4,564 genes: 292 genes have one row, and for 88
of them the variant is not in the panel. Exactly these 88 rows are no longer kept (6,618 rows
kept, against 6,706), and no other row changes. Without the change these 88 were the only kept
variants that the panel does not have.

### clump-tiny-p

**Upstream:** not reported: a choice of method, and what the input no longer holds.

**What the original does.** PLINK 1.9, `plink_ld.c`, `clump_reports`, takes the candidates for
index variant by increasing p-value, and equal p-values by their place in the panel:

```c
// determinism fix (6 Jun 2021): if p-values match, use marker_idx to sort
// instead of letting result vary by OS
if (qsort_ext((char*)sorted_pvals, index_ct, sizeof(double), double_cmp_deref_tiebreak, (char*)pval_map, sizeof(int32_t))) {
```

A table of a large study writes p-values such as 3.9E-1243. A double holds nothing below
4.9E-324, so every reader of numbers returns 0 for them, and the strongest signals of the
table are all tied: the first in the panel leads its clump, whatever its strength. `ieugwasr`
warns of such a tie in `ld_clump` (`warn_tied_pval`: "The lead variant among them will be
chosen arbitrarily, not by strength of association"), not in `ld_clump_local`.

This is not an error of a line of the originals. It is what a double cannot hold, and the
change was decided by the person who directs the work.

**What mr_fast does by default.** Among the candidates whose p-value, as a double, is below the
smallest normal number (2.2E-308: zero or a subnormal number):

1. a p-value whose text in the input is a positive decimal is taken by the value as written,
   the smaller first, compared exactly as decimals at any exponent (2.2E-328 before 2.3E-328);
2. a p-value written as 0, or without a text when the double is 0, comes before every
   positive one; among such rows the larger |beta / se| first, when the table has numeric
   columns `beta` and `se`, finite and with `se` above 0 for the row; rows without them after;
3. what is still tied goes by the original's rule, the place in the panel.

All of them come before every normal double, as they do in the original. Nothing else
changes: `clump_p` is compared with the double, PLINK's files show the double, r2 is the
same arithmetic. The warning of `ld_clump` about tied smallest p-values is not given when the
change left one row alone in first place; when a tie is left, it is given in the original's
words.

**Example.** Three variants in LD on the panel of the tests, in the order of the panel, with
`clump_r2 = 0.001`, so that one of them is kept:

| variant | p as written | as a double | original | mr_fast by default |
|---|---|---|---|---|
| first in the panel | 3E-400 | 0 | kept (first of the tie) | clumped |
| second | 1E-500 | 0 | clumped | kept (smallest as written) |
| third | 2.2E-328 | 0 | clumped | clumped |

With the three written as 0 and effects over standard errors of 10, 30 and 20, the second is
kept by default too. With neither texts nor effects the tie is the original's.

The message, given when the rows kept differ from the exact mode: `mr_fast: clump-tiny-p: 6
p-values below the smallest double were put in order (6 as written, 0 by effect over standard
error, 0 left as the original ties them); 1 index variants are others than the original's`.

**How often it mattered.** Bundled answer key and the tests' calls of `ld_clump` (58 calls,
some with p-values of 0): never, they have neither texts nor effects. The table of 4,564
genes: never, its smallest p-value is 2.1e-175. Of the ten public traits, four have p-values
below the smallest double in their source tables (36, 376, 58 and 151 rows; 30, 251, 6 and 150
of them read as 0). Given the p-values as the source writes them, the change replaces 4, 32,
1 and 20 of the 434, 599, 480 and 863 index variants of the original (the larger numbers
because a new lead variant changes the clumps around it at r2 0.001 within 10 Mb), and the
index variants are, line for line, those that PLINK 1.9 itself gives when these rows are
handed to it with replacement p-values in the written order. Without the texts but with
effects and standard errors: 4, 32, 1 and 20 again, also equal to PLINK's own run.
