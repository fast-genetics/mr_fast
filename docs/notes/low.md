# The changes of the default mode in MR-PRESSO and in clumping

Three changes. Each has a name, can be switched off alone, and is off in the exact mode. When a
change made a call differ from the original, a message `mr_fast: <name>: ...` says so.

### presso-sample-one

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
