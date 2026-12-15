# The two changes of the command line

These two changes correct no error of the originals. They are the way the work is laid out
when a table holds very many pairs. Both rest on one rule: in the default mode a unit (a
pair of `id.exposure` and `id.outcome`, or an id of the clumping table) is computed as the
exact mode computes a table that holds the rows of that unit and nothing else. `--exact`
switches both off, `--without seed-per-pair` or `--without pair-isolation` one of them.

### seed-per-pair

**Upstream:** not reported: a choice of method. One random stream through all pairs is how
R's generator works, not a slip.

Commands: `mr`, `presso`.

What the original does. R has one random stream. `mr()` goes through the pairs one after
the other and draws from it (TwoSampleMR, `R/mr.R`, function `mr`):

```r
  combos <- unique(dat_dt[, .(id.exposure, id.outcome)])
  ...
  results <- lapply(seq_len(nrow(combos)), function(i) {
    ...
    res <- lapply(methods_to_run, function(meth) {
      get(meth)(x$beta.exposure, x$beta.outcome, x$se.exposure, x$se.outcome, parameters)
    })
```

The methods that draw (the medians, the modes, the Egger bootstrap) take their numbers
from wherever the pairs before them left the stream. So the standard error of a pair
depends on which pairs stand before it in the table, and on how many variants they have.
The same holds for `run_mr_presso()` (TwoSampleMR, `R/other_formats.R`), which calls
`MRPRESSO::mr_presso()` for one pair after the other without a seed. This is no error: it
is how R works. But it means that a pair cannot be repeated without the whole table, that
a table cannot be split over jobs, and that pairs cannot be computed side by side.

What mr_fast does by default. Each pair starts from a seed s of its own, made from
`--seed` (1 when it is not given) and the two ids. Every analysis of the pair is
`set.seed(s); f(dat_pair)`: what R gives for the rows of that pair alone. The tables end
with a column `seed` that holds s, so anyone can repeat one pair, in R or with
`mr_fast mr --exact --seed s` on the rows of the pair. The rule for s is in
`docs/INTERFACE.md` ("Seeds"): FNV-1a of 64 bits over the text
`<seed><tab><id.exposure><tab><id.outcome>`, the upper 32 bits xor the lower 32 bits, and of
that the lowest 31 bits. The ids are taken as the text the file has (`007` is not `7`), so the
seed of a pair cannot change when the table is split. In R, without any package:

```r
pair_seed <- function(seed, e, o) {
  h <- c(0x2325, 0x8422, 0x9ce4, 0xcbf2)   # 14695981039346656037 in 16-bit parts, lowest first
  p <- c(0x01b3, 0x0000, 0x0100, 0x0000)   # 1099511628211
  for (b in as.integer(charToRaw(paste(seed, e, o, sep = "\t")))) {
    h[1] <- bitwXor(h[1], b)
    r <- numeric(4)
    for (i in 1:4) for (j in 1:(5 - i)) r[i + j - 1] <- r[i + j - 1] + h[i] * p[j]
    for (k in 1:4) { if (k < 4) r[k + 1] <- r[k + 1] + r[k] %/% 65536; r[k] <- r[k] %% 65536 }
    h <- r
  }
  bitwAnd(bitwXor(h[2], h[4]), 0x7fff) * 65536 + bitwXor(h[1], h[3])
}
pair_seed(1, "e1", "o1")              # 2053281282
pair_seed(42, "ieu-a-2", "ieu-a-7")   # 1621193833
```

Example (synthetic: the table `tests/golden/mr_multi_pairs/dat.tsv`, six pairs,
`--nboot 100`). The pair (e1, o1) is the first of the table, the pair (e3, o1) the third.
Weighted median of the pair (e3, o1), estimate 0.278090 in every row, standard error:

| | standard error of (e3, o1) |
|---|---|
| `--exact --seed 1`, the whole table | 0.0298255 |
| `--exact --seed 1`, the table without the pair (e1, o1) | 0.0349201 |
| default mode, `--seed 1`, the whole table | 0.0307919 (column `seed`: 1139878275) |
| default mode, `--seed 1`, the table without the pair (e1, o1) | 0.0307919 |
| R: `set.seed(1139878275); mr(<rows of the pair>)` | 0.0307919 |

The estimate does not rest on draws and is the same everywhere; the standard error is a
bootstrap, and in the exact mode it moves when a pair before it is removed, as it does in R.

How often it mattered. This change is on purpose: with it, every number that rests on
random draws is another draw than on R's one stream, and no number that rests on none
changes. On the bundled key, with this change alone against the exact mode: of 277 calls of
`mr` and its analyses, 182 write the same bytes and 95 other numbers (those with a method
that draws). Of the 71 calls of MR-PRESSO, 14 write
the same bytes, and 57 other numbers or another outcome of a test (every p-value of
MR-PRESSO is a count over simulated data, so a p-value near the threshold can fall on the
other side, and an outlier be found or not). None of these is more right than the other:
they are two draws. What is checked instead is the rule itself: for every pair of the
bundled key and of the two public campaigns, the rows of the default mode equal the exact
mode run on that pair alone with the stated seed, bit for bit: 341 pairs in the 277 calls
of `mr` and its analyses and 92 pairs in 86 runs of MR-PRESSO on the bundled key; on the
public campaigns 40,311 pairs for `mr()` with 1,000 bootstrap replicates, the same 40,311
pairs for the five sensitivity analyses, and 5,612 pairs for MR-PRESSO with both tests. No
pair differs. For the pairs of one bundled table, `mr()` and `mr_presso()` were also run
in R itself on the rows of each pair with the stated seed: the same numbers.

### pair-isolation

**Upstream:** not reported: a stop, not a silent wrong result.

Commands: `harmonise` (per pair), `mr` and its analyses (per pair), `presso` (per pair),
`clump` with `ld_clump` (per id).

What the original does. The functions go through the pairs in a loop, and an error in one
pair is an error of the call: nothing is returned, for any pair. In `mr()` (`R/mr.R`, see
above) a method that stops inside `lapply` stops `mr()`. `harmonise_data()`
(`R/harmonise.R`):

```r
  for (i in seq_len(nrow(combs))) {
    x <- subset(res.tab, id.exposure == combs$id.exposure[i] & id.outcome == combs$id.outcome[i])
    ...
    x <- harmonise(x, 0.08, x$action[1])
```

and `ld_clump()` (ieugwasr, `R/ld_clump.R`):

```r
	ids <- unique(dat[["id"]])
	res <- list()
	for(i in seq_along(ids))
	{
		x <- subset(dat, dat[["id"]] == ids[i])
		...
				res[[i]] <- ld_clump_local(x, clump_kb=clump_kb, clump_r2=clump_r2, clump_p=clump_p, bfile=bfile, plink_bin=plink_bin, tmpdir=tmpdir, threads=threads, memory=memory)
```

With a hundred thousand pairs, one variant with a standard error of 0 in one of them loses
the run. This too is how R works, not an error; a user of R wraps the call for each pair in
`try()`.

What mr_fast does by default. Each unit is run as a table of its own. A unit on which the
original stops has no rows in the table of that call, and a line in `PREFIX.messages.tsv`
(`command`, `analysis`, `id.exposure`, `id.outcome` or `id`, `kind`, `text`) with the
original's message; the other units are run, and the exit status is 1. The warnings of the
original go to the same table, each with the unit it belongs to, and stderr has one line
per distinct text with the number of units, not one line per unit. The rows of a unit are
those the exact mode gives for a table of that unit alone.

Example (synthetic, in `crates/cli/tests/default.rs`,
`a_pair_that_stops_does_not_stop_the_others`). Three pairs a, b, c with the outcome o, five
variants each; in b one variant has `se.outcome` 0, on which `lm()` inside `mr_ivw` stops.
`mr_fast mr --method-list mr_ivw --heterogeneity`:

| | `--exact` | default mode |
|---|---|---|
| exit status | 3 | 1 |
| `PREFIX.mr.tsv` | not written | the rows of a and c |
| `PREFIX.heterogeneity.tsv` | not written | the rows of a and c |
| stderr | `Error: NA/NaN/Inf in 'x'` (twice) | `mr_fast: mr: error in 1 of 3 pairs: NA/NaN/Inf in 'x'` and the same for `heterogeneity` |
| `PREFIX.messages.tsv` | | `mr  mr  b  o  error  NA/NaN/Inf in 'x'` and the same for `heterogeneity` |

The rows of a and c are, byte for byte, those of `--exact` on the table without b.

How often it mattered. With this change alone against the exact mode, on the bundled key
(437 calls of the commands that have units): no number changes in any call. 394 calls
write the same bytes. In 5 calls of `harmonise` on a table of several pairs the rows are
the same in another order (see below). In 34 calls on which the original stops or returns
NULL for the whole table, the table is written without rows (and the message is in
`PREFIX.messages.tsv`) where the exact mode writes none; these tables have one pair, or
every pair gives the message. In 4 calls of `presso` the pair that stopped has no row where
the exact mode has a row with its message.

On the public campaigns the original stops in 12 of 1,550 calls of the sensitivity
analyses, always in `directionality_test()` on a pair with a p-value of 0 (the error that
the change `steiger-p-zero` corrects where the pair has no usable effect and standard
error; with `steiger-r-from-beta` the r of such a variant comes from them and nothing stops). Nine of these tables hold one pair. Three hold 99,
240 and 248 pairs: there the exact mode writes no table, and with `pair-isolation` 584
pairs have their row and 3 pairs a line in `PREFIX.messages.tsv`. No call of
`harmonise_data()` or `mr()` stops on these data. For clumping, the ten traits give the
same bytes as the exact mode; in the table of 4,564 genes (6,706 index variants) one field
differs: a gene with one row whose variant name is empty has `NA` there instead of an
empty text, because its row is read as a table of its own (next section).

What differs from the exact mode beside the pair that stops:

* The order of the pairs of `harmonise`. `harmonise_data()` merges the two tables by SNP,
  then by `id.outcome`, and takes the pairs as the merged rows bring them: by outcome
  first, the outcomes sorted by id. The default mode takes the exposures in the order of
  the exposure table and, within an exposure, the outcomes in the order of the outcome
  table. For `mr`, `presso` and `clump` the order is that of the originals (first row of
  each unit).
* Each unit is read as a table of its own, and the ids are compared as the text the file
  has (`docs/INTERFACE.md`, "The two modes"). A column that holds whole numbers in one pair
  and decimals in another is an integer column for the first pair alone, as it would be in
  a file of that pair. The columns that are numbers by their meaning are doubles in any
  case. A column that is empty in every row of a unit is missing for that unit: the one
  field that differs from the exact mode on the public clumping table (above). Ids that R
  would read as the same number from different texts (`1` and `1.0`) are two units.
* The warnings are counted per unit. Where the original warns once for the whole table,
  each unit that gives rise to the warning has it.
* A call that returns NULL for a pair (`directionality_test` without sample sizes) gives no
  rows for that pair; the table is still written.
* In `presso` the column `message` of `PREFIX.presso_global.tsv` is not written: a pair that
  stopped has no row.

## The corrections, seen from the command line

The other changes of `mr_fast changes` correct errors of the originals; each is described
in the notes of its part (`docs/notes/`). On the command line they share three things.

* Each has its switch: `--without NAME` gives the run without it, and `--exact` the run
  without any.
* A run says where a correction altered what the exact mode gives: a line of the kind
  `changed` in `PREFIX.messages.tsv` for the pair (or id) and the call, or, for the commands
  without units (`mv`, `clump --function ld_clump_local`), a line `mr_fast: <name>: ...` on
  stderr and in the log. The tests compare every unit of the bundled and the public keys
  with the exact mode on that unit alone: it differs where such a line names it, and
  nowhere else. `presso-sample-one` is the one change whose line reports no difference in
  the result (it leaves the random stream in another state). `steiger-r-from-beta` is a
  choice of method that holds for every variant with an effect and a standard error, so
  nearly every pair of `--directionality` has its line; the three other Steiger changes
  act only on variants whose effect, standard error or sample size cannot be used.
  `steiger-kept-variants` takes the rows of a pair that `mr()` uses; a pair none of whose
  rows is kept has no row in the table of `--directionality` and a line `changed`, and
  the exit status is not raised by it: nothing stopped.
* How often each acts, alone and together, on the bundled key and the two public
  campaigns, is counted by a program and written to `docs/notes/counts.md`.

`mr_fast selftest` runs one small synthetic case per correction
(`crates/cli/src/corrected.rs`): the default mode must give the right value, which is what
the exact mode gives on a second input where the error cannot arise, and the exact mode
must not.

One correction needs something from the command line. `clump-tiny-p` puts p-values that a
double cannot hold in the order in which they are written, so `mr_fast clump` hands the
library the text of every p-value field beside the number read from it. Where the table
holds 0 (it went through R), the order comes from effect over standard error, read from
the columns `--beta-col` and `--se-col` (default `beta` and `se`); the table that is
written has the columns of the input under their own names, in both modes.
