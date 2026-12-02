# Interface

The originals are R functions that take and return data frames. `mr_fast` is one binary,
so the data frames become tab-separated files with a header. The rule kept from the
originals: **their column names, argument names and defaults**, so that a table written
from R with `data.table::fwrite(dat, sep = "\t", na = "NA")` is the input, and the output
read with `fread()` is the data frame the R function returns.

| Command | Reproduces | Input | Output (`--out PREFIX`) |
|---|---|---|---|
| `mr_fast harmonise --exposure E --outcome O --action 2 --out PREFIX` | `harmonise_data()` | the two tables in TwoSampleMR's format (`SNP`, `beta.exposure`, `effect_allele.exposure`, ...) | `PREFIX.harmonised.tsv` |
| `mr_fast mr --exact --seed S --dat D --out PREFIX` | `mr()`, and on request `mr_heterogeneity()`, `mr_pleiotropy_test()`, `mr_singlesnp()`, `mr_leaveoneout()`, `directionality_test()`, `steiger_filtering()` | a harmonised table with any number of exposure-outcome pairs | `PREFIX.mr.tsv`, and `PREFIX.heterogeneity.tsv`, `.pleiotropy.tsv`, `.singlesnp.tsv`, `.leaveoneout.tsv`, `.directionality.tsv`, `.steiger_filtering.tsv` |
| `mr_fast presso --exact --seed S --dat D --out PREFIX` | `mr_presso()` per pair, or `run_mr_presso()` | the same harmonised table | `PREFIX.presso.tsv` (main results, two rows per pair), `PREFIX.presso_global.tsv` (global test, distortion test and message, one row per pair), `PREFIX.presso_outliers.tsv` (outlier test, one row per variant) |
| `mr_fast mv --exposures E --outcome O --out PREFIX` | `mv_multiple()`, `mv_residual()`, `mv_ivw()`, `mv_basic()`, and `mv_harmonise_data()` | harmonised multivariable tables (one row per variant and exposure; one row per variant), or with `--harmonise` the tables `mv_harmonise_data()` takes | `PREFIX.mv.tsv` (the table `result`), `PREFIX.mv_marginal_outcome.tsv`, `PREFIX.mv_plots.tsv`; for `mv_harmonise_data` the list `mvdat` as `PREFIX.mvdat_exposures.tsv`, `.mvdat_outcome.tsv`, `.mvdat_expname.tsv`, `.mvdat_outname.tsv` |
| `mr_fast clump --bfile PANEL --in T --out PREFIX` | `ld_clump()` (one clumping per `id`; the panel is read once) or `ld_clump_local()`, that is PLINK 1.9 `--clump` | a table with `rsid`, `pval` and `id` | `PREFIX.clumped.tsv`, and with `--plink-files` PLINK's own `PREFIX.clumped` and the lines of its log |
| `mr_fast ld --bfile PANEL --variants V --out PREFIX` | `ld_matrix_local()`, that is PLINK 1.9 `--r square` | one variant name per line | `PREFIX.ld.tsv`, and with `--plink-files` PLINK's own `PREFIX.ld` |
| `mr_fast selftest` | | cases of the bundled answer key, compiled into the binary | `selftest: ok`, or what differs |

Every command also writes `PREFIX.log`: the command line, the calls made, the warnings and
errors, the files written. `mr_fast <command> --help` lists the options.

## Options

Options carry the names of the R arguments, with `-` for `_` where R has one:

| Command | Options (defaults are R's) |
|---|---|
| `harmonise` | `--action 2` (`2L` for an R integer; one per outcome as `2,3,1`) |
| `mr` | `--method-list` (default R's six methods; `all` for every method but `mr_raps` and `mr_ivw_radial`), `--nboot 1000`, `--phi 1`, `--penk 20`, `--alpha 0.05`, `--mr false` to leave `mr()` out; `--heterogeneity` (`--heterogeneity-method-list`), `--pleiotropy`, `--singlesnp` (`--single-method`, `--all-method`), `--leaveoneout` (`--leaveoneout-method`), `--directionality`, `--steiger-filtering`; `--threads N` (default: what the process may use) and `--plain` (one thread, none of the shortcuts that keep the result: the code that follows the originals line by line), neither of which changes a result, a message or a file |
| `presso` | `--OUTLIERtest false`, `--DISTORTIONtest false`, `--NbDistribution 1000`, `--SignifThreshold 0.05`, `--all-rows`, `--run-mr-presso`; `--threads N` (default: all the process may use; the pairs side by side, and the simulations of a pair on the threads that are left; the output does not depend on it), `--plain` (one thread, none of the shortcuts that keep the result: the reference they are tested against) |
| `mv` | `--function mv_multiple`, `--intercept false`, `--instrument-specific false`, `--pval-threshold 5e-08`, `--harmonise`, `--harmonise-strictness 2` |
| `clump` | `--function ld_clump`, `--clump-kb 10000`, `--clump-r2 0.001`, `--clump-p 0.99`, `--plink-files`; `--threads N` (default: all the process may use; nothing written depends on it), `--plain` (one thread and none of the shortcuts that keep the result: slower, the same files) |
| `ld` | `--with-alleles true`, `--plink-files`; `--threads N` and `--plain` as for `clump` |

Nothing is read from stdin, there is no configuration file, nothing is asked. An unknown
option, an option given twice or a word that is no option is an error. An on/off option is on
when given alone or with `true`, off with `false`. `mr`, `presso`, `clump` and `ld` take
`--threads N` and `--plain`; neither changes a result, a message or a file, in the exact
mode included.

## Tables

Reading. Tab-separated text with a header line, also as `fwrite` writes it with its text
fields in double quotes. A column gets the type `data.table::fread` gives it (logical for
`TRUE`/`FALSE`, integer for whole numbers, double, text; `NA` and an empty field are missing
values), because the R functions behave differently on an integer and a double, or on a
missing and an empty allele. The columns that are numbers by their meaning are always
doubles: `beta.*`, `se.*`, `eaf.*`, `pval.*`, `samplesize.*` of exposure and outcome, and
`pval` of the clumping table. A number is the double nearest to its text (R's own parsers
do not always return it, see ORIGINALS.md). Whole numbers beyond R's integers are doubles
(fread makes them `integer64`, which the R functions do not handle). Compressed tables are
not read yet.

Writing. Tab-separated, header line, `NA` for a missing value, `NaN`, `Inf`, `-Inf`, `TRUE`,
`FALSE`. Every double is the shortest decimal text that reads back to the same bits, in
scientific notation when its exponent is below -5 or above 15; the comparison with the
originals is made on the bits of what is read back. Integers are written as integers. Text
is in double quotes where `fwrite` would quote it (an empty text, the text `NA`, a tab). A
data frame without columns (R returns one when no pair has a kept variant) is an empty file;
a call that returns `NULL` writes no file.

Lists. What R returns as a list is laid out as tables so that every value of the list is in
a file:

* `mr_presso`: `Main MR results` is `PREFIX.presso.tsv` with the ids of the pair in front.
  `PREFIX.presso_global.tsv` has per pair `Global Test RSSobs`, `Global Test Pvalue`,
  `Distortion Test Outliers Indices` (the places of the outliers among the rows used,
  separated by commas, or the text `mr_presso` puts there), `Distortion Test Distortion
  Coefficient`, `Distortion Test Pvalue` and `message`; the distortion columns are `NA` when
  the list has no distortion test. `PREFIX.presso_outliers.tsv` has a row per variant when
  the list has an outlier test: `row` (the row number in the input, which is R's row name),
  `SNP`, `RSSobs`, `Pvalue`. P-values are as `mr_presso` returns them: text such as `<0.001`
  where R's value is text.
* `mv_residual`, `mv_basic`: the matrix `marginal_outcome` is `PREFIX.mv_marginal_outcome.tsv`,
  a column `SNP` and one column per exposure. `mv_ivw`, `mv_basic`: the plots are
  `PREFIX.mv_plots.tsv` with their number, their two axis labels and their data (`SNP`,
  `outcome`, `exposure`). Their empty theme and the labels "intercept" and "slope", which are
  the same in every call, are not written.
* `mv_harmonise_data`: see the table above; `PREFIX.mvdat_exposures.tsv` and
  `PREFIX.mvdat_outcome.tsv` are tables that `mr_fast mv` takes.
* `ld_matrix_local`: `PREFIX.ld.tsv`, the names in the first column and in the header.

## Messages and exit status

On stderr, `Warning: <message>` and `Error: <message>` are the warnings and the error of
the original, with its text, in its order. A line that starts with `mr_fast` is the tool's
own. Two texts of the originals hold what cannot be reproduced and have a placeholder
instead: `{tmp}` for the name of R's temporary file, `{log}` for the end of PLINK's log
(and `{in}` in PLINK's own log lines for the file ieugwasr gave it).

| Exit status | Meaning |
|---|---|
| 0 | done |
| 1 | done, but some pairs have a message (`presso`: the original stopped on them) |
| 2 | bad arguments, unreadable input, or something that is not ported (the message starts with `mr_fast:`) |
| 3 | the original would have stopped: its message is printed and nothing is written for that call |

In `mr`, each analysis is one R call. A call that stops writes no file; the calls after it
are still run, and the exit status is 3.

## Seeds

* `--exact --seed S` reproduces `set.seed(S); mr(dat)`: one stream over all pairs in the
  original's order. A pair's result then depends on the pairs before it, as in R. The
  analyses asked for with `mr` run after `mr()` in a fixed order (heterogeneity,
  pleiotropy, single SNP, leave one out, directionality, Steiger filtering), each
  continuing the stream where the call before it left it; `--mr false` leaves `mr()` out.
  `--seed` is required when a method draws random numbers.
* `presso --exact --seed S` is `mr_presso(..., seed = S)` for every pair: each pair starts
  from `set.seed(S)`, so a pair gives what it gives alone. `--run-mr-presso` is
  `set.seed(S); run_mr_presso(dat)` instead: one stream through the pairs.
* Default (the improved mode, not written yet; until then `mr` and `presso` ask for
  `--exact`): each pair gets its own stream from `--seed` and the pair's identifiers, so
  that a pair's result does not change when other pairs are added to or removed from the
  table, or when the table is split over jobs. Each pair is then what R gives for that pair
  alone with a seed that the output states.

## Decided (1 December 2026)

1. A thin R function will be offered next to the binary (same arguments as `mr()`, writes
   the table, runs the binary, reads the result), so that an existing R script changes one
   word. It comes after the binary; the validation scripts hold the same code.
2. The default seeding is one stream per pair, as described above; `--exact` reproduces
   R's single stream.
