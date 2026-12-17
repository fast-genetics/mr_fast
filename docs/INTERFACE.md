# Interface

The originals are R functions that take and return data frames. `mr_fast` is one binary,
so the data frames become tab-separated files with a header. The rule kept from the
originals: **their column names, argument names and defaults**, so that a table written
from R with `data.table::fwrite(dat, sep = "\t", na = "NA")` is the input, and the output
read with `fread()` is the data frame the R function returns.

| Command | Reproduces | Input | Output (`--out PREFIX`) |
|---|---|---|---|
| `mr_fast harmonise --exposure E --outcome O --action 2 --out PREFIX` | `harmonise_data()` | the two tables in TwoSampleMR's format (`SNP`, `beta.exposure`, `effect_allele.exposure`, ...) | `PREFIX.harmonised.tsv` |
| `mr_fast mr --dat D --out PREFIX` | `mr()`, and on request `mr_heterogeneity()`, `mr_pleiotropy_test()`, `mr_singlesnp()`, `mr_leaveoneout()`, `directionality_test()`, `steiger_filtering()` | a harmonised table with any number of exposure-outcome pairs | `PREFIX.mr.tsv`, and `PREFIX.heterogeneity.tsv`, `.pleiotropy.tsv`, `.singlesnp.tsv`, `.leaveoneout.tsv`, `.directionality.tsv`, `.steiger_filtering.tsv` |
| `mr_fast presso --dat D --out PREFIX` | `mr_presso()` per pair, or `run_mr_presso()` | the same harmonised table | `PREFIX.presso.tsv` (main results, two rows per pair), `PREFIX.presso_global.tsv` (global test, distortion test and message, one row per pair), `PREFIX.presso_outliers.tsv` (outlier test, one row per variant) |
| `mr_fast mv --exposures E --outcome O --out PREFIX` | `mv_multiple()`, `mv_residual()`, `mv_ivw()`, `mv_basic()`, and `mv_harmonise_data()` | harmonised multivariable tables (one row per variant and exposure; one row per variant), or with `--harmonise` the tables `mv_harmonise_data()` takes | `PREFIX.mv.tsv` (the table `result`), `PREFIX.mv_marginal_outcome.tsv`, `PREFIX.mv_plots.tsv`; for `mv_harmonise_data` the list `mvdat` as `PREFIX.mvdat_exposures.tsv`, `.mvdat_outcome.tsv`, `.mvdat_expname.tsv`, `.mvdat_outname.tsv` |
| `mr_fast clump --bfile PANEL --in T --out PREFIX` | `ld_clump()` (one clumping per `id`; the panel is read once) or `ld_clump_local()`, that is PLINK 1.9 `--clump` | a table with `rsid`, `pval` and `id` | `PREFIX.clumped.tsv`, and with `--plink-files` PLINK's own `PREFIX.clumped` and selected log lines in `PREFIX.plink.log` |
| `mr_fast ld --bfile PANEL --variants V --out PREFIX` | `ld_matrix_local()`, that is PLINK 1.9 `--r square` | one variant name per line | `PREFIX.ld.tsv`, and with `--plink-files` PLINK's own `PREFIX.ld` and selected log lines in `PREFIX.plink.log` |
| `mr_fast changes` | | | the changes of the default mode: name, commands, one line each |
| `mr_fast selftest` | | cases of the bundled answer key, compiled into the binary | `selftest: ok`, or what differs |

With `--plink-files`, `ld` and `clump --function ld_clump_local` record selected PLINK
messages in `PREFIX.plink.log`, including variant and sample counts, warnings, errors and
operation summaries. They omit some informational lines such as `Note: No phenotypes present.`

Each analysis writes `PREFIX.log` with the command line, mode, changes, calls, warnings,
errors and files written. With `pair-isolation` enabled, `harmonise`, `mr`, `presso` and
`clump --function ld_clump` also write `PREFIX.messages.tsv` for the units processed
(see "Messages and exit status"). `mr_fast <command> --help` lists the options.

## The two modes

Every command has two modes.

* **`--exact`**: the originals as they are, bit for bit, errors included. No change is on.
* **The default mode**: the exact mode with the changes that `mr_fast changes` lists. Each
  change has a name and can be switched off alone: `--without NAME[,NAME...]`. A name that is
  no change is an error (exit status 2, with the list of names), and so is `--without` with
  `--exact`. A name of a change of another command is accepted and does nothing. The log
  names the mode, the changes of the command that are on and those that are off.

Two of the changes are no corrections but the way the work is laid out, and they are made
on the command line (`docs/notes/cli.md`). Both rest on one rule:

> In the default mode a **unit** is computed as the exact mode computes a table that holds
> the rows of that unit and nothing else.

A unit is a pair of `id.exposure` and `id.outcome` (`mr`, `presso`, `harmonise`) or a value
of `id` (`clump` with `ld_clump`). Two rules make a unit independent of every other row of
the file, so that it gives the same bytes when the table is split over several files:

* **The ids are text.** Rows belong to one unit when their id fields have the same text in
  the file (the field as written, without the quotes around it). Nothing is read from the
  text: `007` and `7` are two ids, `1` and `1.0` are two ids, and the fields `NA` and `"NA"`
  are one. For `harmonise`, an exposure and an outcome are a pair when a variant name of the
  one is, as text, a variant name of the other. The seed of a pair and
  `PREFIX.messages.tsv` use the same text. (The exact mode compares ids as R does after
  `fread()` infers types over the whole table. In a numeric column `007` and `7` become
  one id, as do `1` and `1.0`.)
* **The rows of a unit are read as a table of their own.** A column has the type
  `fread` gives it in a file that holds these rows alone. So a unit is exactly what
  `mr_fast <command> --exact` gives for such a file, and what R gives for it.

Two consequences of the second rule, both the same when the pair is run alone:

* An id is written into the result tables as R shows it for the rows of the unit. A pair
  whose id is `007` has its seed from `007` and is named `007` in `PREFIX.messages.tsv`; in
  the tables the id is `7`, as in R, because a column that holds only `007` is a column of
  whole numbers.
* A column that is empty in every row of a unit is a column of missing values for that
  unit, also when other units have text in it. Seen once on the public data: in the clumping
  table of 4,564 genes, the one row of a gene has an empty variant name; in the exact mode
  the row is returned with the name `""` (the column is text in the whole table), in the
  default mode with `NA` (one field of 6,706 rows). The two cannot both hold: keeping the
  empty text would make the unit differ from the exact mode on its own file.

A table without rows is one unit whose ids are `NA`.
`mv` and `ld` have no units (a call is one outcome with all its exposures, or one matrix),
and `clump --function ld_clump_local` is one clumping of the whole table.

* `pair-isolation` (all commands with units): a unit on which the original stops has no
  rows, a line in `PREFIX.messages.tsv` and the exit status 1; the other units are run. The
  warnings of each unit go to the same table.
* `seed-per-pair` (`mr`, `presso`): every pair has a random stream of its own, see "Seeds".

Order of the rows in the default mode: the units in the order of their first row in the
input, and the rows of a unit as the original returns them. This is the order of the exact
mode for `mr` and its analyses, `presso` and `clump`. It differs for `harmonise`:
`harmonise_data()` orders the pairs by outcome first (the outcomes sorted by their id, then
the pairs in the order in which the rows merged by SNP bring them), the default mode by
exposure in the order of the exposure table, then by outcome in the order of the outcome
table. The rows of each pair are the same.

What the other switches do. With `--without seed-per-pair`, `mr` runs the pairs one after
the other on one random stream, in their order within a call and from call to call, as R
does on the whole table (a pair that stops leaves the stream where it stopped), and `presso`
gives every pair the seed `--seed`. With `--without pair-isolation`, a pair that stops stops
its call as in R (exit status 3, no table for that call; `presso` keeps its column
`message`). With both off the calls are made on the whole table, as with `--exact`.

## Options

Options carry the names of the R arguments, with `-` for `_` where R has one:

| Command | Options (defaults are R's) |
|---|---|
| `harmonise` | `--action 2` (`2L` for an R integer; one per outcome as `2,3,1`: they go to the outcomes in the order `harmonise_data()` gives them, that of their first rows after the two tables are merged and sorted by `SNP`); `--threads N`, `--plain` (one thread) |
| `mr` | `--seed S` (default mode: 1 when not given; `--exact`: required when a method draws), `--method-list` (default R's six methods; `all` for every method but `mr_raps` and `mr_ivw_radial`), `--nboot 1000`, `--phi 1`, `--penk 20`, `--alpha 0.05`, `--mr false` to leave `mr()` out; `--heterogeneity` (`--heterogeneity-method-list`), `--pleiotropy`, `--singlesnp` (`--single-method`, `--all-method`), `--leaveoneout` (`--leaveoneout-method`), `--directionality`, `--steiger-filtering`; `--threads N` (default: what the process may use) and `--plain` (one thread, none of the shortcuts that keep the result: the code that follows the originals line by line), neither of which changes a result, a message or a file |
| `presso` | `--seed S` (default mode: 1 when not given; `--exact`: required), `--OUTLIERtest false`, `--DISTORTIONtest false`, `--NbDistribution 1000`, `--SignifThreshold 0.05`, `--all-rows`, `--run-mr-presso`; `--threads N` (default: all the process may use; the pairs side by side, and the simulations of a pair on the threads that are left; the output does not depend on it), `--plain` (one thread, none of the shortcuts that keep the result: the reference they are tested against) |
| `mv` | `--function mv_multiple`, `--intercept false`, `--instrument-specific false`, `--pval-threshold 5e-08`, `--harmonise`, `--harmonise-strictness 2` |
| `clump` | `--function ld_clump`, `--clump-kb 10000`, `--clump-r2 0.001`, `--clump-p 0.99`, `--plink-files`; `--beta-col beta`, `--se-col se` (the columns of effect and standard error that `clump-tiny-p` reads; they are written back under the names of the input); `--threads N` (default: all the process may use; nothing written depends on it), `--plain` (one thread and none of the shortcuts that keep the result: slower, the same files) |
| `ld` | `--with-alleles true`, `--plink-files`; `--threads N` and `--plain` as for `clump` |

Nothing is read from stdin, there is no configuration file, nothing is asked. An unknown
option, an option given twice or a word that is no option is an error. An on/off option is on
when given alone or with `true`, off with `false`. Every command takes `--exact` and
`--without LIST`. `harmonise`, `mr`, `presso`, `clump` and `ld` take
`--threads N` and `--plain`; neither changes a result, a message or a file, in either mode.
In the default mode the units run side by side on the threads.

## P-values that a double cannot hold (`clump`)

A p-value below 4.9e-324 reads as 0, so the strongest variants of a large study are tied
and PLINK takes the first of them in the panel. In the default mode (`clump-tiny-p`) such
p-values are put in the order in which they are written. For that the table must hold the
p-values as the source file has them (`3.9E-1243`, as text). A table that went through R
holds 0 there, and then only effect and standard error can help: rows written as 0 are
taken by the larger |beta / se|, from the columns `--beta-col` and `--se-col`.

The column `pval` of `PREFIX.clumped.tsv` is the double in both modes (0 for such a row),
and the columns of effect and standard error keep the names and the place they have in
the input, in both modes. Without `--beta-col` and `--se-col` the columns named `beta` and
`se` are read, when the table has them and they are numbers.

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

Tables of the default mode. The table of a call holds the rows of every unit, one unit
under the other. Its columns are those of the units in the order in which they first appear;
a unit whose table lacks a column has `NA` there. With `seed-per-pair`, the tables of `mr`
and `presso` end with a column `seed`: the seed of the pair of that row. A table is written
for every call asked for, also when no unit has a row (a file with a header, or an empty
file when no unit returned a table); a unit for which the original returns `NULL`
(`directionality_test` without sample sizes) has no rows. In `PREFIX.presso_outliers.tsv`
`row` is the number of the row in `--dat` in both modes.

Lists. What R returns as a list is laid out as tables so that every value of the list is in
a file:

* `mr_presso`: `Main MR results` is `PREFIX.presso.tsv` with the ids of the pair in front.
  `PREFIX.presso_global.tsv` has per pair `Global Test RSSobs`, `Global Test Pvalue`,
  `Distortion Test Outliers Indices` (the places of the outliers among the rows used,
  separated by commas, or the text `mr_presso` puts there), `Distortion Test Distortion
  Coefficient`, `Distortion Test Pvalue` and, with `--exact` or `--without pair-isolation`,
  `message` (in the default mode a pair that stopped has no row, and its message is in
  `PREFIX.messages.tsv`); the distortion columns are `NA` when the list has no distortion
  test. `PREFIX.presso_outliers.tsv` has a row per variant when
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

**With `--exact`.** On stderr, `Warning: <message>` and `Error: <message>` are the warnings
and the error of the original, with its text, in its order. A line that starts with
`mr_fast` is the tool's own.

**With `pair-isolation`** (the default for `harmonise`, `mr`, `presso` and `clump --function ld_clump`).
`PREFIX.messages.tsv` has one line per message, in the order of the units and, within a
unit, of the calls:

| Column | |
|---|---|
| `command` | `harmonise`, `mr`, `presso`, `clump` |
| `analysis` | the call: `harmonise_data`; `mr`, `heterogeneity`, `pleiotropy`, `singlesnp`, `leaveoneout`, `directionality`, `steiger_filtering` (the names of the files of `mr`); `mr_presso` or `run_mr_presso`; `ld_clump` |
| `id.exposure`, `id.outcome` | the pair (for `clump` one column, `id`) |
| `kind` | `error`: the original stopped on this unit in this call, with this message, and the unit has no rows in the table of the call. `warning`: a warning of the original. `changed`: a correction changed what the exact mode would have given for this unit; the text starts with the name of the change |
| `text` | the message; a line end inside it is written `\n` |

Within a call of a unit the lines are: `changed`, then the warnings in their order, then
the error. When no messages arise, the table holds only its header. A stop before any
unit is processed (such as a wrong number of actions in `harmonise`) can leave no table. Stderr
and the log do not repeat it: they have one line per distinct text of each call with the
number of units that have it, `mr_fast: <analysis>: <kind> in <n> of <N> pairs: <text>`
(`ids` for `clump`), and one line with the number of units that stopped. Where a call has more
than three texts of one kind that differ only in what they name (for the kind `changed`: of one
change), one line stands for them: `mr_fast: <analysis>: <kind>: <d> different texts in <n> lines
of PREFIX.messages.tsv (<N> pairs); the first: <text>`.

`mv`, `ld` and `clump --function ld_clump_local` say what the original says in both modes,
as with `--exact`.

**The corrections say what they did.** Where a correction altered what the exact mode gives,
the run says so in one line that starts with the name of the change:

* `harmonise`, `mr`, `presso`, `clump` (ld_clump): a line of the kind `changed` in
  `PREFIX.messages.tsv` for the unit and the call (text `<name>: <what was done>`), and on
  stderr and in the log the count, `mr_fast: <analysis>: changed in <n> of <N> pairs: <name>: ...`.
* `mv` and `clump --function ld_clump_local`: `mr_fast: <name>: <what was done>` on stderr
  and in the log, before the messages of the original.

The rule, which the tests hold the program to on every unit of the bundled and the public
keys: a unit differs from what `--exact` gives for its rows alone (with its seed) where a
line `changed` names a change for that unit and call, and nowhere else; and a line `changed`
without a difference does not occur. The one exception is `presso-sample-one`: its line
says that the result is the original's, and that only the random stream is left in another
state (which matters for `run_mr_presso` on one stream, that is with `--without
seed-per-pair`). A row number in a line of `presso` is the place of the row among the rows
of its pair. One change is no correction of a slip but a choice of method and acts on nearly every
pair: with `steiger-r-from-beta`, `directionality_test` takes the r of every variant from
its effect, standard error and sample size (as `steiger_filtering` does in the original),
so the table of `--directionality` has a line `changed` for nearly every pair, and
`--without steiger-r-from-beta` gives the original's figures from the p-values.
A second decision of method, `steiger-kept-variants`: `directionality_test` runs on the rows
of a pair with `mr_keep` TRUE, as `mr()` does. A pair without such a row has no row in the
table of `--directionality`, as it has none in the table of `mr()`, and a line `changed`
says so; this is no stop, and the exit status stays 0.
With `--without NAME` the change NAME is off and says nothing. How often each change
acts is counted in `docs/notes/counts.md`.

Two texts of the originals hold what cannot be reproduced and have a placeholder instead:
`{tmp}` for the name of R's temporary file, `{log}` for the end of PLINK's log (and `{in}`
in PLINK's own log lines for the file ieugwasr gave it).

| Exit status | Meaning |
|---|---|
| 0 | done |
| 1 | done, but the original stopped on some units (pairs, ids): they have no rows, and their messages are in `PREFIX.messages.tsv` (with `--exact`, `presso`: in the column `message`) |
| 2 | bad arguments, unreadable input, or something that is not ported (the message starts with `mr_fast:`) |
| 3 | the original stopped on a call as a whole: its message is printed and nothing is written for that call. With `--exact` this is any stop of the original; in the default mode only a call without units (`mv`, `ld`, `ld_clump_local`), and `harmonise` when `--action` has not one value per outcome |

In `mr --exact`, each analysis is one R call. A call that stops writes no file; the calls
after it are still run, and the exit status is 3. In the default mode a message that every
unit would give (a method name that `mr()` does not know) is given by every unit: the exit
status is 1 and the tables are empty.

## Seeds

* Default (`seed-per-pair`): each pair gets its own stream, from `--seed` (1 when it is not
  given; the log says which) and the pair's identifiers, so that a pair's result does not
  change when whole pairs are added, removed, reordered or split across jobs, or with the
  number of threads. Preserve the order of variants within a pair. Reordering them keeps
  the same seed but can assign random draws to different variants, changing the result
  just as in R. The output column `seed` gives the pair's seed s, computed as follows.

  1. The text `<seed>`, a tab, `<id.exposure>`, a tab, `<id.outcome>`, as bytes (UTF-8). The
     seed is written in decimal (`-7`, `42`). An id is the text of its field in the file,
     without the quotes around it. It is never a value read from the text, so that the seed
     of a pair does not change with the other rows of the file (which decide whether R reads
     a column as numbers or as text).
  2. h = FNV-1a of 64 bits over these bytes: h starts at 14695981039346656037; for each byte,
     h = (h xor byte) x 1099511628211 modulo 2^64.
  3. s = ((h div 2^32) xor (h mod 2^32)) mod 2^31: a whole number from 0 to 2147483647.

  R takes every such number in `set.seed()` and treats none of them specially (0 is a seed
  like any other), so none is left out. Examples: `--seed 1`, `e1`, `o1` gives 2053281282;
  `--seed 42`, `ieu-a-2`, `ieu-a-7` gives 1621193833; `--seed 42`, `e1`, `o1` gives 980874359.
  Two pairs can have the same seed (one chance in 2^31 for a given two); they then draw the
  same numbers, which changes nothing for either of them.

  In `mr`, every analysis of a pair starts from the seed of the pair: its part of
  `PREFIX.mr.tsv` is `set.seed(s); mr(dat_pair, ...)`, its part of
  `PREFIX.heterogeneity.tsv` is `set.seed(s); mr_heterogeneity(dat_pair, ...)`, and so on
  for the single-SNP, leave-one-out and Steiger analyses, where `dat_pair` are the rows of
  the pair. In `presso` the pair is `mr_presso(..., data = <kept rows of the pair>,
  seed = s)`, and with `--run-mr-presso` it is `set.seed(s); run_mr_presso(dat_pair)`.
  To repeat a pair: `mr_fast mr --exact --seed s` (or `presso --exact --seed s`) on a table
  of its rows, or the same in R.
* `--exact --seed S` reproduces `set.seed(S); mr(dat)`: one stream over all pairs in the
  original's order. A pair's result then depends on the pairs before it, as in R. The
  analyses asked for with `mr` run after `mr()` in a fixed order (heterogeneity,
  pleiotropy, single SNP, leave one out, directionality, Steiger filtering), each
  continuing the stream where the call before it left it; `--mr false` leaves `mr()` out.
  `--seed` is required when a method draws random numbers.
* `presso --exact --seed S` is `mr_presso(..., seed = S)` for every pair: each pair starts
  from `set.seed(S)`, so a pair gives what it gives alone. `--run-mr-presso` is
  `set.seed(S); run_mr_presso(dat)` instead: one stream through the pairs.

## Decided (1 December 2026)

1. A thin R function will be offered next to the binary (same arguments as `mr()`, writes
   the table, runs the binary, reads the result), so that an existing R script changes one
   word. It comes after the binary; the validation scripts hold the same code.
2. The default seeding is one stream per pair, as described above; `--exact` reproduces
   R's single stream.
