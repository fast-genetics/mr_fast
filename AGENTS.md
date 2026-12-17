# Using mr_fast (notes for AI agents and scripts)

`mr_fast` is one command-line binary. It runs a two-sample Mendelian randomisation analysis
and returns the numbers the R originals return: TwoSampleMR 0.7.14 (`harmonise_data`, `mr`
and its sensitivity analyses, the multivariable functions), MRPRESSO 1.0, and clumping as
`ieugwasr::ld_clump` runs it with PLINK 1.9. Use it for thousands of exposure-outcome pairs
(every gene against every trait) and for any MR-PRESSO; for a handful of pairs in an R
session, TwoSampleMR is fine.

**Version `v0.1.3`.** The release workflow runs the bundled tests on Linux x86-64.
On other platforms, build from source and run `selftest` to check a subset of the key.
The state of the port is in
[fast-genetics/skills, issue 8](https://github.com/fast-genetics/skills/issues/8).

## What of the original is here, and what is not

mr_fast is not all of TwoSampleMR, and not PLINK. It covers a two-sample analysis from
instruments to sensitivity tests, on tables that are already on disk.

| Here | As |
|---|---|
| `harmonise_data()` of TwoSampleMR 0.7.14 | `harmonise` |
| `mr()` with 17 methods, and `mr_heterogeneity()`, `mr_pleiotropy_test()`, `mr_singlesnp()`, `mr_leaveoneout()`, `directionality_test()`, `steiger_filtering()` | `mr` |
| `mv_multiple()`, `mv_residual()`, `mv_ivw()`, `mv_basic()`, `mv_harmonise_data()` | `mv` |
| `mr_presso()` of MRPRESSO 1.0, and `run_mr_presso()` | `presso` |
| `ieugwasr::ld_clump()` and `ld_clump_local()`: PLINK 1.9 `--clump` | `clump` |
| `ieugwasr::ld_matrix_local()`: PLINK 1.9 `--r square` | `ld` |

| Not here | Why |
|---|---|
| The functions that query OpenGWAS (`extract_instruments()`, `extract_outcome_data()`, `clump_data()`) | a web service, not computation |
| Plots and reports | presentation |
| `mr_raps`, `mr_ivw_radial` | they call other packages (mr.raps, RadialMR), each an original of its own |
| `mr_meta_fixed`, `mr_meta_random` | they stop in the original too on the pinned platform, for want of their packages |
| `mv_lasso_feature_selection()`, MR-MoE, the separate MVMR package | not ported so far |
| `nboot = 0`, a vector `phi` | not ported so far; the program stops with a message |
| Every other command of PLINK | mr_fast holds only what clumping and the LD matrix need |

To have a part added, look first whether it is listed here, then propose it in an issue of
[fast-genetics/skills](https://github.com/fast-genetics/skills/issues) that names this tool: a part
of TwoSampleMR, MRPRESSO, ieugwasr or PLINK is added to this tool, not made as a new one. The method is the
[`extend-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/extend-tool/SKILL.md).

## Get it

```bash
curl -L -o mr_fast https://github.com/fast-genetics/mr_fast/releases/latest/download/mr_fast-x86_64-linux
chmod +x mr_fast && ./mr_fast selftest     # Linux x86-64, glibc 2.17 or newer, nothing else needed
```

Other platforms (Linux arm64, macOS on M chips, Windows): no binary is released after
version 0.1.1; build from source with `cargo build --release` (a Rust toolchain is all it
needs) and run `target/release/mr_fast selftest`. Containers:
`ghcr.io/fast-genetics/mr_fast:X.Y.Z` (Docker; `apptainer pull docker://...` works too) and
`mr_fast-X.Y.Z-x86_64.sif` on the release page.

## Pick the command

| you have | command |
|---|---|
| summary statistics of the exposures (`rsid`, `pval`, `id`) and a PLINK panel, and need independent instruments | `mr_fast clump` |
| an exposure table and an outcome table in TwoSampleMR's format | `mr_fast harmonise` |
| a harmonised table (what `harmonise_data()` returns) with any number of pairs | `mr_fast mr`, `mr_fast presso` |
| several exposures for one outcome | `mr_fast mv` |
| a list of variants and a panel, and need the LD matrix of PLINK 1.9 `--r square` | `mr_fast ld` |
| an R script that calls `mr()` | `source("r/mr_fast.R")`, then `mr_fast(dat)` |

Every command prints its options with `--help`. Nothing is read from stdin, nothing is
interactive, there is no config file. An unknown option or an option given twice is an
error. On/off options are on when given alone or with `true`, off with `false`. Options
carry the names and defaults of the R arguments.

## The usual run

```bash
mr_fast clump     --bfile panel --in eqtl.tsv --clump-kb 10000 --clump-r2 0.1 --clump-p 1 --out run/eqtl
mr_fast harmonise --exposure run/eqtl.clumped.tsv --outcome outcome.tsv --action 2 --out run/h
mr_fast mr        --dat run/h.harmonised.tsv --heterogeneity --pleiotropy --directionality --out run/mr
mr_fast presso    --dat run/h.harmonised.tsv --OUTLIERtest --DISTORTIONtest --out run/presso
```

A runnable copy on public data is in `examples/` (`./run.sh`, under a second).

Inputs

* Tables: tab-separated text with a header line, **not compressed**. Column names are
  TwoSampleMR's: `SNP`, `beta.exposure`, `se.exposure`, `effect_allele.exposure`,
  `other_allele.exposure`, `eaf.exposure`, `pval.exposure`, `samplesize.exposure`,
  `exposure`, `id.exposure`, and the same with `.outcome`. From R:
  `data.table::fwrite(dat, sep = "\t", na = "NA")`. Missing values are `NA` or empty.
* One table holds any number of pairs. A pair is one value of `id.exposure` with one value
  of `id.outcome`. Default mode groups rows by the text of both ids, so `007` and `7`
  get separate analyses and seeds even though both can print as `7` in result tables.
  `--exact` infers types over the whole table like R's `fread()` and combines those ids
  in a numeric column. Use a text prefix to preserve leading zeros in both modes.
* `clump --in`: columns `rsid`, `pval`, `id` (one clumping per `id`); other columns are
  returned with the rows kept, so a table that also has the exposure columns can go straight
  to `harmonise --exposure`. `--function ld_clump_local` clumps the whole table once.
* Panel (`--bfile`): PLINK 1 binary fileset, variant names equal to the `rsid` values.

Outputs (`--out PREFIX`; the directory is created)

* `clump`: `PREFIX.clumped.tsv`. `harmonise`: `PREFIX.harmonised.tsv`.
* `mr`: `PREFIX.mr.tsv` (`id.exposure`, `id.outcome`, `outcome`, `exposure`, `method`,
  `nsnp`, `b`, `se`, `pval`, plus `seed` in default mode), and per analysis asked for
  `PREFIX.heterogeneity.tsv`,
  `.pleiotropy.tsv`, `.singlesnp.tsv`, `.leaveoneout.tsv`, `.directionality.tsv`,
  `.steiger_filtering.tsv`. Default methods are R's six; `--method-list all` runs 17.
* `presso`: `PREFIX.presso.tsv` (raw and outlier-corrected estimate per pair),
  `PREFIX.presso_global.tsv` (global and distortion test), `PREFIX.presso_outliers.tsv`.
* All six analyses write `PREFIX.log`. With `pair-isolation` on (the default), `mr`,
  `presso`, `harmonise` and `clump --function ld_clump` also write `PREFIX.messages.tsv`
  for the pairs or ids processed. Each message has kind `error`, `warning` or `changed`.
  A stop before pair processing can leave only the log. With `--exact`, check stderr
  and the log instead. For `presso --exact`, also check `message` in `PREFIX.presso_global.tsv`.
* Two commands with the same prefix overwrite each other's log and messages: give each
  its own prefix.

Exit status: 0 = done. 1 = done, but the original stopped on some pairs or ids. See
`PREFIX.messages.tsv` or, with `presso --exact`, `PREFIX.presso_global.tsv`.
2 = bad arguments, unreadable input, or something not ported.
3 = the original stopped on the call as a whole.

Check the exit status and, when present, the counts of `kind` in `PREFIX.messages.tsv`.
`presso` on a table of many small pairs ends with status 1 by design: MR-PRESSO needs at
least four instruments and says "Not enough intrumental variables" for the others.

## The two modes

* **Default**: the originals with 17 named changes (`mr_fast changes` lists them,
  `--without NAME[,NAME]` switches some off). Each pair is computed apart from the others,
  with a random stream of its own from `--seed` (default 1) and the pair's ids; the column
  `seed` states it, and `set.seed(seed); mr(<rows of the pair>)` in R gives the same rows.
  Moving whole pairs between jobs, reordering pairs or changing `--threads` preserves each
  pair's result. Keep the variants within each pair in their original order, since reordering
  them can change bootstrap estimates and MR-PRESSO p-values. Four changes are choices of method
  (`steiger-r-from-beta`, `steiger-kept-variants`, `clump-single-variant`, `clump-tiny-p`),
  see `docs/MR_FAST_NOTES.md`.
* **`--exact`**: the originals bit for bit, errors included. `mr --exact --seed 42` is
  `set.seed(42); mr(dat)`: one random stream through all pairs, so a pair's bootstrap
  results depend on the pairs before it, and one pair that stops takes the call with it
  (exit status 3). `--seed` is required when a method draws. Use it to reproduce an
  existing R analysis.

## Things that go wrong

* **The Steiger figures differ from TwoSampleMR's** in the default mode, for nearly every
  pair: r comes from beta, se and sample size instead of the p-value
  (`--without steiger-r-from-beta` gives the original's).
* **A compressed table.** Not read; decompress first.
* **Numbers through R.** `fwrite` writes at most 15 significant digits, so a table written
  with it is not always the doubles R held. `r/mr_fast.R` writes 17 digits.
* **P-values of 0** in a clumping table (below 4.9e-324 in the source). Give the p-values
  as the source file writes them (text such as `1e-400` is read), or have `beta` and `se`
  columns (`--beta-col`, `--se-col`); otherwise the tied variants are taken in panel order,
  as PLINK does.
* **Variants not in the panel** are dropped by clumping, as in PLINK. In the default mode
  this also holds for an id with a single row (`clump-single-variant`).
* **Memory.** One table of 40,000 pairs needs 0.3 GB (0.9 GB with `--exact`); clumping on
  a panel of 8.5 million variants 0.7 GB, more than PLINK.
* **Speed on single large pairs.** `mr --method-list all` on a pair of hundreds of
  instruments is only 5 to 8 times faster than R (10 s for 835 instruments).

## Do not

* Do not expect the functions that query OpenGWAS (`extract_instruments`,
  `extract_outcome_data`, `clump_data`), plots, `mr_raps`, `mr_ivw_radial`,
  `mv_lasso_feature_selection` or MR-MoE.
* Do not pass VCF, BGEN or PLINK 2 panels; convert with `plink2 --make-bed`.
* Do not compare a default-mode table with R's `mr()` on the whole table: compare pair by
  pair with the pair's seed, or use `--exact`.
* Do not give `--without` together with `--exact`.
* Do not read "faster" as "less memory", and do not claim it is faster than every other
  tool: see `docs/BENCHMARKS.md` for where it is not.

The exact definition of every table, message, exit status and seed is in
[docs/INTERFACE.md](docs/INTERFACE.md).

## Improving this repository

* Build and test: `cargo build --release`,
  `cargo test --release --workspace -- --include-ignored` (the bundled key, whole; about six
  minutes). Without `--include-ignored` it is the part CI runs on a pull request (about two
  minutes): every bundled case against the original's stored result, without the six tests
  marked `#[ignore]`, which run every call of `mr()` again on the plain path, pair by pair
  and with each change. Those run at every release (on Linux x86-64), and by you before
  a change to a result path is pushed. CI builds with `--profile ci` (no link-time
  optimisation; the results do not depend on it). The public campaigns are added through the
  environment variables the tests name (`MR_FAST_MR_KEYS` and the like, see
  `docs/VALIDATION.md`). **A change to a code path that affects results comes with both
  rerun.**
* **Raising the tag of a shared crate** (`fast_core`, `plink_fast`) is not a change to a code path that affects
  results: a released routine there never changes a bit, and that repository's CI holds it
  to that. It comes with the bundled key (`cargo test --release --workspace`), which CI runs on the
  pull request (the six tests marked `#[ignore]` run at the next release), and with nothing more; the public campaign is for changes to the code of this repository.
  The pull request is opened by the crate's release, and says whether a routine used here
  was rewritten: then see [CONTRIBUTING.md, "Raising a pin"](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md#raising-a-pin).
* A new bundled case: add it to `validation/golden/make_golden*.R`, run the script against
  the pinned originals (`container/original`), and commit the case under `tests/golden`.
* **Releasing.** A release is made by merging a pull request: raise `version` in
  `Cargo.toml` and write `docs/releases/vX.Y.Z.md` (what changed, and any result that
  changes) in it. A new version without its notes fails the pull request. When it is merged,
  `release.yml` builds and tests the Linux x86-64 binary, tags the merge commit `vX.Y.Z`,
  builds the Apptainer image from `container/mr_fast.def` and runs `selftest` in it,
  publishes the release with the notes, the binary, the image
  (`mr_fast-X.Y.Z-x86_64.sif`) and their checksums, and pushes the Docker image
  `ghcr.io/fast-genetics/mr_fast`. Nobody makes a tag by hand, and nobody builds an image by
  hand. No binary is released for the other platforms (fast-genetics/skills, issue 26).
  Started by hand on a branch, `release.yml` builds and tests the Linux x86-64 binary and
  the Apptainer image and publishes nothing. No workflow here runs on macOS, Windows or
  Linux arm64: the routines the results rest on are tested on all four platforms in
  fast_core and, for PLINK's routines, in plink_fast.
* The work follows the
  [`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md);
  rules for contributions: [CONTRIBUTING.md](CONTRIBUTING.md).

* `crates/`: one crate per part (`plink` clumping and the LD matrix, `tsmr` TwoSampleMR, `mv`
  its multivariable functions, `presso` MR-PRESSO, `fixes` the named changes of the default
  mode, `cli` the binary). What of R, of glibc and of PLINK's panel reading the results rest
  on is in the shared library [fast_core](https://github.com/fast-genetics/fast_core), pinned
  by tag in `Cargo.toml` (`fast_base`, `fast_libm`, `fast_rlib`, `fast_rstats`); PLINK's clumping, LD matrix and panel reader (`fast_plink_ld`, `fast_plink`) are in
  [plink_fast](https://github.com/fast-genetics/plink_fast), pinned by tag in the same way: `crates/plink` here holds ieugwasr's wrappers,
  the rule for p-values of 0 and this program's wording of what is not ported, and calls it.
  A routine that is missing there is added there, with its answer key, not here. No crate
  here calls the platform's maths library (`exp`, `ln`, `powf`, `log10`, `cos` and the like):
  use `fast_libm::Glibc`, so that every platform gives the same bits.
  `cargo test --workspace -- --include-ignored` runs the bundled answer key (`tests/golden`) through every part
  and through the binary. A result is right when its text, which holds every bit, equals
  the original's: never loosen a comparison.
* A shortcut that keeps the result (step 6) lives beside the code that follows the original,
  never in its place: `--plain` runs the original's path on one thread, and the tests
  require `--plain`, `--threads 1` and `--threads 4` to write the same bytes. A change that
  alters one bit is not a shortcut; it belongs to step 7.
* A change of the default mode (step 7) is one `Fix` of `crates/fixes`, behind
  `fixes.has(...)`, with `Fixes::none()` giving the exact mode bit for bit. It corrects a slip
  of the original whose right outcome follows from the original's own intent; anything that
  is a choice of method is decided by the maintainer first and marked as a decision in
  `docs/MR_FAST_NOTES.md`. It comes with a test that shows the error in the exact mode and
  the right value by an independent route, a line `mr_fast: <name>: ...` where it altered a
  result, a case in `selftest`, and the count in `docs/notes/counts.md` made again. Its long form
  in `docs/notes/` gets its **Upstream:** line (report the error to the original's
  maintainers or not, and why), by the rule of the `port-tool` skill, step 7; no agent files
  a report on its own.
* `docs/ORIGINALS.md`: the pinned originals and everything odd they do; `docs/VALIDATION.md`:
  the answer key and the public campaigns; `docs/MR_FAST_NOTES.md` and `docs/notes/`: what the
  default mode changes and why; `THIRD_PARTY.md`: the files followed.
* `validation/cost/`: the measurements of step 1 (what the originals cost); `validation/bench/`:
  the benchmark of `docs/BENCHMARKS.md`, with its scripts and every measured call.
* `examples/`: the runnable example with its expected output; `r/mr_fast.R`: the R wrappers.
* The originals are read and followed under their licences (TwoSampleMR and ieugwasr MIT,
  MRPRESSO and PLINK 1.9 GPL-3). Every file of theirs that is followed is listed in
  `THIRD_PARTY.md`, with their notices.

## What must never be written here

This repository is public, with its whole history: every
commit of every branch, commit messages, branch names, release files, container images, CI
logs, and the text of issues, pull requests and their comments. A session that has worked on
a cluster or with private data knows things that must not arrive here. Before every commit,
push, issue, pull request and comment, read what you are about to write and look for:

* **Restricted data and what is derived from it:** genotypes, per-variant statistics, LD
  matrices, per-locus or per-sample results. Aggregate counts and timings of a private run
  may be reported, marked as private, if its data access agreement allows it; if you do not
  know that it does, ask.
* **What identifies an unpublished analysis:** the names of its cohorts, datasets, traits or
  studies, its dates, its design, the names of its pipeline stages, its file layout. Write
  "a private production run", not what it was.
* **Where the work ran:** the names of clusters, partitions, queues, accounts and projects,
  host names, user names, home and scratch paths, job logs and job ids.
* **Credentials:** tokens, keys, passwords, and the contents of environment variables.
* **Links into private places:** private documents, internal chats, private repositories.

Test data and examples are synthetic or public and downloadable, never a piece of private
data cut small. Validation scripts that are committed run on public data only; a script
written for a private run stays out of the repository.

If you are not sure whether something may be said, do not write it: describe it in general
terms and ask the person who directs the work. If you find that something of this kind is
already in the repository, in an issue or in a pull request, say so to that person at once,
without repeating it in a new public text, and do not rewrite history on your own.

## Contributing, and where the work is tracked

The organisation's rules are written in one place and hold here:
[CONTRIBUTING.md of fast-genetics/skills](https://github.com/fast-genetics/skills/blob/main/CONTRIBUTING.md).
Read it before starting work: where issues are filed and how work is tracked, who merges a
pull request (the rule differs for members of the organisation and for contributors from
outside), and the bar a tool must meet. The method for making a tool is the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md).
