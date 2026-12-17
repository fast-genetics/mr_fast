# Validation

`mr_fast` is checked against an answer key: what the pinned originals
([docs/ORIGINALS.md](ORIGINALS.md)) return on fixed inputs. The key is built before the
port is written (step 4 of the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md)).
The exact port is identical to the originals on all of it (the tests of each crate, and
the public campaigns through the environment variables their tests name).

## Tier 1: the bundled key (`tests/golden`)

Small synthetic inputs made by `validation/golden/make_golden.R` and
`make_golden_clump.R`, and the originals' stored results with every number in all its bits.
The format is described in [tests/golden/README.md](../tests/golden/README.md). To rebuild
it (about 40 minutes on four cores, almost all of it MR-PRESSO):

```bash
Rscript validation/golden/make_golden.R tests/golden
Rscript validation/golden/make_golden_clump.R tests/golden /usr/bin/plink1.9
Rscript validation/golden/make_golden_ld.R tests/golden /usr/bin/plink1.9
python3 validation/golden/check_inputs.py tests/golden
```

| Part | Cases | What is covered |
|---|---|---|
| `mr_*` | 45 | The 17 methods of `mr()` that are in scope, at 1, 2, 3, 4, 5, 7, 10, 25, 50, 200 and 1,000 instruments; the default method list; `nboot` from 1 to 1,000, `phi`, `penk`; each method alone; the methods in another order (they share one random stream); seeds 0, negative and 2^31 - 1; several pairs in one table, in three row orders. Unusual input: outliers, no effect, weak instruments, every ratio equal, values near 1e-140 and 1e120, effects of exactly 0, missing values, `mr_keep` false for some or all rows, a standard error of 0, a duplicated variant, tied rows |
| `sens_*` | 19 | `mr_heterogeneity`, `mr_pleiotropy_test`, `mr_singlesnp`, `mr_leaveoneout` (three methods), `directionality_test`, `steiger_filtering`, at 1 to 300 instruments and on the unusual inputs; correlations given or computed, a missing sample size, p-values of 0, 1 and 1e-300 |
| `harmonise_*` | 15 | `harmonise_data` with actions 1, 2 and 3 and one action per outcome: every arrangement of alleles and strand, palindromic variants with frequencies near and far from 0.5, missing frequencies, missing other alleles on either side, insertions and deletions, lower case and invalid alleles, partial and no overlap, duplicated rows, several pairs, missing effects; the errors for a missing column and an invalid action |
| `mv_*` | 11 | `mv_multiple`, `mv_residual`, `mv_ivw`, `mv_basic` with 1 to 5 exposures and 3 to 200 instruments, with and without intercept, instrument-specific or not, three p-value thresholds; collinear exposures, an exposure without effect, missing values, more exposures than instruments |
| `mvh_*` | 29 | `mv_harmonise_data` with strictness 1, 2 and 3, on 2, 3 and 6 exposures: alleles swapped and on the other strand against the outcome; palindromic variants with frequencies around 0.5 and missing; variants that the outcome table or one exposure lacks; missing values in the first exposure, the others and the outcome; duplicated rows in either table; a single variant; no overlap; exposure ids that are whole numbers, text in several cases, logical or missing, and names that differ from the ids; several outcomes in the outcome table; shuffled rows; exposures not harmonised with each other; `mr_keep` columns; an outcome table without p-values; an exposure table with a column `keepsnp`; the errors for a missing column in either table, one exposure, no variant in all exposures, an invalid strictness, and the exposure ids `SNP` and `dat`. For eight cases also `mv_multiple`, `mv_residual`, `mv_ivw` and `mv_basic` run on the result (48 calls) |
| `presso_*` | 15 | `mr_presso` at 4 to 80 instruments with 0 to 4 outliers: the global test alone, with the outlier test, with the distortion test; thresholds; `NbDistribution` at and around its limits; its own `seed` and the global stream; TwoSampleMR's wrapper `run_mr_presso` on one and several pairs; missing values, `mr_keep`, every instrument an outlier; the errors for too few instruments and too few simulations |
| `clump_*` | 17 | PLINK 1.9 `--clump` as `ld_clump_local` runs it, on a panel of 120 samples and 900 variants on three chromosomes with missing calls, two variants without variation and two identical ones: `r2` from 0.001 to 1, windows from 1 kb to 100 Mb, `p1` from 5e-8 to 1; a subset, another input order, tied p-values, variants not in the panel, duplicated identifiers, p-values of 0, 1, 1e-300 and the smallest positive number, missing p-values; nothing significant, nothing in the panel, an empty input; PLINK's errors for a p-value above 1, a negative one and `r2` of 1 |
| `ld_*` | 12 | PLINK 1.9 `--r square` as `ld_matrix_local` runs it, on the same panel: a stretch of one chromosome, variants of three chromosomes, shuffled and duplicated input, variants absent from the panel (all of them: an error), one and two variants, variants without variation (`nan`), many missing calls, an empty list; with and without alleles in the names |

Where the original stops with an error or warns, the key holds the message, and the port
has to give the same. What the originals do on these inputs that looks like an error of
theirs is collected in [docs/ORIGINALS.md](ORIGINALS.md) for the improved mode; in the
exact mode it is reproduced.

## Tier 2: the public campaign (`validation/public`)

Real data that anyone can download: ten traits of Loh et al. 2018 from the GWAS Catalog
(listed in `validation/public/studies.tsv`) and the 1000 Genomes European panel
(503 samples, 8,550,156 variants).

| stage | what the originals did | result |
|---|---|---|
| instruments | p < 5e-8, then `ld_clump_local` (10,000 kb, r2 0.001) | 67 to 863 instruments per trait |
| harmonise | `harmonise_data(action = 2)` on all 90 ordered pairs | 36,936 rows, 35,981 kept; 64 to 835 kept per pair |
| `mr()` | every method of the bundled tier, `set.seed(42)` before each pair | 90 pairs |
| sensitivity | heterogeneity, pleiotropy, single SNP, leave one out, Steiger direction | 90 pairs; Steiger stops with an error in 9 |
| MR-PRESSO | 1,000 simulations, seed 42, outlier and distortion tests | 72 pairs; the 18 pairs above 500 instruments are recorded as `NOT_RUN` |

The originals ran once, on the platform of `docs/ORIGINALS.md`, in about 2.5 hours on four
threads, nearly all of it MR-PRESSO. The cap of 500 instruments is a limit of the original's
cost, not of the port. The benchmark later ran the original on one of the 18 pairs above it
(835 instruments, 18.5 minutes): identical on every number to `mr_fast presso --exact`
([BENCHMARKS.md](BENCHMARKS.md), `validation/bench/check_presso_835.py`). The other 17 have
not been run in R.

The key is in `validation/public/key/` as three archives (8.5 MB): `expected.tar.xz` (the
results, in the format of `tests/golden`), `pairs.tar.xz` (the harmonised tables and the
exposure and outcome tables they came from, the inputs of the port) and `instruments.tar.xz`
(the input and the result of clumping). To rebuild it from the downloads:

```bash
bash validation/public/01_download.sh DATA_DIR
for s in instruments harmonise originals; do
  Rscript validation/public/02_run_originals.R DATA_DIR /usr/bin/plink1.9 $s 4
done
```

### Many small pairs: gene expression as exposures (`03_run_qtl.R`)

The case the tool is for. Exposures: the genes of the eQTL Catalogue's GEUVADIS table
(dataset QTD000110, lymphoblastoid cell lines, 445 samples, 4.7 GB, public) with a variant
below 5e-8. Outcomes: the same ten traits.

| stage | what the originals did | result |
|---|---|---|
| instruments | per gene `ieugwasr::ld_clump` (10,000 kb, r2 0.1), one run of PLINK per gene, on the panel restricted to the 334,614 variants in question | 4,564 genes, 4,393 with instruments: 3,146 with one, 773 with two, 474 with three or more |
| harmonise | one call of `harmonise_data(action = 2)` per chromosome and trait (220 calls) | 40,221 pairs, 54,781 rows, 53,009 kept |
| `mr()` | one call per chromosome and trait on all its pairs, `set.seed(42)` before it, so the pairs of a call share one random stream as they do in use; every method on chromosomes 19 to 22, the default methods elsewhere | 220 calls |
| sensitivity | as above | 220 calls; Steiger stops with an error in 3, and then returns nothing for any pair of the call |
| MR-PRESSO | per pair with at least four instruments, chromosomes 19 to 22, 1,000 simulations, seed 42 | 80 pairs |

The originals took 50 minutes on four threads. Every method and MR-PRESSO are limited to four
chromosomes because of the originals' cost (3.5 s per pair with three or more instruments).
The key is in `validation/public/key/` as `qtl_expected.tar.xz`, `qtl_pairs.tar.xz` and
`qtl_clumped.tar.xz` (11.6 MB). To rebuild it, after the first campaign's stage `instruments`:

```bash
curl -o QTL_DIR/QTD000110.all.tsv.gz http://ftp.ebi.ac.uk/pub/databases/spot/eQTL/sumstats/QTS000013/QTD000110/QTD000110.all.tsv.gz
for s in extract instruments harmonise originals; do
  Rscript validation/public/03_run_qtl.R DATA_DIR QTL_DIR /usr/bin/plink1.9 $s 4
done
```

Not covered by real data: the multivariable functions and the LD matrix (bundled cases only).

### A flaw in how the clumping inputs of the campaign were stored, corrected

`data.table::fwrite` (1.14.10) does not write numbers below the smallest normal double
correctly: 2.1e-309 is written as 1.2175369292536e-308. The clumping step ran the original on
the table in memory and stored its input afterwards with `fwrite`, so the inputs first stored
for the ten traits differed from what the original was given in 184 rows of four traits (the
p-values between 4.9e-324 and 2.2e-308). The scripts now write these p-values with 17
significant digits, and the step was run again on 3 December 2026: the original keeps the same
variants for all ten traits, the instruments are the same files, and `instruments.tar.xz` now
holds the inputs as the original was given them (184 rows changed in value, in four traits).
Every other step of the campaign runs the original on the files as read, so there the original
and the port always saw the same numbers.

## The shortcuts against the plain path (step 6)

`mr`, `presso`, `clump` and `ld` take `--threads N` and `--plain`. `--plain` runs the code
that follows the originals line by line, on one thread; without it the shortcuts that keep
the result are on. Three things are checked:

| What | Compared | Result |
|---|---|---|
| The bundled key through the binary | each call with `--plain`, by default, with `--threads 1` and `--threads 4`: every file, stderr, exit status | same bytes |
| The public campaigns through the binary | harmonise 310 files, `mr` 310, sensitivity 310 (1,550 calls), MR-PRESSO 152 calls, with the shortcuts on | identical to the originals |
| The public campaigns on the plain path | the same keys, in the tests of each part | identical to the originals |

For inputs the originals could not afford (MR-PRESSO on the 18 pairs of 588 to 835
instruments) there is no key: the shortcuts are compared with the plain path alone.

In the exact mode all calls share one random stream. The calls of `mr` still run on threads:
the draws of each call are counted first, each call starts from the generator advanced by
the counts, and its end state must equal the start laid out for the next call. If it does
not, the program says so on stderr and runs the plain path.

Wall seconds on one machine with 4 cores, release build, smallest of 3 runs (of 1 or 2 for
the first row), machine otherwise idle. "Before" is the binary before step 6.

| Call | Before | `--plain` | 1 thread | 2 threads | 4 threads |
|---|---|---|---|---|---|
| `mr`, all methods, one pair of 835 instruments | 33.3 | 34.1 | 9.6 | 5.8 | 4.0 |
| `mr`, all methods, 273 pairs of one chromosome | 19.3 | 18.1 | 2.3 | 1.07 | 0.60 |
| `mr`, default methods, the same 273 pairs | 10.1 | 9.9 | 1.02 | 0.49 | 0.37 |
| `presso`, outlier and distortion tests, 430 instruments | 4.9 | 5.3 | 0.34 | 0.32 | 0.19 |
| `presso`, the same, 835 instruments | 18.7 | 19.9 | 1.29 | 0.94 | 0.58 |
| `clump`, one trait of 3,232 rows, panel of 8.5 million variants | 1.93 | 1.78 | 0.70 | 0.52 | 0.40 |
| `clump`, 4,564 genes, 709,545 rows | 2.52 | 3.01 | 1.06 | 0.87 | 0.76 |
| `ld`, 2,000 variants of the same panel | 4.76 | 5.01 | 1.73 | 1.25 | 0.96 |

PLINK 1.9 itself takes 2.45 s for the clumping of the third-last row (files in memory in
both cases). These are the measurements of step 6, not the benchmark of step 8.

## The default mode against the exact mode (step 7)

The default mode is the exact mode plus the named changes of `docs/MR_FAST_NOTES.md`. It is
held to the exact mode pair by pair:

| What | Compared | Result |
|---|---|---|
| The two changes of layout alone (`seed-per-pair`, `pair-isolation`) | every pair of the bundled and public keys against the exact mode run on that pair's rows alone with the pair's seed: 40,311 pairs each of `harmonise`, `mr` and the sensitivity analyses, 5,612 of MR-PRESSO, 84 ids of clumping | identical, bit for bit |
| Every change on | the same pairs, with the rule: a difference only where a line `changed` names a change for that pair, and no such line without a difference | holds for every pair |
| A pair's result and the rest of the table | other thread counts, `--plain`, other row order, the table split in two, every pair alone, one pair removed | the same rows and messages |
| Each change | a small case where the exact mode shows the error and the default mode gives the value derived by another route (`mr_fast selftest`, 16 cases), and its switch | pass |
| Changes checked in R itself | the Steiger changes against TwoSampleMR with its source edited in those places, or run on the rows or r values the change selects; `presso-corrected-estimate` against MR-PRESSO with the distortion test on; `clump-tiny-p` against PLINK 1.9 with the rows in the corrected order | identical |

How many pairs each change alters, the largest difference of a number and every difference of
another kind are in [notes/counts.md](notes/counts.md), with the command that makes the table.
With every change on, no pair of the keys stops that did not stop before.

Looked at by hand: `steiger-kept-variants` turns the Steiger p-value of 40 pairs of the gene
expression campaign from NaN into a number. They are four genes with each of the ten traits;
with every row counted, the summed r squared at the exposure is between 1.005 and 1.106, above
what is possible, and without the rows that `mr()` does not use it is below 1.


## Held-out review

On 17 December 2026 camwolford directed an independent review of
[v0.1.2](https://github.com/fast-genetics/mr_fast/releases/tag/v0.1.2)
(`3f09de9`). Claude Fable 5.2 in Claude Code wrote the original port.
GPT-6 in Codex made the set, recorded the verdict and verified the patch.
Separate Codex agents made the fixes after the
[findings were posted](https://github.com/fast-genetics/skills/issues/111#issuecomment-7814624117).

**First run.** The Linux x86-64 release matched **184 of 198 exact calls**
including the selected PLINK log lines. Tables, native files, R diagnostics and
exit statuses matched on **196 of 198**. The same counts apply to the v0.1.3
candidate. No statistical result needed a code change.

| First difference | Explanation and check |
| --- | --- |
| `check_pairs`, `parallel` | R read the ids as text at the reviewer's request. The CLI inferred a numeric column and treated `007` and `7` as one id, giving 16 instead of 32 and 5 instead of 10 MR rows. A separate upstream run with `data.table::fread` agreed on every field of all eight tables and on the warnings. Default mode splits on raw text and uses separate seeds, even when both ids print as `7`. |
| `ld1`, `ld3`, `ld5`, `ld9`, `ld11`, `plain_ld`, `clump1`, `clump3`, `clump5`, `clump7`, `clump9`, `clump11` | PLINK printed `Note: No phenotypes present.` in its log. The port omits that line. All native LD and clumping files were byte-identical. Help now describes the selected log messages. |

In default mode **153 of 198** matched upstream at the independently computed
pair seeds before allowing documented changes. Of the 45 differences, 33 calls
announced a correction. They cover Steiger calculations and variant selection
(28), a corrected PRESSO estimate (1), and underflow or singleton clumping (4).
Disabling these corrections recovered the upstream behaviour apart from the
id and log effects above. Those effects also occur in default mode and overlap
three of the 33 calls. The remaining difference, `h2`, is the documented
order of outcome groups. The rows agree after reordering. Keep variant order
within each pair fixed. In `power2_ok` and `power2_reverse` the global PRESSO
p-value was 0.285 and 0.268 at the same pair seed, in both R and mr_fast.

The [frozen set and replay instructions](../validation/heldout/2026-12-17/README.md)
include 80 MR calls covering all 17 methods and sensitivity analyses, 58 PRESSO,
23 multivariable, 15 clumping, 12 LD and 10 harmonisation calls. Inputs include
public telomere and bladder cancer summary statistics, simulated data, chained
calls and deliberately damaged inputs. None of the 45 inputs had a byte match
in the bundled key, giving zero duplicate bundled calls. Nine upstream cases
repeated identically. The comparator detected a one-byte change at byte zero.
The [manifest](https://github.com/fast-genetics/skills/issues/111#issuecomment-7814535165)
was posted before analysis and has SHA-256
`45ee714e8169a2ce1b21402a706b2888f22ce4fec02625f27725fc079848a20b`.

[First differences](https://github.com/fast-genetics/skills/issues/111#issuecomment-7814604555)
include the preliminary mechanical counts of 115 exact and 86 default matches.
The reviewer mapped the PRESSO global fields and error row, MV matrix columns
and plot labels to their CLI representations on the original capture. Neither
the calls nor the answers changed. The release executable's SHA-256 was
`687ee887e2ac23e7610f18c2064721296c2e2d6d7374bee51a712c141f6dc51b`.
The v0.1.3 Linux CI-profile candidate's SHA-256 was
`e2fcc2bb7ddfd550f178d15bd826b58dcafb7a5556a06b8229b7fa7341390f76`.
All 396 captures matched the first run after normalising the output directory
and version banner, including statuses, stderr, correction notices and files.

**Validation fixes in v0.1.3.** An explicitly missing campaign passed all four
CLI public tests without comparing results. Requested campaigns now require
matching input and answer inventories, and the CLI reports the PRESSO files
marked `NOT_RUN` separately. A matching subset can still be a smaller campaign,
so check the counts reported against those above. To replay the public CLI
campaigns, unpack `pairs.tar.xz` and `expected.tar.xz` into one directory and
the two `qtl_` archives for pairs and answers into another. Set
`MR_FAST_CLI_KEYS` to their absolute paths separated by a colon and
`MR_FAST_CLI_KEYS_MR=1`, then run
`cargo test --profile ci --locked -p mr_fast_cli --test public -- --nocapture`.

The 835-instrument PRESSO benchmark checker accepted an altered value when the
reference p-value vector was truncated, and ignored extra main and global
rows. It now checks lengths before comparing values. The new regression tests
use bundled upstream cases and deliberately damaged results. This review did
not repeat the original 835-instrument R benchmark. The README now distinguishes
the bundled suite from the smaller self-test and states which platform runs
the release checks.
