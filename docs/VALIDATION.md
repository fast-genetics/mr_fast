# Validation

`mr_fast` is checked against an answer key: what the pinned originals
([docs/ORIGINALS.md](ORIGINALS.md)) return on fixed inputs. The key is built before the
port is written (step 4 of the
[`port-tool` skill](https://github.com/fast-genetics/skills/blob/main/plugins/fast-genetics/skills/port-tool/SKILL.md)).
There is no port yet, so this document describes the key, not a result.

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
cost, not of the port.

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

Not yet covered by real data: the multivariable functions, and very many small pairs
(molecular QTL exposures with one to a few instruments), which is the case the tool is for.
