# Interface

The originals are R functions that take and return data frames. `mr_fast` is one binary,
so the data frames become tab-separated files with a header. The rule kept from the
originals: **their column names, argument names and defaults**, so that a table written
from R with `data.table::fwrite(dat, sep = "\t")` is the input, and the output read with
`fread()` is the data frame the R function returns.

| Command | Reproduces | Input | Output |
|---|---|---|---|
| `mr_fast harmonise --exposure E --outcome O --action 2 --out PREFIX` | `harmonise_data()` | the two tables in TwoSampleMR's format (`SNP`, `beta.exposure`, `effect_allele.exposure`, ...) | `PREFIX.harmonised.tsv` |
| `mr_fast mr --dat D --out PREFIX` | `mr()`, and on request `mr_heterogeneity()`, `mr_pleiotropy_test()`, `mr_singlesnp()`, `mr_leaveoneout()`, `directionality_test()` | a harmonised table with any number of exposure-outcome pairs | `PREFIX.mr.tsv` and one file per analysis asked for |
| `mr_fast presso --dat D --out PREFIX` | `mr_presso()` per pair | the same harmonised table | `PREFIX.presso.tsv` (main results, global test), `PREFIX.presso_outliers.tsv` |
| `mr_fast mv --exposures ... --outcome ... --out PREFIX` | `mv_multiple()`, `mv_residual()`, `mv_ivw()` | harmonised multivariable tables | `PREFIX.mv.tsv` |
| `mr_fast clump --bfile PANEL --in T --out PREFIX` | `ld_clump_local()`, that is PLINK 1.9 `--clump` | a table with `rsid`, `pval` and `id` (one clumping per id); the panel is read once | `PREFIX.clumped.tsv`, and PLINK's own `.clumped` files on request |

Options carry the names of the R arguments: `--method-list`, `--nboot 1000`, `--phi 1`,
`--penk 20`, `--alpha 0.05`, `--action 2`, `--NbDistribution 1000`, `--SignifThreshold 0.05`,
`--clump-kb`, `--clump-r2`, `--clump-p`. Plus `--threads` and `--seed`.

Numbers are written so that reading them back gives the same bits (the shortest decimal
that round-trips), and the comparison with the originals is made on the bits.

## Seeds

* `--exact --seed S` reproduces `set.seed(S); mr(dat)`: one stream over all pairs in the
  original's order. A pair's result then depends on the pairs before it, as in R.
* Default (the improved mode): each pair gets its own stream from `--seed` and
  the pair's identifiers, so that a pair's result does not change when other pairs are
  added to or removed from the table, or when the table is split over jobs. Each pair is
  then what R gives for that pair alone with a seed that the output states.

## Decided (1 December 2026)

1. A thin R function will be offered next to the binary (same arguments as `mr()`, writes
   the table, runs the binary, reads the result), so that an existing R script changes one
   word. It comes after the binary; the validation scripts hold the same code.
2. The default seeding is one stream per pair, as described above; `--exact` reproduces
   R's single stream.
