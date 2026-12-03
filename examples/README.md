# Example: gene expression on chromosome 22 and platelet count

The analysis the tool is for, small enough to ship: every gene of chromosome 22 with an eQTL
as an exposure, one trait as the outcome, from the summary statistics to the MR results. All
of it is public data.

| file in `data/` | what | source |
|---|---|---|
| `eqtl_chr22.tsv` | eQTL statistics of 128 genes, the variants below 5e-8 (17,399 rows) | GEUVADIS lymphoblastoid cell lines, 445 samples, through the eQTL Catalogue (dataset QTD000110) |
| `outcome.tsv` | platelet count, the 146 variants that are instruments | Loh et al. 2018, GWAS Catalog GCST90028999 |
| `kg_eur_chr22` (PLINK fileset) | 503 European samples, 7,987 variants | 1000 Genomes Project |

`eqtl_chr22.tsv` has the three columns clumping reads (`rsid`, `pval`, `id`) and beside them
the columns of TwoSampleMR's exposure format (`SNP`, `beta.exposure`, ...). Clumping returns
the rows it keeps with all their columns, so its result is the exposure table of the next
step. `outcome.tsv` is in TwoSampleMR's outcome format.

## Run it

With `mr_fast` on your PATH, in this directory:

```bash
./run.sh
```

or step by step:

```bash
# 1. instruments: one clumping per gene, the panel read once
mr_fast clump --bfile data/kg_eur_chr22 --in data/eqtl_chr22.tsv \
  --clump-kb 10000 --clump-r2 0.1 --clump-p 1 --out out/1_clump/eqtl

# 2. harmonise the instruments with the outcome
mr_fast harmonise --exposure out/1_clump/eqtl.clumped.tsv --outcome data/outcome.tsv \
  --out out/2_harmonise/platelet

# 3. MR on every gene, with three of the sensitivity analyses
mr_fast mr --dat out/2_harmonise/platelet.harmonised.tsv \
  --heterogeneity --pleiotropy --directionality --out out/3_mr/platelet

# 4. MR-PRESSO
mr_fast presso --dat out/2_harmonise/platelet.harmonised.tsv \
  --OUTLIERtest --DISTORTIONtest --out out/4_presso/platelet
```

It takes under a second. `expected/` holds what these commands wrote on the machine the tool
was validated on (without the logs, which hold the time of the run).

## What comes out

| step | result |
|---|---|
| 1 | 190 instruments for 121 genes in `eqtl.clumped.tsv`. Three genes lose their only variant, which is not in the panel (`clump-single-variant`; TwoSampleMR's `ld_clump` keeps such a row without asking PLINK) |
| 2 | 112 gene-trait pairs, 153 rows in `platelet.harmonised.tsv` |
| 3 | `platelet.mr.tsv`: 134 rows for 110 pairs, most of them a Wald ratio on one instrument. `platelet.heterogeneity.tsv`, `.pleiotropy.tsv`, `.directionality.tsv` |
| 4 | one pair has the four instruments MR-PRESSO needs; the other 111 stop with the original's message "Not enough intrumental variables", so the exit status is 1 |

The strongest results of step 3:

```
id.exposure      method                     nsnp  b        se       pval      seed
ENSG00000073169  Wald ratio                 1     0.1519   0.01024  8.19e-50  1523471857
ENSG00000100266  Inverse variance weighted  3     -0.0399  0.00281  8.71e-46  1010352001
ENSG00000184164  Wald ratio                 1     -0.0493  0.00451  9.26e-28  793704877
```

A small p-value here is no causal claim: with one to three instruments in one region a gene
whose eQTL is in LD with a variant acting on platelets by another route gives the same
picture. The example shows the computation, not a finding.

## What the run tells you

Each step writes `PREFIX.log` and `PREFIX.messages.tsv`. The messages table has one line per
pair (or gene, for clumping) and message, of three kinds:

* `warning`, `error`: what the original says for that pair. An error means the original
  stops on the pair; the pair has no rows, and the other pairs are not affected.
* `changed`: a correction of the default mode altered what the original would have given for
  that pair, with the name of the change. In step 3 nearly every pair has one for the Steiger
  test (`steiger-r-from-beta`, a choice of method: see the README of the repository).

On the screen the same is summed up in a few lines.

## The same numbers as TwoSampleMR

```bash
Rscript compare_with_TwoSampleMR.R      # needs R with TwoSampleMR 0.7.14
```

The column `seed` is the seed of each pair's own random stream. The script takes the gene
with three instruments, calls `set.seed()` with its seed and then `mr()` on its rows, and
prints the largest difference from `platelet.mr.tsv`: 0.

For the originals' results on the whole table as R computes it (one random stream through
all pairs, no corrections), add `--exact --seed 42` to steps 3 and 4 and `--exact` to steps
1 and 2. That is `set.seed(42); mr(dat)`.
