#!/bin/sh
# The whole example. Run it in this directory, with mr_fast on the PATH (or MR_FAST=/path/to/mr_fast).
set -u
B=${MR_FAST:-mr_fast}
rm -rf out && mkdir out

# 1. instruments: clump the eQTL statistics of every gene (one clumping per id, the panel read once)
$B clump --bfile data/kg_eur_chr22 --in data/eqtl_chr22.tsv \
  --clump-kb 10000 --clump-r2 0.1 --clump-p 1 --out out/1_clump/eqtl

# 2. harmonise the instruments with the outcome
$B harmonise --exposure out/1_clump/eqtl.clumped.tsv --outcome data/outcome.tsv --out out/2_harmonise/platelet

# 3. MR on every gene, with three of the sensitivity analyses
$B mr --dat out/2_harmonise/platelet.harmonised.tsv \
  --heterogeneity --pleiotropy --directionality --out out/3_mr/platelet

# 4. MR-PRESSO (exit status 1: all pairs but one have fewer than four instruments)
$B presso --dat out/2_harmonise/platelet.harmonised.tsv \
  --OUTLIERtest --DISTORTIONtest --out out/4_presso/platelet
echo "presso: exit status $?"
