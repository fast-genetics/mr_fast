#!/bin/bash
# Public campaign, step 1: the data. Everything here is public and free to download.
#   01_download.sh DATA_DIR
# * Summary statistics: ten traits of Loh et al. 2018 (PMID 29892013, UK Biobank, European
#   ancestry) from the GWAS Catalog, harmonised files, CC0. Listed in studies.tsv.
# * Reference panel: 1000 Genomes phase 3, European samples, the PLINK fileset that the
#   ieugwasr documentation points to for local clumping.
set -u
D=$1; mkdir -p "$D/sumstats" "$D/panel"
here=$(cd "$(dirname "$0")" && pwd)
get() {   # url, file: resume and retry, the server drops long transfers
  for i in $(seq 1 40); do curl -sS -L -C - --retry 5 --retry-all-errors --retry-delay 5 -m 3000 -o "$2" "$1" && return 0; sleep 5; done; return 1
}
one() {   # accession
  acc=$1; n=${acc#GCST}; n=$((10#$n)); lo=$(( (n - 1) / 1000 * 1000 + 1 )); hi=$(( lo + 999 ))
  base=https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST${lo}-GCST${hi}/$acc/harmonised
  [ -s "$D/sumstats/$acc.done" ] && { echo "$acc already there"; return 0; }
  f=$(curl -sS --retry 10 --retry-all-errors --retry-delay 3 -m 60 "$base/" | grep -o "href=\"[^\"]*\.h\.tsv\.gz\"" | head -n 1 | cut -d'"' -f2)
  [ -n "$f" ] || { echo "no harmonised file found for $acc" >&2; return 1; }
  get "$base/$f" "$D/sumstats/$acc.h.tsv.gz" && gzip -t "$D/sumstats/$acc.h.tsv.gz" && echo "$f" > "$D/sumstats/$acc.done"
  echo "$acc $(ls -la "$D/sumstats/$acc.h.tsv.gz" | awk '{print $5}') bytes"
}
export -f one get; export D
tail -n +2 "$here/studies.tsv" | cut -f1 | xargs -P 4 -I{} bash -c 'one {}'
if [ ! -s "$D/panel/EUR.bed" ]; then
  get http://fileserve.mrcieu.ac.uk/ld/1kg.v3.tgz "$D/panel/1kg.v3.tgz" && tar xzf "$D/panel/1kg.v3.tgz" -C "$D/panel" EUR.bed EUR.bim EUR.fam && rm "$D/panel/1kg.v3.tgz"
fi
