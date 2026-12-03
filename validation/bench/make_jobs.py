#!/usr/bin/env python3
"""The list of calls of the originals, one per line, in the order in which they are run.

  make_jobs.py DATA_DIR QTL_DIR > jobs.txt

MR-PRESSO in R costs hours on the trait campaign, so it is run on a sample: the eight
exposures of at most 500 instruments, each with three outcomes drawn with a fixed seed
(two early in the list, the third at its end), and once on a pair of 835 instruments.
The tables of the gene expression campaign come in random order, so that an interrupted
run leaves a random sample of them."""
import os, random, sys
D, Q = sys.argv[1:3]
P = os.path.join(D, "work", "pairs")
pairs = sorted(f[:-4] for f in os.listdir(P) if f.endswith(".tsv") and f.count(".") == 1)
def kept(p):
    ls = open(os.path.join(P, p + ".tsv")).read().split("\n")
    c = ls[0].split("\t").index('"mr_keep"')
    return sum(1 for l in ls[1:] if l and l.split("\t")[c] == "TRUE")
n = {p: kept(p) for p in pairs}
jobs = ["sub n4 presso", "sub n10 presso", "sub n30 presso", "sub n100 presso", "sub n300 presso", "sub n835",
        "presso GCST90029008_GCST90029021 dump"]
jobs += ["trait " + p for p in sorted(pairs, key=lambda p: -n[p])]
small = [p for p in pairs if n[p] <= 500]
late = []
for e in sorted(set(p.split("_")[0] for p in small)):
    mine = [p for p in small if p.startswith(e)]
    pick = random.Random(e).sample(mine, 3)
    if e == "GCST90029026" and "GCST90029026_GCST90029007" not in pick:     # the pair of 430 rows named in docs/VALIDATION.md
        pick[0] = "GCST90029026_GCST90029007"
    jobs += ["presso " + p for p in pick[:2]]; late.append("presso " + pick[2])
G = os.path.join(Q, "work", "pairs")
chunks = sorted(f[:-4] for f in os.listdir(G) if f.endswith(".tsv") and f.count(".") == 1)
random.Random(1).shuffle(chunks)
jobs += ["gene " + c for c in chunks]
jobs += ["gene_default " + c for c in chunks if int(c.split("_")[0][3:]) >= 19]
jobs += ["clump_genes " + u for u in ("g1", "g10", "g100", "g1000", "part0", "part1", "part2")]
jobs += late
print("\n".join(jobs))
