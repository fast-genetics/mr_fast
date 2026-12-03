#!/usr/bin/env python3
"""Inputs of the scaling runs, made from the public campaign tables (fixed seeds).

  make_inputs.py DATA_DIR QTL_DIR WORK_DIR

WORK_DIR/sub/n<N>.tsv        N kept instruments drawn from the pair of 835 (BIG below); n835 is the pair's table
WORK_DIR/clump/g<N>.tsv      the clumping rows of N genes drawn from the 4,564; part<i>.tsv the three parts
                             in which the original is run on all genes; all.tsv every row
WORK_DIR/scale/p<label>.tsv  the tables of the gene expression campaign, drawn in random order until
                             about 100, 1,000, 10,000 pairs are reached, and all of them, as one table;
                             p<label>.list names the tables
"""
import csv, os, random, sys
D, Q, W = sys.argv[1:4]
BIG = "GCST90029008_GCST90029021"
for s in ("sub", "clump", "scale"):
    os.makedirs(os.path.join(W, s), exist_ok=True)

# instruments of one pair
lines = open(os.path.join(D, "work", "pairs", BIG + ".tsv")).read().split("\n")
head, body = lines[0], [l for l in lines[1:] if l]
keep_col = head.split("\t").index('"mr_keep"')
kept = [i for i, l in enumerate(body) if l.split("\t")[keep_col] == "TRUE"]
for n in (4, 10, 30, 100, 300):
    pick = sorted(random.Random(n).sample(kept, n))
    open(os.path.join(W, "sub", "n%d.tsv" % n), "w").write("\n".join([head] + [body[i] for i in pick]) + "\n")
open(os.path.join(W, "sub", "n%d.tsv" % len(kept)), "w").write("\n".join([head] + body) + "\n")

# genes of the clumping table
lines = open(os.path.join(Q, "work", "clumped", "in.tsv")).read().split("\n")
head, body = lines[0], [l for l in lines[1:] if l]
genes = list(dict.fromkeys(l.split("\t")[2] for l in body))
def write(name, sel):
    sel = set(sel)
    open(os.path.join(W, "clump", name + ".tsv"), "w").write("\n".join([head] + [l for l in body if l.split("\t")[2] in sel]) + "\n")
for n in (1, 10, 100, 1000):
    write("g%d" % n, random.Random(n).sample(genes, n))
for i in range(3):
    write("part%d" % i, genes[i::3])
write("all", genes)

# tables of the gene expression campaign
P = os.path.join(Q, "work", "pairs")
chunks = sorted(f[:-4] for f in os.listdir(P) if f.endswith(".tsv") and f.count(".") == 1)
def pairs_of(c):
    r = list(csv.reader(open(os.path.join(P, c + ".tsv")), delimiter="\t"))
    ie, io = r[0].index("id.exposure"), r[0].index("id.outcome")
    return len(set((x[ie], x[io]) for x in r[1:]))
npairs = {c: pairs_of(c) for c in chunks}
order = chunks[:]; random.Random(1).shuffle(order)
for label, target in (("100", 100), ("1000", 1000), ("10000", 10000), ("all", 10 ** 9)):
    sel, tot = [], 0
    for c in order:
        if tot >= target: break
        if target == 100 and not 80 <= npairs[c] <= 120: continue
        sel.append(c); tot += npairs[c]
    head = None
    with open(os.path.join(W, "scale", "p%s.tsv" % label), "w") as out:
        for c in sel:
            ls = open(os.path.join(P, c + ".tsv")).read().split("\n")
            if head is None:
                head = ls[0]; out.write(head + "\n")
            assert ls[0] == head, c
            out.write("\n".join(l for l in ls[1:] if l) + "\n")
    open(os.path.join(W, "scale", "p%s.list" % label), "w").write("".join("%s\t%d\n" % (c, npairs[c]) for c in sel))
    print("scale", label, len(sel), "tables", tot, "pairs")
