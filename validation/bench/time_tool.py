#!/usr/bin/env python3
"""Step 8, the tool: wall time, CPU time and peak memory of every call of mr_fast.

  time_tool.py BINARY DATA_DIR QTL_DIR WORK_DIR OUT.tsv SET [SET ...]

Each call is one process, timed from its start to its end (reading the tables and writing
the results included). A call that takes less than REPEAT_BELOW seconds (default 20) is run
three times and the run with the smallest wall time is kept. A row already in OUT.tsv is
not run again. Columns:
  set stage unit mode threads wall_s cpu_s maxrss_kb exit runs
Sets:
  trait      the trait campaign per pair: harmonise, mr (every method), sensitivity, presso
  gene       the gene expression campaign per table: harmonise, mr (every method on chromosomes
             19 to 22, the default ones elsewhere), sensitivity, presso (chromosomes 19 to 22)
  clump      ld_clump_local per trait on the full panel; ld_clump on the gene table and on
             1, 10, 100 and 1,000 of its genes
  sub        4 to 835 instruments of one pair: mr (every method), mr (default), presso
  scale      mr with the default methods on about 100, 1,000, 10,000 and all pairs in one table
Modes and threads: exact and default on one thread, default on four; the sets sub, scale and
clump also exact on four.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from measure import measure

BIN, D, Q, W, OUT = sys.argv[1:6]
SETS = sys.argv[6:]
REPEAT_BELOW = float(os.environ.get("REPEAT_BELOW", "20"))
done = set()
if os.path.exists(OUT):
    for l in open(OUT).read().split("\n")[1:]:
        if l: done.add(tuple(l.split("\t")[:5]))
else:
    open(OUT, "w").write("set\tstage\tunit\tmode\tthreads\twall_s\tcpu_s\tmaxrss_kb\texit\truns\n")

def call(set_, stage, unit, mode, threads, args):
    key = (set_, stage, unit, mode, str(threads))
    if key in done: return
    out = os.path.join(W, "tool", "%s_t%d" % (mode, threads), set_); os.makedirs(out, exist_ok=True)
    cmd = [BIN] + args + ["--out", os.path.join(out, "%s.%s" % (unit, stage)), "--threads", str(threads)] + (["--exact"] if mode == "exact" else [])
    r = measure(cmd)
    if r["wall"] < REPEAT_BELOW:
        r = min([r, measure(cmd), measure(cmd)], key=lambda x: x["wall"]); r["runs"] = 3
    with open(OUT, "a") as f:
        f.write("%s\t%s\t%s\t%s\t%d\t%.3f\t%.3f\t%d\t%d\t%d\n" % (key[:4] + (threads, r["wall"], r["cpu"], r["rss"], r["exit"], r["runs"])))

SENS = ["--mr", "false", "--heterogeneity", "--pleiotropy", "--singlesnp", "--leaveoneout", "--directionality", "--seed", "42"]
PRESSO = ["--seed", "42", "--OUTLIERtest", "--DISTORTIONtest"]
def units(dir_):
    return sorted(f[:-4] for f in os.listdir(dir_) if f.endswith(".tsv") and f.count(".") == 1)
def configs(four_exact=False):
    return [("exact", 1), ("default", 1), ("default", 4)] + ([("exact", 4)] if four_exact else [])

for s in SETS:
    if s == "trait":
        P = os.path.join(D, "work", "pairs")
        for mode, t in configs():
            for u in units(P):
                f = os.path.join(P, u)
                call(s, "harmonise", u, mode, t, ["harmonise", "--exposure", f + ".exposure.tsv", "--outcome", f + ".outcome.tsv", "--action", "2"])
                call(s, "mr_all", u, mode, t, ["mr", "--dat", f + ".tsv", "--method-list", "all", "--seed", "42"])
                call(s, "sensitivity", u, mode, t, ["mr", "--dat", f + ".tsv"] + SENS)
                call(s, "presso", u, mode, t, ["presso", "--dat", f + ".tsv"] + PRESSO)
    if s == "gene":
        P = os.path.join(Q, "work", "pairs")
        for mode, t in configs():
            for u in units(P):
                f = os.path.join(P, u); full = int(u.split("_")[0][3:]) >= 19
                call(s, "harmonise", u, mode, t, ["harmonise", "--exposure", f + ".exposure.tsv", "--outcome", f + ".outcome.tsv", "--action", "2"])
                call(s, "mr_all" if full else "mr_default", u, mode, t, ["mr", "--dat", f + ".tsv", "--seed", "42"] + (["--method-list", "all"] if full else []))
                call(s, "sensitivity", u, mode, t, ["mr", "--dat", f + ".tsv"] + SENS)
                if full: call(s, "presso", u, mode, t, ["presso", "--dat", f + ".tsv"] + PRESSO)
    if s == "clump":
        C = os.path.join(D, "work", "clumped")
        for mode, t in configs(True):
            for u in sorted(f[:-7] for f in os.listdir(C) if f.endswith(".in.tsv")):
                call(s, "ld_clump_local", u, mode, t, ["clump", "--bfile", os.path.join(D, "panel", "EUR"), "--in", os.path.join(C, u + ".in.tsv"),
                     "--function", "ld_clump_local", "--clump-kb", "10000", "--clump-r2", "0.001", "--clump-p", "1"])
            for u in ("g1", "g10", "g100", "g1000", "all"):
                call(s, "ld_clump", u, mode, t, ["clump", "--bfile", os.path.join(Q, "panel"), "--in", os.path.join(W, "clump", u + ".tsv"),
                     "--clump-kb", "10000", "--clump-r2", "0.1", "--clump-p", "1"])
    if s == "sub":
        for mode, t in configs(True):
            for u in sorted(units(os.path.join(W, "sub")), key=lambda x: int(x[1:])):
                f = os.path.join(W, "sub", u + ".tsv")
                call(s, "mr_all", u, mode, t, ["mr", "--dat", f, "--method-list", "all", "--seed", "42"])
                call(s, "mr_default", u, mode, t, ["mr", "--dat", f, "--seed", "42"])
                call(s, "presso", u, mode, t, ["presso", "--dat", f] + PRESSO)
    if s == "scale":
        for mode, t in configs(True):
            for u in ("p100", "p1000", "p10000", "pall"):
                call(s, "mr_default", u, mode, t, ["mr", "--dat", os.path.join(W, "scale", u + ".tsv"), "--seed", "42"])
