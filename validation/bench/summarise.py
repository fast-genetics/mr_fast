#!/usr/bin/env python3
"""From the raw measurements in WORK_DIR to the tables of validation/bench/results.

  summarise.py DATA_DIR QTL_DIR WORK_DIR RESULTS_DIR

Copies the raw tables (timings and counts only) and derives:
  totals.tsv      one row per stage of each campaign
  presso_estimate.tsv  the original's MR-PRESSO: the pairs that were run, and the estimate for the
                  pairs that were not (the mean of the measured pairs of the same exposure)
  hard_cases.tsv  the cases named in docs/BENCHMARKS.md
  scaling.tsv     time and memory against the size of the problem
  summary.md      the same as text tables
All times are CPU seconds (user + system) unless the column says wall."""
import csv, glob, os, sys
import numpy as np
D, Q, W, R = sys.argv[1:5]
os.makedirs(R, exist_ok=True)

def read(path):
    if not os.path.exists(path): return []
    with open(path) as f:
        return [r for r in csv.DictReader(f, delimiter="\t") if None not in r.values()]
def write(name, rows, cols=None):
    if not rows: return
    cols = cols or list(rows[0])
    with open(os.path.join(R, name), "w") as f:
        f.write("\t".join(cols) + "\n")
        for r in rows: f.write("\t".join(str(r.get(c, "")) for c in cols) + "\n")
def fmt(x, d=1):
    if x is None: return ""
    if x == 0: return "0"
    if x >= 100: return "{:,.0f}".format(x)
    if x >= 10: return "%.1f" % x
    return "%.2f" % x if x >= 0.1 else "%.3f" % x

# ---- raw tables
orig = []
for f in sorted(glob.glob(os.path.join(W, "orig", "*__*.tsv"))): orig += read(f)
for r in orig: r["cpu_s"] = float(r["cpu_s"]); r["wall_s"] = float(r["wall_s"]); r["hwm_kb"] = int(r["hwm_kb"]); r["rows"] = int(r["rows"]); r["pairs"] = int(r["pairs"]); r["pairs3"] = int(r["pairs3"])
write("original_calls.tsv", orig)
proc = read(os.path.join(W, "orig", "proc.tsv")); write("original_processes.tsv", proc)
procrss = {r["label"]: int(r["maxrss_kb"]) for r in proc}
tool = read(os.path.join(W, "tool_calls.tsv")); write("tool_calls.tsv", tool)
for r in tool: r["cpu_s"] = float(r["cpu_s"]); r["wall_s"] = float(r["wall_s"]); r["maxrss_kb"] = int(r["maxrss_kb"])
startup = read(os.path.join(W, "startup.tsv")); write("startup.tsv", startup)
genal = read(os.path.join(W, "genal_calls.tsv")); write("other_tools_calls.tsv", genal)
check = []
for f in sorted(glob.glob(os.path.join(W, "check", "*_*_*.tsv"))):
    if os.path.basename(f).startswith(("alone", "three")):
        for r in read(f):
            if r.get("stage") not in (None, "loaded"): check.append(dict(run=os.path.basename(f).split("_")[0], unit=r["unit"], stage=r["stage"], cpu_s=r["cpu_s"]))
write("parallel_check.tsv", check)

def O(kind, stages, units=None):
    """unit -> (cpu, wall, peak kb) of the original, summed over the stages"""
    out = {}
    for r in orig:
        if r["kind"] == kind and r["stage"] in stages and (units is None or r["unit"] in units):
            c, w, m = out.get(r["unit"], (0, 0, 0)); out[r["unit"]] = (c + r["cpu_s"], w + r["wall_s"], max(m, r["hwm_kb"]))
    return out
def T(set_, stage, mode, threads, units=None):
    out = {}
    for r in tool:
        if (r["set"], r["stage"], r["mode"], r["threads"]) == (set_, stage, mode, str(threads)) and (units is None or r["unit"] in units):
            out[r["unit"]] = (r["cpu_s"], r["wall_s"], r["maxrss_kb"])
    return out
def tot(d):
    return (sum(v[0] for v in d.values()), sum(v[1] for v in d.values()), max([v[2] for v in d.values()] or [0])) if d else (None, None, 0)

def kept_rows(path):
    ls = open(path).read().split("\n"); c = ls[0].split("\t").index('"mr_keep"')
    return sum(1 for l in ls[1:] if l and l.split("\t")[c] == "TRUE")
P = os.path.join(D, "work", "pairs")
tpairs = sorted(f[:-4] for f in os.listdir(P) if f.endswith(".tsv") and f.count(".") == 1)
nkept = {p: kept_rows(os.path.join(P, p + ".tsv")) for p in tpairs}
afford = [p for p in tpairs if nkept[p] <= 500]
G = os.path.join(Q, "work", "pairs")
chunks = sorted(f[:-4] for f in os.listdir(G) if f.endswith(".tsv") and f.count(".") == 1)
full = [c for c in chunks if int(c.split("_")[0][3:]) >= 19]

# ---- the original's MR-PRESSO: fit on the pairs that were run
pm = O("presso", ["presso"])
ok = {r["unit"] for r in orig if r["kind"] == "presso" and r["stage"] == "presso" and r["status"] == "ok"}
fitp = sorted(p for p in pm if p in ok and p in afford)
fit_rows, coef, pred, spread = [], None, {}, 0.0
# The time of mr_presso follows the exposure (its instruments are the same for every outcome): a pair
# that was not run takes the mean of the pairs of its exposure that were run.
byexp = {}
for p in fitp: byexp.setdefault(p.split("_")[0], []).append(pm[p][0])
if byexp and all(p.split("_")[0] in byexp for p in afford):
    coef = True
    for p in afford + [p for p in pm if p not in afford]:
        v = byexp.get(p.split("_")[0]); pred[p] = sum(v) / len(v) if v else None
        if p in fitp: spread = max(spread, abs(pm[p][0] / pred[p] - 1))
        fit_rows.append(dict(pair=p, instruments=nkept[p], measured_cpu_s="%.1f" % pm[p][0] if p in pm else "",
                             estimate_cpu_s="%.1f" % pred[p] if pred[p] else "", pairs_of_the_exposure_measured=len(v) if v else 0))
    fit_rows.append(dict(pair="largest relative distance of a measured pair from the mean of its exposure", instruments="", measured_cpu_s="%.3f" % spread, estimate_cpu_s="", pairs_of_the_exposure_measured=""))
write("presso_estimate.tsv", fit_rows)

# ---- totals
rows = []
def stage(campaign, name, calls_note, o, o_expected, tset, tstage, units=None, o_note=None, o_cpu=None, o_mem=None):
    oc, ow, om = tot(o)
    r = dict(campaign=campaign, stage=name, calls=calls_note, original_calls_measured="%d of %d" % (len(o), o_expected),
             original_cpu_s=o_cpu if o_cpu is not None else oc, original_how=o_note or ("measured" if len(o) == o_expected else "measured on %d of %d calls, sum of those" % (len(o), o_expected)),
             original_wall_s=ow, original_peak_mb=(o_mem if o_mem is not None else om) / 1024)
    for mode, t in (("exact", 1), ("default", 1), ("default", 4)):
        c, w, m = tot(T(tset, tstage, mode, t, units)); k = "%s%d" % (mode, t)
        r[k + "_calls"] = len(T(tset, tstage, mode, t, units)); r[k + "_cpu_s"] = c; r[k + "_wall_s"] = w; r[k + "_peak_mb"] = m / 1024
    for k in ("exact1", "default1", "default4"):
        r["ratio_cpu_" + k] = r["original_cpu_s"] / r[k + "_cpu_s"] if r["original_cpu_s"] and r[k + "_cpu_s"] else None
    rows.append(r)

SENS = ["heterogeneity", "pleiotropy", "singlesnp", "leaveoneout", "steiger"]
ct = O("clump_trait", ["ld_clump_local"])
stage("traits", "clumping (ld_clump_local, full panel)", "10 traits", ct, 10, "clump", "ld_clump_local",
      o_mem=max([procrss.get("clump_trait:" + u, 0) for u in ct] or [0]))
stage("traits", "harmonise_data", "90 pairs", O("trait", ["harmonise"]), 90, "trait", "harmonise")
stage("traits", "mr(), 17 methods", "90 pairs", O("trait", ["mr_all"]), 90, "trait", "mr_all")
stage("traits", "sensitivity analyses and Steiger", "90 pairs, 5 calls each", O("trait", SENS), 90, "trait", "sensitivity")
om = {p: pm[p] for p in fitp}
if coef is not None:
    total = sum(pm[p][0] if p in om else pred[p] for p in afford)
    stage("traits", "MR-PRESSO, pairs of at most 500 instruments", "72 pairs", om, 72, "trait", "presso", units=set(afford),
          o_cpu=total, o_note="measured" if len(om) == 72 else "measured on %d of 72 pairs (%.0f s), the other %d from the mean of the measured pairs of the same exposure" % (len(om), sum(v[0] for v in om.values()), 72 - len(om)))
parts = O("clump_genes", ["ld_clump"], {"part0", "part1", "part2"})
stage("genes", "clumping (ld_clump, 4,564 genes)", "4,564 ids (original: in 3 calls; mr_fast: 1 call)", parts, 3, "clump", "ld_clump", units={"all"},
      o_mem=max([procrss.get("clump_genes:" + u, 0) for u in parts] or [0]))
stage("genes", "harmonise_data", "220 tables, 40,221 pairs", O("gene", ["harmonise"]), 220, "gene", "harmonise")
gm = O("gene", ["mr_all", "mr_default"])
r0 = len(rows)
stage("genes", "mr(), default methods (chromosomes 1 to 18)", "180 tables", {u: v for u, v in gm.items() if u not in full}, 180, "gene", "mr_default")
stage("genes", "mr(), 17 methods (chromosomes 19 to 22)", "40 tables", {u: v for u, v in gm.items() if u in full}, 40, "gene", "mr_all")
stage("genes", "sensitivity analyses and Steiger", "220 tables, 5 calls each", O("gene", SENS), 220, "gene", "sensitivity")
gp = O("gene", ["presso"]); npresso = sum(1 for r in orig if r["kind"] == "gene" and r["stage"] == "presso")
done_full = [u for u in full if u in gm]
stage("genes", "MR-PRESSO (chromosomes 19 to 22)", "80 pairs of 4 or more instruments (original: %d calls; mr_fast: the 40 tables)" % npresso,
      {u: gp.get(u, (0, 0, 0)) for u in done_full}, 40, "gene", "presso")
# the campaigns as a whole: the sum of their stages
def whole(name, part):
    r = dict(campaign=name, stage="all stages", calls="", original_calls_measured="")
    est = sum(x["original_cpu_s"] for x in part if "measured on" in x["original_how"]) - sum(sum(v[0] for v in om.values()) for x in part if "measured on" in x["original_how"])
    for k in part[0]:
        if k.endswith(("_cpu_s", "_wall_s", "_calls")): r[k] = sum(x[k] or 0 for x in part)
        if k.endswith("_peak_mb"): r[k] = max(x[k] for x in part)
    r["original_how"] = "sum of the stages" + (", of which %.0f s are estimated (MR-PRESSO)" % est if est > 0 else ", all measured")
    for k in ("exact1", "default1", "default4"): r["ratio_cpu_" + k] = r["original_cpu_s"] / r[k + "_cpu_s"] if r[k + "_cpu_s"] else None
    return r
if rows and all(r["original_cpu_s"] is not None and r["default1_cpu_s"] is not None for r in rows):
    tr = [r for r in rows if r["campaign"] == "traits"]; ge = [r for r in rows if r["campaign"] == "genes"]
    rows += [whole("traits", tr), whole("traits without MR-PRESSO", tr[:-1]), whole("genes", ge), whole("both campaigns", tr + ge)]

# ---- the hard cases
hard = []
def case(name, o, tset, tstage, unit, o_note="", units=None):
    if o: hard.append(dict(case=name, program="original", cpu_s="%.2f" % o[0], wall_s="%.2f" % o[1], peak_mb="%.0f" % (o[2] / 1024), note=o_note))
    else: hard.append(dict(case=name, program="original", cpu_s="", wall_s="", peak_mb="", note=o_note or "not run"))
    for mode, t in (("exact", 1), ("default", 1), ("exact", 4), ("default", 4)):
        d = T(tset, tstage, mode, t, units or {unit})
        if d: c, w, m = tot(d); hard.append(dict(case=name, program="mr_fast %s, %d thread%s" % (mode, t, "s" if t > 1 else ""), cpu_s="%.2f" % c, wall_s="%.2f" % w, peak_mb="%.0f" % (m / 1024), note=""))
BIG = "GCST90029008_GCST90029021"
case("MR-PRESSO, pair of 430 rows (423 kept), GCST90029026_GCST90029007", pm.get("GCST90029026_GCST90029007"), "trait", "presso", "GCST90029026_GCST90029007")
case("MR-PRESSO, pair of 835 instruments, " + BIG, pm.get(BIG), "sub", "presso", "n835", "run once; the validation campaign never ran it")
case("MR-PRESSO, the 18 pairs of 588 to 835 instruments", None, "trait", "presso", None, "one of the 18 run (the row above)", units={p for p in tpairs if nkept[p] > 500})
case("mr(), 17 methods, pair of 835 instruments, " + BIG, O("sub", ["mr_all"]).get("n835"), "sub", "mr_all", "n835")
x = O("clump_trait", ["ld_clump_local"]).get("GCST90029008")
case("clumping one trait of 304,956 rows, panel of 8.5 million variants", (x[0], x[1], procrss.get("clump_trait:GCST90029008", 0)) if x else None, "clump", "ld_clump_local", "GCST90029008", "peak memory: PLINK")
case("clumping the gene table: 4,564 ids, 709,545 rows", (tot(parts)[0], tot(parts)[1], max([procrss.get("clump_genes:part%d" % i, 0) for i in range(3)])) if len(parts) == 3 else None, "clump", "ld_clump", "all", "three calls, one PLINK run per id")
write("hard_cases.tsv", hard)

cols = list(rows[0]) if rows else []
write("totals.tsv", [{k: ("" if v is None else ("%.3f" % v if isinstance(v, float) else v)) for k, v in r.items()} for r in rows], cols)

# ---- scaling
sc = []
def add(series, size, program, v, note=""):
    if v and v[0] is not None: sc.append(dict(series=series, size=size, program=program, cpu_s="%.3f" % v[0], wall_s="%.3f" % v[1], peak_mb="%.0f" % (v[2] / 1024), note=note))
MODES = (("exact", 1), ("default", 1), ("exact", 4), ("default", 4))
subs = sorted({r["unit"] for r in orig if r["kind"] == "sub"} | {r["unit"] for r in tool if r["set"] == "sub"}, key=lambda u: int(u[1:]))
for st in ("mr_all", "mr_default", "presso"):
    for u in subs:
        o = O("sub", [st], {u}).get(u)
        if st == "presso" and u == "n835" and "GCST90029008_GCST90029021" in pm and "GCST90029008_GCST90029021" in ok: o = pm["GCST90029008_GCST90029021"]
        add("instruments:" + st, int(u[1:]), "original", o)
        for mode, t in MODES: add("instruments:" + st, int(u[1:]), "mr_fast %s, %d thread%s" % (mode, t, "s" if t > 1 else ""), T("sub", st, mode, t).get(u))
gd = O("gene", ["mr_default"]); gd.update(O("gene_default", ["mr_default"]))
for label in ("100", "1000", "10000", "all"):
    lst = [l.split("\t") for l in open(os.path.join(W, "scale", "p%s.list" % label)).read().split("\n") if l]
    npairs = sum(int(x[1]) for x in lst); have = [x[0] for x in lst if x[0] in gd]
    if len(have) == len(lst): add("pairs:mr_default", npairs, "original", tot({u: gd[u] for u in have}), "sum of %d calls, one per table" % len(lst))
    elif have: add("pairs:mr_default", npairs, "original", tot({u: gd[u] for u in have}), "INCOMPLETE: %d of %d tables" % (len(have), len(lst)))
    for mode, t in MODES: add("pairs:mr_default", npairs, "mr_fast %s, %d thread%s" % (mode, t, "s" if t > 1 else ""), T("scale", "mr_default", mode, t).get("p" + label), "one call on one table")
cg = O("clump_genes", ["ld_clump"])
for u, n in (("g1", 1), ("g10", 10), ("g100", 100), ("g1000", 1000), ("all", 4564)):
    if u == "all":
        if len(parts) == 3: c, w, m = tot(parts); add("ids:clump", n, "original", (c, w, max(procrss.get("clump_genes:part%d" % i, 0) for i in range(3))), "sum of 3 calls")
    elif u in cg: add("ids:clump", n, "original", (cg[u][0], cg[u][1], procrss.get("clump_genes:" + u, 0)))
    for mode, t in MODES: add("ids:clump", n, "mr_fast %s, %d thread%s" % (mode, t, "s" if t > 1 else ""), T("clump", "ld_clump", mode, t).get(u))
for g in genal:
    series = {"mr_all": "instruments:mr_all", "mr_default": "instruments:mr_default", "presso": "instruments:presso"}[g["set"]]
    v = (float(g["cpu_s"]), float(g["wall_s"]), int(g["maxrss_kb"]))
    if g["unit"].startswith("n") and g["unit"][1:].isdigit(): add(series, int(g["unit"][1:]), "Genal", v, "not a port: other methods and numbers")
    if g["unit"].startswith("p") and g["set"] == "mr_default": add("pairs:mr_default", int(g["pairs"]), "Genal", v, "not a port: other methods and numbers")
write("scaling.tsv", sc)

# ---- text
with open(os.path.join(R, "summary.md"), "w") as f:
    f.write("Totals (CPU seconds; wall and peak memory beside)\n\n| campaign | stage | calls | original CPU | how | mr_fast exact, 1 thread | mr_fast default, 1 thread | default, 4 threads: CPU / wall | ratio (original / default, 1 thread) | peak memory: original / mr_fast |\n|---|---|---|---|---|---|---|---|---|---|\n")
    for r in rows:
        f.write("| %s | %s | %s | %s | %s | %s (wall %s) | %s (wall %s) | %s / %s | %s | %s MB / %s MB |\n" % (r["campaign"], r["stage"], r["calls"], fmt(r["original_cpu_s"]), r["original_how"],
            fmt(r["exact1_cpu_s"]), fmt(r["exact1_wall_s"]), fmt(r["default1_cpu_s"]), fmt(r["default1_wall_s"]), fmt(r["default4_cpu_s"]), fmt(r["default4_wall_s"]),
            fmt(r["ratio_cpu_default1"]), fmt(r["original_peak_mb"]), fmt(r["default1_peak_mb"])))
    f.write("\nHard cases\n\n| case | program | CPU s | wall s | peak MB | note |\n|---|---|---|---|---|---|\n")
    for r in hard: f.write("| %s | %s | %s | %s | %s | %s |\n" % tuple(r[k] for k in ("case", "program", "cpu_s", "wall_s", "peak_mb", "note")))
    f.write("\nScaling\n\n| series | size | program | CPU s | wall s | peak MB | note |\n|---|---|---|---|---|---|---|\n")
    for r in sc: f.write("| %s | %s | %s | %s | %s | %s | %s |\n" % tuple(r[k] for k in ("series", "size", "program", "cpu_s", "wall_s", "peak_mb", "note")))
    if fit_rows: f.write("\nMR-PRESSO estimate: %s %s\n" % (fit_rows[-1]["pair"], fit_rows[-1]["measured_cpu_s"]))
print("original calls", len(orig), "tool calls", len(tool), "totals rows", len(rows), "scaling rows", len(sc))
