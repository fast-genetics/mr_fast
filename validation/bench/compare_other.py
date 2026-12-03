#!/usr/bin/env python3
"""How far Genal's estimates are from TwoSampleMR's and MR-PRESSO's on the same pairs.

  compare_other.py WORK_DIR RESULTS_DIR

TwoSampleMR's and MR-PRESSO's numbers are taken from `mr_fast --exact` (WORK_DIR/tool/exact_t1),
which returns them bit for bit; Genal's from other_tools.py (WORK_DIR/genal). The 90 pairs
of the trait campaign. Per method: pairs compared, the median and the largest relative
difference of the estimate b and of its standard error. Writes other_tools_agreement.tsv."""
import csv, glob, math, os, sys
W, R = sys.argv[1:3]
NAME = {"Inverse-Variance Weighted": "Inverse variance weighted", "MR Egger": "MR Egger", "Weighted Median": "Weighted median",
        "Simple mode": "Simple mode", "Weighted mode": "Weighted mode", "MR Egger bootstrap": "MR Egger (bootstrap)",
        "Penalised Weighted Median": "Penalised weighted median", "Simple Median": "Simple median",
        "Inverse Variance Weighted (Random Effects)": "Inverse variance weighted (multiplicative random effects)",
        "Inverse Variance Weighted (Fixed Effects)": "Inverse variance weighted (fixed effects)",
        "Unweighted Regression": "Unweighted regression", "Sign concordance test": "Sign concordance test"}
def read(p):
    with open(p) as f: return list(csv.DictReader(f, delimiter="\t"))
def num(x):
    try: return float(x)
    except (ValueError, TypeError): return float("nan")
def rel(a, b):
    return abs(a - b) / abs(b) if b else (0.0 if a == b else float("inf"))
diff = {}
def note(key, col, a, b):
    if math.isnan(a) or math.isnan(b): return
    diff.setdefault((key, col), []).append(rel(a, b))
for g in sorted(glob.glob(os.path.join(W, "genal", "GCST*.mr_all.tsv"))):
    unit = os.path.basename(g).split(".")[0]
    t = os.path.join(W, "tool", "exact_t1", "trait", unit + ".mr_all.mr.tsv")
    if not os.path.exists(t): continue
    ref = {r["method"]: r for r in read(t)}
    for r in read(g):
        m = NAME.get(r["method"])
        if m in ref:
            note(r["method"], "b", num(r["b"]), num(ref[m]["b"])); note(r["method"], "se", num(r["se"]), num(ref[m]["se"]))
for g in sorted(glob.glob(os.path.join(W, "genal", "GCST*.presso.tsv"))):
    unit = os.path.basename(g).split(".")[0]
    t = os.path.join(W, "tool", "exact_t1", "trait", unit + ".presso")
    if not os.path.exists(t + ".presso.tsv"): continue
    ref = {r["MR Analysis"]: r for r in read(t + ".presso.tsv")}; glob_ = read(t + ".presso_global.tsv")[0]
    for r in read(g):
        k = "MR-PRESSO, " + r["method"].lower()
        if r["method"] in ref:
            note(k, "b", num(r["b"]), num(ref[r["method"]]["Causal Estimate"])); note(k, "se", num(r["se"]), num(ref[r["method"]]["Sd"]))
        if r["method"] == "Raw":
            note("MR-PRESSO, observed RSS of the global test", "b", num(r["rssobs"]), num(glob_["Global Test RSSobs"]))
            idx = glob_["Distortion Test Outliers Indices"]
            n_ref = len(idx.split(",")) if idx and idx[0].isdigit() else 0
            diff.setdefault(("MR-PRESSO, pairs with the same number of outliers", "same"), []).append(1.0 if int(float(r["outliers"])) == n_ref else 0.0)
rows = []
keys = list(dict.fromkeys(k for k, _ in diff))
med = lambda v: sorted(v)[len(v) // 2]
for k in keys:
    if (k, "same") in diff:
        v = diff[(k, "same")]; rows.append((k, len(v), "%d of %d" % (sum(v), len(v)), "", "", "")); continue
    b = diff.get((k, "b"), []); s = diff.get((k, "se"), [])
    rows.append((k, len(b), "%.2g" % med(b) if b else "", "%.2g" % max(b) if b else "", "%.2g" % med(s) if s else "", "%.2g" % max(s) if s else ""))
with open(os.path.join(R, "other_tools_agreement.tsv"), "w") as f:
    f.write("genal_method\tpairs\tb_median_rel_diff\tb_max_rel_diff\tse_median_rel_diff\tse_max_rel_diff\n")
    for r in rows: f.write("\t".join(str(x) for x in r) + "\n")
print(open(os.path.join(R, "other_tools_agreement.tsv")).read())
