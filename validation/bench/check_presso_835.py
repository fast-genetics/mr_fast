#!/usr/bin/env python3
"""The original's MR-PRESSO on the pair of 835 instruments, which the validation campaign
never ran, against `mr_fast presso --exact` on the same table: every number, on its bits.

  check_presso_835.py WORK_DIR

Reads WORK_DIR/orig/presso__GCST90029008_GCST90029021.result.txt (written by
time_original.R, numbers in C99 hexadecimal) and WORK_DIR/tool/exact_t1/sub/n835.presso.*"""
import csv, os, sys
W = sys.argv[1]
R = {}
NAMES = ["Causal Estimate", "MR Analysis", "Outliers Indices", "Distortion Coefficient"]
for l in open(os.path.join(W, "orig", "presso__GCST90029008_GCST90029021.result.txt")):
    l = l.rstrip("\n"); k, _, v = l.rpartition("$")
    name = next((n for n in NAMES if v.startswith(n + " ")), v.split(" ")[0])
    R[k.split("$", 1)[1] + "$" + name] = v[len(name) + 1:].split(" ")
def fx(x):
    try: return float.fromhex(x)
    except ValueError: return x
def same(a, b):
    try: return float(a) == fx(b)
    except ValueError: return a == b
def same_text(a, b):        # the p-values of the outlier test are text in R ("1", "<0.835")
    try: return float(a) == float(b)
    except ValueError: return a == b
T = os.path.join(W, "tool", "exact_t1", "sub", "n835.presso.")
rd = lambda n: list(csv.DictReader(open(T + n), delimiter="\t"))
main, g, o = rd("presso.tsv"), rd("presso_global.tsv")[0], rd("presso_outliers.tsv")
checks = {
    "main results (8 numbers)": all(same(main[i][c], R["Main MR results$" + c][i]) for c in ("Causal Estimate", "Sd", "T-stat", "P-value") for i in (0, 1)),
    "global test": same(g["Global Test RSSobs"], R["MR-PRESSO results$Global Test$RSSobs"][0]) and same(g["Global Test Pvalue"], R["MR-PRESSO results$Global Test$Pvalue"][0]),
    "outlier test (%d rows: row, RSSobs, p-value)" % len(o): len(o) == len(R["MR-PRESSO results$Outlier Test$RSSobs"]) and all(
        r["row"] == n and same(r["RSSobs"], x) and same_text(r["Pvalue"], p) for r, n, x, p in zip(o, R["MR-PRESSO results$Outlier Test$.rownames"],
        R["MR-PRESSO results$Outlier Test$RSSobs"], R["MR-PRESSO results$Outlier Test$Pvalue"])),
    "distortion test (outliers, coefficient, p-value)": g["Distortion Test Outliers Indices"].split(",") == R["MR-PRESSO results$Distortion Test$Outliers Indices"]
        and same(g["Distortion Test Distortion Coefficient"], R["MR-PRESSO results$Distortion Test$Distortion Coefficient"][0])
        and same(g["Distortion Test Pvalue"], R["MR-PRESSO results$Distortion Test$Pvalue"][0]),
}
for k, v in checks.items(): print("identical" if v else "DIFFERENT", k)
sys.exit(0 if all(checks.values()) else 1)
