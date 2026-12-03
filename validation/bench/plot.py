#!/usr/bin/env python3
"""The charts of docs/BENCHMARKS.md, from the tables of validation/bench/results.

  plot.py RESULTS_DIR IMG_DIR

Writes <name>-light.svg and <name>-dark.svg for: totals, scaling-instruments, scaling-pairs,
scaling-memory. All times are CPU seconds (user + system). The images have no background of
their own; text and grid take the colours of the theme."""
import csv, os, sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
R, IMG = sys.argv[1:3]
os.makedirs(IMG, exist_ok=True)
def read(name):
    with open(os.path.join(R, name)) as f: return list(csv.DictReader(f, delimiter="\t"))
THEME = {"light": dict(text="#191919", sub="#666666", grid="#e3e3e3", c=["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]),
         "dark": dict(text="#efefef", sub="#9c9c9c", grid="#3a3a3a", c=["#338ced", "#e76624", "#00a888", "#d28e05", "#e24d8b"])}
# one colour and one marker per program, the same in every chart
PROG = [("original", "original (R, PLINK 1.9), 1 thread", 0, "o", "-"), ("mr_fast exact, 1 thread", "mr_fast --exact, 1 thread", 1, "s", "-"),
        ("mr_fast default, 1 thread", "mr_fast, default mode, 1 thread", 2, "^", "-"), ("mr_fast default, 4 threads", "mr_fast, default mode, 4 threads", 3, "D", "--"),
        ("Genal", "Genal 1.8 (not a port)", 4, "x", ":")]
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "svg.fonttype": "none"})

def style(ax, t):
    ax.set_facecolor("none")
    for s in ("top", "right"): ax.spines[s].set_visible(False)
    for s in ("left", "bottom"): ax.spines[s].set_color(t["grid"])
    ax.tick_params(colors=t["sub"], which="both", length=0)
    ax.grid(True, which="major", color=t["grid"], linewidth=0.6); ax.set_axisbelow(True)
    ax.xaxis.label.set_color(t["sub"]); ax.yaxis.label.set_color(t["sub"]); ax.title.set_color(t["text"])
def save(fig, name, mode):
    fig.savefig(os.path.join(IMG, "%s-%s.svg" % (name, mode)), transparent=True, bbox_inches="tight"); plt.close(fig)
def lines(ax, t, rows, series, ycol, progs=None):
    for key, label, ci, mk, ls in PROG:
        if progs and key not in progs: continue
        pts = sorted((int(r["size"]), float(r[ycol])) for r in rows if r["series"] == series and r["program"] == key and "INCOMPLETE" not in r["note"])
        if pts: ax.plot([p[0] for p in pts], [max(p[1], 1e-3) for p in pts], ls, color=t["c"][ci], marker=mk, markersize=6, linewidth=2, label=label)
    ax.set_xscale("log"); ax.set_yscale("log")
def legend(fig, ax, t, ncol=3):
    h, l = ax.get_legend_handles_labels()
    fig.legend(h, l, loc="upper center", ncol=ncol, frameon=False, labelcolor=t["text"], bbox_to_anchor=(0.5, 0.0))

sc = read("scaling.tsv"); totals = read("totals.tsv")
for mode, t in THEME.items():
    # totals: one pair of bars per stage
    rows = [r for r in totals if r["original_cpu_s"] and r["default1_cpu_s"] and r["stage"] != "all stages"]
    fig, ax = plt.subplots(figsize=(8.6, 0.52 * len(rows) + 1.2)); style(ax, t)
    y = range(len(rows))[::-1]
    for i, r in zip(y, rows):
        o, d = float(r["original_cpu_s"]), float(r["default1_cpu_s"])
        ax.barh(i + 0.19, o, 0.34, color=t["c"][0], label="original (R, PLINK 1.9)" if i == len(rows) - 1 else None)
        ax.barh(i - 0.19, d, 0.34, color=t["c"][2], label="mr_fast, default mode" if i == len(rows) - 1 else None)
        ax.text(o * 1.15, i + 0.19, ("%s s" % "{:,.0f}".format(o) if o >= 10 else "%.2g s" % o) + (" (two thirds estimated)" if "measured on" in r["original_how"] else ""), va="center", color=t["text"], fontsize=9)
        ax.text(d * 1.15, i - 0.19, ("%s s" % "{:,.0f}".format(d) if d >= 10 else "%.2g s" % d) + "   (%s times less)" % ("{:,.0f}".format(o / d) if o / d >= 10 else "%.1f" % (o / d)), va="center", color=t["text"], fontsize=9)
    ax.set_yticks(list(y)); ax.set_yticklabels(["%s: %s" % (r["campaign"], r["stage"].split(" (")[0].replace(", pairs of at most 500 instruments", "")) for r in rows], color=t["text"])
    ax.set_xscale("log"); ax.set_xlim(0.01, max(float(r["original_cpu_s"]) for r in rows) * 60); ax.set_xlabel("CPU seconds, one thread (log scale)")
    ax.grid(False, axis="y"); legend(fig, ax, t, 2); save(fig, "totals", mode)

    # time against the number of instruments of one pair
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.6), sharey=True)
    for ax, (s, title) in zip(axs, (("instruments:mr_default", "mr(), default methods"), ("instruments:mr_all", "mr(), 17 methods"), ("instruments:presso", "MR-PRESSO, 1,000 simulations"))):
        style(ax, t); lines(ax, t, sc, s, "cpu_s"); ax.set_title(title, fontsize=10); ax.set_xlabel("instruments of the pair")
    axs[0].set_ylabel("CPU seconds"); legend(fig, axs[0], t, 3); save(fig, "scaling-instruments", mode)

    # time against the number of pairs, and of clumped ids
    fig, axs = plt.subplots(1, 2, figsize=(9, 3.6))
    for ax, (s, title, xl) in zip(axs, (("pairs:mr_default", "mr(), default methods", "exposure-outcome pairs"), ("ids:clump", "clumping (ld_clump)", "exposures (ids) clumped"))):
        style(ax, t); lines(ax, t, sc, s, "cpu_s"); ax.set_title(title, fontsize=10); ax.set_xlabel(xl)
    axs[0].set_ylabel("CPU seconds"); legend(fig, axs[0], t, 3); save(fig, "scaling-pairs", mode)

    # peak memory at the same sizes
    fig, axs = plt.subplots(1, 4, figsize=(12, 3.4), sharey=True)
    for ax, (s, title, xl) in zip(axs, (("instruments:mr_all", "mr(), 17 methods", "instruments"), ("instruments:presso", "MR-PRESSO", "instruments"),
                                       ("pairs:mr_default", "mr(), default methods", "pairs"), ("ids:clump", "clumping", "ids"))):
        style(ax, t); lines(ax, t, sc, s, "peak_mb", ("original", "mr_fast default, 1 thread", "mr_fast default, 4 threads")); ax.set_title(title, fontsize=10); ax.set_xlabel(xl)
    axs[0].set_ylabel("peak memory, MB"); legend(fig, axs[0], t, 3); save(fig, "scaling-memory", mode)
