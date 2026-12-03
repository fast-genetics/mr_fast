#!/usr/bin/env python3
"""Another tool on the same inputs: Genal (Python, `pip install genal-python`), its MR
methods and its MR-PRESSO. Genal is no port: its numbers are its own.

  other_tools.py WORK_DIR OUT.tsv SET FILE [FILE ...]

FILE is a harmonised table as TwoSampleMR writes it; the rows with mr_keep TRUE of every
pair are given (as pandas columns, like Geno.MR gives them) to Genal's functions (genal.MR, genal.MRpresso), which is what Geno.MR and
Geno.MRpresso call after their own harmonisation. SET:
  mr_all      the twelve methods of Genal
  mr_default  the five that mr() of TwoSampleMR runs by default (Egger, weighted median, IVW,
              simple mode, weighted mode), the Wald ratio for a pair of one instrument
  presso      mr_presso, 1,000 simulations, outlier and distortion tests, seed 42
One row per FILE is appended to OUT.tsv: set, unit, pairs, rows, cpu_s, wall_s, maxrss_kb
(CPU and wall around the computation of all pairs of the file, not around the import or the
reading; the peak memory is that of the process so far). The estimates go to
WORK_DIR/genal/<unit>.<set>.tsv, to be compared with TwoSampleMR's (compare_other.py)."""
import contextlib, io, os, resource, sys, time, warnings
import numpy as np, pandas as pd
warnings.filterwarnings("ignore")
t_import = time.process_time()
from genal import MR as gmr
from genal.MRpresso import mr_presso
from genal.MR_tools import method_seeds
t_import = time.process_time() - t_import

W, OUT, SET = sys.argv[1:4]
os.makedirs(os.path.join(W, "genal"), exist_ok=True)
NBOOT, PHI, PENK = 1000, 1, 20

def methods(be, se, bo, so, which, seed=42):
    if len(be) == 1:
        return gmr.mr_wald_ratio(be, se, bo, so)
    s = method_seeds(seed)
    f = {"Egger": lambda: gmr.mr_egger_regression(be, se, bo, so),
         "WM": lambda: gmr.mr_weighted_median(be, se, bo, so, NBOOT, seed=s["WM"]),
         "IVW": lambda: gmr.mr_ivw(be, se, bo, so),
         "Simple-mode": lambda: gmr.mr_simple_mode(be, se, bo, so, PHI, NBOOT, 1, show_progress=False, seed=s["Simple-mode"]),
         "Weighted-mode": lambda: gmr.mr_weighted_mode(be, se, bo, so, PHI, NBOOT, 1, show_progress=False, seed=s["Weighted-mode"]),
         "Egger-boot": lambda: gmr.mr_egger_regression_bootstrap(be, se, bo, so, NBOOT, seed=s["Egger-boot"]),
         "WM-pen": lambda: gmr.mr_pen_wm(be, se, bo, so, NBOOT, PENK, seed=s["WM-pen"]),
         "Simple-median": lambda: gmr.mr_simple_median(be, se, bo, so, NBOOT, seed=s["Simple-median"]),
         "IVW-RE": lambda: gmr.mr_ivw_re(be, se, bo, so), "IVW-FE": lambda: gmr.mr_ivw_fe(be, se, bo, so),
         "UWR": lambda: gmr.mr_uwr(be, se, bo, so), "Sign": lambda: gmr.mr_sign(be, bo)}
    names = ["Egger", "WM", "IVW", "Simple-mode", "Weighted-mode"] if which == "mr_default" else list(f)
    out = []
    for m in names:
        out.extend(f[m]())
    return out

for path in sys.argv[4:]:
    unit = os.path.basename(path)[:-4]
    d = pd.read_csv(path, sep="\t")
    d = d[d["mr_keep"].astype(str).str.upper() == "TRUE"]
    groups = list(d.groupby(["id.exposure", "id.outcome"], sort=False))
    res = []; c0 = time.process_time(); w0 = time.time(); failed = 0
    with contextlib.redirect_stdout(io.StringIO()):
        for (e, o), g in groups:
            try:
                if SET == "presso":
                    x = pd.DataFrame({"BETA_e": g["beta.exposure"].to_numpy(), "SE_e": g["se.exposure"].to_numpy(),
                                      "BETA_o": g["beta.outcome"].to_numpy(), "SE_o": g["se.outcome"].to_numpy()})
                    mod, glob, outl, bias, _ = mr_presso(x, n_iterations=1000, outlier_test=True, distortion_test=True, significance_p=0.05, seed=42)
                    nout = int((outl["Pvalue"] < 0.05).sum()) if isinstance(outl, pd.DataFrame) and "Pvalue" in outl else 0
                    r = pd.DataFrame(mod); r["rssobs"] = glob.get("RSSobs", np.nan) if isinstance(glob, dict) else np.nan
                    r["outliers"] = nout
                else:
                    r = pd.DataFrame(methods(*[g[c].reset_index(drop=True) for c in
                                             ("beta.exposure", "se.exposure", "beta.outcome", "se.outcome")], SET))
                r.insert(0, "id.outcome", o); r.insert(0, "id.exposure", e); res.append(r)
            except Exception as ex:
                failed += 1; sys.stderr.write("%s %s: %s\n" % (e, o, ex))
    cpu = time.process_time() - c0; wall = time.time() - w0
    if res: pd.concat(res).to_csv(os.path.join(W, "genal", "%s.%s.tsv" % (unit, SET)), sep="\t", index=False)
    new = not os.path.exists(OUT)
    with open(OUT, "a") as f:
        if new: f.write("set\tunit\tpairs\tfailed\trows\tcpu_s\twall_s\tmaxrss_kb\timport_cpu_s\n")
        f.write("%s\t%s\t%d\t%d\t%d\t%.3f\t%.3f\t%d\t%.2f\n" % (SET, unit, len(groups), failed, len(d), cpu, wall,
                resource.getrusage(resource.RUSAGE_SELF).ru_maxrss, t_import))
