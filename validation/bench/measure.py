#!/usr/bin/env python3
"""Run one command and append a line with its cost to a table.

  measure.py OUT.tsv LABEL [--reps N] [--timeout SECONDS] -- command ...

Columns: label, wall_s, cpu_s (user + system, the process and the children it waited for),
maxrss_kb (the largest resident set of the process or of one of its children), exit, runs.
With --reps N the command runs N times and the line is the run with the smallest wall time.
This is what `/usr/bin/time -v` reports (wait4 and its rusage)."""
import os, signal, sys, time

def run(cmd, timeout=None):
    t0 = time.time()
    pid = os.fork()
    if pid == 0:
        os.setsid()
        dn = os.open(os.devnull, os.O_WRONLY)
        if os.environ.get("MEASURE_KEEP_OUTPUT") != "1":
            os.dup2(dn, 1); os.dup2(dn, 2)
        try:
            os.execvp(cmd[0], cmd)
        finally:
            os._exit(127)
    if timeout:
        signal.signal(signal.SIGALRM, lambda *a: os.killpg(pid, signal.SIGKILL))
        signal.alarm(int(timeout))
    _, status, ru = os.wait4(pid, 0)
    signal.alarm(0)
    code = os.waitstatus_to_exitcode(status)
    return dict(wall=time.time() - t0, cpu=ru.ru_utime + ru.ru_stime, rss=ru.ru_maxrss, exit=code)

def measure(cmd, reps=1, timeout=None):
    runs = [run(cmd, timeout) for _ in range(reps)]
    best = min(runs, key=lambda r: r["wall"])
    best["runs"] = reps
    return best

if __name__ == "__main__":
    a = sys.argv[1:]
    i = a.index("--")
    out, label, opts, cmd = a[0], a[1], a[2:i], a[i + 1:]
    reps = int(opts[opts.index("--reps") + 1]) if "--reps" in opts else 1
    timeout = float(opts[opts.index("--timeout") + 1]) if "--timeout" in opts else None
    r = measure(cmd, reps, timeout)
    new = not os.path.exists(out)
    with open(out, "a") as f:
        if new:
            f.write("label\twall_s\tcpu_s\tmaxrss_kb\texit\truns\n")
        f.write("%s\t%.3f\t%.3f\t%d\t%d\t%d\n" % (label, r["wall"], r["cpu"], r["rss"], r["exit"], r["runs"]))
