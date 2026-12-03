#!/usr/bin/env python3
"""Checks the inputs of the bundled answer key: the doubles the originals ran on
(expected/input.<file>.txt, with all bits) must be what a correctly rounding parser
(Python's float) gives for the text of the input file.   check_inputs.py tests/golden"""
import csv, glob, os, sys
bad = n = 0
for exp in sorted(glob.glob(os.path.join(sys.argv[1], "*", "expected", "input.*.txt"))):
    case = os.path.dirname(os.path.dirname(exp))
    table = os.path.join(case, os.path.basename(exp)[len("input."):-len(".txt")])
    rows = list(csv.DictReader(open(table), delimiter="\t"))
    for line in open(exp):
        tag, *vals = line.rstrip("\n").split(" ")
        if not rows and vals == [""]: continue
        col = tag.split("$", 1)[1]
        assert len(vals) == len(rows), (exp, col)
        for r, v in zip(rows, vals):
            n += 1
            if v == "NA":
                ok = r[col] == "NA"
            else:
                ok = float(r[col]).hex() == float.fromhex(v).hex()
            if not ok:
                bad += 1; print("DIFFERS", table, col, r[col], v)
print(f"{n} numbers checked, {bad} differ")
sys.exit(1 if bad else 0)
