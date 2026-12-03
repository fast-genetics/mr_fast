#!/usr/bin/env python3
"""Prints, for the named columns of a tab-separated file, each value as the double nearest to
its decimal text (Python's float is correctly rounding), in hexadecimal, one column per line.
Used by lib.R as the referee for R's parsers.   parse_exact.py FILE COLUMN..."""
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1]), delimiter="\t"))
for col in sys.argv[2:]:
    print(" ".join("NA" if r[col] == "NA" else float(r[col]).hex() for r in rows))
