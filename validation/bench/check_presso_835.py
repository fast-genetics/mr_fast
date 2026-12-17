#!/usr/bin/env python3
"""Check the original's MR-PRESSO result on the pair of 835 instruments against
`mr_fast presso --exact` on the same table, with every bit of each number.

  check_presso_835.py WORK_DIR

Reads WORK_DIR/orig/presso__GCST90029008_GCST90029021.result.txt (written by
time_original.R, numbers in C99 hexadecimal) and WORK_DIR/tool/exact_t1/sub/n835.presso.*"""
import csv
from pathlib import Path
import sys

REFERENCE = "orig/presso__GCST90029008_GCST90029021.result.txt"
PREFIX = "tool/exact_t1/sub/n835.presso."
NAMES = ("Causal Estimate", "MR Analysis", "Outliers Indices", "Distortion Coefficient")


def reference(path):
    values = {}
    for line in path.read_text().splitlines():
        key, _, field = line.rpartition("$")
        name = next((n for n in NAMES if field.startswith(n + " ")), field.partition(" ")[0])
        label = key.split("$", 1)[-1] + "$" + name
        if label in values:
            raise ValueError(f"duplicate reference field {label}")
        values[label] = field[len(name) + 1:].split()
    return values


def table(path):
    with path.open(newline="") as src:
        reader = csv.DictReader(src, delimiter="\t", strict=True)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames):
            raise ValueError(f"missing or duplicate header in {path.name}")
        rows = list(reader)
    if any(None in row or None in row.values() for row in rows):
        raise ValueError(f"ragged rows in {path.name}")
    return rows


def same(value, expected, parse=float.fromhex):
    # Outlier p-values are text in R ("1", "<0.835"). Numeric text is decimal.
    if expected.startswith("<") or expected == "NA":
        return value == expected
    actual, wanted = float(value), parse(expected)
    return actual == wanted and actual.hex() == wanted.hex()


def compare(work, instruments=835):
    ref = reference(work / REFERENCE)
    main, global_rows, outliers = (table(work / (PREFIX + name)) for name in
                                   ("presso.tsv", "presso_global.tsv", "presso_outliers.tsv"))

    def column(rows, count, field, label, equal=same):
        expected = ref[label]
        if len(rows) != count or len(expected) != count:
            raise ValueError(f"{label} needs {count} values, got {len(expected)} in R and {len(rows)} in mr_fast")
        return all(equal(row[field], expected[i]) for i, row in enumerate(rows))

    def scalar(test, field):
        return column(global_rows, 1, test + " Test " + field, f"MR-PRESSO results${test} Test${field}")

    main_ok = all(column(main, 2, c, "Main MR results$" + c)
                  for c in ("Causal Estimate", "Sd", "T-stat", "P-value"))
    main_ok = main_ok and all(column(main, 2, c, "Main MR results$" + c, str.__eq__)
                              for c in ("Exposure", "MR Analysis"))
    global_ok = scalar("Global", "RSSobs") and scalar("Global", "Pvalue")
    outlier = "MR-PRESSO results$Outlier Test$"
    outliers_ok = (column(outliers, instruments, "row", outlier + ".rownames", str.__eq__)
                   and column(outliers, instruments, "RSSobs", outlier + "RSSobs")
                   and column(outliers, instruments, "Pvalue", outlier + "Pvalue",
                              lambda a, b: same(a, b, float)))
    indices = ref["MR-PRESSO results$Distortion Test$Outliers Indices"]
    distortion_ok = (global_rows[0]["Distortion Test Outliers Indices"].split(",") == indices
                     and scalar("Distortion", "Distortion Coefficient") and scalar("Distortion", "Pvalue"))
    return {
        "main results (8 numbers)": main_ok,
        "global test": global_ok,
        f"outlier test ({instruments} rows: row, RSSobs, p-value)": outliers_ok,
        "distortion test (outliers, coefficient, p-value)": distortion_ok,
    }


if __name__ == "__main__":
    try:
        checks = compare(Path(sys.argv[1]))
    except (OSError, csv.Error, KeyError, ValueError) as error:
        sys.exit(f"DIFFERENT or incomplete evidence: {error}")
    for label, ok in checks.items():
        print("identical" if ok else "DIFFERENT", label)
    sys.exit(0 if all(checks.values()) else 1)
