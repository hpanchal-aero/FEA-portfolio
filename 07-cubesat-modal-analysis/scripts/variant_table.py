#!/usr/bin/env python3
"""
Type-matched comparison of Project 07 modal cases: modes are compared by what they are, not by index.

    /usr/bin/python3 scripts/variant_table.py <reference case> <case> [<case> ...]
        e.g. A_t2mm_h3_hr1_fixed_b8 C_t2mm_m13_h3_hr1_fixed_b8 B_h3_hr1_fixed_b8

Reads results/modes_<case>.csv (written by modes_summary.py; run that first). Mode types, from the
normalised columns of that file:
  lateral  payload lateral pair   |payload x,y| >= 0.8        (mean of the two lowest)
  torsion  payload z-torsion      |rotation z| >= 0.8         (lowest)
  rocking  payload rocking pair   |rotation x,y| >= 0.8       (mean of the two lowest)
  axial    payload axial          lowest mode with |payload z| > 0.2 (and none of the above)
  panel    lowest mode whose largest displacement lies in the region 'panel' (the rule registered in
           docs/predictions.md, Addendum 2); not applicable to variant B, which has no panels
  other    lowest mode that is none of the payload types (exploratory, not a registered quantity)
Each cell shows the frequency in Hz, the mode number(s) and, for cases other than the reference,
the ratio to the reference case.
"""
import csv
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
TYPES = ["lateral", "torsion", "rocking", "axial", "panel", "other"]


def load(case):
    path = os.path.join(ROOT, "results", "modes_%s.csv" % case)
    if not os.path.exists(path):
        sys.exit("ABORT: %s not found (run modes_summary.py first)" % path)
    rows = []
    with open(path) as f:
        for r in csv.DictReader(f):
            rows.append({k: (v if k == "max_region" else float(v)) for k, v in r.items()})
    return rows


def kind(r):
    if math.hypot(r["pay_x"], r["pay_y"]) >= 0.8:
        return "lateral"
    if abs(r["rot_z"]) >= 0.8:
        return "torsion"
    if math.hypot(r["rot_x"], r["rot_y"]) >= 0.8:
        return "rocking"
    if abs(r["pay_z"]) > 0.2:
        return "axial"
    return None


def classify(rows):
    out = {t: [] for t in TYPES}
    for r in rows:
        k = kind(r)
        if k:
            out[k].append(r)
        else:
            out["other"].append(r)
        if r["max_region"] == "panel":
            out["panel"].append(r)
    return out


def pick(cls, t):
    rows = cls[t]
    if not rows:
        return None
    rows = rows[:2] if t in ("lateral", "rocking") else rows[:1]
    f = sum(r["f_Hz"] for r in rows) / len(rows)
    return f, [int(r["mode"]) for r in rows]


def main():
    names = sys.argv[1:]
    if len(names) < 2:
        sys.exit(__doc__)
    cls = {c: classify(load(c)) for c in names}
    ref = names[0]
    width = 33
    print("%-8s" % "type" + "".join("%*s" % (width, c) for c in names))
    for t in TYPES:
        line = "%-8s" % t
        p0 = pick(cls[ref], t)
        for c in names:
            if t == "panel" and c.startswith("B_"):
                cell = "n/a (no panels)"
            else:
                p = pick(cls[c], t)
                if p is None:
                    cell = "-"
                else:
                    cell = "%.1f (m%s)" % (p[0], ",".join(str(m) for m in p[1]))
                    if c != ref and p0 is not None:
                        cell += " r=%.4f" % (p[0] / p0[0])
            line += "%*s" % (width, cell)
        print(line)
    for c in names:
        n = len(cls[c]["lateral"])
        if n < 2:
            print("WARNING: %s has %d lateral modes (expected at least 2)" % (c, n))


if __name__ == "__main__":
    main()
