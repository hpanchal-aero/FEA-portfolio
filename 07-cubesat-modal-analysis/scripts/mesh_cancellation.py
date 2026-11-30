#!/usr/bin/env python3
"""
Does the mesh error cancel between variants?  (docs/predictions.md, Addendum 2, P25)

    /usr/bin/python3 scripts/mesh_cancellation.py <ref_coarse>:<ref_fine> <case_coarse>:<case_fine> [...]

For each case the frequency ratio to the reference (same mesh level, same mode type; see
variant_table.py) is computed at the coarse and at the fine level. Printed per mode type: both ratios,
their difference in percentage points of ratio ((fine - coarse) x 100), and the change of the absolute
frequency of that mode type between the two levels. Registered limits (P25): payload types
(lateral, torsion, rocking, axial) 0.3 percentage points, lowest panel mode 1.0 percentage point.
Requires results/modes_<case>.csv for every case named (run modes_summary.py first).
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from variant_table import TYPES, classify, load, pick  # noqa: E402


def main():
    pairs = []
    for a in sys.argv[1:]:
        if ":" not in a:
            sys.exit(__doc__)
        c, f = a.split(":")
        pairs.append((c, f))
    if len(pairs) < 2:
        sys.exit(__doc__)
    cls = {}
    for c, f in pairs:
        for n in (c, f):
            if n not in cls:
                cls[n] = classify(load(n))
    rc, rf = pairs[0]
    print("reference: %s (coarse) : %s (fine)" % (rc, rf))
    print("%-30s %-8s %9s %9s %8s | %9s %9s %8s" %
          ("case (coarse)", "type", "r_coarse", "r_fine", "dr[pp]", "f_coarse", "f_fine", "df[%]"))
    for c, f in pairs[1:]:
        for t in TYPES:
            if t == "other" or (t == "panel" and c.startswith("B_")):
                continue
            pc, pf = pick(cls[c], t), pick(cls[f], t)
            p0c, p0f = pick(cls[rc], t), pick(cls[rf], t)
            if None in (pc, pf, p0c, p0f):
                print("%-30s %-8s missing mode type" % (c, t))
                continue
            r_c, r_f = pc[0] / p0c[0], pf[0] / p0f[0]
            print("%-30s %-8s %9.4f %9.4f %8.3f | %9.1f %9.1f %8.3f" %
                  (c, t, r_c, r_f, (r_f - r_c) * 100.0, pc[0], pf[0], (pf[0] / pc[0] - 1.0) * 100.0))


if __name__ == "__main__":
    main()
