#!/usr/bin/env python3
"""
Participation of the structure in each mode, as a continuous measure.

    /usr/bin/python3 scripts/participation.py <case> [<case> ...]

For every mode, the mean nodal displacement magnitude of three node groups divided by the largest
nodal displacement of that mode (the same normalisation as the colour scale in plot_modes.py):

    top_plate : top end plate and the rail stubs above it  (|z| >= 50, z > 0)
    rails     : rail nodes below the plates                (|x| > 41.5 and |y| > 41.5, |z| < 50)
    panels    : side-panel nodes                           (everything else that is not rod)

The region rules are those of modes_summary.regions(). Unlike the share_* columns of
modes_<case>.csv (share of nodes above 0.5 of the maximum) this metric has no threshold.
Writes results/participation.csv with one row per case and mode.
"""
import csv
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from plot_mesh import read_inp  # noqa: E402
from modes_summary import read_frd, read_freqs, regions  # noqa: E402

N_PRINT = 10


def participation(case):
    d = os.path.join(ROOT, "simulation", case)
    info = json.load(open(os.path.join(ROOT, "results", "case_%s.json" % case)))
    mids, _, elems = read_inp(os.path.join(ROOT, "mesh", info["mesh"]))
    steel = np.unique(np.array(elems["STEEL"]).ravel())

    fids, fxyz, disp = read_frd(os.path.join(d, case + ".frd"))
    freqs = read_freqs(os.path.join(d, case + ".dat"))
    if len(disp) != len(freqs):
        raise SystemExit("ABORT: block count and frequency count differ for %s" % case)

    real = fids <= mids.max()
    is_rod = np.isin(fids, steel)
    reg = regions(fxyz, is_rod)
    z = fxyz[:, 2]
    groups = {
        "top_plate": real & (reg == 1) & (z > 0.0),
        "rails": real & (reg == 2),
        "panels": real & (reg == 3),
    }
    print("\n== %s" % case)
    print("nodes: real %d, top_plate %d, rails %d, panels %d"
          % (real.sum(), groups["top_plate"].sum(), groups["rails"].sum(), groups["panels"].sum()))
    print("mode   f[Hz]  top_plate   rails   panels")

    rows = []
    for k in range(len(disp)):
        mag = np.linalg.norm(disp[k], axis=1)
        umax = np.where(real, mag, 0.0).max()
        vals = [(mag[m].mean() / umax) if m.any() else float("nan") for m in groups.values()]
        f = freqs[k + 1]
        rows.append([case, k + 1, f, *vals])
        if k < N_PRINT:
            print("%4d %8.1f  %9.3f %7.3f %8.3f" % (k + 1, f, *vals))
    return rows


def main():
    if len(sys.argv) < 2:
        print(__doc__)
        sys.exit(2)
    all_rows = []
    for case in sys.argv[1:]:
        all_rows.extend(participation(case))
    out = os.path.join(ROOT, "results", "participation.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "mode", "f_Hz", "top_plate", "rails", "panels"])
        w.writerows(all_rows)
    print("\nwritten:", out)


if __name__ == "__main__":
    main()
