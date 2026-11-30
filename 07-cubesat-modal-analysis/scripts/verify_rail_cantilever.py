#!/usr/bin/env python3
"""
V2: isolated cantilever bar (8.5 x 8.5 x 113.5 mm, Al 6061-T6), bending frequencies vs beam theory.

    CCX=/path/to/ccx /usr/bin/python3 scripts/verify_rail_cantilever.py [--h 4 2.5 1.5]

The bar is meshed with Gmsh (C3D10, same Gmsh -> CalculiX node-order swap as the main pipeline), fixed on
the z = 0 face, solved with CalculiX, and compared with Euler-Bernoulli (and a first-order shear-corrected
estimate). Criterion V2: first bending pair within 2 % of Euler-Bernoulli on the finest level, pair split
below 1 %. Writes results/verification_V2_rail_cantilever.csv.
"""
import argparse
import csv
import math
import os
import subprocess
import sys

import gmsh
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from modes_summary import read_freqs  # noqa: E402

W, L = 8.5, 113.5
E, NU, RHO = 68900.0, 0.33, 2.7e-9
ABAQUS_ORDER = [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]
BETA_L = [1.8751040687, 4.6940911330]
TOL_PCT, SPLIT_PCT = 2.0, 1.0


def analytic():
    inertia, area = W ** 4 / 12.0, W * W
    base = math.sqrt(E * inertia / (RHO * area)) / (2.0 * math.pi * L * L)
    eb = [b * b * base for b in BETA_L]
    g = E / (2.0 * (1.0 + NU))
    kappa = 10.0 * (1.0 + NU) / (12.0 + 11.0 * NU)
    r2 = inertia / area
    tb = [f / math.sqrt(1.0 + b * b * (r2 / L ** 2) * (1.0 + E / (kappa * g))) for f, b in zip(eb, BETA_L)]
    return eb, tb


def make_case(h):
    name = "v2_rail_h%s" % str(h).replace(".", "p")
    outdir = os.path.join(ROOT, "simulation", name)
    os.makedirs(outdir, exist_ok=True)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.model.add(name)
    gmsh.model.occ.addBox(-W / 2, -W / 2, 0.0, W, W, L)
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMax", h)
    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.setOrder(2)
    types, etags, enodes = gmsh.model.mesh.getElements(3)
    ntags, coords, _ = gmsh.model.mesh.getNodes()
    gmsh.finalize()
    if list(types) != [11]:
        raise SystemExit("ABORT: unexpected element types %s" % list(types))
    conn = np.array(enodes[0], dtype=np.int64).reshape(-1, 10)
    etag = np.array(etags[0], dtype=np.int64)
    order = np.argsort(ntags)
    ntags = np.array(ntags, dtype=np.int64)[order]
    xyz = np.array(coords).reshape(-1, 3)[order]

    p = xyz[np.searchsorted(ntags, conn[:, :4])]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0]) / 6.0
    if (vol <= 0).any():
        raise SystemExit("ABORT: %d non-positive tetrahedron volumes" % int((vol <= 0).sum()))
    mass_g = vol.sum() * RHO * 1e6
    conn = conn[:, ABAQUS_ORDER]
    used = np.unique(conn)
    pos = np.searchsorted(ntags, used)
    fixed = used[xyz[pos, 2] < 1e-9]

    lines = ["** V2 isolated cantilever bar, h = %s mm" % h, "*NODE"]
    lines += ["%d, %.9f, %.9f, %.9f" % (n, *xyz[i]) for n, i in zip(used, pos)]
    lines += ["*ELEMENT, TYPE=C3D10, ELSET=RAIL"]
    lines += ["%d, " % t + ", ".join(str(n) for n in c) for t, c in zip(etag, conn)]
    lines += ["*NSET, NSET=FIXED"]
    lines += [", ".join(str(n) for n in fixed[i:i + 8]) for i in range(0, len(fixed), 8)]
    lines += ["*MATERIAL, NAME=AL6061T6", "*ELASTIC", "%.1f, %.3f" % (E, NU), "*DENSITY", "%.6e" % RHO,
              "*SOLID SECTION, ELSET=RAIL, MATERIAL=AL6061T6", "*BOUNDARY", "FIXED, 1, 3",
              "*STEP", "*FREQUENCY", "4", "*NODE FILE", "U", "*END STEP"]
    with open(os.path.join(outdir, name + ".inp"), "w") as f:
        f.write("\n".join(lines) + "\n")
    return name, outdir, len(used), len(conn), mass_g


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h", type=float, nargs="+", default=[4.0, 2.5, 1.5])
    args = ap.parse_args()
    ccx = os.environ.get("CCX")
    if not ccx:
        raise SystemExit("ABORT: set CCX to the CalculiX 2.23 binary")

    eb, tb = analytic()
    print("beam theory: bending 1 EB %.2f Hz, shear-corrected %.2f Hz; bending 2 EB %.2f Hz, corrected %.2f Hz"
          % (eb[0], tb[0], eb[1], tb[1]))
    print("bar mass from the exact beam: %.4f g" % (W * W * L * RHO * 1e6))
    rows = []
    print("    h   nodes  elems  mass[g]      f1        f2        f3        f4   f1/EB-1[%]  split12[%]  f3/EB-1[%]  f3/TB-1[%]")
    for h in args.h:
        name, outdir, nn, ne, mass_g = make_case(h)
        with open(os.path.join(outdir, "ccx.log"), "w") as lg:
            rc = subprocess.run([ccx, "-i", name], cwd=outdir, stdout=lg, stderr=subprocess.STDOUT).returncode
        if rc != 0:
            raise SystemExit("ABORT: CalculiX failed for h = %s (exit %d), see %s/ccx.log" % (h, rc, outdir))
        f = read_freqs(os.path.join(outdir, name + ".dat"))
        f1, f2, f3, f4 = f[1], f[2], f[3], f[4]
        e1 = (f1 / eb[0] - 1.0) * 100.0
        sp = abs(f2 - f1) / f1 * 100.0
        e3 = (f3 / eb[1] - 1.0) * 100.0
        t3 = (f3 / tb[1] - 1.0) * 100.0
        rows.append([h, nn, ne, mass_g, f1, f2, f3, f4, e1, sp, e3, t3])
        print("%5.2f %7d %6d %8.4f %9.2f %9.2f %9.2f %9.2f %10.3f %11.3f %11.3f %11.3f"
              % (h, nn, ne, mass_g, f1, f2, f3, f4, e1, sp, e3, t3))

    out = os.path.join(ROOT, "results", "verification_V2_rail_cantilever.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["h_mm", "nodes", "elements", "mass_g", "f1", "f2", "f3", "f4", "f1_vs_EB_pct",
                    "split12_pct", "f3_vs_EB_pct", "f3_vs_TB_pct"])
        w.writerows(rows)
    print("written:", out)
    fin = rows[-1]
    ok = abs(fin[8]) < TOL_PCT and fin[9] < SPLIT_PCT
    print("V2: finest level first bending %+.3f %% vs Euler-Bernoulli, pair split %.3f %% -> %s"
          % (fin[8], fin[9], "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
