#!/usr/bin/env python3
"""
Summarise the modal results of a Project 07 case from its .frd and .dat files.

    /usr/bin/python3 scripts/modes_summary.py <case>      e.g. A_t2mm_h4_hr1p5_fixed

For each mode: frequency, payload translation (mean displacement of the rod mid-plane nodes),
rod-group rotation about x, y, z (as an equivalent displacement at the rod radius),
all normalised by the largest nodal displacement of the mode, the location and region
of that largest displacement, and the share of high-displacement nodes (|u| > 0.5 max)
in each region. Writes results/modes_<case>.csv.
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

R_ROD = 49.5  # mm, distance of the rod axes from the z axis (35 * sqrt 2)
REGIONS = ["rod", "endplate/stub", "rail", "panel"]


def parse_block(blk):
    ids = np.array([int(l[3:13]) for l in blk])
    vals = np.array([[float(l[13:25]), float(l[25:37]), float(l[37:49])] for l in blk])
    return ids, vals


def read_frd(path):
    ids = xyz = None
    disp = []
    state, blk = None, []
    with open(path) as f:
        for line in f:
            if state is None:
                if line.startswith("    2C"):
                    state, blk = "node", []
                elif line.startswith(" -4  DISP"):
                    state, blk = "disp", []
            elif line.startswith(" -1"):
                blk.append(line)
            elif line.startswith(" -3"):
                i, v = parse_block(blk)
                if state == "node":
                    ids, xyz = i, v
                else:
                    if not np.array_equal(i, ids):
                        raise SystemExit("ABORT: displacement block node order differs from the node block")
                    disp.append(v)
                state = None
    return ids, xyz, np.array(disp)


def read_freqs(path):
    out, on = {}, False
    with open(path) as f:
        for line in f:
            if "E I G E N V A L U E" in line:
                on = True
                continue
            if on and "P A R T I C I P A T I O N" in line:
                break
            p = line.split()
            if on and len(p) == 5:
                try:
                    out[int(p[0])] = float(p[3])
                except ValueError:
                    pass
    return out


def regions(xyz, is_rod):
    x, y, z = xyz.T
    reg = np.full(len(xyz), 3)
    reg[(np.abs(x) > 41.5 - 1e-6) & (np.abs(y) > 41.5 - 1e-6)] = 2
    reg[np.abs(z) >= 50.0 - 1e-6] = 1
    reg[is_rod] = 0
    return reg


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    case = sys.argv[1]
    d = os.path.join(ROOT, "simulation", case)
    info = json.load(open(os.path.join(ROOT, "results", "case_%s.json" % case)))
    mids, _, elems = read_inp(os.path.join(ROOT, "mesh", info["mesh"]))
    steel = np.unique(np.array(elems["STEEL"]).ravel())

    fids, fxyz, disp = read_frd(os.path.join(d, case + ".frd"))
    freqs = read_freqs(os.path.join(d, case + ".dat"))
    print("frd nodes %d, displacement blocks %d, frequencies read %d" % (len(fids), len(disp), len(freqs)))
    if len(disp) != len(freqs):
        raise SystemExit("ABORT: block count and frequency count differ")

    real = fids <= mids.max()
    is_rod = np.isin(fids, steel)
    mid = is_rod & (np.abs(fxyz[:, 2]) < 1e-6)
    reg = regions(fxyz, is_rod)
    print("rod mid-plane nodes %d, rod nodes %d" % (mid.sum(), is_rod.sum()))

    xm, ym = fxyz[mid, 0], fxyz[mid, 1]
    rows = []
    hdr = "mode  f[Hz]    payload(x,y,z)         rot(x,y,z)@rod         max at (x, y, z)       region   share rod/plate/rail/panel %"
    print(hdr)
    for k in range(len(disp)):
        u = disp[k]
        mag = np.linalg.norm(u, axis=1)
        mag_r = np.where(real, mag, 0.0)
        imax = int(np.argmax(mag_r))
        umax = mag_r[imax]
        pt = u[mid].mean(axis=0) / umax
        ux, uy, uz = u[mid].T
        rz = np.mean((xm * uy - ym * ux) / (xm * xm + ym * ym))
        rx = np.sum(ym * uz) / np.sum(ym * ym)
        ry = -np.sum(xm * uz) / np.sum(xm * xm)
        rot = np.array([rx, ry, rz]) * R_ROD / umax
        hi = real & (mag > 0.5 * umax)
        share = np.array([np.sum(hi & (reg == r)) for r in range(4)]) / hi.sum() * 100.0
        f = freqs[k + 1]
        loc = fxyz[imax]
        print("%3d %8.1f  %5.2f %5.2f %5.2f   %5.2f %5.2f %5.2f   (%6.1f,%6.1f,%6.1f)  %-13s %3.0f %3.0f %3.0f %3.0f"
              % (k + 1, f, pt[0], pt[1], pt[2], rot[0], rot[1], rot[2], loc[0], loc[1], loc[2],
                 REGIONS[reg[imax]], *share))
        rows.append([k + 1, f, *pt, *rot, *loc, REGIONS[reg[imax]], *share])

    out = os.path.join(ROOT, "results", "modes_%s.csv" % case)
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mode", "f_Hz", "pay_x", "pay_y", "pay_z", "rot_x", "rot_y", "rot_z",
                    "max_x", "max_y", "max_z", "max_region",
                    "share_rod", "share_endplate", "share_rail", "share_panel"])
        w.writerows(rows)
    print("written:", out)


if __name__ == "__main__":
    main()
