"""V4 S2 diagnostic 2 (Amendment 42): which displacement block of the CalculiX buckle .dat is the static
(prestress) solution and which are eigenmodes. Read-only on existing outputs (no solver run).
Usage (project root): python3 scripts/diag_v4_blocks.py <design> [nz=150]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_v4_static as rs
from run_v4_buckle import KEY_U, read_blocks

FOLDER = os.path.join("simulation", "v4_shell")


def as_dict(rows):
    return {int(r[0]): np.array(r[1:4], dtype=float) for r in rows}


def main(name, nz):
    dat = os.path.join(FOLDER, "%s_buckle_nz%d.dat" % (name, nz))
    blocks = read_blocks(dat, KEY_U, 1, 3)
    print("design %s nz %d: %d displacement blocks in %s" % (name, nz, len(blocks), os.path.basename(dat)))
    stat = None
    smax = float("nan")
    dat_s = os.path.join(FOLDER, "%s_static_nz%d.dat" % (name, nz))
    try:
        stat = as_dict(rs.read_block(dat_s, getattr(rs, "KEY_U", KEY_U), 1, 3))
        smax = max(np.linalg.norm(v) for v in stat.values())
        print("static run: %d nodes with displacements, max |u| %.6e mm" % (len(stat), smax))
    except Exception as exc:
        print("static displacement block not read (%s: %s)" % (type(exc).__name__, exc))
    print(" block   nodes      max|u|     max|uy|   common   cosine_with_static   max|u|/static_max")
    for k, rows in enumerate(blocks):
        b = as_dict(rows)
        umax = max(np.linalg.norm(v) for v in b.values())
        uymax = max(abs(v[1]) for v in b.values())
        cos = ratio = float("nan")
        ncommon = 0
        if stat:
            common = sorted(set(b) & set(stat))
            ncommon = len(common)
            if common:
                a = np.array([b[i] for i in common]).ravel()
                s = np.array([stat[i] for i in common]).ravel()
                cos = float(a @ s / (np.linalg.norm(a) * np.linalg.norm(s)))
                ratio = umax / smax
        print("  %4d  %6d  %10.4e  %10.4e  %6d   %18.6f   %16.6f" % (k + 1, len(b), umax, uymax, ncommon, cos, ratio))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 150)
