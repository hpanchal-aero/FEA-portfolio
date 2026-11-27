"""V4 S2 diagnostic (Amendment 41): inspect the lowest buckling modes and the prestress near the free tip from
the existing CalculiX outputs (no solver run). Reads simulation/v4_shell/<design>_buckle_nz<nz>.dat and
<design>_static_nz<nz>.dat. Meshes: nz 150 -> (nxf, nyw) = (4, 4); nz 300 -> (6, 6).
Usage (project root): python3 scripts/diag_v4_mode.py <design> [nz=150] [modes e.g. 1,2]
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_v4_shell as gen
from run_v4_buckle import KEY_U, read_blocks
from run_v4_static import KEY_S, read_block

FOLDER = os.path.join("simulation", "v4_shell")
MESH = {150: (4, 4), 300: (6, 6)}


def main(name, nz, modes):
    d = gen.DESIGNS[name]
    nxf, nyw = MESH[nz]
    m = gen.build(d, nz, nxf, nyw)
    co = np.array(m["coords"])
    dat = os.path.join(FOLDER, "%s_buckle_nz%d.dat" % (name, nz))
    blocks = read_blocks(dat, KEY_U, 1, 3)
    print("design %s, nz %d: %d nodes, %d displacement blocks in %s" % (name, nz, len(co), len(blocks), os.path.basename(dat)))
    for k in modes:
        u = np.zeros((len(co), 3))
        for r in blocks[k - 1]:
            u[int(r[0]) - 1] = r[1:4]
        mag = np.linalg.norm(u, axis=1)
        umax = mag.max()
        order = np.argsort(-mag)[:12]
        print("\nmode %d: max |u| %.4e (normalised to 1 below)" % (k, umax))
        print("   node       x        y        z     ux/umax  uy/umax  uz/umax  |u|/umax")
        for i in order:
            print("  %6d %8.3f %8.3f %8.2f  %8.4f %8.4f %8.4f  %8.4f" % (i + 1, co[i, 0], co[i, 1], co[i, 2], *(u[i] / umax), mag[i] / umax))
        for frac in (0.5, 0.1, 0.01):
            sel = mag >= frac * umax
            print("  nodes with |u| >= %.2f max: %d (z from %.1f to %.1f mm)" % (frac, sel.sum(), co[sel, 2].min(), co[sel, 2].max()))
    dat_s = os.path.join(FOLDER, "%s_static_nz%d.dat" % (name, nz))
    s = read_block(dat_s, KEY_S, 2, 6)
    per = {}
    for r in s:
        per.setdefault(int(r[0]), []).append(r[2:5])
    nweb = len(m["web"])
    print("\ntop-flange prestress (static run, limit load) in the last rows before the tip [MPa]")
    print("   row   z_mid   mean sxx   mean syy   mean szz   max|sxx|   max|syy|")
    for ez in range(nz - 8, nz):
        first = nweb + 1 + ez * 2 * nxf
        vals = np.array([v for e in range(first, first + nxf) for v in per[e]])
        zm = 0.5 * (m["z_of"](2 * ez) + m["z_of"](2 * ez + 2))
        print("  %4d %7.2f %10.3f %10.3f %10.3f %10.3f %10.3f" % (ez, zm, *vals.mean(axis=0), np.abs(vals[:, 0]).max(), np.abs(vals[:, 1]).max()))


if __name__ == "__main__":
    name = sys.argv[1]
    nz = int(sys.argv[2]) if len(sys.argv) > 2 else 150
    modes = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else [1, 2]
    main(name, nz, modes)
