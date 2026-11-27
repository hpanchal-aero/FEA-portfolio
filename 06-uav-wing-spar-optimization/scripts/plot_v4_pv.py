"""3D PyVista figures of the V4 shell results (Amendments 66 and 67). No solver runs.
Mesh from the .inp (S8R -> VTK quadratic quad, corners first, mid-side nodes after); fields from the buckle .dat:
block 1 = static state at limit load, blocks 2..7 = modes 1..6 (checked in run_v4_buckle.py); lambda from the .dat table.
Usage (project root): python3 scripts/plot_v4_pv.py <design> <static|modeK> [--zc mm] [--span mm] [--amp mm] [--dy mm]
  design: baseline | opt204 | gauge242 | relaxed23 (mesh nz150); zc/span: centre and length of the visible span [mm];
  amp: drawn amplitude of a mode [mm]; dy: vertical shift of the view centre [mm].
Output: figures/fig3d_<design>_<what>[_zoom].png  (_zoom when span < 1000 mm)
"""
import argparse
import os
import sys

import numpy as np
import pyvista as pv

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_v4_buckle import read_blocks, KEY_U

pv.OFF_SCREEN = True
SIM = os.path.join("simulation", "v4_shell")
FIG = "figures"
INK = "#191919"
# classification of mode 1 taken from results/v4_shell_buckle.txt (nz150 table)
CLASS = {("baseline", 1): "LTB (FE classifier)", ("opt204", 1): "local mode near the root (FE classifier); no LTB-type mode in the first 6",
         ("gauge242", 1): "LTB (FE classifier)"}
STATIC_SHOW_MM = 100.0
MODE_SHOW_MM = 40.0


def parse_inp(path):
    nodes, elems, mode = [], [], None
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("**"):
                continue
            if s.startswith("*"):
                u = s.upper()
                if u == "*NODE":
                    mode = "node"
                elif u.startswith("*ELEMENT") and "TYPE=S8R" in u.replace(" ", ""):
                    mode = "elem"
                else:
                    mode = None
                continue
            p = s.replace(",", " ").split()
            if mode == "node":
                nodes.append([float(x) for x in p[:4]])
            elif mode == "elem":
                elems.append([int(x) for x in p[:9]])
    return np.array(nodes), np.array(elems)


def factors(path):
    with open(path) as f:
        lines = f.read().splitlines()
    for i, l in enumerate(lines):
        if "B U C K L I N G" in l:
            out = []
            for l2 in lines[i + 1:]:
                p = l2.split()
                if len(p) == 2 and p[0].isdigit():
                    out.append(float(p[1]))
                elif out and not p:
                    break
            return out
    sys.exit("no buckling factor table in " + path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("design")
    ap.add_argument("what")
    ap.add_argument("--zc", type=float, default=500.0)
    ap.add_argument("--span", type=float, default=1050.0)
    ap.add_argument("--amp", type=float, default=MODE_SHOW_MM)
    ap.add_argument("--dy", type=float, default=None)
    a = ap.parse_args()
    design, what = a.design, a.what
    inp = os.path.join(SIM, "%s_buckle_nz150.inp" % design)
    dat = os.path.join(SIM, "%s_buckle_nz150.dat" % design)
    for p in (inp, dat):
        if not os.path.isfile(p):
            sys.exit("MISSING FILE: " + p)
    nodes, elems = parse_inp(inp)
    ids = nodes[:, 0].astype(int)
    pts = nodes[:, 1:4].copy()
    idx = {n: i for i, n in enumerate(ids)}
    conn = np.array([[idx[n] for n in row[1:9]] for row in elems])
    n_el = len(conn)
    grid = pv.UnstructuredGrid(np.hstack([np.full((n_el, 1), 8), conn]).ravel(), np.full(n_el, 23, dtype=np.uint8), pts)
    lin = pv.UnstructuredGrid(np.hstack([np.full((n_el, 1), 4), conn[:, :4]]).ravel(), np.full(n_el, 9, dtype=np.uint8), pts)
    edges = lin.extract_surface(algorithm="dataset_surface").extract_feature_edges(feature_angle=30, boundary_edges=True, non_manifold_edges=True,
                                                        feature_edges=True, manifold_edges=False)
    lam = factors(dat)
    blocks = read_blocks(dat, KEY_U, 1, 3)
    print("nodes %d, S8R elements %d, displacement blocks %d, lambda %s" % (len(nodes), n_el, len(blocks), " ".join("%.4f" % x for x in lam)))
    if len(blocks) != len(lam) + 1:
        sys.exit("block count %d does not match factors %d + 1" % (len(blocks), len(lam)))
    if what == "static":
        k, label = 0, "static deformed shape at limit load"
    elif what.startswith("mode"):
        k = int(what[4:])
        label = "buckling mode %d, lambda %.4f, %s" % (k, lam[k - 1], CLASS.get((design, k), "mode"))
    else:
        sys.exit("what must be static or modeK")
    rows = blocks[k]
    if len(rows) != len(nodes):
        sys.exit("block has %d rows, mesh has %d nodes" % (len(rows), len(nodes)))
    U = np.zeros((len(nodes), 3))
    for r in rows:
        U[idx[int(r[0])]] = r[1:4]
    mag = np.linalg.norm(U, axis=1)
    imax = int(np.argmax(mag))
    print("%s %s: max |U| %.4f at z = %.1f mm (node %d)" % (design, what, mag.max(), pts[imax, 2], ids[imax]))
    if what == "static":
        scale = STATIC_SHOW_MM / mag.max()
        shown = mag
        bar = "displacement magnitude [mm]"
        title = "%s, shell model: %s; max displacement %.2f mm; deformation drawn x%.1f" % (design, label, mag.max(), scale)
        dy = 0.4 * STATIC_SHOW_MM if a.dy is None else a.dy
    else:
        scale = a.amp
        U = U / mag.max()
        shown = mag / mag.max()
        bar = "relative displacement (max = 1)"
        title = "%s, shell model: %s; shape only, amplitude drawn as %.0f mm" % (design, label, a.amp)
        dy = 0.0 if a.dy is None else a.dy
    warped = grid.copy()
    warped.points = pts + scale * U
    warped["disp"] = shown

    p = pv.Plotter(off_screen=True, window_size=(1800, 600))
    p.set_background("white")
    p.add_mesh(edges, color="#8a8a8a", line_width=1.0)
    p.add_mesh(warped, scalars="disp", cmap="viridis", show_edges=False,
               scalar_bar_args=dict(title=" ", color=INK, vertical=False, position_x=0.62, position_y=0.05, width=0.33, height=0.07,
                                    label_font_size=12))
    p.add_text(bar, position=(1116, 100), font_size=10, color=INK)
    p.add_text(title, position="upper_left", font_size=10, color=INK)
    center = np.array([0.0, dy, a.zc])
    p.camera.focal_point = center
    p.camera.position = center + np.array([700.0, 450.0, 0.0])
    p.camera.up = (0.0, 1.0, 0.0)
    p.camera.parallel_projection = True
    p.camera.parallel_scale = a.span / 5.64
    os.makedirs(FIG, exist_ok=True)
    out = os.path.join(FIG, "fig3d_%s_%s%s.png" % (design, what, "_zoom" if a.span < 1000 else ""))
    p.screenshot(out)
    p.close()
    print("written %s %d bytes" % (out, os.path.getsize(out)))


if __name__ == "__main__":
    main()
