#!/usr/bin/env python3
"""
Mode-shape figure for a Project 07 case (PyVista, off screen).

    /usr/bin/python3 scripts/plot_modes.py <case> <mesh .inp>
        e.g. A_t2mm_h3_hr1_fixed_b8 mesh/A_t2mm_h3_hr1.inp

Four panels: payload lateral (first mode of the pair), payload z-torsion, payload axial, and the lowest mode
that is not payload-controlled ('other', see variant_table.py). The three payload modes are cut at y = 0 so the
rods are visible; the fourth is drawn from outside. Each shape is the CalculiX displacement normalised so the
largest nodal displacement is 1, drawn with a 10 mm warp; colour is |u| / max|u|; the grey lines are the
undeformed outline. Needs results/modes_<case>.csv and simulation/<case>/<case>.frd.
Writes figures/modes_<case>.png.
"""
import os
import sys

import numpy as np
import pyvista as pv

pv.OFF_SCREEN = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from modes_summary import read_frd  # noqa: E402
from plot_mesh import build_grid, read_inp  # noqa: E402
from variant_table import classify, load, pick  # noqa: E402

WARP_MM = 10.0
VIEW_OUT = [(260.0, -260.0, 180.0), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]    # outside, from -y and +x
VIEW_CUT = [(260.0, 260.0, 180.0), (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]    # inside, looking at the y = 0 cut from +y


def mode_fields(case, grid, mesh_inp):
    """Displacements of every mode at the mesh nodes, in the node order of the grid."""
    frd = os.path.join(ROOT, "simulation", case, case + ".frd")
    fid, fxyz, fdisp = read_frd(frd)
    ids, _, _ = read_inp(mesh_inp)
    ids = np.sort(ids)
    order = np.argsort(fid)
    fid_s = fid[order]
    idx = np.searchsorted(fid_s, ids)
    if idx.max() >= len(fid_s) or not np.array_equal(fid_s[idx], ids):
        raise SystemExit("ABORT: not every mesh node is present in the .frd file")
    sel = order[idx]
    if not np.allclose(fxyz[sel], grid.points, atol=1e-3):
        raise SystemExit("ABORT: .frd node coordinates do not match the mesh")
    return fdisp[:, sel, :]


def choose(case):
    rows = load(case)
    cls = classify(rows)
    freq = {int(r["mode"]): r["f_Hz"] for r in rows}
    spec = []
    for t, label in (("lateral", "payload lateral"), ("torsion", "payload z-torsion"),
                     ("axial", "payload axial"), ("other", "lowest structure-controlled mode")):
        p = pick(cls, t)
        if p is None:
            raise SystemExit("ABORT: no %s mode found for %s" % (t, case))
        spec.append((t, label, p[1][0], freq[p[1][0]]))
    return spec


def panel(pl, grid, u, title, cut, scalar_bar):
    mag = np.linalg.norm(u, axis=1)
    g = grid.copy()
    g.point_data["disp"] = u / mag.max()
    g.point_data["mag"] = mag / mag.max()
    w = g.warp_by_vector("disp", factor=WARP_MM)
    edges = grid.extract_surface(algorithm="dataset_surface").extract_feature_edges(feature_angle=40.0)
    if cut:
        w = w.clip(normal=(0.0, 1.0, 0.0), origin=(0.0, 0.0, 0.0), invert=True)
        edges = edges.clip(normal=(0.0, 1.0, 0.0), origin=(0.0, 0.0, 0.0), invert=True)
    pl.add_mesh(w, scalars="mag", cmap="viridis", clim=[0.0, 1.0], show_edges=False,
                show_scalar_bar=scalar_bar,
                scalar_bar_args={"title": " ", "vertical": False, "width": 0.5,
                                 "position_x": 0.25, "position_y": 0.02} if scalar_bar else None)
    pl.add_mesh(edges, color="#555555", line_width=0.6)
    pl.add_text(title, font_size=9, color="black")
    if scalar_bar:
        pl.add_text("colour: displacement / max", position="lower_left",
                    font_size=9, color="black")
    pl.camera_position = VIEW_CUT if cut else VIEW_OUT


def main():
    if len(sys.argv) != 3:
        print(__doc__)
        sys.exit(2)
    case, mesh_inp = sys.argv[1], sys.argv[2]
    grid = build_grid(mesh_inp)
    disp = mode_fields(case, grid, mesh_inp)
    spec = choose(case)
    pl = pv.Plotter(shape=(2, 2), off_screen=True, window_size=(1800, 1300))
    pl.set_background("white")
    for k, (t, label, m, f) in enumerate(spec):
        pl.subplot(k // 2, k % 2)
        cut = t != "other"
        title = "%s: mode %d, %.1f Hz, %s (%s)" % (case, m, f, label, "cut at y = 0" if cut else "exterior")
        panel(pl, grid, disp[m - 1], title, cut, k == 3)
        print("mode %d: %.1f Hz, %s" % (m, f, label))
    out = os.path.join(ROOT, "figures", "modes_%s.png" % case)
    pl.screenshot(out)
    pl.close()
    print("written:", out)


if __name__ == "__main__":
    main()
