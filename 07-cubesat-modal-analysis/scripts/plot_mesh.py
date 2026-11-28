#!/usr/bin/env python3
"""
Plot a Project 07 mesh (.inp written by mesh_cubesat.py) to PNG files with PyVista, off screen.

Run from the project root with the system interpreter:

    /usr/bin/python3 scripts/plot_mesh.py mesh/A_t2mm_h3_hr1.inp

Writes figures/<name>_exterior.png, <name>_cut.png and <name>_rods.png.
"""
import os
import sys

import numpy as np
import pyvista as pv

pv.OFF_SCREEN = True
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
ALUMINIUM, STEEL = 0, 1


def read_inp(path):
    ids, xyz = [], []
    elems = {}
    mode, cur = None, None
    with open(path) as f:
        for line in f:
            s = line.strip()
            if not s or s.startswith("**"):
                continue
            if s.startswith("*"):
                parts = [p.strip() for p in s.split(",")]
                key = parts[0].upper()
                if key == "*NODE":
                    mode = "node"
                elif key == "*ELEMENT":
                    mode = "elem"
                    for p in parts[1:]:
                        k, _, v = p.partition("=")
                        if k.strip().upper() == "ELSET":
                            cur = v.strip()
                    elems.setdefault(cur, [])
                else:
                    mode = None
                continue
            vals = [v.strip() for v in s.split(",") if v.strip()]
            if mode == "node":
                ids.append(int(vals[0]))
                xyz.append([float(v) for v in vals[1:4]])
            elif mode == "elem":
                elems[cur].append([int(v) for v in vals[1:11]])
    return np.array(ids), np.array(xyz), elems


def build_grid(path):
    ids, xyz, elems = read_inp(path)
    order = np.argsort(ids)
    ids, xyz = ids[order], xyz[order]
    conn, material = [], []
    for name, code in (("ALUMINIUM", ALUMINIUM), ("STEEL", STEEL)):
        rows = np.array(elems.get(name, []), dtype=np.int64).reshape(-1, 10)
        conn.append(np.searchsorted(ids, rows))
        material.append(np.full(len(rows), code))
    conn = np.vstack(conn)
    material = np.concatenate(material)
    cells = np.hstack([np.full((len(conn), 1), 10, dtype=np.int64), conn]).ravel()
    celltypes = np.full(len(conn), int(pv.CellType.QUADRATIC_TETRA), dtype=np.uint8)
    grid = pv.UnstructuredGrid(cells, celltypes, xyz)
    grid.cell_data["material"] = material
    return grid


def shot(mesh, path, eye, title, edges=True):
    pl = pv.Plotter(off_screen=True, window_size=(1600, 1100))
    pl.set_background("white")
    pl.add_mesh(mesh, scalars="material", cmap=["#8fa3ad", "#d9822b"], clim=[0, 1], n_colors=2,
                show_edges=edges, edge_color="#333333", line_width=0.3, show_scalar_bar=False)
    pl.add_text(title, font_size=12, color="black")
    pl.camera_position = [eye, (0.0, 0.0, 0.0), (0.0, 0.0, 1.0)]
    pl.screenshot(path)
    pl.close()
    print("written:", path)


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    inp = sys.argv[1]
    name = os.path.splitext(os.path.basename(inp))[0]
    grid = build_grid(inp)
    print("cells %d, points %d" % (grid.n_cells, grid.n_points))
    print("bounds x %.3f..%.3f, y %.3f..%.3f, z %.3f..%.3f" % grid.bounds)
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    label = "%s | %d nodes | %d quadratic tetrahedra" % (name, grid.n_points, grid.n_cells)

    shot(grid, os.path.join(ROOT, "figures", name + "_exterior.png"),
         (260.0, -260.0, 180.0), label + " | exterior")

    half = grid.clip(normal=(0.0, 1.0, 0.0), origin=(0.0, 0.0, 0.0))
    ymid = 0.5 * (half.bounds[2] + half.bounds[3])
    print("cutaway keeps y from %.3f to %.3f" % (half.bounds[2], half.bounds[3]))
    eye_y = 330.0 if ymid < 0 else -330.0
    shot(half, os.path.join(ROOT, "figures", name + "_cut.png"),
         (60.0, eye_y, 120.0), label + " | cut at y = 0")

    rods = grid.extract_cells(np.where(grid.cell_data["material"] == STEEL)[0])
    print("rod cells %d" % rods.n_cells)
    shot(rods, os.path.join(ROOT, "figures", name + "_rods.png"),
         (170.0, -170.0, 110.0), label + " | tie rods only")


if __name__ == "__main__":
    main()
