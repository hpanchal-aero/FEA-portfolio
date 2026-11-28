#!/usr/bin/env python3
"""
Check the C3D10 node order written by mesh_cubesat.py, independent of the solver.

CalculiX/Abaqus C3D10: mid-edge nodes 5..10 lie on edges 1-2, 2-3, 3-1, 1-4, 2-4, 3-4.
For every element the distance of each mid node from the midpoint of its two corner nodes
is divided by the edge length (d). Straight edges give d = 0. Gmsh places mid nodes of
boundary edges on the curved geometry, so curved edges give d > 0; for a circular arc of
at most 90 degrees d <= (sqrt(2) - 1) / 2 = 0.20711.

Criteria (revised after the first run, whose criteria were badly designed; see report):
  (a) as written: every d <= 0.20715
  (b) the two columns affected by the Gmsh -> Abaqus swap (mid nodes 9 and 10):
      as-written median d < 0.001 and unswapped median d > 0.3
  (c) elements where the as-written total d is below the unswapped total d: >= 99.9 %
  (d) all corner tetrahedron volumes positive (CalculiX makes the final call)

Usage: /usr/bin/python3 scripts/check_inp_order.py mesh/<name>.inp
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from plot_mesh import read_inp  # noqa: E402

EDGES = [(0, 1), (1, 2), (2, 0), (0, 3), (1, 3), (2, 3)]
ARC90 = 0.20715


def deviations(xyz, conn):
    out = []
    for k, (a, b) in enumerate(EDGES):
        pa, pb, pm = xyz[conn[:, a]], xyz[conn[:, b]], xyz[conn[:, 4 + k]]
        out.append(np.linalg.norm(pm - 0.5 * (pa + pb), axis=1) / np.linalg.norm(pb - pa, axis=1))
    return np.array(out)


def main():
    if len(sys.argv) != 2:
        print(__doc__)
        sys.exit(2)
    ids, xyz, elems = read_inp(sys.argv[1])
    order = np.argsort(ids)
    ids, xyz = ids[order], xyz[order]
    rows = [np.array(v, dtype=np.int64).reshape(-1, 10) for v in elems.values() if len(v)]
    conn = np.searchsorted(ids, np.vstack(rows))
    print("elements %d, nodes %d" % (len(conn), len(ids)))

    d = deviations(xyz, conn)
    d_un = deviations(xyz, conn[:, [0, 1, 2, 3, 4, 5, 6, 7, 9, 8]])

    dmax = d.max()
    med_w, med_u = np.median(d[4:6]), np.median(d_un[4:6])
    better = float(np.mean(d.sum(axis=0) < d_un.sum(axis=0))) * 100.0
    print("(a) as written max d: %.5f (limit %.5f)" % (dmax, ARC90))
    print("(b) mid nodes 9-10 median d: as written %.5f, unswapped %.5f" % (med_w, med_u))
    print("(c) elements better as written than unswapped: %.4f %%" % better)

    p = xyz[conn[:, :4]]
    vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0]) / 6.0
    print("(d) corner volumes: min %.4e mm3, negative %d" % (vol.min(), int((vol <= 0).sum())))

    ok = dmax <= ARC90 and med_w < 0.001 and med_u > 0.3 and better >= 99.9 and (vol > 0).all()
    print("RESULT:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
