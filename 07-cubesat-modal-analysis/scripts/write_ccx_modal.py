#!/usr/bin/env python3
"""
Write a CalculiX modal case for a Project 07 mesh (.inp from mesh_cubesat.py).

    /usr/bin/python3 scripts/write_ccx_modal.py mesh/<name>.inp --bc fixed|free
        [--modes 20] [--total-mass 1.33] [--rod-E 193000] [--payload block8|point] [--block A B H]

Writes simulation/<case>/<case>.inp and results/case_<case>.json.
Payload mass = total mass target - structure mass computed from the mesh (exact tet10 volumes).
Payload = point mass at the origin, rigidly tied to the ROD_MID node set (*RIGID BODY).
Units: mm, tonne, s, N, MPa.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from plot_mesh import read_inp  # noqa: E402

RHO = {"ALUMINIUM": 2.7e-9, "STEEL": 8.0e-9}
E_AL, NU_AL = 68900.0, 0.33
NU_SS = 0.29
MASS_ELEMENT_ID = 9000001

A_, B_ = 0.1381966011250105, 0.5854101966249685
GAUSS = np.array([[B_, A_, A_, A_], [A_, B_, A_, A_], [A_, A_, B_, A_], [A_, A_, A_, B_]])


def dn_dl(L):
    """Derivatives of the 10 quadratic tetrahedron shape functions (Abaqus order) w.r.t. L1..L4."""
    l1, l2, l3, l4 = L
    d = np.zeros((10, 4))
    d[0, 0], d[1, 1], d[2, 2], d[3, 3] = 4 * l1 - 1, 4 * l2 - 1, 4 * l3 - 1, 4 * l4 - 1
    d[4, 0], d[4, 1] = 4 * l2, 4 * l1
    d[5, 1], d[5, 2] = 4 * l3, 4 * l2
    d[6, 2], d[6, 0] = 4 * l1, 4 * l3
    d[7, 0], d[7, 3] = 4 * l4, 4 * l1
    d[8, 1], d[8, 3] = 4 * l4, 4 * l2
    d[9, 2], d[9, 3] = 4 * l4, 4 * l3
    return d


def tet10_volumes(xyz, conn):
    """Exact volumes of quadratic tetrahedra (4-point Gauss rule, exact for the quadratic det J)."""
    X = xyz[conn]
    vol = np.zeros(len(conn))
    for L in GAUSS:
        d = dn_dl(L)
        dxi = d[:, 1:4] - d[:, 0:1]
        J = np.einsum("ia,nib->nab", dxi, X)
        vol += np.linalg.det(J) / 24.0
    return vol


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("mesh")
    ap.add_argument("--bc", choices=["fixed", "free"], required=True)
    ap.add_argument("--modes", type=int, default=20)
    ap.add_argument("--total-mass", type=float, default=1.33, help="total mass in kg")
    ap.add_argument("--rod-E", type=float, default=193000.0, help="rod Young's modulus in MPa")
    ap.add_argument("--payload", choices=["block8", "point"], default="block8",
                    help="block8: eight point masses with the inertia of a uniform block; point: one point mass")
    ap.add_argument("--block", type=float, nargs=3, default=[90.0, 90.0, 80.0], metavar=("A", "B", "H"),
                    help="payload block size in mm (x, y, z) for --payload block8")
    args = ap.parse_args()

    mesh = os.path.abspath(args.mesh)
    mname = os.path.splitext(os.path.basename(mesh))[0]
    case = (mname + "_" + args.bc + ("_b8" if args.payload == "block8" else "")).replace(".", "p")
    if abs(args.total_mass - 1.33) > 1e-9:    # other total-mass cases must not overwrite the 1.33 kg baseline
        case += ("_M%gkg" % args.total_mass).replace(".", "p")
    outdir = os.path.join(ROOT, "simulation", case)
    os.makedirs(outdir, exist_ok=True)
    os.makedirs(os.path.join(ROOT, "results"), exist_ok=True)

    ids, xyz, elems = read_inp(mesh)
    order = np.argsort(ids)
    ids, xyz = ids[order], xyz[order]

    stats, structure_t, vmin, nbad = {}, 0.0, np.inf, 0
    for name in ("ALUMINIUM", "STEEL"):
        rows = np.array(elems.get(name, []), dtype=np.int64).reshape(-1, 10)
        if len(rows) == 0:
            continue
        v = tet10_volumes(xyz, np.searchsorted(ids, rows))
        vmin, nbad = min(vmin, float(v.min())), nbad + int((v <= 0).sum())
        m_t = float(v.sum()) * RHO[name]
        structure_t += m_t
        stats[name] = {"elements": len(rows), "volume_mm3": float(v.sum()), "mass_g": m_t * 1e6}
        print("%-9s elements %7d  volume %.1f mm3  mass %.3f g" % (name, len(rows), v.sum(), m_t * 1e6))
    if nbad:
        print("ABORT: %d elements with non-positive volume" % nbad)
        sys.exit(1)

    payload_t = args.total_mass * 1e-3 - structure_t
    if payload_t <= 0:
        print("ABORT: structure mass exceeds the total mass target")
        sys.exit(1)
    print("min element volume %.4e mm3" % vmin)
    print("structure mass %.3f g, payload %.3f g, total %.3f g"
          % (structure_t * 1e6, payload_t * 1e6, (structure_t + payload_t) * 1e6))

    ref, rot = int(ids.max()) + 1, int(ids.max()) + 2
    rel = os.path.relpath(mesh, outdir)
    if args.payload == "point":
        rb_set = "ROD_MID"
        payload_lines = ["*NODE", "%d, 0., 0., 0." % ref, "%d, 0., 0., 0." % rot,
                         "*ELEMENT, TYPE=MASS, ELSET=PAYLOAD", "%d, %d" % (MASS_ELEMENT_ID, ref),
                         "*MASS, ELSET=PAYLOAD", "%.10e" % payload_t]
    else:
        rb_set = "PAYLOAD_RB"
        a, b, h = args.block
        k = 2.0 * np.sqrt(3.0)
        pts = [(sx * a / k, sy * b / k, sz * h / k) for sx in (-1, 1) for sy in (-1, 1) for sz in (-1, 1)]
        mass_nodes = [ref + 2 + i for i in range(8)]
        m8 = payload_t / 8.0
        ixx = sum(m8 * (p[1] ** 2 + p[2] ** 2) for p in pts)
        iyy = sum(m8 * (p[0] ** 2 + p[2] ** 2) for p in pts)
        izz = sum(m8 * (p[0] ** 2 + p[1] ** 2) for p in pts)
        print("payload block %.0f x %.0f x %.0f mm, inertia Ixx %.4f Iyy %.4f Izz %.4f t mm2"
              % (a, b, h, ixx, iyy, izz))
        # a node that exists only in a MASS element cannot be a dependent node of *RIGID BODY (CalculiX 2.23,
        # add_bo_st error), so each lumped mass is carried by one tiny dense C3D4 tetrahedron instead
        pa = 0.5  # mm, half-size of the tetrahedron (volume 8 pa^3 / 3)
        v = [(pa, pa, pa), (pa, -pa, -pa), (-pa, pa, -pa), (-pa, -pa, pa)]
        if np.linalg.det(np.array([np.subtract(v[1], v[0]), np.subtract(v[2], v[0]), np.subtract(v[3], v[0])])) < 0:
            v = [v[0], v[1], v[3], v[2]]
        vol = 8.0 * pa ** 3 / 3.0
        tet_nodes, node_lines, elem_lines = [], [], []
        for i, p in enumerate(pts):
            ns = [ref + 2 + 4 * i + j for j in range(4)]
            tet_nodes += ns
            node_lines += ["%d, %.6f, %.6f, %.6f" % (n, p[0] + q[0], p[1] + q[1], p[2] + q[2]) for n, q in zip(ns, v)]
            elem_lines.append("%d, %d, %d, %d, %d" % (MASS_ELEMENT_ID + i, *ns))
        payload_lines = ["*NODE", "%d, 0., 0., 0." % ref, "%d, 0., 0., 0." % rot] + node_lines
        payload_lines += ["*ELEMENT, TYPE=C3D4, ELSET=PAYLOAD"] + elem_lines
        payload_lines += ["*MATERIAL, NAME=PAYLOADDENSE", "*ELASTIC", "1000., 0.3", "*DENSITY", "%.6e" % (m8 / vol),
                          "*SOLID SECTION, ELSET=PAYLOAD, MATERIAL=PAYLOADDENSE"]
        payload_lines += ["*NSET, NSET=PAYLOAD_NODES"] + ["%d" % n for n in tet_nodes]
        payload_lines += ["*NSET, NSET=PAYLOAD_RB", "ROD_MID, PAYLOAD_NODES"]
        print("own inertia of the eight dense tetrahedra: %.2e t mm2 per axis" % (8 * m8 * 2 * pa ** 2 / 5))
    L = [
        "** Project 07 modal case %s" % case,
        "*INCLUDE, INPUT=%s" % rel,
    ] + payload_lines + [
        "*MATERIAL, NAME=AL6061T6",
        "*ELASTIC",
        "%.1f, %.3f" % (E_AL, NU_AL),
        "*DENSITY",
        "%.6e" % RHO["ALUMINIUM"],
        "*MATERIAL, NAME=AISI304",
        "*ELASTIC",
        "%.1f, %.3f" % (args.rod_E, NU_SS),
        "*DENSITY",
        "%.6e" % RHO["STEEL"],
        "*SOLID SECTION, ELSET=ALUMINIUM, MATERIAL=AL6061T6",
        "*SOLID SECTION, ELSET=STEEL, MATERIAL=AISI304",
        "*RIGID BODY, NSET=%s, REF NODE=%d, ROT NODE=%d" % (rb_set, ref, rot),
    ]
    if args.bc == "fixed":
        L += ["*BOUNDARY", "BASE, 1, 3"]
    L += ["*STEP", "*FREQUENCY", "%d" % args.modes, "*NODE FILE", "U", "*END STEP"]
    path = os.path.join(outdir, case + ".inp")
    with open(path, "w") as f:
        f.write("\n".join(L) + "\n")
    print("written:", path)

    info = {
        "case": case, "mesh": os.path.basename(mesh), "bc": args.bc, "modes": args.modes,
        "rod_E_MPa": args.rod_E, "total_mass_kg": args.total_mass,
        "structure_mass_g": structure_t * 1e6, "payload_mass_g": payload_t * 1e6,
        "min_element_volume_mm3": vmin, "sets": stats,
        "payload_model": args.payload, "payload_block_mm": list(args.block),
    }
    with open(os.path.join(ROOT, "results", "case_%s.json" % case), "w") as f:
        json.dump(info, f, indent=2)


if __name__ == "__main__":
    main()
