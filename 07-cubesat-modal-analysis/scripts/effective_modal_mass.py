#!/usr/bin/env python3
"""Effective modal mass from CalculiX eigenvectors, own implementation (Project 07, decision D13).

CalculiX's printed effective-modal-mass table is not used (rows permuted relative to the frequency order,
unequal translation totals; see docs/specification.md).

Definition, for a fixed-base model and unit base translation in direction d:
    m_eff,d(mode) = (sum_j m_j phi_jd)^2 / (sum_j m_j |phi_j|^2)
with lumped nodal masses m_j. Eigenvector normalisation cancels.

Lumping: C3D4 nodes get m/4. C3D10 uses HRZ weights (corner 6/216, mid 32/216 of the element mass) derived
from the exact diagonal of the consistent mass matrix; the diagonal is re-derived and asserted below.

Usage:  effective_modal_mass.py CASE [CASE ...]     (CASE = directory name under simulation/)
Outputs results/effective_mass_<CASE>.csv. Cases named v2_rail_* are checked against the closed-form
cantilever values; other cases are checked against the total mass in results/case_<CASE>.json.
Exit status 1 if any check fails.
"""
import csv
import json
import math
import os
import sys
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from modes_summary import read_frd, read_freqs  # noqa: E402

A_, B_ = 0.1381966011250105, 0.5854101966249685
GAUSS = np.array([[B_, A_, A_, A_], [A_, B_, A_, A_], [A_, A_, B_, A_], [A_, A_, A_, B_]])

# V2 closed-form cantilever (Euler-Bernoulli) effective-mass ratios and acceptance
V2_W, V2_L, V2_RHO = 8.5, 113.5, 2.7e-9
V2_REF = (0.6131, 0.1884)
V2_TOL = (0.02, 0.05)
MASS_TOL = 1e-4


def mono(a, b, c, d):
    """Integral of L1^a L2^b L3^c L4^d over a tetrahedron divided by its volume (exact)."""
    f = math.factorial
    return Fraction(6 * f(a) * f(b) * f(c) * f(d), f(a + b + c + d + 3))


def hrz10():
    corner = 4 * mono(4, 0, 0, 0) - 4 * mono(3, 0, 0, 0) + mono(2, 0, 0, 0)   # int N_corner^2 / V
    mid = 16 * mono(2, 2, 0, 0)                                               # int N_mid^2 / V
    assert corner == Fraction(6, 420), corner
    assert mid == Fraction(32, 420), mid
    tot = 4 * corner + 6 * mid
    return np.array([float(corner / tot)] * 4 + [float(mid / tot)] * 6)


def dn_dl(L):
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
    X = xyz[conn]
    vol = np.zeros(len(conn))
    for L in GAUSS:
        d = dn_dl(L)
        dxi = d[:, 1:4] - d[:, 0:1]
        J = np.einsum("ia,nib->nab", dxi, X)
        vol += np.linalg.det(J) / 24.0
    return vol


def parse_inp(path, st=None):
    """Minimal recursive reader: nodes, solid elements per ELSET, densities, section assignments."""
    if st is None:
        st = {"nodes": {}, "elsets": {}, "rho": {}, "section": {}, "skipped": {}}
    base = os.path.dirname(os.path.abspath(path))
    mode = cur_set = cur_type = cur_mat = None
    with open(path) as f:
        for raw in f:
            s = raw.strip()
            if not s or s.startswith("**"):
                continue
            if s.startswith("*"):
                parts = [p.strip() for p in s.split(",")]
                key = parts[0].upper()
                opts = {}
                for p in parts[1:]:
                    k, _, v = p.partition("=")
                    opts[k.strip().upper()] = v.strip()
                mode = None
                if key == "*INCLUDE":
                    parse_inp(os.path.normpath(os.path.join(base, opts["INPUT"])), st)
                elif key == "*NODE":
                    mode = "node"
                elif key == "*ELEMENT":
                    cur_type = opts.get("TYPE", "").upper()
                    cur_set = opts.get("ELSET", "").upper()
                    if cur_type in ("C3D10", "C3D4"):
                        d = st["elsets"].setdefault(cur_set, {"type": cur_type, "conn": []})
                        if d["type"] != cur_type:
                            raise SystemExit("ABORT: element set %s mixes %s and %s" % (cur_set, d["type"], cur_type))
                        mode = "elem"
                    else:
                        st["skipped"][cur_type] = st["skipped"].get(cur_type, 0)
                        mode = "skip"
                elif key == "*MATERIAL":
                    cur_mat = opts["NAME"].upper()
                elif key == "*DENSITY":
                    mode = "density"
                elif key == "*SOLID SECTION":
                    st["section"][opts["ELSET"].upper()] = opts["MATERIAL"].upper()
                continue
            vals = [v.strip() for v in s.split(",") if v.strip()]
            if mode == "node":
                st["nodes"][int(vals[0])] = [float(v) for v in vals[1:4]]
            elif mode == "elem":
                n = 10 if cur_type == "C3D10" else 4
                if len(vals) != n + 1:
                    raise SystemExit("ABORT: %s element line with %d ids: %s" % (cur_type, len(vals) - 1, s[:60]))
                st["elsets"][cur_set]["conn"].append([int(v) for v in vals[1:]])
            elif mode == "skip":
                st["skipped"][cur_type] += 1
            elif mode == "density":
                st["rho"][cur_mat] = float(vals[0])
                mode = None
    return st


def lump(st):
    ids = np.array(sorted(st["nodes"]), dtype=np.int64)
    xyz = np.array([st["nodes"][i] for i in ids])
    m = np.zeros(len(ids))
    w10 = hrz10()
    per_set = {}
    for name, d in st["elsets"].items():
        if name not in st["section"]:
            print("note: element set %s has no *SOLID SECTION, ignored" % name)
            continue
        rho = st["rho"][st["section"][name]]
        conn = np.array(d["conn"], dtype=np.int64)
        rows = np.searchsorted(ids, conn)
        if not np.array_equal(ids[np.minimum(rows, len(ids) - 1)], conn):
            raise SystemExit("ABORT: element set %s references a node that is not defined" % name)
        if d["type"] == "C3D10":
            vol = tet10_volumes(xyz, rows)
            w = w10
        else:
            p = xyz[rows]
            vol = np.einsum("ij,ij->i", np.cross(p[:, 1] - p[:, 0], p[:, 2] - p[:, 0]), p[:, 3] - p[:, 0]) / 6.0
            w = np.full(4, 0.25)
        if (vol <= 0).any():
            raise SystemExit("ABORT: %d non-positive volumes in %s" % (int((vol <= 0).sum()), name))
        em = rho * vol
        for k in range(rows.shape[1]):
            np.add.at(m, rows[:, k], em * w[k])
        per_set[name] = (len(conn), float(em.sum()) * 1e6)
    return ids, m, per_set


def run_case(case):
    sim = os.path.join(ROOT, "simulation", case)
    inp, frd, dat = (os.path.join(sim, case + e) for e in (".inp", ".frd", ".dat"))
    for p in (inp, frd, dat):
        if not os.path.isfile(p):
            raise SystemExit("ABORT: missing %s" % p)
    st = parse_inp(inp)
    ids, m, per_set = lump(st)
    mtot = float(m.sum())
    print("\n=== %s ===" % case)
    for k, (n, g) in per_set.items():
        print("  set %-10s %8d elements  mass %.4f g" % (k, n, g))
    if st["skipped"]:
        print("  skipped element types (no mass): %s" % st["skipped"])
    print("  lumped total mass %.4f g, %d nodes with mass" % (mtot * 1e6, int((m > 0).sum())))

    fids, _, disp = read_frd(frd)
    order = np.argsort(fids)
    sf = fids[order]
    sel = np.where(m > 0)[0]
    j = np.searchsorted(sf, ids[sel])
    if (j >= len(sf)).any() or not np.array_equal(sf[j], ids[sel]):
        raise SystemExit("ABORT: some massive nodes are missing in the .frd")
    phi = disp[:, order[j], :]
    ms = m[sel]
    md = np.einsum("n,mnd->md", ms, phi)
    mg = np.einsum("n,mnd,mnd->m", ms, phi, phi)
    meff = md ** 2 / mg[:, None]
    freqs = read_freqs(dat)
    nm = len(meff)

    out = os.path.join(ROOT, "results", "effective_mass_%s.csv" % case)
    with open(out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["mode", "f_Hz", "meff_x_g", "meff_y_g", "meff_z_g", "frac_x", "frac_y", "frac_z"])
        for i in range(nm):
            g = meff[i] * 1e6
            w.writerow([i + 1, "%.4f" % freqs.get(i + 1, float("nan"))] + ["%.6f" % v for v in g] +
                       ["%.6f" % (meff[i, d] / mtot) for d in range(3)])
    print("  written %s" % os.path.relpath(out, ROOT))
    print("  mode      f_Hz   frac_x   frac_y   frac_z")
    for i in range(nm):
        print("  %4d %9.2f %8.4f %8.4f %8.4f" % (i + 1, freqs.get(i + 1, float("nan")), *(meff[i] / mtot)))
    cum = meff.sum(axis=0) / mtot
    print("  cumulative over %d modes: x %.4f  y %.4f  z %.4f" % (nm, *cum))

    ok = True
    if case.startswith("v2_rail"):
        exact = V2_RHO * V2_W ** 2 * V2_L
        dev = mtot / exact - 1.0
        flag = abs(dev) <= MASS_TOL
        ok &= flag
        print("  CHECK total mass vs rho*W^2*L: %+.3e  %s" % (dev, "PASS" if flag else "FAIL"))
        for (a, b), ref, tol in zip(((0, 2), (2, 4)), V2_REF, V2_TOL):
            for d, dn in enumerate("xy"):
                val = float(meff[a:b, d].sum() / exact)
                flag = abs(val / ref - 1.0) <= tol
                ok &= flag
                print("  CHECK modes %d-%d, %s: %.4f m vs %.4f m (%+.2f %%, tol %.0f %%)  %s" %
                      (a + 1, b, dn, val, ref, 100 * (val / ref - 1.0), 100 * tol, "PASS" if flag else "FAIL"))
    else:
        jp = os.path.join(ROOT, "results", "case_%s.json" % case)
        if os.path.isfile(jp):
            cj = json.load(open(jp))
            expect = (cj["structure_mass_g"] + cj["payload_mass_g"])
            dev = mtot * 1e6 / expect - 1.0
            flag = abs(dev) <= MASS_TOL
            ok &= flag
            print("  CHECK total mass vs case json (%.4f g): %+.3e  %s" % (expect, dev, "PASS" if flag else "FAIL"))
        else:
            print("  note: no case json, total mass not cross-checked")
    return ok


def main():
    if len(sys.argv) < 2:
        raise SystemExit(__doc__)
    ok = True
    for c in sys.argv[1:]:
        ok &= run_case(c)
    print("\nOVERALL: %s" % ("PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
