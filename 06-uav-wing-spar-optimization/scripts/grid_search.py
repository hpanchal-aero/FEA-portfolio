"""V5 brute-force grid over the Project 06 design space (Amendments 24, 26).

Usage (run from the project root):
  python3 scripts/grid_search.py <material> [limit|full] [basis]
material: Al2024T3, Al7075T6 or Ti6Al4V; basis typ (default) or min.
With limit (an integer) only that many designs, evenly strided through the grid, are
evaluated and nothing is saved (timing and sanity test). Without limit the full grid is
evaluated and saved to results/v5_grid_<material>_<basis>_N0-10.npz (not committed: large).
Environment variable P06_LTB_CREDIT (Amendment 50, sensitivity study): when not 1.0 the output name carries the
suffix _ltb<credit> (results/v5_grid_<material>_<basis>_ltb<credit>_N0-10.npz) so that the default results are
never overwritten.
Grid: tw 0.5 to 3 step 0.25 (11), bc 6 to 20 step 2 (8), tcr and tct 1 to 5 step 0.5 (9 each),
xc 0.20 to 0.40 step 0.05 (5), n_ribs 0 to 10 (11; widened from 2 to 10 by D11, Amendment 26):
392,040 designs per material, 1,176,120 for three materials.
"""
import itertools
import multiprocessing as mp
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate as ev

TW = np.round(np.arange(0.5, 3.0 + 1e-9, 0.25), 6)
BC = np.arange(6.0, 20.0 + 1e-9, 2.0)
TC = np.arange(1.0, 5.0 + 1e-9, 0.5)
XC = np.round(np.arange(0.20, 0.40 + 1e-9, 0.05), 6)
NR = np.arange(0, 11)
COLS = ["valid", "feasible", "unverified", "mass", "mass_spar", "mass_rib", "defl", "max_vm",
        "m_stress", "m_defl", "m_web", "m_cap", "m_ltb"]
BIND = ["stress", "deflection", "web", "cap", "ltb"]


def _work(args):
    row, material, basis = args
    x = dict(tw=row[0], bc=row[1], tcr=row[2], tct=row[3], xc=row[4], n_ribs=int(row[5]))
    r = ev.evaluate(x, material, basis)
    if not r["valid"]:
        return [0.0, 0.0, 0.0] + [np.nan] * 10
    m = r["margins"]
    return [1.0, float(r["feasible"]), float(r["unverified"]), r["mass_g"], r["mass_spar_g"], r["mass_rib_g"],
            r["defl"], r["max_vm"], m["stress"], m["deflection"], m["web"], m["cap"], m["ltb"]]


def design_array():
    return np.array(list(itertools.product(TW, BC, TC, TC, XC, NR)), dtype=float)


def run(material, limit=None, basis="typ"):
    X = design_array()
    if limit is not None:
        X = X[np.linspace(0, len(X) - 1, int(limit)).astype(int)]
    t0 = time.time()
    with mp.Pool(os.cpu_count()) as pool:
        Y = np.array(pool.map(_work, [(r, material, basis) for r in X], chunksize=500))
    dt = time.time() - t0
    return X, Y, dt


def summary(X, Y, dt, material, basis):
    c = {k: i for i, k in enumerate(COLS)}
    n = len(X)
    valid = Y[:, c["valid"]] == 1.0
    unver = Y[:, c["unverified"]] == 1.0
    feas = Y[:, c["feasible"]] == 1.0
    print("material %s, basis %s, LTB credit %g: %d designs in %.1f s (%.2f ms each, %d cores)" % (
        material, basis, ev.LTB_CREDIT, n, dt, 1000.0 * dt / n * os.cpu_count(), os.cpu_count()))
    print("valid %d, unverified %d, feasible %d (%.2f %%)" % (valid.sum(), (valid & unver).sum(), feas.sum(), 100.0 * feas.sum() / n))
    if feas.sum() == 0:
        print("no feasible design")
        return
    idx = np.where(feas)[0]
    best = idx[np.argmin(Y[idx, c["mass"]])]
    marg = Y[best, c["m_stress"]:c["m_ltb"] + 1]
    print("best feasible mass %.3f g (spar %.3f, ribs %.3f): tw %.2f bc %.0f tcr %.1f tct %.1f xc %.2f N %d" % (
        Y[best, c["mass"]], Y[best, c["mass_spar"]], Y[best, c["mass_rib"]],
        X[best, 0], X[best, 1], X[best, 2], X[best, 3], X[best, 4], X[best, 5]))
    print("  tip deflection %.3f mm, max von Mises %.2f MPa, margins %s, binding %s" % (
        Y[best, c["defl"]], Y[best, c["max_vm"]], np.round(marg, 3), BIND[int(np.argmin(marg))]))
    print("best feasible mass by rib count:")
    for n_r in NR:
        sel = idx[X[idx, 5] == n_r]
        if len(sel):
            b = sel[np.argmin(Y[sel, c["mass"]])]
            print("  N %2d: %8.3f g (spar %8.3f, ribs %7.3f) defl %6.3f ltb margin %.3f" % (
                n_r, Y[b, c["mass"]], Y[b, c["mass_spar"]], Y[b, c["mass_rib"]], Y[b, c["defl"]], Y[b, c["m_ltb"]]))
        else:
            print("  N %2d: no feasible design" % n_r)
    bind = np.argmin(Y[idx][:, c["m_stress"]:c["m_ltb"] + 1], axis=1)
    print("binding constraint among the feasible designs: " +
          ", ".join("%s %d" % (BIND[i], (bind == i).sum()) for i in range(5)))


if __name__ == "__main__":
    material = sys.argv[1]
    limit = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[2] != "full" else None
    basis = sys.argv[3] if len(sys.argv) > 3 else "typ"
    X, Y, dt = run(material, limit, basis)
    summary(X, Y, dt, material, basis)
    if limit is None:
        suffix = "" if ev.LTB_CREDIT == 1.0 else "_ltb%g" % ev.LTB_CREDIT
        out = os.path.join("results", "v5_grid_%s_%s%s_N0-10.npz" % (material, basis, suffix))
        np.savez_compressed(out, X=X, Y=Y, cols=np.array(COLS))
        print("saved %s (%d bytes)" % (out, os.path.getsize(out)))
