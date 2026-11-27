"""Seed-reproducibility diagnostic for the two cases that failed check (b) (Amendment 28).

Runs the same differential evolution as optimize.py for seeds 1..6 on (Al7075T6, N 2) and
(Ti6Al4V, N 3) and prints mass, design, feasibility and convergence per seed.
Usage (project root): python3 scripts/diag_seeds.py
"""
import multiprocessing as mp
import os
import sys
import time

from scipy.optimize import differential_evolution

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import optimize as op
import evaluate as ev

CASES = [("Al7075T6", 2), ("Ti6Al4V", 3)]
SEEDS = [1, 2, 3, 4, 5, 6]


def run(a):
    material, n, seed = a
    b = op.make_bounds()
    r = differential_evolution(op.objective, b, args=(n, material, "typ"), popsize=op.POP, maxiter=op.MAXITER,
                               tol=1e-8, seed=seed, polish=False, updating="immediate", workers=1)
    d = dict(zip(op.NAMES, [float(t) for t in r.x]), n_ribs=n)
    q = ev.evaluate(d, material, "typ")
    return material, n, seed, q, int(r.nit), int(r.nfev), r.message, float(r.fun)


if __name__ == "__main__":
    tasks = [(m, n, s) for m, n in CASES for s in SEEDS]
    t0 = time.time()
    with mp.Pool(os.cpu_count()) as p:
        out = p.map(run, tasks, chunksize=1)
    print("seed diagnostic in %.0f s (%d cores)" % (time.time() - t0, os.cpu_count()))
    for m, n, s, q, nit, nfev, msg, fun in out:
        print("%-8s N %d seed %d mass %.3f feas %s obj %.3f tw %.3f bc %.3f tcr %.3f tct %.3f xc %.3f ltbm %.4f nit %d %s" % (
            m, n, s, q["mass_g"], q["feasible"], fun, q["tw"], q["bc"], q["tcr"], q["tct"], q["xc"],
            q["margins"]["ltb"], nit, msg[:40]))
