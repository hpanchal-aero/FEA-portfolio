"""DE population sweep on the two cases that failed seed reproducibility (Amendment 29).

Runs differential evolution (as in optimize.py) with a given population multiplier for seeds
1..n on (Al7075T6, N 2) and (Ti6Al4V, N 3). A run is TRAPPED if its mass exceeds the known
optimum by more than 0.3 % (optima from Amendment 28: 206.643 g and 257.527 g) or it is not feasible.
Usage (project root): python3 scripts/sweep_pop.py <popsize> <n_seeds>
"""
import multiprocessing as mp
import os
import sys
import time

from scipy.optimize import differential_evolution

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import optimize as op
import evaluate as ev

CASES = [("Al7075T6", 2, 206.643), ("Ti6Al4V", 3, 257.527)]


def run(a):
    material, n, seed, pop = a
    r = differential_evolution(op.objective, op.make_bounds(), args=(n, material, "typ"), popsize=pop,
                               maxiter=op.MAXITER, tol=1e-8, seed=seed, polish=False,
                               updating="immediate", workers=1)
    d = dict(zip(op.NAMES, [float(t) for t in r.x]), n_ribs=n)
    q = ev.evaluate(d, material, "typ")
    return material, n, seed, float(q["mass_g"]), bool(q["feasible"])


if __name__ == "__main__":
    pop = int(sys.argv[1])
    n_seeds = int(sys.argv[2])
    t0 = time.time()
    tasks = [(m, n, s, pop) for m, n, _ in CASES for s in range(1, n_seeds + 1)]
    with mp.Pool(os.cpu_count()) as p:
        out = p.map(run, tasks, chunksize=1)
    print("popsize %d, %d seeds per case: %.0f s (%d cores)" % (pop, n_seeds, time.time() - t0, os.cpu_count()))
    total = 0
    for m, n, ref in CASES:
        rows = [o for o in out if o[0] == m]
        trapped = [o for o in rows if (not o[4]) or o[3] > ref * 1.003]
        total += len(trapped)
        print("%s N %d: masses %s" % (m, n, [round(o[3], 3) for o in rows]))
        print("  trapped %d of %d (reference %.3f g)" % (len(trapped), len(rows), ref))
    print("TOTAL trapped %d of %d" % (total, len(out)))
