"""V5 continuous optimizer for the Project 06 design space (Amendment 27).

For each material and each rib count N = 0..10, differential evolution (scipy) over the five
continuous variables (tw, bc, tcr, tct, xc) within the bounds minimizes spar + rib mass with
a penalty on constraint violation (margins below MARGIN_TARGET, the D10 domain, verified-range
flags). The tasks (material, N, seed) run in parallel, each differential evolution serial and
deterministic for its seed. The best strictly feasible design over N and seeds is the optimum
of the material; it is re-evaluated with evaluate().

Revision (Amendment 31): each (material, N, seed) task runs RESTARTS independent differential-evolution
runs (population POP_PROD x 5) with seeds seed*100 + k and keeps the best penalized objective; the penalty
weight is PENALTY = 1e4 g per unit violation (1e3 let N = 10 end infeasible). The first version (POP 20, one
run, PENALTY 1e3) produced results/v5_optimizer_typ.txt and failed check (b); the diagnostic scripts
diag_seeds.py and sweep_pop.py (Amendments 28-30) used POP and PENALTY 1e3 of that version.

Usage (project root):
  python3 scripts/optimize.py [Al2024T3 Al7075T6 Ti6Al4V] [seeds=3] [twmin=0.5] [tcmin=1.0] [basis=typ] [pop=40] [restarts=3]
Checks (Amendment 27): (a) optimum within 0.5 % above the grid optimum (grid: results/
v5_grid_<material>_typ_N0-10.npz, only for twmin = 0.5, tcmin = 1.0, basis typ) and strictly
feasible; (b) the optimum masses of the seeds agree within 0.3 %; (c) no feasible design with
more than 0.1 % less mass among 4000 random designs within +-1 % of each variable at the optimum.
Sensitivity study (Amendment 53): with the environment variable P06_LTB_CREDIT not 1.0 the grid used by
check (a) is the credit-suffixed file written by grid_search.py (v5_grid_<material>_typ_ltb<credit>_N0-10.npz).
"""
import multiprocessing as mp
import os
import sys
import time

import numpy as np
from scipy.optimize import differential_evolution

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beam
import evaluate as ev
import ltb_design as ltbd

MARGIN_TARGET = 1.0005   # aim slightly inside the constraints so the result is strictly feasible
PENALTY = 1.0e4          # g per unit of violation (Amendment 31; first version 1e3)
POP = 20                 # legacy population multiplier of the first version (used by diag_seeds.py)
POP_PROD = 40            # production population multiplier (population = POP_PROD * 5 individuals)
RESTARTS = 3             # independent DE restarts per (material, N, seed)
MAXITER = 400
NAMES = ["tw", "bc", "tcr", "tct", "xc"]


def make_bounds(twmin=0.5, tcmin=1.0):
    return [(twmin, 3.0), (6.0, 20.0), (tcmin, 5.0), (tcmin, 5.0), (0.20, 0.40)]


def _hs_max(xc, tcr, tct):
    h_root = 2.0 * beam.naca0012_half_thickness(xc) * beam.C_ROOT
    h_tip = 2.0 * beam.naca0012_half_thickness(xc) * beam.C_TIP
    return max(h_root - tcr, h_tip - tct)


def objective(v, n, material, basis):
    x = dict(tw=v[0], bc=v[1], tcr=v[2], tct=v[3], xc=v[4], n_ribs=n)
    r = ev.evaluate(x, material, basis)
    if not r["valid"]:
        return 1.0e6
    viol = sum(max(0.0, MARGIN_TARGET - m) for m in r["margins"].values())
    a = beam.SPAN / (n + 1)
    viol += max(0.0, max(v[2], v[3]) / v[1] - ltbd.TB_DOMAIN_MAX) / ltbd.TB_DOMAIN_MAX
    viol += max(0.0, ltbd.LENGTH_RATIO_MIN * _hs_max(v[4], v[2], v[3]) / a - 1.0)
    if r["flags"]:
        viol += 1.0
    return r["mass_g"] + PENALTY * viol


def _task(args):
    material, n, seed, bounds, basis, pop, restarts = args
    runs = []
    for k in range(restarts):
        res = differential_evolution(objective, bounds, args=(n, material, basis), popsize=pop, maxiter=MAXITER,
                                     tol=1e-8, seed=seed * 100 + k, polish=False, updating="immediate", workers=1)
        runs.append(([float(t) for t in res.x], float(res.fun), int(res.nfev)))
    return material, n, seed, runs


def optimize(materials, seeds, bounds, basis, pop, restarts):
    tasks = [(m, n, s, bounds, basis, pop, restarts) for m in materials for n in range(0, 11) for s in seeds]
    with mp.Pool(os.cpu_count()) as pool:
        out = pool.map(_task, tasks, chunksize=1)
    results = {}
    trapped = {m: [0, 0] for m in materials}
    for material, n, seed, runs in out:
        evals = [ev.evaluate(dict(zip(NAMES, x), n_ribs=n), material, basis) for x, fun, nfev in runs]
        i_best = int(np.argmin([fun for x, fun, nfev in runs]))
        results[(material, n, seed)] = (evals[i_best], sum(r[2] for r in runs))
        for q in evals:     # informational: restarts that ended infeasible or more than 0.3 % heavier than the kept one
            trapped[material][1] += 1
            if (not q["feasible"]) != (not evals[i_best]["feasible"]) or (q["feasible"] and q["mass_g"] > evals[i_best]["mass_g"] * 1.003):
                trapped[material][0] += 1
    return results, trapped


def grid_best(material, basis="typ"):
    suffix = "" if ev.LTB_CREDIT == 1.0 else "_ltb%g" % ev.LTB_CREDIT
    d = np.load(os.path.join("results", "v5_grid_%s_%s%s_N0-10.npz" % (material, basis, suffix)))
    X, Y, cols = d["X"], d["Y"], list(d["cols"])
    feas = Y[:, cols.index("feasible")] == 1.0
    i = np.where(feas)[0][np.argmin(Y[feas, cols.index("mass")])]
    return float(Y[i, cols.index("mass")]), X[i]


def local_check(r, material, basis, bounds, n_samples=4000, seed=7):
    """Count feasible designs with more than 0.1 % less mass in a +-1 % box around the optimum."""
    rng = np.random.default_rng(seed)
    v0 = np.array([r[k] for k in NAMES])
    lo = np.array([b[0] for b in bounds])
    hi = np.array([b[1] for b in bounds])
    better = 0
    for _ in range(n_samples):
        v = np.clip(v0 * (1.0 + rng.uniform(-0.01, 0.01, 5)), lo, hi)
        q = ev.evaluate(dict(zip(NAMES, v), n_ribs=r["n_ribs"]), material, basis)
        if q["feasible"] and q["mass_g"] < r["mass_g"] * 0.999:
            better += 1
    return better


if __name__ == "__main__":
    kv = dict(a.split("=") for a in sys.argv[1:] if "=" in a)
    mats = [a for a in sys.argv[1:] if "=" not in a] or ["Al2024T3", "Al7075T6", "Ti6Al4V"]
    n_seeds = int(kv.get("seeds", 3))
    twmin = float(kv.get("twmin", 0.5))
    tcmin = float(kv.get("tcmin", 1.0))
    basis = kv.get("basis", "typ")
    pop = int(kv.get("pop", POP_PROD))
    restarts = int(kv.get("restarts", RESTARTS))
    bounds = make_bounds(twmin, tcmin)
    seeds = list(range(1, n_seeds + 1))
    t0 = time.time()
    results, trapped = optimize(mats, seeds, bounds, basis, pop, restarts)
    print("optimizer: %d materials x 11 rib counts x %d seeds x %d restarts, population %d, penalty %g, in %.0f s (%d cores); bounds tw >= %.2f, cap >= %.2f, basis %s, LTB credit %g" % (
        len(mats), n_seeds, restarts, pop, PENALTY, time.time() - t0, os.cpu_count(), twmin, tcmin, basis, ev.LTB_CREDIT))
    ok_all = True
    for material in mats:
        print("material %s" % material)
        print("   N  mass[g]  spar[g]  ribs[g]    tw      bc    tcr    tct     xc  defl[mm] vonMises  margins(stress defl web cap ltb)   seeds feasible")
        best = None
        opt_by_seed = {s: None for s in seeds}
        for n in range(0, 11):
            cand = [(results[(material, n, s)][0], s) for s in seeds]
            feas = [(r, s) for r, s in cand if r["feasible"]]
            for r, s in feas:
                if opt_by_seed[s] is None or r["mass_g"] < opt_by_seed[s]["mass_g"]:
                    opt_by_seed[s] = r
            if feas:
                r, s = min(feas, key=lambda t: t[0]["mass_g"])
                m = r["margins"]
                print("  %2d %8.3f %8.3f %8.3f %6.3f %7.3f %6.3f %6.3f %6.3f %8.3f %8.2f  %s  %d/%d" % (
                    n, r["mass_g"], r["mass_spar_g"], r["mass_rib_g"], r["tw"], r["bc"], r["tcr"], r["tct"], r["xc"],
                    r["defl"], r["max_vm"], np.round([m[k] for k in ("stress", "deflection", "web", "cap", "ltb")], 3), len(feas), len(seeds)))
                if best is None or r["mass_g"] < best["mass_g"]:
                    best = r
            else:
                print("  %2d no strictly feasible design found" % n)
        masses = [r["mass_g"] for r in opt_by_seed.values() if r is not None]
        spread = (max(masses) - min(masses)) / min(masses) if len(masses) == len(seeds) else float("nan")
        line = "  optimum %.3f g at N %d, binding %s; seed spread %.3f %%" % (best["mass_g"], best["n_ribs"], best["binding"], 100.0 * spread)
        ok_b = spread <= 0.003
        ok_c = local_check(best, material, basis, bounds) == 0
        ok_a = True
        if twmin == 0.5 and tcmin == 1.0 and basis == "typ":
            gmass, gx = grid_best(material)
            rel = best["mass_g"] / gmass - 1.0
            ok_a = best["feasible"] and rel <= 0.005
            line += "; grid optimum %.3f g (N %d), optimizer vs grid %+.3f %%" % (gmass, int(gx[5]), 100.0 * rel)
        print(line)
        print("  restarts ended infeasible or >0.3 %% heavier than the kept restart (informational): %d of %d" % tuple(trapped[material]))
        print("  checks: (a) vs grid %s  (b) seeds %s  (c) local optimality %s" % (
            "ok" if ok_a else "FAIL", "ok" if ok_b else "FAIL", "ok" if ok_c else "FAIL"))
        ok_all = ok_all and ok_a and ok_b and ok_c
    print("RESULT: %s" % ("PASS" if ok_all else "FAIL"))
