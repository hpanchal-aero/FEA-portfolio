"""V3b (cap outstand), blind test D5 of Amendment 7: CalculiX *BUCKLE of
one-free-edge compression strips of width b and thickness t against
sigma_cr = [6 (1 - nu) / pi^2 + (b/a)^2] pi^2 E / (12 (1 - nu^2)) (t/b)^2 (1 - 0.72 t/b).
Cases: (b, t) = (10, 0.75), (10, 1.5), (5, 0.5), (5, 0.75) mm; a/b = 20, 10, 4;
ny = 4 and 8; UY restraint on. Pass (Amendment 7): finer-mesh FE within 5 % of
the formula in every case and ny = 4 against ny = 8 within 2 %.
Amendment 8 adds a unit-invariance check: buckling stress / E depends only on
t/b, a/b and nu, so cases with equal t/b and a/b (b = 5 mm, t = 0.75 against
b = 10 mm, t = 1.5) must give identical FE values (relative difference below
1e-6); the case b = 5 mm, t = 0.5 repeats run D1 (t/b = 0.1) and is not blind.
Run from simulation/v3b. Environment variable CCX overrides the solver path.
"""
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import gen_v3b_cap as gen
from run_v3b_web import parse_factors

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
CASES = ((10.0, 0.75), (10.0, 1.5), (5.0, 0.5), (5.0, 0.75))
RATIOS = (20.0, 10.0, 4.0)
MESHES = (4, 8)
SLOPE = 0.72


def formula(a, b, t):
    k0 = 6.0 * (1.0 - gen.NU) / np.pi**2
    pref = np.pi**2 * gen.E / (12.0 * (1.0 - gen.NU**2)) * (t / b)**2
    return pref * (k0 + (b / a)**2) * (1.0 - SLOPE * t / b)


def run_case(a, ny, t, b):
    job = "d5_b%02d_t%03d_a%d_ny%d" % (round(b), round(100 * t), round(a), ny)
    gen.write(a, ny, job + ".inp", t, True, b)
    with open(job + ".log", "w") as log:
        rc = subprocess.run([CCX, job], stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError("ccx exit code %d for %s" % (rc, job))
    return parse_factors(job + ".dat")


if __name__ == "__main__":
    print("%5s %6s %6s %6s %4s %12s %12s %9s %9s %s" % ("b", "t", "t/b", "a", "ny", "FE sig_cr",
                                                          "formula", "FE/f-1[%]", "mesh[%]", ""))
    ok = True
    seen = {}
    for b, t in CASES:
        for r in RATIOS:
            a = r * b
            fe = {ny: min(x for x in run_case(a, ny, t, b) if x > 0.0) for ny in MESHES}
            f = formula(a, b, t)
            fine, coarse = fe[MESHES[1]], fe[MESHES[0]]
            d_mesh = 100.0 * (coarse - fine) / fine
            case_ok = abs(fine / f - 1.0) <= 0.05 and abs(d_mesh) <= 2.0
            ok = ok and case_ok
            for ny in MESHES:
                seen.setdefault((round(t / b, 6), r, ny), []).append((b, fe[ny]))
            for ny in MESHES:
                last = ny == MESHES[1]
                print("%5.1f %6.2f %6.3f %6.0f %4d %12.4f %12.4f %9.3f %9.3f %s" % (
                    b, t, t / b, a, ny, fe[ny], f, 100.0 * (fe[ny] / f - 1.0),
                    d_mesh if last else float("nan"), ("ok" if case_ok else "FAIL") if last else ""))
    print("\nunit-invariance check (equal t/b and a/b, different b):")
    inv_ok = True
    for key, vals in sorted(seen.items()):
        if len(vals) > 1:
            rel = abs(vals[0][1] - vals[1][1]) / vals[0][1]
            good = rel < 1e-6
            inv_ok = inv_ok and good
            print("  t/b %.3f  a/b %2.0f  ny %d  b = %g and %g mm: rel. diff %.2e  %s" % (
                key[0], key[1], key[2], vals[0][0], vals[1][0], rel, "ok" if good else "FAIL"))
    ok = ok and inv_ok
    print("\ncriteria: finer mesh within 5 % of the formula; coarse vs fine within 2 %; invariance below 1e-6")
    print("RESULT:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
