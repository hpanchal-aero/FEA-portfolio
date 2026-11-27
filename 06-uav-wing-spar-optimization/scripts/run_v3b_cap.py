"""V3b (cap outstand): CalculiX *BUCKLE of one-free-edge compression strips
against the closed form (local_buckling.sigma_cr_outstand). Strip b = 10 mm,
t = 1 mm, lengths a = 200, 100, 40 mm, two meshes (ny = 4 and 8). Pass
criteria: docs/specification.md, Amendment 5 (finer mesh within 5 % of the
formula, the two meshes within 2 % of each other).
Run from simulation/v3b. Environment variable CCX overrides the solver path.
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import gen_v3b_cap as gen
import local_buckling as lb
from run_v3b_web import parse_factors

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
LENGTHS = (200.0, 100.0, 40.0)
MESHES = (4, 8)


def run_case(a, ny):
    job = "cap_a%d_ny%d" % (round(a), ny)
    gen.write(a, ny, job + ".inp")
    with open(job + ".log", "w") as log:
        rc = subprocess.run([CCX, job], stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError("ccx exit code %d for %s" % (rc, job))
    return parse_factors(job + ".dat")


if __name__ == "__main__":
    print("%6s %4s %12s %12s %9s %9s %s" % ("a[mm]", "ny", "FE sig_cr", "formula", "FE/f-1[%]", "mesh[%]", ""))
    ok = True
    for a in LENGTHS:
        f_formula = float(lb.sigma_cr_outstand(gen.E, gen.NU, gen.T, gen.B, a))
        fe = {}
        for ny in MESHES:
            fe[ny] = min(x for x in run_case(a, ny) if x > 0.0)
        fine, coarse = fe[MESHES[1]], fe[MESHES[0]]
        e_fine = 100.0 * (fine / f_formula - 1.0)
        d_mesh = 100.0 * (coarse - fine) / fine
        case_ok = abs(e_fine) <= 5.0 and abs(d_mesh) <= 2.0
        ok = ok and case_ok
        for ny in MESHES:
            print("%6.0f %4d %12.4f %12.4f %9.3f %9.3f %s" % (
                a, ny, fe[ny], f_formula, 100.0 * (fe[ny] / f_formula - 1.0),
                d_mesh if ny == MESHES[1] else float("nan"),
                "ok" if case_ok and ny == MESHES[1] else ("FAIL" if ny == MESHES[1] else "")))
    print("\ncriteria: finer mesh within 5 % of the formula; coarse vs fine within 2 %")
    print("RESULT:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
