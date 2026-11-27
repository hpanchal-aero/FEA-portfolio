"""V3b (web shear), thickness sweeps (Amendments 9 and 10): CalculiX *BUCKLE of
simply supported shear panels (hw = 30 mm) against
tau_cr = local_buckling.tau_cr_web / (1 + C (tw/hw)^2),
lengths a = 200, 100 and 40 mm, meshes ny = 6 and 12.
Pass: in the cases with a/hw >= 2.8 (a = 200 and 100 mm) the finer mesh is
within 5 % of the formula and the two meshes within 2 %. The a = 40 mm cases
(a/hw = 1.33) are listed but not counted.
Usage (from simulation/v3b): python3 ../../scripts/run_v3b_web_t.py <C> <tw1,tw2,...>
  D6 (Amendment 9):  run_v3b_web_t.py 0 1.2,1.5,2.25
  D7 (Amendment 10): run_v3b_web_t.py 14 1.0,1.875,3.0
Environment variable CCX overrides the solver path.
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import gen_v3b_web as gen
import local_buckling as lb
from run_v3b_web import parse_factors

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
LENGTHS = (200.0, 100.0, 40.0)
MESHES = (6, 12)
COUNTED_MIN_RATIO = 2.8


def run_case(a, ny, tw):
    job = "webt_t%03d_a%d_ny%d" % (round(100 * tw), round(a), ny)
    gen.write(a, ny, job + ".inp", tw)
    with open(job + ".log", "w") as log:
        rc = subprocess.run([CCX, job], stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError("ccx exit code %d for %s" % (rc, job))
    return parse_factors(job + ".dat")


if __name__ == "__main__":
    C = float(sys.argv[1])
    THICKNESSES = [float(x) for x in sys.argv[2].split(",")]
    print("C = %g, thicknesses %s" % (C, THICKNESSES))
    print("%6s %6s %6s %4s %12s %12s %9s %9s %s" % ("tw", "tw/hw", "a[mm]", "ny", "FE tau_cr",
                                                    "formula", "FE/f-1[%]", "mesh[%]", ""))
    ok = True
    for tw in THICKNESSES:
        for a in LENGTHS:
            f = float(lb.tau_cr_web(gen.E, gen.NU, tw, gen.HW, a)) / (1.0 + C * (tw / gen.HW)**2)
            fe = {ny: min(x for x in run_case(a, ny, tw) if x > 0.0) for ny in MESHES}
            fine, coarse = fe[MESHES[1]], fe[MESHES[0]]
            d_mesh = 100.0 * (coarse - fine) / fine
            case_ok = abs(fine / f - 1.0) <= 0.05 and abs(d_mesh) <= 2.0
            counted = a / gen.HW >= COUNTED_MIN_RATIO
            if counted:
                ok = ok and case_ok
            for ny in MESHES:
                last = ny == MESHES[1]
                tag = ("ok" if case_ok else "FAIL") if last else ""
                if last and not counted:
                    tag = (tag + " (not counted)")
                print("%6.2f %6.3f %6.0f %4d %12.4f %12.4f %9.3f %9.3f %s" % (
                    tw, tw / gen.HW, a, ny, fe[ny], f, 100.0 * (fe[ny] / f - 1.0),
                    d_mesh if last else float("nan"), tag))
    print("\ncriteria (a/hw >= 2.8): finer mesh within 5 % of the formula; ny 6 vs ny 12 within 2 %")
    print("RESULT:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
