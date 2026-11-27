"""V3b (web shear): CalculiX *BUCKLE of simply supported shear panels against
the closed form (local_buckling.tau_cr_web). Panel hw = 30 mm, tw = 0.8 mm,
lengths a = 200, 100, 40 mm, two meshes (ny = 6 and 12). Pass criteria:
docs/specification.md, Amendment 5 (finer mesh within 5 % of the formula,
the two meshes within 2 % of each other).
Run from simulation/v3b. Environment variable CCX overrides the solver path.
"""
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import gen_v3b_web as gen
import local_buckling as lb

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
LENGTHS = (200.0, 100.0, 40.0)
MESHES = (6, 12)


def parse_factors(path):
    """Buckling factors listed in the *.dat file, in the order printed."""
    lines = open(path).read().splitlines()
    start = next(i for i, s in enumerate(lines) if "B U C K L I N G" in s)
    out = []
    for s in lines[start + 1:]:
        m = re.match(r"^\s*(\d+)\s+([-+0-9.]+E[-+]\d+)\s*$", s)
        if m:
            out.append(float(m.group(2)))
        elif out:
            break
    if not out:
        raise RuntimeError("no buckling factors found in " + path)
    return out


def run_case(a, ny):
    job = "web_a%d_ny%d" % (round(a), ny)
    gen.write(a, ny, job + ".inp")
    with open(job + ".log", "w") as log:
        rc = subprocess.run([CCX, job], stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError("ccx exit code %d for %s" % (rc, job))
    return parse_factors(job + ".dat")


if __name__ == "__main__":
    print("%6s %4s %12s %12s %9s %9s %s" % ("a[mm]", "ny", "FE tau_cr", "formula", "FE/f-1[%]", "mesh[%]", ""))
    ok = True
    rows = []
    for a in LENGTHS:
        f_formula = float(lb.tau_cr_web(gen.E, gen.NU, gen.TW, gen.HW, a))
        fe = {}
        for ny in MESHES:
            fe[ny] = min(x for x in run_case(a, ny) if x > 0.0)
        e_fine = 100.0 * (fe[12] / f_formula - 1.0)
        d_mesh = 100.0 * (fe[6] - fe[12]) / fe[12]
        case_ok = abs(e_fine) <= 5.0 and abs(d_mesh) <= 2.0
        ok = ok and case_ok
        for ny in MESHES:
            print("%6.0f %4d %12.4f %12.4f %9.3f %9.3f %s" % (
                a, ny, fe[ny], f_formula, 100.0 * (fe[ny] / f_formula - 1.0),
                d_mesh if ny == 12 else float("nan"), "ok" if case_ok and ny == 12 else ""))
    print("\ncriteria: finer mesh within 5 % of the formula; ny 6 vs ny 12 within 2 %")
    print("RESULT:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
