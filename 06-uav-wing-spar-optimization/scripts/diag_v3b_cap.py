"""V3b (cap outstand), diagnostic after run 1: same strip (b = 10 mm) with a
chosen thickness t and the in-plane restraint option. Prints the CalculiX
critical stress against (A) the formula as specified in Amendment 4,
k = 0.456 + (b/a)^2, (B) the same form with the coefficient
6 (1 - nu) / pi^2 = 0.4073 for nu = 0.33, and (C) formula B divided by
(1 + C_SHEAR (t/b)^2), the shear-deformation knock-down of Amendment 6
(C_SHEAR = 7.74, fitted to the t = 1 mm, a = 100 mm, ny = 8 result of run D1).
Diagnostic only: no pass/fail.
Usage (from simulation/v3b): python3 ../../scripts/diag_v3b_cap.py <t_mm> <inplane|free>
"""
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import gen_v3b_cap as gen
import local_buckling as lb
from run_v3b_web import parse_factors

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
LENGTHS = (200.0, 100.0, 40.0)
MESHES = (4, 8)
C_SHEAR = 7.74


def run_case(a, ny, t, inplane):
    job = "capd_t%03d_%s_a%d_ny%d" % (round(100 * t), "ip" if inplane else "free", round(a), ny)
    gen.write(a, ny, job + ".inp", t, inplane)
    with open(job + ".log", "w") as log:
        rc = subprocess.run([CCX, job], stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError("ccx exit code %d for %s" % (rc, job))
    return parse_factors(job + ".dat")


if __name__ == "__main__":
    t = float(sys.argv[1])
    inplane = sys.argv[2] == "inplane"
    pref = np.pi**2 * gen.E / (12.0 * (1.0 - gen.NU**2)) * (t / gen.B)**2
    k0 = 6.0 * (1.0 - gen.NU) / np.pi**2
    print("t = %g mm (t/b = %g), in-plane restraint: %s, k0(nu) = %.4f" % (t, t / gen.B, inplane, k0))
    print("%6s %4s %12s %12s %9s %12s %9s %12s %9s" % ("a[mm]", "ny", "FE sig_cr", "formula A", "FE/A-1[%]",
                                                    "formula B", "FE/B-1[%]", "formula C", "FE/C-1[%]"))
    for a in LENGTHS:
        for ny in MESHES:
            fe = min(x for x in run_case(a, ny, t, inplane) if x > 0.0)
            fa = pref * (0.456 + (gen.B / a)**2)
            fb = pref * (k0 + (gen.B / a)**2)
            fc = fb / (1.0 + C_SHEAR * (t / gen.B)**2)
            print("%6.0f %4d %12.4f %12.4f %9.3f %12.4f %9.3f %12.4f %9.3f" % (
                a, ny, fe, fa, 100.0 * (fe / fa - 1.0), fb, 100.0 * (fe / fb - 1.0),
                fc, 100.0 * (fe / fc - 1.0)))
