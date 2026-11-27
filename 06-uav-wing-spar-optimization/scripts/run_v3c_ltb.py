"""V3c: CalculiX *BUCKLE of I-section segments with forked ends under uniform
moment against the lateral-torsional buckling formula of local_buckling.py
(Amendment 5): M_cr = (pi/L) sqrt(E Iy G J) sqrt(1 + pi^2 E Cw / (G J L^2)).
Sections (tw, hw, tc, bc) in mm: S1 = (0.8, 30, 1, 8) a light spar section,
S2 = (2, 30, 3, 8) the baseline root section. Lengths L = 100, 200, 300 mm,
meshes n = 4 and 6 elements across a flange. Pass (Amendment 5): the finer-mesh
critical moment within 5 % of the formula and the two meshes within 2 %.
Informational column B (not part of the criterion): the same formula with the
rectangle torsion constant J = b t^3 (1/3 - 0.21 (t/b)(1 - t^4/(12 b^4))) for
the flanges and the web (web height hs = hw + tc, as in the shell model).
Run from simulation/v3c. Environment variable CCX overrides the solver path.
"""
import os
import subprocess
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import gen_v3c_ltb as gen
import local_buckling as lb
from run_v3b_web import parse_factors

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
SECTIONS = {"S1": (0.8, 30.0, 1.0, 8.0), "S2": (2.0, 30.0, 3.0, 8.0)}
LENGTHS = (100.0, 200.0, 300.0)
MESHES = (4, 6)


def rect_j(b, t):
    return b * t**3 * (1.0 / 3.0 - 0.21 * (t / b) * (1.0 - t**4 / (12.0 * b**4)))


def formulas(sec, L):
    tw, hw, tc, bc = sec
    G = gen.E / (2.0 * (1.0 + gen.NU))
    iy, j, cw = lb.ltb_properties(tw, hw, tc, bc)
    a = float(lb.ltb_mcr(gen.E, G, iy, j, cw, L))
    hs = hw + tc
    jb = 2.0 * rect_j(bc, tc) + rect_j(hs, tw)
    iyb = 2.0 * tc * bc**3 / 12.0 + hs * tw**3 / 12.0
    b = float(lb.ltb_mcr(gen.E, G, iyb, jb, iyb * hs**2 / 4.0, L))
    return a, b


def run_case(name, sec, L, n):
    job = "ltb_%s_L%d_n%d" % (name, round(L), n)
    gen.write(L, n, *sec, job + ".inp")
    with open(job + ".log", "w") as log:
        rc = subprocess.run([CCX, job], stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError("ccx exit code %d for %s" % (rc, job))
    return [x * gen.M0 for x in parse_factors(job + ".dat")]


if __name__ == "__main__":
    print("%4s %5s %3s %12s %12s %12s %9s %9s %9s %s" % ("sec", "L", "n", "FE M_cr", "formula A", "formula B",
                                                           "FE/A-1[%]", "FE/B-1[%]", "mesh[%]", ""))
    ok = True
    modes = []
    for name, sec in SECTIONS.items():
        for L in LENGTHS:
            fa, fb = formulas(sec, L)
            res = {n: run_case(name, sec, L, n) for n in MESHES}
            fe = {n: min(x for x in res[n] if x > 0.0) for n in MESHES}
            fine, coarse = fe[MESHES[1]], fe[MESHES[0]]
            d_mesh = 100.0 * (coarse - fine) / fine
            case_ok = abs(fine / fa - 1.0) <= 0.05 and abs(d_mesh) <= 2.0
            ok = ok and case_ok
            for n in MESHES:
                last = n == MESHES[1]
                print("%4s %5.0f %3d %12.2f %12.2f %12.2f %9.3f %9.3f %9.3f %s" % (
                    name, L, n, fe[n], fa, fb, 100.0 * (fe[n] / fa - 1.0), 100.0 * (fe[n] / fb - 1.0),
                    d_mesh if last else float("nan"), ("ok" if case_ok else "FAIL") if last else ""))
            modes.append((name, L, res[MESHES[1]]))
    print("\nfirst modes of the finer meshes (critical moments, N*mm):")
    for name, L, r in modes:
        print("  %s L=%3.0f: %s" % (name, L, "  ".join("%.1f" % x for x in r)))
    print("\ncriteria: finer mesh within 5 % of formula A; n = 4 vs n = 6 within 2 %")
    print("RESULT:", "PASS" if ok else "FAIL")
    sys.exit(0 if ok else 1)
