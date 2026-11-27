"""V3c diagnostic after the first run (Amendment 13): the same sections S1 and S2
at lengths L = 600 and 1000 mm with the n = 4 mesh only (mesh differences were
at most 0.11 % in the first run). Prints the CalculiX critical moment against
formula A (Amendment 5) and formula B (rectangle torsion constants, information
only). No pass/fail: it tests whether the deficit of FE against formula B
vanishes as 1/L (an end effect) or tends to a constant.
Run from simulation/v3c. Environment variable CCX overrides the solver path.
"""
import sys
import os

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__))))
import run_v3c_ltb as r

LENGTHS = (600.0, 1000.0)
N = 4

if __name__ == "__main__":
    print("%4s %5s %3s %12s %12s %12s %9s %9s %12s" % ("sec", "L", "n", "FE M_cr", "formula A", "formula B",
                                                        "FE/A-1[%]", "FE/B-1[%]", "(FE/B-1)*L"))
    for name, sec in r.SECTIONS.items():
        for L in LENGTHS:
            fa, fb = r.formulas(sec, L)
            res = r.run_case(name, sec, L, N)
            fe = min(x for x in res if x > 0.0)
            print("%4s %5.0f %3d %12.2f %12.2f %12.2f %9.3f %9.3f %12.1f" % (
                name, L, N, fe, fa, fb, 100.0 * (fe / fa - 1.0), 100.0 * (fe / fb - 1.0), 100.0 * (fe / fb - 1.0) * L / 100.0))
            print("      modes: %s" % "  ".join("%.1f" % x for x in res))
