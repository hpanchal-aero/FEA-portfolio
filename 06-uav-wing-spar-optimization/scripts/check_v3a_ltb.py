"""V3a (LTB): implementation check of the lateral-torsional buckling formula.

Checks the two limiting forms of M_cr (St. Venant only and warping only),
the section properties against hand arithmetic, an explicit hand calculation
of M_cr for one section, and the algebraically equivalent form of NCCI
SN003b-EN-EU, Eq. 3 (SCI / Access Steel). Pass criteria:
docs/specification.md, Amendment 5. Whether the formula predicts the
buckling of the real section between ribs is V3c (CalculiX).
"""
import sys
import numpy as np
import local_buckling as lb

E, NU = 73100.0, 0.33
G = E / (2.0 * (1.0 + NU))
checks = []


def check(name, value, reference, tol):
    rel = abs(value - reference) / abs(reference)
    checks.append(rel <= tol)
    print("%-56s %14.8g %14.8g %10.2e  %s" % (name, value, reference, rel, "ok" if rel <= tol else "FAIL"))


tw, hw, tc, bc, L = 0.8, 30.0, 1.0, 8.0, 200.0
iy, j, cw = lb.ltb_properties(tw, hw, tc, bc)
print("%-56s %14s %14s %10s" % ("check", "value", "reference", "rel.diff"))
check("Iy = 2 tc bc^3/12 + hw tw^3/12", iy, 2 * 1.0 * 512.0 / 12.0 + 30.0 * 0.512 / 12.0, 1e-12)
check("J = (2 bc tc^3 + hw tw^3)/3", j, (2 * 8.0 * 1.0 + 30.0 * 0.512) / 3.0, 1e-12)
check("Cw = Iy hs^2/4 with hs = hw + tc", cw, iy * 31.0**2 / 4.0, 1e-12)
check("M_cr, Cw = 0: (pi/L) sqrt(E Iy G J)", lb.ltb_mcr(E, G, iy, j, 0.0, L),
      (np.pi / L) * np.sqrt(E * iy * G * j), 1e-12)
check("M_cr, J -> 0: pi^2 E sqrt(Iy Cw)/L^2", lb.ltb_mcr(E, G, iy, 1e-12, cw, L),
      np.pi**2 * E * np.sqrt(iy * cw) / L**2, 1e-6)
hand = (np.pi / L) * np.sqrt(E * iy * G * j) * np.sqrt(1.0 + np.pi**2 * E * cw / (G * j * L**2))
check("M_cr explicit hand formula, L = 200 mm", lb.ltb_mcr(E, G, iy, j, cw, L), hand, 1e-12)
ncci = (np.pi**2 * E * iy / L**2) * np.sqrt(cw / iy + L**2 * G * j / (np.pi**2 * E * iy))
check("M_cr vs NCCI SN003b Eq. 3 form (C1 = 1), L = 200 mm", lb.ltb_mcr(E, G, iy, j, cw, L), ncci, 1e-12)
check("M_cr scales as 1/L in the long-beam limit (L, 100 L)",
      lb.ltb_mcr(E, G, iy, j, 0.0, 100.0 * L) * 100.0, lb.ltb_mcr(E, G, iy, j, 0.0, L), 1e-12)

ok = all(checks)
print("\ncriteria: every check within the stated tolerance")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
