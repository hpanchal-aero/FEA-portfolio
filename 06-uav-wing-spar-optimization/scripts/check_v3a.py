"""V3a: implementation check of the closed-form local buckling formulas.

Checks the published limiting values (square panel 9.35, long panel 5.35,
outstand with a/b = 2 giving 0.706), symmetry of the shear coefficient in the
two sides, and the dimensional form of the critical stress against an
explicit hand calculation. Pass criteria: docs/specification.md, Amendment 4.
Whether the formulas predict the buckling of the actual panels is V3b (CalculiX).
"""
import sys
import numpy as np
import local_buckling as lb

E, NU = 73100.0, 0.33
checks = []


def check(name, value, reference, tol):
    rel = abs(value - reference) / abs(reference)
    checks.append(rel <= tol)
    print("%-52s %14.8g %14.8g %10.2e  %s" % (name, value, reference, rel, "ok" if rel <= tol else "FAIL"))


print("%-52s %14s %14s %10s" % ("check", "value", "reference", "rel.diff"))
check("shear k, square panel (a = b)", lb.shear_k(30.0, 30.0), 9.35, 1e-12)
check("shear k, long panel (a = 1e9 b)", lb.shear_k(30.0e9, 30.0), 5.35, 1e-9)
check("shear k symmetric: k(60, 30) vs k(30, 60)", lb.shear_k(60.0, 30.0), lb.shear_k(30.0, 60.0), 1e-12)
check("shear k, a/b = 2", lb.shear_k(60.0, 30.0), 5.35 + 4.0 * 0.25, 1e-12)
check("outstand k, a/b = 2 (textbook 0.706)", lb.outstand_k(1.0, 2.0), 0.706, 1e-12)
check("outstand k, long plate (b/a -> 0)", lb.outstand_k(1.0, 1.0e9), 0.456, 1e-9)

# explicit hand calculation: web tw = 2, hw = 30, square panel, E = 73100, nu = 0.33
pref = np.pi**2 * 73100.0 / (12.0 * (1.0 - 0.33**2))
tau_hand = 9.35 * pref * (2.0 / 30.0)**2
check("tau_cr web 2 x 30 mm square vs hand formula", lb.tau_cr_web(E, NU, 2.0, 30.0, 30.0), tau_hand, 1e-12)
sig_hand = (0.456 + (2.5 / 200.0)**2) * pref * (3.0 / 2.5)**2
check("sigma_cr outstand 3 x 2.5 mm, a = 200 mm vs hand formula", lb.sigma_cr_outstand(E, NU, 3.0, 2.5, 200.0), sig_hand, 1e-12)

ok = all(checks)
print("\ncriteria: every check within the stated tolerance")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
