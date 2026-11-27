"""V2: beam solver and section model against the Project 03 spar v2 reference.

Project 03 reference values (spar v2 alone: caps 8 x 3 mm, web 2 mm, depth =
airfoil depth at 30 % chord, Al 2024-T3 E = 73100 MPa, rho = 2780e-12 t/mm3):
  volume            89910.4455 mm3  (Project 03, numerical integration)
  tip deflection    2.157189 mm     (Project 03 tapered-beam reference, half-wing
                                     lift 24.5 N elliptical + self-weight, n = 1)
Pass criteria: docs/specification.md, Amendment 3.
"""
import sys
import numpy as np
import beam

E, RHO = 73100.0, 2780e-12
LIFT, NLOAD = 24.5, 1.0
VOL_REF, TIP_REF = 89910.4455, 2.157189
TW, BC, TC, XC = 2.0, 8.0, 3.0, 0.3


def run(npts, trim, nx=41):
    z = np.linspace(0.0, beam.SPAN, npts)
    sec = beam.spar_section(z, TW, BC, TC, TC, XC, trim=trim, nx=nx)
    res = beam.solve(z, sec, E, RHO, LIFT, NLOAD)
    vol = np.trapezoid(sec["A"], z) if hasattr(np, "trapezoid") else np.trapz(sec["A"], z)
    return vol, res["tip_deflection"]


def pct(a, b):
    return 100.0 * (a - b) / b


print("reference: volume %.4f mm3, tip %.6f mm" % (VOL_REF, TIP_REF))
print()
print("%-22s %12s %10s %12s %10s" % ("model", "volume[mm3]", "vs ref[%]", "tip[mm]", "vs ref[%]"))
out = {}
for label, trim, npts, nx in (("flat caps, N=2001", False, 2001, 41),
                              ("trimmed caps, N=2001", True, 2001, 41),
                              ("trimmed caps, N=4001", True, 4001, 41),
                              ("trimmed, N=2001, nx=161", True, 2001, 161)):
    v, t = run(npts, trim, nx)
    out[label] = (v, t)
    print("%-22s %12.4f %10.4f %12.6f %10.4f" % (label, v, pct(v, VOL_REF), t, pct(t, TIP_REF)))

v, t = out["trimmed caps, N=2001"]
dN = pct(out["trimmed caps, N=4001"][1], t)
dx = pct(out["trimmed, N=2001, nx=161"][1], t)
print("\nsensitivity of the trimmed tip deflection: N 2001 -> 4001: %.4f %%; nx 41 -> 161: %.5f %%" % (dN, dx))

ok = (abs(pct(t, TIP_REF)) < 0.25 and abs(pct(v, VOL_REF)) < 0.05
      and abs(dN) < 0.02 and abs(dx) < 0.005)
print("criteria (trimmed caps): tip within 0.25 %; volume within 0.05 %; N change below 0.02 %; nx change below 0.005 %")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
