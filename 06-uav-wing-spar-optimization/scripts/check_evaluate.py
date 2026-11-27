"""Check of evaluate.py (Amendment 23). Criteria (tolerances registered before the run):
  (a) rib area fraction: analytic 2*0.6*[...] vs numerical integral, rel <= 1e-5;
  (b) rib mass N = 4 (six ribs, 200 mm spacing) equals the explicit hand sum, rel <= 1e-12, and
      lies within 5 % of the 107 g of the six ribs of Project 03 (spec section 12, P4);
  (c) z-convergence of the baseline: nz = 401 vs 1601, tip deflection <= 0.1 %, max von Mises
      <= 0.5 %, LTB factor <= 0.5 %;
  (d) baseline (tw 2, bc 8, tc 3/3, 30 % chord, N = 4, Al 2024-T3): tip deflection within 1 % of
      the preliminary 17.5 mm and spar mass within 1 % of 250 g (preliminary estimates of
      spec section 11, unverified; the root stress 80.9 MPa there is lift-only, printed for information);
  (e) logic: baseline N = 4 feasible; N = 2 infeasible with LTB binding; N = 10 unverified and
      infeasible although every margin is >= 1; a geometry failure returns valid False; stress
      margin with basis min = margin with basis typ * sy_min / sy_typ (rel <= 1e-12); Ti with
      basis min raises ValueError; binding = the smallest margin.
Run from the project root.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beam
import evaluate as ev
import materials as mt

BASE = dict(tw=2.0, bc=8.0, tcr=3.0, tct=3.0, xc=0.30, n_ribs=4)
checks = []


def check(name, ok, detail=""):
    checks.append(bool(ok))
    print("%-72s %s %s" % (name, "ok" if ok else "FAIL", detail))


if __name__ == "__main__":
    # (a)
    xs = np.linspace(0.0, 1.0, 200001)
    integ = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    num = 2.0 * integ(beam.naca0012_half_thickness(xs), xs)
    rel = abs(ev.AREA_FRACTION - num) / num
    check("(a) area fraction analytic vs numeric", rel <= 1e-5, "%.6f %.6f rel %.2e" % (ev.AREA_FRACTION, num, rel))

    # (b)
    rho = mt.MATERIALS["Al2024T3"]["rho"]
    hand = sum(ev.AREA_FRACTION * c ** 2 for c in (300.0, 270.0, 240.0, 210.0, 180.0, 150.0)) * 1.5 * rho * 1.0e6
    m4 = ev.rib_mass_g(4)
    check("(b) rib mass N = 4 vs explicit hand sum", abs(m4 - hand) / hand <= 1e-12, "%.4f g" % m4)
    check("(b) rib mass N = 4 within 5 % of 107 g (Project 03)", abs(m4 - 107.0) / 107.0 <= 0.05,
          "%.2f g (%+.2f %%)" % (m4, 100.0 * (m4 / 107.0 - 1.0)))

    # (c)
    r1 = ev.evaluate(BASE, "Al2024T3", nz=401)
    r2 = ev.evaluate(BASE, "Al2024T3", nz=1601)
    d_def = abs(r1["defl"] / r2["defl"] - 1.0)
    d_vm = abs(r1["max_vm"] / r2["max_vm"] - 1.0)
    d_ltb = abs(r1["f_ltb"] / r2["f_ltb"] - 1.0)
    check("(c) z-convergence deflection / max vm / LTB (401 vs 1601)", d_def <= 1e-3 and d_vm <= 5e-3 and d_ltb <= 5e-3,
          "%.2e %.2e %.2e" % (d_def, d_vm, d_ltb))

    # (d)
    check("(d) baseline tip deflection within 1 % of 17.5 mm", abs(r1["defl"] / 17.5 - 1.0) <= 0.01, "%.4f mm" % r1["defl"])
    check("(d) baseline spar mass within 1 % of 250 g", abs(r1["mass_spar_g"] / 250.0 - 1.0) <= 0.01, "%.3f g" % r1["mass_spar_g"])
    print("    info: baseline max von Mises %.2f MPa with spar weight (preliminary 80.9 MPa is the lift-only root stress), total mass %.2f g" % (r1["max_vm"], r1["mass_g"]))
    print("    info: baseline margins %s, binding %s" % ({k: round(v, 3) for k, v in r1["margins"].items()}, r1["binding"]))

    # (e)
    check("(e) baseline N = 4 feasible, not unverified", r1["feasible"] and not r1["unverified"])
    r_n2 = ev.evaluate(dict(BASE, n_ribs=2), "Al2024T3")
    check("(e) N = 2 infeasible with LTB binding", (not r_n2["feasible"]) and r_n2["binding"] == "ltb",
          "ltb factor %.4f" % r_n2["f_ltb"])
    r_n10 = ev.evaluate(dict(BASE, n_ribs=10), "Al2024T3")
    check("(e) N = 10 unverified and infeasible, all margins >= 1",
          r_n10["unverified"] and (not r_n10["feasible"]) and min(r_n10["margins"].values()) >= 1.0,
          "min margin %.3f" % min(r_n10["margins"].values()))
    r_geo = ev.evaluate(dict(BASE, tcr=10.0, tct=10.0), "Al2024T3")
    check("(e) geometry failure -> valid False, infeasible", (not r_geo["valid"]) and (not r_geo["feasible"]) and r_geo["binding"] == "geometry")
    r_min = ev.evaluate(BASE, "Al2024T3", basis="min")
    ratio = r_min["margins"]["stress"] / r1["margins"]["stress"]
    ref = mt.MATERIALS["Al2024T3"]["sy_min"] / mt.MATERIALS["Al2024T3"]["sy_typ"]
    check("(e) stress margin basis min / typ = sy_min / sy_typ", abs(ratio - ref) / ref <= 1e-12, "%.6f" % ratio)
    try:
        ev.evaluate(BASE, "Ti6Al4V", basis="min")
        check("(e) Ti with basis min raises ValueError", False)
    except ValueError:
        check("(e) Ti with basis min raises ValueError", True)
    m = r1["margins"]
    check("(e) binding = smallest margin", m[r1["binding"]] == min(m.values()))

    t0 = time.time()
    for _ in range(50):
        ev.evaluate(BASE, "Al2024T3")
    dt = (time.time() - t0) / 50.0
    print("\ninfo: %.2f ms per evaluation" % (1000.0 * dt))
    print("criteria: every check above")
    print("RESULT: %s" % ("PASS" if all(checks) else "FAIL"))
