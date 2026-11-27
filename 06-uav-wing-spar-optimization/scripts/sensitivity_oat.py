"""Local one-at-a-time sensitivity of mass around a design (Amendments 58 and 59, spec section 8).
Each continuous variable (tw, bc, tcr, tct, xc) is varied by -10, -5, +5, +10 % with the others fixed and the number
of interior ribs by -1 and +1; steps outside the study bounds (optimize.make_bounds(0.5, 1.0), N 0 to 10) are not
evaluated. Reported: total mass, change against the central design, mass elasticity (dm/m)/(dv/v), smallest margin,
binding constraint, feasibility (evaluate()). The LTB credit of the process (environment variable P06_LTB_CREDIT) is
printed; relaxed23 needs P06_LTB_CREDIT=2.3.
Usage (project root): python3 scripts/sensitivity_oat.py opt204|relaxed23|al7075_opt|ti64_opt
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate as ev
import optimize as op

BASE = {
    "opt204": (dict(tw=0.5, bc=18.511, tcr=1.0, tct=1.0, xc=0.20, n_ribs=2), "Al2024T3"),
    "relaxed23": (dict(tw=0.5, bc=8.228, tcr=3.085, tct=1.0, xc=0.20, n_ribs=1), "Al2024T3"),
    "al7075_opt": (dict(tw=0.5, bc=18.635, tcr=1.0, tct=1.0, xc=0.20, n_ribs=2), "Al7075T6"),
    "ti64_opt": (dict(tw=0.5, bc=13.097, tcr=1.0, tct=1.0, xc=0.20, n_ribs=3), "Ti6Al4V"),
}
STEPS = (-0.10, -0.05, 0.05, 0.10)


def one(x, material):
    r = ev.evaluate(x, material)
    if not r["valid"]:
        return None
    return r


def line(label, value, r, m0, step):
    if r is None:
        print("  %-6s %9s  invalid geometry" % (label, value))
        return
    dm = r["mass_g"] / m0 - 1.0
    el = ("%+8.3f" % (dm / step)) if step else "     n/a"
    print("  %-6s %9s %9.3f %+9.3f %s %10.4f  %-10s %s%s" % (
        label, value, r["mass_g"], 100.0 * dm, el, min(r["margins"].values()), r["binding"],
        "feasible" if r["feasible"] else "INFEASIBLE", " (unverified domain)" if r["unverified"] else ""))


if __name__ == "__main__":
    name = sys.argv[1]
    x0, material = BASE[name]
    bounds = dict(zip(op.NAMES, op.make_bounds(0.5, 1.0)))
    r0 = one(x0, material)
    m0 = r0["mass_g"]
    print("design %s, %s, LTB credit %g: %s" % (name, material, ev.LTB_CREDIT, sorted(x0.items())))
    print("central: mass %.3f g (spar %.3f, ribs %.3f), margins %s, binding %s, feasible %s, unverified %s"
          % (m0, r0["mass_spar_g"], r0["mass_rib_g"], {k: round(v, 4) for k, v in r0["margins"].items()},
             r0["binding"], r0["feasible"], r0["unverified"]))
    for var in op.NAMES:
        lo, hi = bounds[var]
        print("\nvariable %s = %g (study bounds %g to %g)" % (var, x0[var], lo, hi))
        print("  %-6s %9s %9s %9s %8s %10s  %-10s %s" % ("step", "value", "mass[g]", "dmass[%]", "elastic.", "min margin", "binding", "status"))
        for s in STEPS:
            v = x0[var] * (1.0 + s)
            if v < lo - 1e-12 or v > hi + 1e-12:
                print("  %+5.0f%% %9.4f  outside the study bounds: not evaluated" % (100.0 * s, v))
                continue
            x = dict(x0)
            x[var] = v
            line("%+.0f%%" % (100.0 * s), "%.4f" % v, one(x, material), m0, s)
    print("\nvariable n_ribs = %d (study range 0 to 10)" % x0["n_ribs"])
    print("  %-6s %9s %9s %9s %8s %10s  %-10s %s" % ("step", "value", "mass[g]", "dmass[%]", "elastic.", "min margin", "binding", "status"))
    for dn in (-1, 1):
        n = x0["n_ribs"] + dn
        if n < 0 or n > 10:
            print("  %+5d  %9d  outside the study range: not evaluated" % (dn, n))
            continue
        x = dict(x0)
        x["n_ribs"] = n
        line("%+d" % dn, "%d" % n, one(x, material), m0, 0.0)
