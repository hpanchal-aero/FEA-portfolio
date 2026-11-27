"""V3a (design formulas): implementation check of the design buckling formulas
of Amendments 7 to 10 in local_buckling.py (web with thickness knock-down, cap
outstand with the nu-dependent coefficient and the linear knock-down, the t/b
cap, and the wiring of local_buckling_factors). The checks use independent
hand arithmetic and the formula copies used by the CalculiX drivers. Pass
criteria: docs/specification.md, Amendment 11. Agreement with CalculiX is
already established by runs D5 and D7; this script checks the implementation only.
Amendment 21: the LTB factor of local_buckling_factors is now the design capacity
(rectangle torsion constants, clear web, knock-down 0.92) with the D10 domain key
ltb_domain; its reference below is independent hand arithmetic (formula copy, 0.92
written out), and the domain and the t > b fallback are tested.
"""
import math
import sys
import numpy as np
import local_buckling as lb
import run_v3b_cap_d5 as d5

E, NU = 73100.0, 0.33
SQ3 = math.sqrt(3.0)
checks = []


def check(name, value, reference, tol):
    rel = abs(value - reference) / abs(reference)
    checks.append(rel <= tol)
    print("%-60s %14.8g %14.8g %10.2e  %s" % (name, value, reference, rel, "ok" if rel <= tol else "FAIL"))


def flag(name, condition):
    checks.append(bool(condition))
    print("%-60s %43s" % (name, "ok" if condition else "FAIL"))


pref = math.pi**2 * E / (12.0 * (1.0 - NU**2))
k0 = 6.0 * (1.0 - NU) / math.pi**2
print("%-60s %14s %14s %10s" % ("check", "value", "reference", "rel.diff"))

# cap outstand: hand arithmetic, b = 5, t = 0.5 (t/b = 0.1), a = 100
hand = (k0 + (5.0 / 100.0)**2) * pref * 0.1**2 * (1.0 - 0.72 * 0.1)
check("cap design, b 5, t 0.5, a 100 vs hand arithmetic", float(lb.sigma_cr_outstand_design(E, NU, 0.5, 5.0, 100.0)), hand, 1e-12)

worst = 0.0
for b, t in d5.CASES:
    for r in d5.RATIOS:
        a = r * b
        v = float(lb.sigma_cr_outstand_design(E, NU, t, b, a))
        worst = max(worst, abs(v - d5.formula(a, b, t)) / d5.formula(a, b, t))
check("cap design vs D5 driver formula, 12 cases (worst)", 1.0 + worst, 1.0, 1e-12)

# web: hand arithmetic, hw = 30, tw = 1.5, a = 100 (a/hw = 3.33)
k = 5.35 + 4.0 * (30.0 / 100.0)**2
hand = k * pref * (1.5 / 30.0)**2 / (1.0 + 14.0 * (1.5 / 30.0)**2)
check("web design, tw 1.5, hw 30, a 100 vs hand arithmetic", float(lb.tau_cr_web_design(E, NU, 1.5, 30.0, 100.0)), hand, 1e-12)

worst = 0.0
for tw in (1.0, 1.875, 3.0):
    for a in (200.0, 100.0, 40.0):
        ref = float(lb.tau_cr_web(E, NU, tw, 30.0, a)) / (1.0 + 14.0 * (tw / 30.0)**2)
        worst = max(worst, abs(float(lb.tau_cr_web_design(E, NU, tw, 30.0, a)) - ref) / ref)
check("web design vs D7 driver formula, 9 cases (worst)", 1.0 + worst, 1.0, 1e-12)

# limits
tb = 1e-6
thin = (k0 + (10.0 / 100.0)**2) * pref * tb**2
check("cap design -> thin-plate formula as t/b -> 0", float(lb.sigma_cr_outstand_design(E, NU, 10.0 * tb, 10.0, 100.0)), thin, 1e-5)
tb = 0.5
capped = (k0 + (10.0 / 100.0)**2) * pref * tb**2 * (1.0 - 0.72 * 0.2)
check("cap design at t/b = 0.5 uses the knock-down at t/b = 0.2", float(lb.sigma_cr_outstand_design(E, NU, 5.0, 10.0, 100.0)), capped, 1e-12)
flag("cap design positive at t/b = 2", float(lb.sigma_cr_outstand_design(E, NU, 20.0, 10.0, 100.0)) > 0.0)

# wiring of local_buckling_factors: one station, tw 1, hw 30, tc 2, bc 10, I 5000, a 100
sec = dict(tw=np.array([1.0]), hw=np.array([30.0]), tc=np.array([2.0]), bc=np.array([10.0]), I=np.array([5000.0]))


def jr(b, t):
    """Rectangle torsion constant, formula B, written out (independent of ltb_design)."""
    return b * t**3 * (1.0 / 3.0 - 0.21 * (t / b) * (1.0 - t**4 / (12.0 * b**4)))


def hand_factors(M, vm_na, a):
    tw, hw, tc, bc, I = 1.0, 30.0, 2.0, 10.0, 5000.0
    tau = vm_na / SQ3
    taucr = (5.35 + 4.0 * (hw / a)**2) * pref * (tw / hw)**2 / (1.0 + 14.0 * (tw / hw)**2)
    b_out = (bc - tw) / 2.0
    tb = tc / b_out
    sigcr = (k0 + (b_out / a)**2) * pref * tb**2 * (1.0 - 0.72 * min(tb, 0.2))
    sig = M * (hw / 2.0 + tc / 2.0) / I
    G = E / (2.0 * (1.0 + NU))
    iy = 2.0 * tc * bc**3 / 12.0 + hw * tw**3 / 12.0
    j = 2.0 * jr(bc, tc) + jr(hw, tw)
    cw = iy * (hw + tc)**2 / 4.0
    mcr = 0.92 * (math.pi / a) * math.sqrt(E * iy * G * j) * math.sqrt(1.0 + math.pi**2 * E * cw / (G * j * a**2))
    return taucr / tau, sigcr / sig, mcr / M


for M in (1.0e5, 1.0e6):
    res = dict(V=np.array([0.0]), M=np.array([M]), vm_na=np.array([100.0]))
    out = lb.local_buckling_factors(sec, res, E, NU, 100.0)
    fw, fc, fl = hand_factors(M, 100.0, 100.0)
    check("factors M = %.0e: web" % M, out["web"], fw, 1e-12)
    check("factors M = %.0e: cap" % M, out["cap"], fc, 1e-12)
    check("factors M = %.0e: LTB (design, 0.92, rect. J)" % M, out["ltb"], fl, 1e-12)
    flag("factors M = %.0e: inside the LTB domain" % M, out["ltb_domain"] is True)
    if M == 1.0e5:
        flag("no flag when the cap factor is above 3", out["flags"] == [])
    else:
        flag("cap flag raised (t/b 0.44 > 0.2, cap factor below 3)",
             out["flags"] == ["cap t/b above 0.2 with cap factor below 3"])


def run_case(over, a):
    base = dict(tw=1.0, hw=30.0, tc=2.0, bc=10.0, I=5000.0)
    base.update(over)
    s = {key: np.array([v]) for key, v in base.items()}
    r = dict(V=np.array([0.0]), M=np.array([1.0e5]), vm_na=np.array([100.0]))
    return lb.local_buckling_factors(s, r, E, NU, a)


# D10 domain (tc/bc <= 0.375 and a >= 3 hs, hs = hw + tc) and the t > b fallback
o = run_case({}, 100.0)
flag("domain: baseline (tc/bc 0.2, a/hs 3.1) inside", o["ltb_domain"] is True)
o = run_case({"tc": 3.75}, 102.0)
flag("domain: edge tc/bc 0.375, a 102 >= 3 x 33.75 inside", o["ltb_domain"] is True)
o = run_case({"tc": 4.0}, 100.0)
flag("domain: tc/bc 0.4 outside, LTB factor still computed", o["ltb_domain"] is False and o["ltb"] > 0.0)
o = run_case({}, 90.0)
flag("domain: a = 90 < 3 x 32 outside", o["ltb_domain"] is False and o["ltb"] > 0.0)
o = run_case({"hw": 0.5, "tw": 1.0}, 100.0)
flag("domain: web tw > hw -> ltb_domain False and LTB factor 0", o["ltb_domain"] is False and o["ltb"] == 0.0)

ok = all(checks)
print("\ncriteria: every check within the stated tolerance")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
