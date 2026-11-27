"""Check of ltb_design.py (Amendments 16, 21). Criteria:
  (a)  the hs variant (web height hw + tc in J, Iy, Cw) reproduces the 10 registered formula B
       values of the V3c runs within 3e-6 relative (printed precision);
  (a2) the clear-web module equals an independent evaluation through local_buckling.ltb_properties
       and ltb_mcr (with the rectangle J substituted) within 1e-9 relative;
  (b)  CalculiX M_cr >= design capacity (0.92 * clear-web formula) in all 10 cases;
  (c)  KNOCKDOWN == 0.92, design = KNOCKDOWN * raw, j_rect rejects t > b;
  (d)  array input gives the same values as the scalar calls (1e-12 relative);
  (e)  domain_ok: S1, S2, B1, B2 at L = 100 True; B3 at L = 100 and 400 False; S2 at L = 98 False;
       tc/bc = 0.3875 False; array input returns an array.
Run from the project root.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ltb_design as d
import local_buckling as lb

E = 73100.0
NU = 0.33
SECS = {"S1": (0.8, 30.0, 1.0, 8.0), "S2": (2.0, 30.0, 3.0, 8.0)}
# (section, L [mm], CalculiX M_cr [N*mm], registered formula B (web height hs) [N*mm])
CASES = [
    ("S1", 100.0, 100827.9, 105494.16),
    ("S1", 200.0, 31250.69, 31961.08),
    ("S1", 300.0, 17290.82, 17580.89),
    ("S2", 100.0, 426246.4, 465641.67),
    ("S2", 200.0, 174216.0, 183495.56),
    ("S2", 300.0, 111415.7, 115215.47),
    ("S1", 600.0, 7391.13, 7452.14),
    ("S1", 1000.0, 4262.80, 4280.53),
    ("S2", 600.0, 54690.35, 55363.65),
    ("S2", 1000.0, 32798.35, 32923.82),
]

if __name__ == "__main__":
    print("%4s %6s %12s %10s %12s %10s %8s %8s %10s" % ("sec", "L", "B hs-variant", "vs reg.", "B clear web",
                                                         "vs indep.", "FE/B_hs", "FE/B_hw", "FE/design"))
    ok_a = ok_a2 = ok_b = ok_c = True
    worst = 1e9
    G = E / (2.0 * (1.0 + NU))
    scal = []
    for name, L, fe, breg in CASES:
        tw, hw, tc, bc = SECS[name]
        hs = hw + tc
        b_hs = d.mcr_uniform(E, NU, tw, hs, tc, bc, L, hs=hs)
        b_hw = d.mcr_uniform(E, NU, tw, hw, tc, bc, L)
        iy, _, cw = lb.ltb_properties(tw, hw, tc, bc)
        jj = 2.0 * d.j_rect(bc, tc) + d.j_rect(hw, tw)
        b_ind = float(lb.ltb_mcr(E, G, iy, jj, cw, L))
        bdes = d.mcr_design(E, NU, tw, hw, tc, bc, L)
        scal.append(float(bdes))
        r_a = b_hs / breg - 1.0
        r_a2 = b_hw / b_ind - 1.0
        worst = min(worst, fe / bdes)
        ok_a = ok_a and abs(r_a) <= 3e-6
        ok_a2 = ok_a2 and abs(r_a2) <= 1e-9
        ok_b = ok_b and fe >= bdes
        ok_c = ok_c and abs(bdes - d.KNOCKDOWN * b_hw) <= 1e-9 * b_hw
        print("%4s %6.0f %12.2f %10.2e %12.2f %10.2e %8.4f %8.4f %10.4f" % (
            name, L, b_hs, r_a, b_hw, r_a2, fe / b_hs, fe / b_hw, fe / bdes))
    ok_c = ok_c and d.KNOCKDOWN == 0.92
    try:
        d.j_rect(1.0, 2.0)
        ok_c = False
    except ValueError:
        pass

    # (d) array input
    tw_a = np.array([SECS[c[0]][0] for c in CASES])
    hw_a = np.array([SECS[c[0]][1] for c in CASES])
    tc_a = np.array([SECS[c[0]][2] for c in CASES])
    bc_a = np.array([SECS[c[0]][3] for c in CASES])
    L_a = np.array([c[1] for c in CASES])
    arr = d.mcr_design(E, NU, tw_a, hw_a, tc_a, bc_a, L_a)
    ok_d = isinstance(arr, np.ndarray) and arr.shape == (10,) and \
        bool(np.all(np.abs(arr / np.array(scal) - 1.0) <= 1e-12))

    # (e) domain
    dom = [
        d.domain_ok(30.0, 1.0, 8.0, 100.0),      # S1
        d.domain_ok(30.0, 3.0, 8.0, 100.0),      # S2 (edge: tc/bc 0.375, L/hs 3.03)
        d.domain_ok(25.0, 2.0, 20.0, 100.0),     # B1
        d.domain_ok(20.0, 1.5, 8.0, 100.0),      # B2
    ]
    nodom = [
        d.domain_ok(30.0, 5.0, 10.0, 100.0),     # B3, L = 100
        d.domain_ok(30.0, 5.0, 10.0, 400.0),     # B3, L = 400 (tc/bc 0.5)
        d.domain_ok(30.0, 3.0, 8.0, 98.0),       # S2 at L = 98 < 3 hs
        d.domain_ok(30.0, 3.1, 8.0, 400.0),      # tc/bc = 0.3875
    ]
    arr_dom = d.domain_ok(np.array([30.0, 30.0]), np.array([3.0, 5.0]), 8.0, 400.0)
    ok_e = all(bool(x) for x in dom) and not any(bool(x) for x in nodom) \
        and isinstance(arr_dom, np.ndarray) and list(arr_dom) == [True, False]

    print()
    print("worst FE/design = %.4f" % worst)
    f = lambda x: "ok" if x else "FAIL"
    print("criteria: (a) %s  (a2) %s  (b) %s  (c) %s  (d) %s  (e) %s" % (
        f(ok_a), f(ok_a2), f(ok_b), f(ok_c), f(ok_d), f(ok_e)))
    print("RESULT: %s" % ("PASS" if (ok_a and ok_a2 and ok_b and ok_c and ok_d and ok_e) else "FAIL"))
