"""Re-scoring of the V3c blind test against the full constraint set (Amendment 20).
For each case: FE M_cr (n = 6, read from results/v3c_blind.txt) against
  min( 0.92 * B_hw (ltb_design.mcr_design),  M_local )
where M_local is the moment at which the cap-outstand design formula
(local_buckling.sigma_cr_outstand_design, b_out = (bc - tw)/2, a = L) is reached by the cap
bending stress at the cap mid-thickness: M_local = sigma_cr * Ix / (hs/2),
Ix = 2 bc tc (hs/2)^2 + tw hs^3 / 12 (the FE model's section, hs = hw + tc).
Domain (D10): tc/bc <= 0.375 and L >= 3 hs. Overall result = all in-domain cases FE >= minimum.
Run from the project root.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import local_buckling as lb
import ltb_design as d

E = 73100.0
NU = 0.33
BLIND = {"B1": (1.5, 25.0, 2.0, 20.0), "B2": (1.0, 20.0, 1.5, 8.0), "B3": (3.0, 30.0, 5.0, 10.0)}
RES = "results/v3c_blind.txt"


def read_fe(path):
    fe = {}
    for line in open(path):
        t = line.split()
        if len(t) >= 4 and t[0] in BLIND:
            try:
                fe[(t[0], float(t[1]))] = float(t[3])
            except ValueError:
                pass
    return fe


if __name__ == "__main__":
    fe = read_fe(RES)
    if len(fe) != 9:
        print("expected 9 cases in %s, found %d" % (RES, len(fe)))
        sys.exit(1)
    print("%4s %5s %11s %11s %11s %6s %8s %7s %8s" % (
        "sec", "L", "FE", "0.92 B_hw", "M_local", "gov.", "FE/min", "domain", "t/b>0.2"))
    ok = True
    for (name, L), f in sorted(fe.items()):
        tw, hw, tc, bc = BLIND[name]
        hs = hw + tc
        ix = 2.0 * bc * tc * (hs / 2.0) ** 2 + tw * hs ** 3 / 12.0
        b_out = (bc - tw) / 2.0
        sig = float(lb.sigma_cr_outstand_design(E, NU, tc, b_out, L))
        m_loc = sig * ix / (hs / 2.0)
        m_des = d.mcr_design(E, NU, tw, hw, tc, bc, L)
        m_min = min(m_des, m_loc)
        gov = "local" if m_loc < m_des else "LTB"
        in_dom = (tc / bc <= 0.375) and (L >= 3.0 * hs)
        ratio = f / m_min
        if in_dom:
            ok = ok and ratio >= 1.0
        print("%4s %5.0f %11.1f %11.1f %11.1f %6s %8.4f %7s %8s" % (
            name, L, f, m_des, m_loc, gov, ratio, "yes" if in_dom else "no",
            "yes" if tc / b_out > lb.TB_MAX else "no"))
    print()
    print("RESULT (all in-domain cases FE >= min(design LTB, local)): %s" % ("PASS" if ok else "FAIL"))
