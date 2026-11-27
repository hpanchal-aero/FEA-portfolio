"""V3c step 1 (Amendment 14): formula B (rectangle torsion constant, 0.21 form)
against the exact St Venant series solution for a rectangle of long side b and
short side t:
    J = (b t^3 / 3) * [1 - (192 t / (pi^5 b)) * sum_{n odd} tanh(n pi b / (2 t)) / n^5]
Criteria (pre-registered in Amendment 14):
  (a) series square-section coefficient J/(b t^3) = 0.1406 within 0.0005
  (b) series converged: 399 terms vs 199 terms within 1e-9 relative
  (c) max |B/series - 1| <= 1 % for t/b from 0.005 to 1
Also prints the flange and web rectangles of sections S1 and S2 (information).
Run from the project root.
"""
import math

C_SERIES = 192.0 / math.pi ** 5


def j_series(b, t, nmax=399):
    if t > b:
        raise ValueError("series requires b >= t")
    s = 0.0
    for n in range(1, nmax + 1, 2):
        s += math.tanh(n * math.pi * b / (2.0 * t)) / n ** 5
    return b * t ** 3 / 3.0 * (1.0 - C_SERIES * (t / b) * s)


def j_formula_b(b, t):
    return b * t ** 3 * (1.0 / 3.0 - 0.21 * (t / b) * (1.0 - t ** 4 / (12.0 * b ** 4)))


def j_thin(b, t):
    return b * t ** 3 / 3.0


if __name__ == "__main__":
    grid = [0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.375, 0.5, 0.75, 1.0]
    print("%7s %10s %10s %10s %9s %9s" % ("t/b", "J series", "J formulaB", "J thin", "B/ser-1%", "thin/ser-1%"))
    worst = 0.0
    for r in grid:
        b, t = 1.0, r
        s = j_series(b, t)
        fb = j_formula_b(b, t)
        th = j_thin(b, t)
        e = 100.0 * (fb / s - 1.0)
        worst = max(worst, abs(e))
        print("%7.3f %10.6f %10.6f %10.6f %9.3f %9.3f" % (r, s, fb, th, e, 100.0 * (th / s - 1.0)))

    ksq = j_series(1.0, 1.0)
    conv = abs(j_series(1.0, 0.3, 399) / j_series(1.0, 0.3, 199) - 1.0)
    conv_sq = abs(j_series(1.0, 1.0, 399) / j_series(1.0, 1.0, 199) - 1.0)
    print()
    print("series square coefficient = %.6f (textbook 0.1406)" % ksq)
    print("convergence 399 vs 199 terms: t/b=0.3 %.2e, t/b=1 %.2e" % (conv, conv_sq))
    print("max |B/series - 1| over grid = %.3f %%" % worst)

    print()
    print("Sections (flange b=bc, t=tc; web b=hw, t=tw), J total = 2*flange + web [mm^4]")
    print("%4s %10s %10s %10s %9s %9s" % ("sec", "J thin", "J B", "J series", "B/ser-1%", "thin/ser-1%"))
    for name, (tw, hw, tc, bc) in (("S1", (0.8, 30.0, 1.0, 8.0)), ("S2", (2.0, 30.0, 3.0, 8.0))):
        jt = 2 * j_thin(bc, tc) + j_thin(hw, tw)
        jb = 2 * j_formula_b(bc, tc) + j_formula_b(hw, tw)
        js = 2 * j_series(bc, tc) + j_series(hw, tw)
        print("%4s %10.3f %10.3f %10.3f %9.3f %9.3f" % (name, jt, jb, js, 100.0 * (jb / js - 1.0), 100.0 * (jt / js - 1.0)))

    ok_a = abs(ksq - 0.1406) <= 0.0005
    ok_b = conv <= 1e-9 and conv_sq <= 1e-9
    ok_c = worst <= 1.0
    print()
    print("criteria: (a) %s  (b) %s  (c) %s" % ("ok" if ok_a else "FAIL", "ok" if ok_b else "FAIL", "ok" if ok_c else "FAIL"))
    print("RESULT: %s" % ("PASS" if (ok_a and ok_b and ok_c) else "FAIL"))
