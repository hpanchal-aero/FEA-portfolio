"""LTB design capacity of the spar I-section between ribs (Amendments 14-21, D9, D10).

Uniform moment, forked ends, C1 = 1 (NCCI SN003b Eq. 3 form):
  M_cr = (pi/L) sqrt(E Iy G J) sqrt(1 + pi^2 E Cw / (G J L^2))
  Iy = 2 tc bc^3/12 + hw tw^3/12 ;  hs = hw + tc ;  Cw = Iy hs^2 / 4 ;  G = E/(2(1+nu))
Torsion constant J = 2 J_rect(bc, tc) + J_rect(hw, tw) with formula B for a rectangle
(long side b, short side t):  J = b t^3 (1/3 - 0.21 (t/b)(1 - t^4/(12 b^4))).
Formula B agrees with the exact St Venant series within 0.261 % for t/b 0.005-1
(check_j_series.py, results/v3a_j_series.txt).

hw is the clear web height (design definition). The V3c shell model and the registered
formula B of run_v3c_ltb.py use the web height hs = hw + tc (cap mid-plane to cap
mid-plane); that variant is obtained by calling mcr_uniform(..., hw + tc, ..., hs = hw + tc).

Design capacity = KNOCKDOWN * M_cr (clear web). The knock-down bounds the worst observed
CalculiX/formula ratio inside the verified domain (0.9299, S2 at L = 100) and was tested
blind on B1, B2, B3 (Amendments 17-21). Validity domain (D10): tc/bc <= 0.375 and
L >= 3 hs; designs outside it are rejected as unverified (domain_ok).
All functions accept numpy arrays (sections vary along the span). Units: mm, N, MPa; M in N*mm.
"""
import numpy as np

KNOCKDOWN = 0.92
TB_DOMAIN_MAX = 0.375   # largest verified cap tc/bc (S2)
LENGTH_RATIO_MIN = 3.0  # smallest verified L/hs (S2 at L = 100: 3.03)


def j_rect(b, t):
    """Torsion constant of a solid rectangle, formula B (b = long side)."""
    b = np.asarray(b, dtype=float)
    t = np.asarray(t, dtype=float)
    if np.any(t > b):
        raise ValueError("j_rect requires b >= t")
    return b * t ** 3 * (1.0 / 3.0 - 0.21 * (t / b) * (1.0 - t ** 4 / (12.0 * b ** 4)))


def section_props(tw, hw, tc, bc, hs=None):
    """Return (Iy, J, Cw): web tw x hw, caps bc x tc; hs defaults to hw + tc."""
    if hs is None:
        hs = hw + tc
    iy = 2.0 * tc * bc ** 3 / 12.0 + hw * tw ** 3 / 12.0
    j = 2.0 * j_rect(bc, tc) + j_rect(hw, tw)
    cw = iy * hs ** 2 / 4.0
    return iy, j, cw


def mcr_uniform(E, nu, tw, hw, tc, bc, length, hs=None):
    """Elastic critical moment, uniform moment, unreduced [N*mm]."""
    g = E / (2.0 * (1.0 + nu))
    iy, j, cw = section_props(tw, hw, tc, bc, hs)
    return (np.pi / length) * np.sqrt(E * iy * g * j) * np.sqrt(
        1.0 + np.pi ** 2 * E * cw / (g * j * length ** 2))


def mcr_design(E, nu, tw, hw, tc, bc, length):
    """Design capacity = KNOCKDOWN * elastic critical moment (clear web) [N*mm]."""
    return KNOCKDOWN * mcr_uniform(E, nu, tw, hw, tc, bc, length)


def domain_ok(hw, tc, bc, length):
    """True where the LTB design formula is inside its verified domain (D10)."""
    hw = np.asarray(hw, dtype=float)
    tc = np.asarray(tc, dtype=float)
    return (tc / bc <= TB_DOMAIN_MAX) & (length >= LENGTH_RATIO_MIN * (hw + tc))
