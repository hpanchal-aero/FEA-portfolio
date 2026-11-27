"""Closed-form local buckling of the spar web (shear) and cap outstand (compression).

Formulas (Timoshenko and Gere, Theory of Elastic Stability, Eq. 11.21 and 11.22
as reproduced in MIT OCW 2.080J Lecture 11):
  critical stress  sigma_cr = k pi^2 E / (12 (1 - nu^2)) (t / s)^2
  web shear, simply supported on four edges:  k = 5.35 + 4 (s / l)^2
  cap outstand, one edge free, the other simply supported,
  uniform compression:  k = 0.456 + (b / a)^2
with s the short side and l the long side of the web panel; b the outstand
width and a the panel length (rib spacing). Simply supported edges are a
conservative idealisation of the restraint by the neighbouring parts.

Design formulas (Amendments 6 to 10; the formulas above are the thin-plate
Amendment 4 forms, kept unchanged so that the V3a and V3b checks reproduce):
  web:  tau_cr = tau_thin / (1 + C_WEB (tw/hw)^2),  C_WEB = 14
        (verified by CalculiX for a/hw >= 2.8, tw/hw 0.027 to 0.1)
  cap:  sigma_cr = [6 (1 - nu)/pi^2 + (b/a)^2] pref (t/b)^2 (1 - S_CAP t/b),
        S_CAP = 0.72, pref = pi^2 E / (12 (1 - nu^2))
        (verified by CalculiX for t/b 0.025 to 0.2, a/b 4 to 20, nu = 0.33);
        in the knock-down t/b is capped at TB_MAX = 0.2 so that the factor
        stays positive; beyond that range the result is flagged.

Lateral-torsional buckling of the I-section between ribs (Timoshenko and
Gere, doubly symmetric I-beam, uniform moment, forked ends, unbraced length
L = rib spacing):
  M_cr = (pi / L) sqrt(E Iy G J) sqrt(1 + pi^2 E Cw / (G J L^2))
  Iy = 2 tc bc^3 / 12 + hw tw^3 / 12,  Cw = Iy hs^2 / 4,  hs = hw + tc,
  G = E / (2 (1 + nu))
Formula A (J = (2 bc tc^3 + hw tw^3) / 3; ltb_properties and ltb_mcr below) is the
thin-wall form. CalculiX (V3c) found it up to 11 % non-conservative for stout
sections, so it is kept only for the V3a checks. The design capacity is
ltb_design.mcr_design (Amendments 14 to 21): rectangle torsion constants
(formula B), clear web, knock-down 0.92, valid only inside the D10 domain
(tc/bc <= 0.375 and L >= 3 hs), reported by the key ltb_domain.
A uniform moment is conservative for a moment that decreases along the bay.
Units: mm, N, MPa.
"""
import numpy as np

import ltb_design as ltbd

C_WEB = 14.0         # web thickness knock-down constant (Amendment 10)
S_CAP = 0.72         # cap-outstand linear knock-down slope (Amendment 7)
TB_MAX = 0.2         # largest verified t/b of the outstand (Amendment 7)
WEB_TB_MAX = 0.1     # largest verified tw/hw of the web (Amendment 10)
WEB_RATIO_MIN = 2.8  # smallest verified a/hw of the web (Amendment 9)


def _prefactor(E, nu):
    return np.pi**2 * E / (12.0 * (1.0 - nu**2))


def shear_k(a, b):
    """Shear buckling coefficient of a simply supported a x b panel."""
    s = np.minimum(a, b)
    l = np.maximum(a, b)
    return 5.35 + 4.0 * (s / l)**2


def outstand_k(b, a):
    """Compression buckling coefficient of an outstand of width b, length a."""
    return 0.456 + (b / a)**2


def tau_cr_web(E, nu, tw, hw, a):
    """Critical shear stress of a web panel of height hw and length a [MPa]."""
    s = np.minimum(a, hw)
    return shear_k(a, hw) * _prefactor(E, nu) * (tw / s)**2


def sigma_cr_outstand(E, nu, tc, b_out, a):
    """Critical compressive stress of a cap outstand [MPa]."""
    return outstand_k(b_out, a) * _prefactor(E, nu) * (tc / b_out)**2


def tau_cr_web_design(E, nu, tw, hw, a):
    """Design critical shear stress of a web panel [MPa] (Amendment 10)."""
    return tau_cr_web(E, nu, tw, hw, a) / (1.0 + C_WEB * (tw / hw)**2)


def outstand_k_nu(b, a, nu):
    """Compression coefficient of an outstand with the nu-dependent long-strip term."""
    return 6.0 * (1.0 - nu) / np.pi**2 + (b / a)**2


def sigma_cr_outstand_design(E, nu, tc, b_out, a):
    """Design critical compressive stress of a cap outstand [MPa] (Amendments 7 and 9)."""
    tb = tc / b_out
    knock = 1.0 - S_CAP * np.minimum(tb, TB_MAX)
    return outstand_k_nu(b_out, a, nu) * _prefactor(E, nu) * tb**2 * knock


def ltb_properties(tw, hw, tc, bc):
    """Lateral section properties of the I-section, formula A (thin-wall J)."""
    iy = 2.0 * tc * bc**3 / 12.0 + hw * tw**3 / 12.0
    j = (2.0 * bc * tc**3 + hw * tw**3) / 3.0
    hs = hw + tc
    cw = iy * hs**2 / 4.0
    return iy, j, cw


def ltb_mcr(E, G, iy, j, cw, length):
    """Critical moment of lateral-torsional buckling, uniform moment [N*mm]."""
    return (np.pi / length) * np.sqrt(E * iy * G * j) \
        * np.sqrt(1.0 + np.pi**2 * E * cw / (G * j * length**2))


def local_buckling_factors(sec, res, E, nu, a):
    """Smallest local buckling factors over the span for one design (web shear,
    cap outstand, lateral-torsional buckling between ribs), with the design
    formulas of Amendments 7 to 10 and the LTB design capacity of Amendments
    14 to 21 (ltb_design.mcr_design); flags lists designs outside the verified
    range of the web and cap formulas.

    sec : section dict from beam.spar_section; res : result dict from beam.solve
    a   : panel length (rib spacing) [mm]
    Applied stresses: web shear at the neutral axis; cap bending stress at the
    cap mid-thickness. Factor = critical stress / applied stress (limit load).
    ltb_domain is False when any station violates the D10 domain of the LTB
    formula (tc/bc <= 0.375, a >= 3 hs) or has a rectangle with t > b (then
    the LTB factor is set to 0): such designs are rejected as unverified.
    """
    tw, hw, tc, bc = sec["tw"], sec["hw"], sec["tc"], sec["bc"]
    I, V, M = sec["I"], res["V"], res["M"]
    tau = res["vm_na"] / np.sqrt(3.0)
    sigma_cap = np.abs(M) * (hw / 2.0 + tc / 2.0) / I
    b_out = (bc - tw) / 2.0
    tiny = 1e-12
    f_web = tau_cr_web_design(E, nu, tw, hw, a) / np.maximum(tau, tiny)
    f_cap = sigma_cr_outstand_design(E, nu, tc, b_out, a) / np.maximum(sigma_cap, tiny)
    ltb_domain = bool(np.all(ltbd.domain_ok(hw, tc, bc, a)))
    try:
        f_ltb = ltbd.mcr_design(E, nu, tw, hw, tc, bc, a) / np.maximum(np.abs(M), tiny)
    except ValueError:
        f_ltb = np.zeros_like(np.abs(M))
        ltb_domain = False
    flags = []
    if np.any((tc / b_out > TB_MAX) & (f_cap < 3.0)):
        flags.append("cap t/b above %.1f with cap factor below 3" % TB_MAX)
    if np.any((tw / hw > WEB_TB_MAX) & (f_web < 3.0)):
        flags.append("web tw/hw above %.1f with web factor below 3" % WEB_TB_MAX)
    if np.any((a / hw < WEB_RATIO_MIN) & (f_web < 3.0)):
        flags.append("web a/hw below %.1f with web factor below 3" % WEB_RATIO_MIN)
    return dict(web=float(f_web.min()), cap=float(f_cap.min()), ltb=float(f_ltb.min()),
                web_station=int(np.argmin(f_web)), cap_station=int(np.argmin(f_cap)),
                ltb_station=int(np.argmin(f_ltb)), ltb_domain=ltb_domain, flags=flags)
