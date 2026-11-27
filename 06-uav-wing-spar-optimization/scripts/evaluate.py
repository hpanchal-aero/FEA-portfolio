"""Design-space evaluator for Project 06 (Amendment 23).

One design = spar section variables + rib count + material. evaluate() runs the tapered
beam (beam.py, verified V1, V2), the local-buckling constraints (local_buckling.py: web
shear, cap outstand, LTB between ribs; V3a, V3b, V3c) and the rib mass, and reports mass,
constraint margins, the binding constraint and feasibility.

Variables (dict x): tw web thickness, bc cap width, tcr cap thickness at the root, tct cap
thickness at the tip (linear taper), xc spar position (fraction of chord), n_ribs interior
ribs (uniform spacing SPAN / (n_ribs + 1); ribs also at the root and the tip).
Load (D3): 10 kg MTOW, n = 3.8, half-wing lift n m g / 2 = 186.39 N, elliptical; spar
self-weight at n g. Limit load. Units: mm, N, MPa, tonne; masses reported in g.

Constraints (margin = capacity / requirement, feasible when every margin >= 1):
  stress      allowable (yield / 1.5) / max von Mises
  deflection  50 mm / tip deflection (D4)
  web, cap, ltb   buckling factor / 1.5 (D8 adds LTB)
A design is also "unverified" (and counted infeasible) when ltb_domain is False (D10) or
when a verified-range flag of the web or cap formula is raised.
Ribs (spec section 3): solid airfoil plates, 1.5 mm, Al 2024-T3, not variables.
Caps follow the airfoil envelope (trim = True, as in the Project 03 CAD); the buckling
formulas assume flat caps (limitation).

Sensitivity hook (Amendment 50, decision D13-A): environment variable P06_LTB_CREDIT multiplies the beam LTB
factor in the ltb margin. Default 1.0 = the verified model (all published results). A value above 1 relaxes the
LTB requirement for the sensitivity study only (the shell FE found the beam LTB factor conservative by 2.3 to 2.5).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beam
import local_buckling as lb
import materials as mt

N_LOAD = 3.8
MTOW_KG = 10.0
LIFT = N_LOAD * MTOW_KG * 9.81 / 2.0
DEFL_LIMIT = 0.05 * beam.SPAN
FOS = 1.5
F_BUCKLE_MIN = 1.5
RIB_T = 1.5
RIB_MATERIAL = "Al2024T3"
NZ = 401
LTB_CREDIT = float(os.environ.get("P06_LTB_CREDIT", "1.0"))

# area of the NACA 0012 section as a fraction of chord^2: 2 * integral of the half-thickness
AREA_FRACTION = 2.0 * 0.6 * (0.2969 * 2.0 / 3.0 - 0.1260 / 2.0 - 0.3516 / 3.0
                             + 0.2843 / 4.0 - 0.1015 / 5.0)


def rib_mass_g(n_ribs):
    """Mass of the ribs [g]: n_ribs interior ribs plus the root and tip ribs."""
    z = np.arange(int(n_ribs) + 2) * beam.SPAN / (int(n_ribs) + 1)
    c = beam.chord(z)
    rho = mt.MATERIALS[RIB_MATERIAL]["rho"]
    return float(np.sum(AREA_FRACTION * c ** 2) * RIB_T * rho * 1.0e6)


def evaluate(x, material, basis="typ", nz=NZ):
    """Evaluate one design; x keys: tw, bc, tcr, tct, xc, n_ribs."""
    mat = mt.MATERIALS[material]
    E, nu, rho = mat["E"], mat["nu"], mat["rho"]
    allow = mt.allowable(material, basis, FOS)
    n = int(x["n_ribs"])
    a = beam.SPAN / (n + 1)
    out = dict(x)
    out.update(material=material, basis=basis, rib_spacing=a, allow=allow)
    z = np.linspace(0.0, beam.SPAN, nz)
    try:
        sec = beam.spar_section(z, x["tw"], x["bc"], x["tcr"], x["tct"], x["xc"])
    except ValueError:
        out.update(valid=False, feasible=False, unverified=False, binding="geometry",
                   mass_g=float("nan"), flags=[])
        return out
    res = beam.solve(z, sec, E, rho, LIFT, N_LOAD)
    fac = lb.local_buckling_factors(sec, res, E, nu, a)
    m_spar = res["mass"] * 1.0e6
    m_rib = rib_mass_g(n)
    defl = abs(res["tip_deflection"])
    margins = dict(stress=float(allow / res["max_vm"]), deflection=float(DEFL_LIMIT / defl),
                   web=fac["web"] / F_BUCKLE_MIN, cap=fac["cap"] / F_BUCKLE_MIN,
                   ltb=fac["ltb"] * LTB_CREDIT / F_BUCKLE_MIN)
    unverified = (not fac["ltb_domain"]) or len(fac["flags"]) > 0
    out.update(valid=True, mass_spar_g=m_spar, mass_rib_g=m_rib, mass_g=m_spar + m_rib,
               max_vm=float(res["max_vm"]), defl=defl, f_web=fac["web"], f_cap=fac["cap"],
               f_ltb=fac["ltb"], ltb_domain=fac["ltb_domain"], flags=fac["flags"],
               margins=margins, binding=min(margins, key=margins.get), unverified=unverified,
               ltb_credit=LTB_CREDIT,
               feasible=bool(all(v >= 1.0 for v in margins.values()) and not unverified))
    return out
