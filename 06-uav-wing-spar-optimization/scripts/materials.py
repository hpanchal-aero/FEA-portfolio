"""Material properties for Project 06 (units: mm, N, tonne, s, MPa).

Source and caveats: docs/specification.md, Amendment 1.
Typical values are not design allowables. Minimums are the Aluminum
Standards and Data Table 11.1 extrusion limits (up to 0.249 in).
"""

KSI = 6.894757  # MPa per ksi

MATERIALS = {
    "Al2024T3": dict(E=73100.0, nu=0.33, rho=2.78e-9,
                     sy_typ=345.0, su_typ=483.0,
                     sy_min=42.0 * KSI, su_min=57.0 * KSI),
    "Al7075T6": dict(E=71700.0, nu=0.33, rho=2.81e-9,
                     sy_typ=503.0, su_typ=572.0,
                     sy_min=70.0 * KSI, su_min=78.0 * KSI),
    "Ti6Al4V": dict(E=113800.0, nu=0.342, rho=4.43e-9,
                    sy_typ=880.0, su_typ=950.0,
                    sy_min=None, su_min=None),
}


def yield_stress(name, basis="typ"):
    """Yield stress in MPa; basis is 'typ' or 'min'."""
    value = MATERIALS[name]["sy_" + basis]
    if value is None:
        raise ValueError("no %s yield value recorded for %s" % (basis, name))
    return value


def allowable(name, basis="typ", fos=1.5):
    """Allowable stress at limit load: yield / fos."""
    return yield_stress(name, basis) / fos


if __name__ == "__main__":
    print("%-10s %8s %6s %10s %8s %8s %10s %10s"
          % ("material", "E[MPa]", "nu", "rho[t/mm3]", "sy_typ", "sy_min",
             "allow_typ", "allow_min"))
    for name, m in MATERIALS.items():
        amin = "%10.1f" % allowable(name, "min") if m["sy_min"] else "%10s" % "n/a"
        symin = "%8.1f" % m["sy_min"] if m["sy_min"] else "%8s" % "n/a"
        print("%-10s %8.0f %6.3f %10.3e %8.1f %s %10.1f %s"
              % (name, m["E"], m["nu"], m["rho"], m["sy_typ"], symin,
                 allowable(name, "typ"), amin))
