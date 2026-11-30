#!/usr/bin/env python3
"""
V6: CDS compliance of the Project 07 geometry (docs/specification.md, section 3.3).

    /usr/bin/python3 scripts/verify_cds_compliance.py [A_t1mm A_t2mm A_t3mm B C_t2mm_m13]

Imports the STEP files written by geometry/cubesat_geometry.py (geometry/cubesat_<name>.step) and measures
the rules of section 3.3 on the imported model, not on the constants used to build it. The "shall" rules
and the 3.1 envelope decide the verdict; "should" rules and notes are reported. Rules 2.2.6 and 2.2.13
(surface roughness, anodizing) are not modelled. Writes results/verification_V6_cds_compliance.csv.
This is a conformance check of the geometry against the standard; it does not validate the model.
"""
import csv
import os
import sys

import gmsh

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "geometry"))
import cubesat_geometry as cg  # noqa: E402  (classify() and the densities only)

ENV, LEN, TOL_DIM = 100.0, 113.5, 0.1    # drawing CDS-14-001
MAX_PROTRUSION = 6.5                     # 2.2.3
MIN_RAIL_W = 8.5                         # 2.2.5
MIN_CONTACT = 6.5                        # 2.2.8
MAX_COG = 20.0                           # 2.2.11, Table 2 (1U), mm
MIN_FILLET = 1.0                         # 2.2.7
MIN_CONTACT_FRAC = 0.75                  # 2.2.9
MAX_MASS_KG = 2.00                       # 2.2.10, Table 1 (1U)
STUDY_MASSES_KG = (1.0, 1.33, 2.0)       # decision D6
DEFAULT_CASES = ["A_t1mm", "A_t2mm", "A_t3mm", "B", "C_t2mm_m13"]


def measure(name):
    path = os.path.join(ROOT, "geometry", "cubesat_%s.step" % name)
    if not os.path.exists(path):
        raise SystemExit("ABORT: %s not found (run geometry/cubesat_geometry.py first)" % path)
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.add(name)
        gmsh.model.occ.importShapes(path)
        gmsh.model.occ.synchronize()
        occ = gmsh.model.occ
        xa, ya, za, xb, yb, zb = gmsh.model.getBoundingBox(-1, -1)
        out = {"ext": (xb - xa, yb - ya, zb - za),
               "protrusion": max(0.0, max(abs(xa), abs(xb), abs(ya), abs(yb)) - ENV / 2.0)}

        sides, areas, n_end = [], [], []
        for sz in (-1, 1):
            z = sz * LEN / 2.0
            faces = gmsh.model.getEntitiesInBoundingBox(-ENV, -ENV, z - cg.EPS, ENV, ENV, z + cg.EPS, 2)
            n_end.append(len(faces))
            for _, t in faces:
                a, b, c, d, e, f = gmsh.model.getBoundingBox(2, t)
                sides.append(min(d - a, e - b))
                areas.append(occ.getMass(2, t))
        out["n_end"] = n_end
        out["min_side"] = min(sides) if sides else 0.0
        out["min_area"] = min(areas) if areas else 0.0

        fil = []
        for _, t in gmsh.model.getEntities(2):
            if gmsh.model.getType(2, t) == "Cylinder":
                a, b, c, d, e, f = gmsh.model.getBoundingBox(2, t)
                if abs((f - c) - LEN) < 1e-3:
                    fil.append((min(d - a, e - b), f - c))
        out["fillets"] = fil

        body, rods = cg.classify()
        mt, mc = 0.0, [0.0, 0.0, 0.0]
        for tags, rho in ((body, cg.RHO_AL), (rods, cg.RHO_SS)):
            for t in tags:
                m = occ.getMass(3, t) * rho
                cm = occ.getCenterOfMass(3, t)
                mt += m
                for i in range(3):
                    mc[i] += m * cm[i]
        out["mass_g"] = mt * 1.0e6
        out["cog"] = [x / mt for x in mc]
        out["n_vol"] = (len(body), len(rods))
        return out
    finally:
        gmsh.finalize()


def rules(m):
    e = m["ext"]
    rows = []
    ok = abs(e[0] - ENV) <= TOL_DIM and abs(e[1] - ENV) <= TOL_DIM and abs(e[2] - LEN) <= TOL_DIM
    rows.append(("3.1", "shall", "envelope 100.0 x 100.0 x 113.5 mm +/-0.1",
                 "%.3f x %.3f x %.3f mm" % e, "PASS" if ok else "FAIL"))
    rows.append(("2.2.3", "shall", "protrusion beyond the rail plane <= 6.5 mm",
                 "%.3f mm" % m["protrusion"], "PASS" if m["protrusion"] <= MAX_PROTRUSION else "FAIL"))
    ends_ok = m["n_end"] == [4, 4]
    rows.append(("2.2.5", "shall", "rail width >= 8.5 mm",
                 "%.3f mm (end faces %d+%d)" % (m["min_side"], m["n_end"][0], m["n_end"][1]),
                 "PASS" if ends_ok and m["min_side"] >= MIN_RAIL_W - 1e-3 else "FAIL"))
    rows.append(("2.2.8", "shall", "rail end contact >= 6.5 x 6.5 mm",
                 "min side %.3f mm, min area %.2f mm2" % (m["min_side"], m["min_area"]),
                 "PASS" if ends_ok and m["min_side"] >= MIN_CONTACT and m["min_area"] >= MIN_CONTACT ** 2
                 else "FAIL"))
    cg_max = max(abs(c) for c in m["cog"])
    rows.append(("2.2.11", "shall", "CoG within +/-20 mm of the geometric centre",
                 "max |c| = %.2e mm" % cg_max, "PASS" if cg_max <= MAX_COG else "FAIL"))

    fil = m["fillets"]
    fil_ok = len(fil) == 4 and min(r for r, _ in fil) >= MIN_FILLET - 1e-3
    rows.append(("2.2.7", "should", "rail edges rounded, r >= 1 mm",
                 "%d long corner fillets, r = %s mm" % (len(fil), "/".join("%.3f" % r for r, _ in fil) or "-"),
                 "PARTIAL (documented: other rail edges sharp)" if fil_ok else "NOT MET"))
    frac = min(z for _, z in fil) / LEN if fil else 0.0
    rows.append(("2.2.9", "should", ">= 75 % of the rail length in contact",
                 "continuous rail edge %.1f %% of 113.5 mm" % (100.0 * frac),
                 "MET" if fil_ok and frac >= MIN_CONTACT_FRAC else "NOT MET"))
    masses_ok = m["mass_g"] / 1000.0 <= MAX_MASS_KG and max(STUDY_MASSES_KG) <= MAX_MASS_KG
    rows.append(("2.2.10", "note", "typical maximum mass 2.00 kg (1U)",
                 "structure %.1f g; study totals %s kg" % (m["mass_g"], "/".join("%.2f" % x for x in STUDY_MASSES_KG)),
                 "MET" if masses_ok else "NOT MET"))
    rows.append(("2.2.12", "should", "aluminium alloy structure",
                 "Al 6061-T6 in the model (rho %.3g t/mm3)" % cg.RHO_AL, "BY SPECIFICATION"))
    rows.append(("2.2.6", "should", "surface roughness below 1.6 um", "-", "NOT MODELLED"))
    rows.append(("2.2.13", "shall", "hard anodizing of external aluminium surfaces", "-", "NOT MODELLED"))
    return rows


def main():
    cases = sys.argv[1:] or DEFAULT_CASES
    all_rows, bad = [], 0
    for name in cases:
        m = measure(name)
        print("=== %s: structure + rods %.1f g, CoG %.1e %.1e %.1e mm, %d body + %d rod-half volumes ===" %
              ((name, m["mass_g"]) + tuple(m["cog"]) + m["n_vol"]))
        for rule, strength, req, meas, status in rules(m):
            print("%-6s %-7s %-46s %-46s %s" % (rule, strength, req, meas, status))
            all_rows.append([name, rule, strength, req, meas, status])
            if strength == "shall" and status not in ("PASS", "NOT MODELLED"):
                bad += 1
    out = os.path.join(ROOT, "results", "verification_V6_cds_compliance.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "rule", "strength", "requirement", "measured", "status"])
        w.writerows(all_rows)
    print("written:", out)
    print("V6: %d of the measured shall-rule checks failed across %d cases -> %s" %
          (bad, len(cases), "PASS" if bad == 0 else "FAIL"))
    sys.exit(0 if bad == 0 else 1)


if __name__ == "__main__":
    main()
