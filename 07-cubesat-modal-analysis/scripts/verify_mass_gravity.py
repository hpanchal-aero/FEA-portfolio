#!/usr/bin/env python3
"""
V4: model mass against geometry volume times density, and the assembled-input gravity reaction check.

    /usr/bin/python3 scripts/verify_mass_gravity.py

1. Mass: CAD structure mass (aluminium + rods, results/geometry_*.json) against the mesh structure mass
   (results/case_<case>.json, exact tet10 volumes times density). Criterion: within 0.1 %.
2. Gravity: the static 1 g reaction at the fixed base (scripts/mass_check_gravity.sh, g = 9810 mm/s^2) against
   total mass x 9.81 N. This is the independent check of the assembled solver input, because the payload mass is
   computed as the total minus the structure, so the total mass is the target by construction. Criterion: within 0.1 %.
Reads the printed "total force" block of simulation/<case>_grav/<case>_grav.dat; does not run the solver.
Writes results/verification_V4_mass.csv and results/verification_V4_gravity.csv. Exit code 0 when both pass.
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
LIMIT_PCT = 0.1
G = 9.81

MASS_CASES = [
    "A_t1mm_h3_hr1_fixed_b8", "A_t2mm_h3_hr1_fixed_b8", "A_t3mm_h3_hr1_fixed_b8",
    "B_h3_hr1_fixed_b8", "C_t2mm_m13_h3_hr1_fixed_b8",
    "A_t1mm_h2p5_hr1_fixed_b8", "A_t2mm_h2p5_hr0p85_fixed_b8", "B_h2p5_hr0p85_fixed_b8",
    "C_t2mm_m13_h2p5_hr0p85_fixed_b8", "A_t2mm_h4_hr1p5_fixed_b8",
]
GRAV_CASES = [
    "A_t2mm_h3_hr1_fixed_b8", "B_h3_hr1_fixed_b8", "C_t2mm_m13_h3_hr1_fixed_b8",
    "A_t2mm_h3_hr1_fixed_b8_M1kg", "A_t2mm_h3_hr1_fixed_b8_M2kg",
]


def geometry_file(case):
    for prefix, name in (("A_t1mm", "A_t1mm"), ("A_t2mm", "A_t2mm"), ("A_t3mm", "A_t3mm"),
                         ("B_", "B"), ("C_t2mm_m13", "C_t2mm_m13")):
        if case.startswith(prefix):
            return os.path.join(ROOT, "results", "geometry_%s.json" % name)
    sys.exit("ABORT: no geometry record known for %s" % case)


def read_total_force(path):
    lines = open(path).read().splitlines()
    for i, line in enumerate(lines):
        if "total force" in line:
            for nxt in lines[i + 1:i + 6]:
                p = nxt.split()
                if len(p) >= 3:
                    try:
                        return [float(x) for x in p[:3]]
                    except ValueError:
                        continue
    sys.exit("ABORT: no total force block found in %s" % path)


def main():
    ok = True
    rows = []
    print("1. structure mass: CAD against mesh")
    print("%-34s %12s %12s %10s  %s" % ("case", "CAD [g]", "mesh [g]", "diff %", "within %.1f %%" % LIMIT_PCT))
    for case in MASS_CASES:
        info = json.load(open(os.path.join(ROOT, "results", "case_%s.json" % case)))
        gpath = geometry_file(case)
        geo = json.load(open(gpath))
        for key in ("aluminium_mass_g", "rod_mass_g"):
            if key not in geo:
                sys.exit("ABORT: key %s missing in %s (keys: %s)" % (key, gpath, ", ".join(geo)))
        cad = geo["aluminium_mass_g"] + geo["rod_mass_g"]
        mesh = info["structure_mass_g"]
        diff = 100.0 * (mesh / cad - 1.0)
        good = abs(diff) < LIMIT_PCT
        ok = ok and good
        print("%-34s %12.4f %12.4f %10.4f  %s" % (case, cad, mesh, diff, "yes" if good else "NO"))
        rows.append([case, "%.4f" % cad, "%.4f" % mesh, "%.5f" % diff, "yes" if good else "no"])
    out = os.path.join(ROOT, "results", "verification_V4_mass.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "cad_structure_mass_g", "mesh_structure_mass_g", "difference_pct", "within_0p1pct"])
        w.writerows(rows)
    print("written:", out)

    print("\n2. gravity reaction at the fixed base")
    print("%-30s %9s %12s %12s %11s %9s %10s  %s" % ("case", "M [kg]", "expected [N]", "Fz [N]", "diff [N]", "diff %", "diff [g]", "within"))
    grows = []
    for case in GRAV_CASES:
        info = json.load(open(os.path.join(ROOT, "results", "case_%s.json" % case)))
        dat = os.path.join(ROOT, "simulation", "%s_grav" % case, "%s_grav.dat" % case)
        if not os.path.exists(dat):
            sys.exit("ABORT: %s not found. Create it with:\n  export CCX=/home/harsh/miniconda3/envs/ccx223/bin/ccx\n"
                     "  bash scripts/mass_check_gravity.sh %s" % (dat, case))
        fx, fy, fz = read_total_force(dat)
        m = info["total_mass_kg"]
        expected = m * G
        diff = fz - expected
        pct = 100.0 * diff / expected
        gram = diff / G * 1000.0
        good = abs(pct) < LIMIT_PCT and abs(fx) < 1e-3 * expected and abs(fy) < 1e-3 * expected
        ok = ok and good
        print("%-30s %9.3f %12.5f %12.5f %11.5f %9.4f %10.3f  %s" % (case, m, expected, fz, diff, pct, gram, "yes" if good else "NO"))
        grows.append([case, "%.3f" % m, "%.6f" % expected, "%.6f" % fz, "%.6f" % diff, "%.5f" % pct,
                      "%.4f" % gram, "%.3e" % fx, "%.3e" % fy, "yes" if good else "no"])
    out = os.path.join(ROOT, "results", "verification_V4_gravity.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "total_mass_kg", "expected_Fz_N", "reaction_Fz_N", "difference_N", "difference_pct",
                    "difference_mass_equivalent_g", "reaction_Fx_N", "reaction_Fy_N", "within_0p1pct"])
        w.writerows(grows)
    print("written:", out)
    print("V4 %s" % ("PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
