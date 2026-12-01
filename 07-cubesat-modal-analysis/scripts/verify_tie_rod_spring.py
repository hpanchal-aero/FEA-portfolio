#!/usr/bin/env python3
"""
V5: tie-rod payload mode against a one-mass-on-a-spring estimate (specification section 9).

    /usr/bin/python3 scripts/verify_tie_rod_spring.py

Estimate. Each of the four tie rods is clamped at both end plates and the payload tie prevents rotation of its
mid-section, so a rod is a fixed-fixed beam loaded at mid-span: lateral stiffness k = 192 E I / L^3,
I = pi d^4 / 64. Four rods in parallel carry the payload mass M:
    f_est = sqrt(4 k / M) / (2 pi).
The estimate idealises the end plates as rigid and neglects the mass of the rods.
FE value: mean of the two lowest payload-lateral modes (variant_table.pick), the same number as in the
type-matched tables. Criterion V5: |f_FE / f_est - 1| below 15 % (reported for every case; exit code 1 if any case
exceeds it). Inputs: results/case_<case>.json (payload mass, rod modulus) and results/modes_<case>.csv.
Writes results/verification_V5_tie_rod_spring.csv.
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from variant_table import classify, load, pick  # noqa: E402

ROD_D, ROD_L, N_ROD = 3.0, 100.0, 4      # mm, mm, number of rods (specification D9)
LIMIT_PCT = 15.0
CASES = [
    "A_t2mm_h3_hr1_fixed_b8", "A_t1mm_h3_hr1_fixed_b8", "A_t3mm_h3_hr1_fixed_b8",
    "A_t2mm_h3_hr1_fixed_b8_M1kg", "A_t2mm_h3_hr1_fixed_b8_M2kg",
    "B_h3_hr1_fixed_b8", "C_t2mm_m13_h3_hr1_fixed_b8",
    "A_t2mm_h2p5_hr0p85_fixed_b8", "B_h2p5_hr0p85_fixed_b8", "C_t2mm_m13_h2p5_hr0p85_fixed_b8",
]


def main():
    inertia = math.pi * ROD_D ** 4 / 64.0
    rows, worst = [], 0.0
    print("rod second moment of area I = %.5f mm^4" % inertia)
    print("%-34s %10s %12s %10s %11s  %s" % ("case", "payload g", "f_est [Hz]", "f_FE [Hz]", "deviation %", "within %.0f %%" % LIMIT_PCT))
    for case in CASES:
        info = json.load(open(os.path.join(ROOT, "results", "case_%s.json" % case)))
        e_rod = info["rod_E_MPa"]
        mass_t = info["payload_mass_g"] * 1e-6                   # tonne
        k_total = N_ROD * 192.0 * e_rod * inertia / ROD_L ** 3   # N/mm
        f_est = math.sqrt(k_total / mass_t) / (2.0 * math.pi)
        p = pick(classify(load(case)), "lateral")
        if p is None:
            sys.exit("ABORT: no lateral modes found for %s" % case)
        f_fe = p[0]
        dev = 100.0 * (f_fe / f_est - 1.0)
        ok = abs(dev) < LIMIT_PCT
        worst = max(worst, abs(dev))
        print("%-34s %10.3f %12.2f %10.2f %11.2f  %s" % (case, info["payload_mass_g"], f_est, f_fe, dev, "yes" if ok else "NO"))
        rows.append([case, "%.3f" % info["payload_mass_g"], "%.4f" % f_est, "%.4f" % f_fe, "%.3f" % dev, "yes" if ok else "no"])
    out = os.path.join(ROOT, "results", "verification_V5_tie_rod_spring.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "payload_mass_g", "f_estimate_Hz", "f_FE_Hz", "deviation_pct", "within_15pct"])
        w.writerows(rows)
    n_out = sum(1 for r in rows if r[5] == "no")
    print("cases outside %.0f %%: %d of %d; largest absolute deviation %.2f %%" % (LIMIT_PCT, n_out, len(rows), worst))
    print("written:", out)
    sys.exit(0 if n_out == 0 else 1)


if __name__ == "__main__":
    main()
