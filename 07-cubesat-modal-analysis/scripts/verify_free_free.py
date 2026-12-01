#!/usr/bin/env python3
"""
V1: free-free modal solve, rigid-body modes (specification section 9).

    /usr/bin/python3 scripts/verify_free_free.py [<case>]      default: A_t2mm_h4_hr1p5_free_b8

The case is produced by
    /usr/bin/python3 scripts/write_ccx_modal.py mesh/A_t2mm_h4_hr1.5.inp --bc free
followed by a CalculiX run of simulation/<case>/<case>.inp.

Handling of the singular stiffness matrix: none. The input has no *BOUNDARY block and a plain *FREQUENCY step;
CalculiX 2.23 factorises it with SPOOLES and returns the rigid-body modes as eigenvalues of very small magnitude.
A negative eigenvalue is printed with a zero real frequency, so this script works from the eigenvalue and
uses an equivalent frequency f_eq = sqrt(|eigenvalue|) / (2 pi).

Criterion V1: six rigid-body modes, each with f_eq below 0.1 % of the first elastic frequency (mode 7).
Reads simulation/<case>/<case>.dat and results/case_<case>.json, writes results/verification_V1_free_free.csv.
Exit code 0 when V1 passes.
"""
import csv
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
CASE = sys.argv[1] if len(sys.argv) > 1 else "A_t2mm_h4_hr1p5_free_b8"
N_RB = 6
LIMIT_PCT = 0.1


def read_table(path):
    rows, on = [], False
    with open(path) as f:
        for line in f:
            if "E I G E N V A L U E" in line:
                on = True
                continue
            if on and "P A R T I C I P A T I O N" in line:
                break
            p = line.split()
            if on and len(p) == 5:
                try:
                    rows.append((int(p[0]), float(p[1]), float(p[3])))   # mode, eigenvalue, frequency in cycles/time
                except ValueError:
                    pass
    return rows


def main():
    info = json.load(open(os.path.join(ROOT, "results", "case_%s.json" % CASE)))
    if info["bc"] != "free":
        sys.exit("ABORT: case %s is not a free-free case (bc = %s)" % (CASE, info["bc"]))
    path = os.path.join(ROOT, "simulation", CASE, CASE + ".dat")
    if not os.path.exists(path):
        sys.exit("ABORT: %s not found; run the case first" % path)
    rows = read_table(path)
    if len(rows) < N_RB + 1 or [r[0] for r in rows] != list(range(1, len(rows) + 1)):
        sys.exit("ABORT: eigenvalue table incomplete or not numbered 1..n (%d rows)" % len(rows))
    f_first = rows[N_RB][2]
    if f_first <= 0.0:
        sys.exit("ABORT: mode %d has a non-positive frequency %.4g" % (N_RB + 1, f_first))

    out_rows, ok = [], True
    print("V1 free-free case %s" % CASE)
    print("mode  eigenvalue [(rad/s)^2]   f_equivalent [Hz]   % of first elastic   status")
    for mode, lam, f in rows[:N_RB]:
        f_eq = math.sqrt(abs(lam)) / (2.0 * math.pi)
        pct = 100.0 * f_eq / f_first
        status = "PASS" if pct < LIMIT_PCT else "FAIL"
        ok = ok and status == "PASS"
        print("%4d  %20.6e  %18.6e  %19.3e   %s" % (mode, lam, f_eq, pct, status))
        out_rows.append([mode, "%.6e" % lam, "%.6e" % f_eq, "%.6e" % pct, "rigid-body", status])
    mode, lam, f = rows[N_RB]
    print("%4d  %20.6e  %18.6e  %19s   first elastic mode" % (mode, lam, f, "-"))
    out_rows.append([mode, "%.6e" % lam, "%.6e" % f, "", "first elastic", "-"])
    ratio = lam / max(abs(r[1]) for r in rows[:N_RB])
    print("eigenvalue of the first elastic mode / largest rigid-body magnitude: %.3e" % ratio)
    print("V1 %s: six rigid-body modes, each below %.1f %% of the first elastic frequency (%.4f Hz)"
          % ("PASS" if ok else "FAIL", LIMIT_PCT, f_first))

    out = os.path.join(ROOT, "results", "verification_V1_free_free.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mode", "eigenvalue_rad2_per_s2", "f_equivalent_Hz", "percent_of_first_elastic", "role", "status"])
        w.writerows(out_rows)
    print("written:", out)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
