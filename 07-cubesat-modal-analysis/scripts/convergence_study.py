#!/usr/bin/env python3
"""
V3 mesh-convergence analysis for three Project 07 cases (coarse, medium, fine).

    /usr/bin/python3 scripts/convergence_study.py <coarse> <medium> <fine> --tag NAME

Characteristic size h = (V / N_elements)^(1/3) from results/case_<case>.json.
Per mode: successive changes, observed order p from the three values (capped at 4, the theoretical
eigenvalue rate 2k for k = 2 quadratic elements; p = 2 is assumed and flagged when it cannot be
determined or is below 1 (rule added after the first run, which gave unreliable error bars for modes
with p below 1)), Richardson extrapolation, error of the fine level and GCI (Fs = 1.25, Celik et al. 2008).
Criterion V3: modes 1-6 change by less than 1 % between the two finest levels.
Writes results/convergence_<tag>.csv and figures/convergence_<tag>.png. Exit code 0 when V3 passes.
"""
import argparse
import csv
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy.optimize import brentq  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from modes_summary import read_freqs  # noqa: E402

P_CAP, P_ASSUMED, P_MIN, FS = 4.0, 2.0, 1.0, 1.25
OKABE = ["#0072B2", "#E69F00", "#009E73", "#D55E00", "#CC79A7", "#56B4E9"]
MARKS = ["o", "s", "^", "D", "v", "P"]


def size_info(case):
    info = json.load(open(os.path.join(ROOT, "results", "case_%s.json" % case)))
    n = sum(v["elements"] for v in info["sets"].values())
    vol = sum(v["volume_mm3"] for v in info["sets"].values())
    return n, (vol / n) ** (1.0 / 3.0)


def observed_order(e21, e32, r21, r32):
    if e21 * e32 <= 0 or abs(e32) >= abs(e21):
        return np.nan
    target = e21 / e32
    g = lambda p: r32 ** p * (r21 ** p - 1.0) / (r32 ** p - 1.0) - target
    try:
        return brentq(g, 0.2, 12.0)
    except ValueError:
        return np.nan


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cases", nargs=3)
    ap.add_argument("--tag", default="study")
    args = ap.parse_args()
    cases = args.cases

    freqs = [read_freqs(os.path.join(ROOT, "simulation", c, c + ".dat")) for c in cases]
    n = min(len(f) for f in freqs)
    sizes = [size_info(c) for c in cases]
    h = [s[1] for s in sizes]
    r21, r32 = h[0] / h[1], h[1] / h[2]
    for c, (nel, hh) in zip(cases, sizes):
        print("%-32s elements %7d  h = %.4f mm" % (c, nel, hh))
    print("refinement ratios r21 = %.4f, r32 = %.4f" % (r21, r32))

    rows = []
    print("mode      f1       f2       f3   d21[%]   d32[%]  p_obs p_used   f_ext  err_fine[%]  GCI[%]")
    for k in range(1, n + 1):
        f1, f2, f3 = freqs[0][k], freqs[1][k], freqs[2][k]
        e21, e32 = f2 - f1, f3 - f2
        p_obs = observed_order(e21, e32, r21, r32)
        flag = ""
        if np.isnan(p_obs) or p_obs < P_MIN:
            p, flag = P_ASSUMED, "*"
        else:
            p = min(p_obs, P_CAP)
        fext = f3 + e32 / (r32 ** p - 1.0)
        err_fine = (f3 - fext) / fext * 100.0
        gci = FS * abs(e32 / f3) / (r32 ** p - 1.0) * 100.0
        d21, d32 = e21 / f1 * 100.0, e32 / f2 * 100.0
        rows.append([k, f1, f2, f3, d21, d32, p_obs, p, fext, err_fine, gci, flag])
        print("%4d %8.2f %8.2f %8.2f %8.3f %8.3f %6s %6.2f %8.2f %10.3f %8.3f %s"
              % (k, f1, f2, f3, d21, d32, "nan" if np.isnan(p_obs) else "%.2f" % p_obs, p, fext, err_fine, gci, flag))
    print("* order not determinable (non-monotone steps) or below %.1f (not asymptotic): p = %.1f assumed"
          % (P_MIN, P_ASSUMED))

    out_csv = os.path.join(ROOT, "results", "convergence_%s.csv" % args.tag)
    with open(out_csv, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["mode", "f_coarse", "f_medium", "f_fine", "d_coarse_medium_pct", "d_medium_fine_pct",
                    "p_observed", "p_used", "f_extrapolated", "error_fine_pct", "GCI_fine_pct", "p_assumed_flag"])
        w.writerows(rows)
    print("written:", out_csv)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11.5, 4.6))
    modes = np.arange(1, n + 1)
    ax1.semilogy(modes, np.abs([r[4] for r in rows]), "o-", color=OKABE[0], lw=1.2, ms=5, label="coarse to medium")
    ax1.semilogy(modes, np.abs([r[5] for r in rows]), "s-", color=OKABE[1], lw=1.2, ms=5, label="medium to fine")
    ax1.axhline(1.0, color="#444444", ls="--", lw=1.0, label="V3 criterion (1 %)")
    ax1.set_xlabel("mode")
    ax1.set_ylabel("|change in frequency| between levels [%]")
    ax1.set_title("Change between successive mesh levels")
    ax1.set_xticks(modes[::2])
    ax1.grid(alpha=0.25, lw=0.5)
    ax1.legend(frameon=False, fontsize=9)
    for j in range(6):
        r = rows[j]
        y = [(f - r[8]) / r[8] * 100.0 for f in (r[1], r[2], r[3])]
        ax2.plot(h, y, MARKS[j] + "-", color=OKABE[j], lw=1.2, ms=5, label="mode %d (%.0f Hz)" % (r[0], r[3]))
    ax2.axhline(0.0, color="#444444", lw=0.8)
    ax2.set_xlabel("characteristic size h = (V/N)^(1/3) [mm]")
    ax2.set_ylabel("error vs extrapolated frequency [%]")
    ax2.set_title("Modes 1-6 approaching the extrapolated value")
    ax2.grid(alpha=0.25, lw=0.5)
    ax2.legend(frameon=False, fontsize=8)
    fig.tight_layout()
    os.makedirs(os.path.join(ROOT, "figures"), exist_ok=True)
    out_png = os.path.join(ROOT, "figures", "convergence_%s.png" % args.tag)
    fig.savefig(out_png, dpi=200)
    print("written:", out_png)

    worst = max(abs(r[5]) for r in rows[:6])
    ok = worst < 1.0
    print("V3: modes 1-6 maximum change between the two finest levels = %.3f %% -> %s" % (worst, "PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
