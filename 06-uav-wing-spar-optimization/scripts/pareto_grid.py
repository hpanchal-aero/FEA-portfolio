"""Pareto front of spar + rib mass against tip deflection from the V5 grids (Amendment 32; figure style Amendment 65).

Uses the stored grids results/v5_grid_<material>_typ_N0-10.npz (no new evaluations). A design is
admissible if it is valid, verified, and satisfies the stress, web, cap and LTB constraints (margin
>= 1); the tip-deflection constraint is replaced by a swept limit. Self-check: with the 50 mm limit
the admissible set must reproduce the stored feasible flag exactly and the grid optimum mass.
Outputs: results/v5_pareto_grid.csv, results/v5_pareto_grid.txt (stdout), figures/v5_pareto_mass_deflection.png
Usage (project root): python3 scripts/pareto_grid.py
"""
import csv
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

INK, INK2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": INK2, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "lines.linewidth": 2.0, "savefig.dpi": 200,
})

MATERIALS = [("Al2024T3", "Al 2024-T3", "#257de0"), ("Al7075T6", "Al 7075-T6", "#f47230"), ("Ti6Al4V", "Ti-6Al-4V", "#00b894")]
LIMITS = [50, 40, 35, 30, 25, 20, 15, 12, 10, 8, 7, 6, 5, 4, 3]
BIND = ["stress", "web", "cap", "ltb"]
DEFL_LIMIT = 50.0


def load(material):
    d = np.load(os.path.join("results", "v5_grid_%s_typ_N0-10.npz" % material))
    cols = list(d["cols"])
    X, Y = d["X"], d["Y"]
    return X, {c: Y[:, i] for i, c in enumerate(cols)}


def admissible(c):
    m = np.min(np.vstack([c["m_stress"], c["m_web"], c["m_cap"], c["m_ltb"]]), axis=0)
    return (c["valid"] == 1.0) & (c["unverified"] == 0.0) & (m >= 1.0)


def front(c, adm):
    idx = np.where(adm)[0]
    order = idx[np.lexsort((c["mass"][idx], c["defl"][idx]))]   # defl ascending, then mass
    keep, best = [], np.inf
    for i in order:
        if c["mass"][i] < best - 1e-9:
            keep.append(i)
            best = c["mass"][i]
    return np.array(keep)


if __name__ == "__main__":
    rows = []
    fig, ax = plt.subplots(figsize=(7.5, 4.8))
    ok = True
    for material, label, color in MATERIALS:
        X, c = load(material)
        adm = admissible(c)
        feas_stored = c["feasible"] == 1.0
        feas_rebuilt = adm & (c["defl"] <= DEFL_LIMIT)
        same = bool(np.array_equal(feas_stored, feas_rebuilt))
        # the stored feasible flag uses margin m_defl >= 1 with limit 50 mm: compare as well
        same_m = bool(np.array_equal(feas_stored, adm & (c["m_defl"] >= 1.0)))
        gopt = c["mass"][feas_stored].min()
        fr = front(c, adm)
        fr50 = fr[c["defl"][fr] <= DEFL_LIMIT]
        ok = ok and same_m and abs(c["mass"][fr50].min() - gopt) < 1e-9
        print("material %s: admissible %d, stored feasible %d, rebuilt (m_defl) identical %s, rebuilt (defl <= 50) identical %s, front size %d" % (
            label, adm.sum(), feas_stored.sum(), same_m, same, len(fr)))
        print("  grid optimum %.3f g; front minimum at defl <= 50 mm %.3f g" % (gopt, c["mass"][fr50].min()))
        print("   limit[mm]  mass[g]   defl[mm]  N    tw     bc   tcr   tct    xc  binding   mass vs 50 mm")
        base = None
        for lim in LIMITS:
            sel = fr[c["defl"][fr] <= lim]
            if len(sel) == 0:
                print("   %6.1f   no admissible design" % lim)
                rows.append([material, lim, "", "", "", "", "", "", "", "", ""])
                continue
            i = sel[np.argmin(c["mass"][sel])]
            if lim == 50:
                base = c["mass"][i]
            mm = np.array([c["m_stress"][i], c["m_web"][i], c["m_cap"][i], c["m_ltb"][i]])
            bind = BIND[int(np.argmin(mm))]
            if c["defl"][i] >= 0.995 * lim:
                bind = "deflection"
            print("   %6.1f %9.3f %9.3f %3d %5.2f %6.1f %5.1f %5.1f %5.2f  %-10s %+6.1f %%" % (
                lim, c["mass"][i], c["defl"][i], int(X[i, 5]), X[i, 0], X[i, 1], X[i, 2], X[i, 3], X[i, 4], bind,
                100.0 * (c["mass"][i] / base - 1.0)))
            rows.append([material, lim, round(c["mass"][i], 3), round(c["defl"][i], 3), int(X[i, 5]), X[i, 0], X[i, 1], X[i, 2], X[i, 3], X[i, 4], bind])
        xs = np.append(c["defl"][fr], DEFL_LIMIT)
        ys = np.append(c["mass"][fr], c["mass"][fr][-1])
        ax.step(xs, ys, where="post", color=color, lw=2.0, label=label)
    ax.axvline(DEFL_LIMIT, color=INK2, lw=1.0, ls="--")
    ax.set_ylim(190, 650)
    ax.text(DEFL_LIMIT - 0.8, 640, "D4 limit 50 mm", ha="right", va="top", fontsize=8, color=INK2)
    ax.set_xlabel("tip deflection at limit load [mm]")
    ax.set_ylabel("spar + rib mass [g]")
    ax.set_title("Mass-deflection Pareto front (grid, typical yield, N = 0..10)")
    ax.set_xlim(0, 55)
    ax.legend(frameon=False, loc="upper right", bbox_to_anchor=(0.98, 0.9))
    fig.text(0.01, 0.005, "Grid values; about 2 to 3 % above the DE optimum on the plateau. Below about 6 mm the fronts sit on design-variable bounds.",
             fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    os.makedirs("figures", exist_ok=True)
    fig.savefig(os.path.join("figures", "v5_pareto_mass_deflection.png"))
    with open(os.path.join("results", "v5_pareto_grid.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["material", "limit_mm", "mass_g", "defl_mm", "N", "tw", "bc", "tcr", "tct", "xc", "binding"])
        w.writerows(rows)
    print("SELF-CHECK: %s" % ("PASS" if ok else "FAIL"))
