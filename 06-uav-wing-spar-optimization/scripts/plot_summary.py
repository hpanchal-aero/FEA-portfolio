"""Summary figures for Project 06 from stored result files (Amendments 62 and 63). No evaluations.
Figures (figures/): fig_mass_vs_N.png, fig_constraint_limits.png, fig_ltb_credit.png, fig_sensitivity_elasticity.png,
fig_margins_at_optimum.png.
Usage (project root): python3 scripts/plot_summary.py
"""
import csv
import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Patch

R, F = "results", "figures"
INK, INK2, GRID, SURF = "#191919", "#666666", "#e6e6e6", "#ffffff"
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"

plt.rcParams.update({
    "figure.facecolor": SURF, "axes.facecolor": SURF, "savefig.facecolor": SURF,
    "axes.edgecolor": INK2, "text.color": INK, "axes.labelcolor": INK,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left",
    "lines.linewidth": 2.0, "savefig.dpi": 200,
})


def read(fn):
    path = os.path.join(R, fn)
    if not os.path.isfile(path):
        sys.exit("MISSING FILE: " + path)
    with open(path) as f:
        return f.read()


def grid_best(fn):
    m = re.search(r"best feasible mass ([0-9.]+) g", read(fn))
    if not m:
        sys.exit("no 'best feasible mass' line in " + fn)
    return float(m.group(1))


def de_opt(fn, index=0):
    m = re.findall(r"optimum ([0-9.]+) g at N (\d+)", read(fn))
    if len(m) <= index:
        sys.exit("no optimum line in " + fn)
    return float(m[index][0])


def parse_mass_vs_n():
    """Per material: list of (N, mass, margins[stress, deflection, web, cap, ltb]) from the optimizer table."""
    data, cur = {}, None
    for line in read("v5_optimizer_v2_typ.txt").splitlines():
        if line.startswith("material "):
            cur = line.split()[1]
            data[cur] = []
            continue
        m = re.match(r"^\s+(\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s+(\d+\.\d+)\s", line)
        mm = re.search(r"\[\s*([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s+([0-9.]+)\s*\]", line)
        if m and mm and cur is not None and len(data[cur]) < 11:
            data[cur].append((int(m.group(1)), float(m.group(2)), [float(mm.group(i)) for i in range(1, 6)]))
    for k, v in data.items():
        if [p[0] for p in v] != list(range(11)):
            sys.exit("N rows of %s are not 0..10: %s" % (k, [p[0] for p in v]))
    return data


def parse_elasticity(fn):
    out, cur = {}, None
    for line in read(fn).splitlines():
        if line.startswith("variable "):
            cur = line.split()[1]
            continue
        parts = line.split()
        if cur and parts and parts[0] == "+5%" and len(parts) >= 5:
            try:
                out[cur] = float(parts[4])
            except ValueError:
                pass
    return out


def fig_mass_vs_n(data):
    fig, ax = plt.subplots(figsize=(7, 4.2))
    cols = {"Al2024T3": BLUE, "Al7075T6": ORANGE, "Ti6Al4V": AQUA}
    offs = {"Al2024T3": (-14, -24), "Al7075T6": (-26, 12), "Ti6Al4V": (8, 12)}
    for mat, pts in data.items():
        n = [p[0] for p in pts]
        m = [p[1] for p in pts]
        ax.plot(n, m, color=cols[mat], label=mat, marker="o", markersize=5)
        i = m.index(min(m))
        ax.plot(n[i], m[i], "o", markersize=10, markerfacecolor="none", markeredgecolor=cols[mat], markeredgewidth=2)
        ax.annotate("%.1f g (N %d)" % (m[i], n[i]), (n[i], m[i]), xytext=offs[mat], textcoords="offset points",
                    fontsize=8, color=INK)
    ax.set_ylim(160, 530)
    ax.set_xlabel("interior rib count N")
    ax.set_ylabel("optimum mass, spar + ribs [g]")
    ax.set_xticks(range(11))
    ax.set_title("Optimum mass against rib count (typical yield, credit 1.0)")
    ax.legend(frameon=False, loc="upper left")
    fig.text(0.01, 0.005, "N 10 is a different design regime (stiff, heavy spar); each point is the best of 3 seeds x 3 restarts.",
             fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(F, "fig_mass_vs_N.png"))
    plt.close(fig)


def fig_constraint_limits():
    rows = []
    with open(os.path.join(R, "constraint_sensitivity.csv")) as f:
        for r in csv.DictReader(f):
            rows.append((r["group"], r["limit_changed"].split(" (baseline")[0], r["method"], float(r["dmass_pct"])))
    fig, ax = plt.subplots(figsize=(8.5, 5.4))
    cmap = {"grid": BLUE, "DE": ORANGE}
    ys = list(range(len(rows)))[::-1]
    for y, (g, lab, meth, d) in zip(ys, rows):
        ax.barh(y, d, height=0.6, color=cmap[meth])
        ax.text(d + (1.0 if d >= 0 else -1.0), y, "%+.2f %%" % d, va="center", ha="left" if d >= 0 else "right", fontsize=8)
    ax.set_yticks(ys)
    ax.set_yticklabels(["%s: %s" % (g, lab) for g, lab, _, _ in rows], fontsize=8)
    ax.axvline(0, color=INK2, linewidth=1)
    ax.set_xlim(-25, 56)
    ax.set_xlabel("mass change against the baseline of the same method [%]")
    ax.legend(handles=[Patch(color=BLUE, label="grid (baseline 210.380 g)"), Patch(color=ORANGE, label="DE (baseline 204.640 g)")],
              frameon=False, loc="lower right")
    ax.grid(axis="y", visible=False)
    fig.suptitle("Sensitivity of the optimum mass to the constraint limits (Al2024T3 unless stated)",
                 x=0.01, ha="left", fontsize=10, fontweight="bold")
    fig.text(0.01, 0.005, "LTB-credit rows include designs outside the verified D10 domain: model sensitivities, not verified designs.",
             fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 0.95))
    fig.savefig(os.path.join(F, "fig_constraint_limits.png"))
    plt.close(fig)


def fig_ltb_credit():
    ks = [1.0, 1.5, 2.0, 2.3, 2.5]
    grid = [grid_best("v5_grid_Al2024T3_typ_N0-10.txt")] + [grid_best("v5_grid_Al2024T3_typ_ltb%s.txt" % k) for k in ("1.5", "2.0", "2.3", "2.5")]
    de = [(1.0, de_opt("v5_optimizer_v2_typ.txt", 0)), (2.3, de_opt("v5_optimizer_ltb2.3_Al2024T3.txt"))]
    fig, ax = plt.subplots(figsize=(7, 4.2))
    ax.plot(ks, grid, color=BLUE, marker="o", markersize=6, label="grid")
    ax.plot([p[0] for p in de], [p[1] for p in de], color=ORANGE, marker="s", markersize=6, label="DE")
    for k, m in zip(ks, grid):
        ax.annotate("%.1f" % m, (k, m), xytext=(0, 8), textcoords="offset points", ha="center", fontsize=8)
    for k, m in de:
        ax.annotate("%.1f" % m, (k, m), xytext=(0, -14), textcoords="offset points", ha="center", fontsize=8)
    ax.set_xlabel("LTB credit K (multiplier on the beam LTB factor)")
    ax.set_ylabel("optimum mass [g]")
    ax.set_ylim(170, 220)
    ax.set_title("Mass against LTB credit (Al2024T3, typical yield)")
    ax.legend(frameon=False, loc="upper right")
    fig.text(0.01, 0.005, "K > 1 is partly outside the verified D10 domain; the shell FE check supports K up to about 2.3 (FE/beam 2.33 to 2.53).",
             fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(F, "fig_ltb_credit.png"))
    plt.close(fig)


def fig_sensitivity():
    files = (("Al2024T3 N 2 (credit 1.0)", "sens_oat_opt204.txt", BLUE),
             ("Al2024T3 relaxed, N 1 (credit 2.3)", "sens_oat_relaxed23.txt", ORANGE),
             ("Al7075T6 N 2 (credit 1.0)", "sens_oat_al7075.txt", AQUA),
             ("Ti6Al4V N 3 (credit 1.0)", "sens_oat_ti64.txt", YELLOW))
    vars_ = ["tw", "bc", "tcr", "tct", "xc"]
    el = {lab: parse_elasticity(fn) for lab, fn, _ in files}
    for lab in el:
        for v in vars_:
            if v not in el[lab]:
                sys.exit("missing +5%% elasticity for %s %s" % (lab, v))
    fig, ax = plt.subplots(figsize=(7.5, 4.4))
    w = 0.2
    for j, (lab, fn, col) in enumerate(files):
        xs = [i + (j - 1.5) * w for i in range(len(vars_))]
        ax.bar(xs, [el[lab][v] for v in vars_], width=w - 0.02, color=col, label=lab)
    ax.set_xticks(range(len(vars_)))
    ax.set_xticklabels(vars_)
    ax.set_xlabel("design variable (step +5 %, others fixed)")
    ax.set_ylabel("mass elasticity (dm/m) / (dv/v)")
    ax.set_title("Local mass sensitivity around the optima")
    ax.legend(frameon=False, loc="upper right", fontsize=8)
    ax.grid(axis="x", visible=False)
    fig.text(0.01, 0.005, "Relaxed design: tcr +5 % is flagged infeasible (leaves the verified D10 domain). N: one rib is about +/-7 to 10 % of mass.",
             fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(F, "fig_sensitivity_elasticity.png"))
    plt.close(fig)
    return el


def fig_margins(data):
    names = ["stress", "deflection", "web shear", "cap local", "LTB"]
    cols = {"Al2024T3": BLUE, "Al7075T6": ORANGE, "Ti6Al4V": AQUA}
    opt = {mat: min(pts, key=lambda p: p[1]) for mat, pts in data.items()}
    fig, ax = plt.subplots(figsize=(7.5, 4.6))
    h = 0.25
    for j, (mat, p) in enumerate(opt.items()):
        ys = [i + (1 - j) * h for i in range(len(names))][::-1]
        ys = [len(names) - 1 - i + (1 - j) * h for i in range(len(names))]
        ax.barh(ys, p[2], height=h - 0.02, color=cols[mat], label="%s (N %d, %.1f g)" % (mat, p[0], p[1]))
        for y, v in zip(ys, p[2]):
            ax.text(v + 0.08, y, "%.2f" % v, va="center", fontsize=7)
    ax.axvline(1.0, color=INK, linewidth=1.2, linestyle="--")
    ax.text(1.05, len(names) - 0.35, "limit (margin 1.0)", fontsize=8, va="bottom")
    ax.set_ylim(-0.6, len(names))
    ax.set_yticks([len(names) - 1 - i for i in range(len(names))])
    ax.set_yticklabels(names)
    ax.set_xlim(0, 8.6)
    ax.set_xlabel("constraint margin at the optimum (1.0 = exactly at the limit; 1.0 or more is feasible)")
    ax.set_title("Constraint margins at the optimum: LTB is the only constraint at its limit")
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    ax.grid(axis="y", visible=False)
    fig.text(0.01, 0.005, "Typical yield, credit 1.0, minimum gauges (web 0.5 mm, caps 1.0 mm); optimizer v2 (best of 3 seeds x 3 restarts).",
             fontsize=7, color=INK2)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(F, "fig_margins_at_optimum.png"))
    plt.close(fig)
    return opt


if __name__ == "__main__":
    os.makedirs(F, exist_ok=True)
    data = parse_mass_vs_n()
    print("mass against N (optimizer v2):")
    for mat, pts in data.items():
        best = min(pts, key=lambda p: p[1])
        print("  %-9s %s  minimum %.3f g at N %d" % (mat, " ".join("%.1f" % p[1] for p in pts), best[1], best[0]))
    exp = {"Al2024T3": (204.640, 2), "Al7075T6": (206.643, 2), "Ti6Al4V": (257.527, 3)}
    ok = all(abs(min(p[1] for p in data[k]) - v[0]) < 5e-4 and min(data[k], key=lambda p: p[1])[0] == v[1] for k, v in exp.items())
    fig_mass_vs_n(data)
    fig_constraint_limits()
    fig_ltb_credit()
    el = fig_sensitivity()
    opt = fig_margins(data)
    print("elasticity at +5 %:")
    for lab, d in el.items():
        print("  %-36s %s" % (lab, "  ".join("%s %+.3f" % (v, d[v]) for v in ("tw", "bc", "tcr", "tct", "xc"))))
    print("margins at the optimum [stress defl web cap ltb]:")
    for mat, p in opt.items():
        print("  %-9s N %d  %s" % (mat, p[0], "  ".join("%.3f" % v for v in p[2])))
    ok = ok and abs(el["Al2024T3 N 2 (credit 1.0)"]["bc"] - 0.424) < 5e-4
    ok = ok and all(abs(p[2][4] - 1.001) < 5e-4 for p in opt.values())
    for fn in ("fig_mass_vs_N.png", "fig_constraint_limits.png", "fig_ltb_credit.png",
               "fig_sensitivity_elasticity.png", "fig_margins_at_optimum.png"):
        p = os.path.join(F, fn)
        print("written %s %d bytes" % (p, os.path.getsize(p)))
    print("RESULT: %s" % ("PASS" if ok else "FAIL"))
    sys.exit(0 if ok else 1)
