#!/usr/bin/env python3
"""
Summary figures for Project 07 (CubeSat modal analysis), built only from the committed results/ CSVs.

    /usr/bin/python3 scripts/make_summary_figures.py

Mode types and the picked frequencies come from variant_table.py (classify, pick), so every number is
the one in the type-matched tables. Headline values are checked against the values reported earlier and
the script aborts if one disagrees. Every plotted value is also written to results/summary_figure_data.csv.

Figures written to figures/:
    summary_architecture_frequencies.png   frequency by mode type, A / B / C
    summary_panel_sweep.png                variant A, panel thickness 1 / 2 / 3 mm
    summary_mass_sensitivity.png           variant A, payload mass 552.5 / 882.5 / 1552.5 g
    summary_participation.png              top end plate and rail participation, lateral and torsion modes
"""
import csv
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.ticker import NullFormatter, ScalarFormatter  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, HERE)
from variant_table import classify, load, pick  # noqa: E402

FIG = os.path.join(ROOT, "figures")
RES = os.path.join(ROOT, "results")

BASE = {"A": "A_t2mm_h3_hr1_fixed_b8", "B": "B_h3_hr1_fixed_b8", "C": "C_t2mm_m13_h3_hr1_fixed_b8"}
LABEL = {"A": "A: closed panels, 2 mm", "B": "B: no panels", "C": "C: windowed panels, 2 mm"}
COL = {"A": "#257de0", "B": "#f47230", "C": "#00b894"}   # validated categorical slots 1 to 3
MRK = {"A": "o", "B": "s", "C": "^"}
INK, GREY, GRID = "#191919", "#666666", "#e6e6e6"

plt.rcParams.update({
    "font.size": 9.5, "text.color": INK, "axes.labelcolor": INK, "xtick.color": INK, "ytick.color": INK,
    "axes.edgecolor": GREY, "axes.spines.top": False, "axes.spines.right": False,
    "figure.facecolor": "white", "axes.facecolor": "white", "savefig.facecolor": "white",
})

# headline values reported earlier from variant_table.py (Hz), used as a consistency check
EXPECT_F1 = {
    ("A", "lateral"): 120.8, ("C", "lateral"): 113.8, ("B", "lateral"): 100.1,
    ("A", "torsion"): 168.2, ("C", "torsion"): 159.5, ("B", "torsion"): 145.8,
    ("A", "rocking"): 1473.2, ("C", "rocking"): 1370.2, ("B", "rocking"): 1053.8,
    ("A", "axial"): 1278.0, ("C", "axial"): 1146.7, ("B", "axial"): 811.7,
    ("A", "other"): 1687.7, ("C", "other"): 977.4, ("B", "other"): 417.9,
    ("A", "panel"): 1687.7, ("C", "panel"): 3881.9,
}

ROWS = []


def add(fig, series, x, quantity, value):
    ROWS.append([fig, series, x, quantity, "%.6g" % value])


def check(name, value, expected, tol=0.1):
    if value is None or abs(value - expected) > tol:
        sys.exit("ABORT: %s = %s but %.4g was reported earlier" % (name, value, expected))


def tidy_log_axis(ax, xt=None, yt=None):
    if xt:
        ax.set_xticks(xt)
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.xaxis.set_minor_formatter(NullFormatter())
    if yt:
        ax.set_yticks(yt)
        ax.yaxis.set_major_formatter(ScalarFormatter())
        ax.yaxis.set_minor_formatter(NullFormatter())


def fig_architecture():
    cls = {v: classify(load(BASE[v])) for v in "ABC"}
    types = ["lateral", "torsion", "rocking", "axial", "other", "panel"]
    names = ["payload\nlateral pair", "payload\nz-torsion", "payload\nrocking pair", "payload\naxial",
             "lowest structure-\ncontrolled mode", "lowest panel-\ndominated mode"]
    off = {"A": -0.2, "B": 0.0, "C": 0.2}
    fig, ax = plt.subplots(figsize=(8.4, 4.8))
    for v in "ABC":
        xs, ys = [], []
        for i, t in enumerate(types):
            if t == "panel" and v == "B":
                continue
            p = pick(cls[v], t)
            if p is None:
                sys.exit("ABORT: no %s mode found for %s" % (t, v))
            check("%s %s" % (v, t), p[0], EXPECT_F1[(v, t)])
            xs.append(i + off[v])
            ys.append(p[0])
            add("architecture", v, t, "frequency_Hz", p[0])
            if t == "other":
                ax.annotate("%.0f Hz" % p[0], (i + off[v], p[0]), xytext=(7, 0),
                            textcoords="offset points", va="center", fontsize=8, color=GREY)
        ax.plot(xs, ys, linestyle="none", marker=MRK[v], ms=8.5, color=COL[v], mec="white", mew=1.2,
                label=LABEL[v])
    ax.set_yscale("log")
    ax.set_ylim(60, 6000)
    ax.set_xlim(-0.6, 5.6)
    tidy_log_axis(ax, yt=[100, 200, 500, 1000, 2000, 5000])
    ax.set_xticks(range(len(types)))
    ax.set_xticklabels(names, fontsize=8.5)
    ax.set_ylabel("Frequency [Hz], log scale")
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", frameon=False, fontsize=8.5)
    ax.set_title("Natural frequencies by mode type (fixed base, 1.33 kg total, h3 mesh)", loc="left", fontsize=10)
    path = os.path.join(FIG, "summary_architecture_frequencies.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("written:", path)


def fig_panel_sweep():
    sweep = [(1, "A_t1mm_h3_hr1_fixed_b8"), (2, BASE["A"]), (3, "A_t3mm_h3_hr1_fixed_b8")]
    expect = {"panel": {1: 1035.1, 2: 1687.7, 3: 2077.2}, "lateral": {1: 115.0, 2: 120.8, 3: 127.6}}
    f = {"panel": {}, "lateral": {}}
    for t_mm, case in sweep:
        cls = classify(load(case))
        for t in f:
            p = pick(cls, t)
            if p is None:
                sys.exit("ABORT: no %s mode for %s" % (t, case))
            check("%s %d mm" % (t, t_mm), p[0], expect[t][t_mm])
            f[t][t_mm] = p[0]
            add("panel_sweep", t, t_mm, "frequency_Hz", p[0])
    thick = [1, 2, 3]
    r = {t: [f[t][k] / f[t][2] for k in thick] for t in f}
    for t in f:
        for k, val in zip(thick, r[t]):
            add("panel_sweep", t, k, "ratio_to_2mm", val)

    fig, ax = plt.subplots(figsize=(6.6, 4.4))
    ax.plot(thick, [k / 2.0 for k in thick], linestyle="--", color=GREY, linewidth=1.2,
            label="reference: frequency proportional to thickness")
    ax.plot(thick, r["panel"], marker="o", ms=8, color=COL["A"], mec="white", mew=1.2, linewidth=2,
            label="lowest panel-dominated mode")
    ax.plot(thick, r["lateral"], marker="s", ms=7.5, mfc="white", mec=COL["A"], mew=1.8, color=COL["A"],
            linewidth=2, label="payload lateral pair")
    for k, val in zip(thick, r["panel"]):
        if k != 2:
            ax.annotate("%.3f" % val, (k, val), xytext=(0, 9), textcoords="offset points", ha="center",
                        fontsize=8, color=GREY)
    for k, val in zip(thick, r["lateral"]):
        if k != 2:
            ax.annotate("%.3f" % val, (k, val), xytext=(0, -15), textcoords="offset points", ha="center",
                        fontsize=8, color=GREY)
    ax.set_xticks(thick)
    ax.set_xlim(0.7, 3.3)
    ax.set_ylim(0.4, 1.6)
    ax.set_xlabel("Side-panel thickness [mm]")
    ax.set_ylabel("Frequency / frequency at 2 mm")
    ax.grid(axis="y", color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="upper left", frameon=False, fontsize=8.5)
    ax.set_title("Variant A: panel thickness sweep (fixed base, h3 mesh)", loc="left", fontsize=10)
    path = os.path.join(FIG, "summary_panel_sweep.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("written:", path)


def fig_mass_sensitivity():
    m0 = 882.490
    cases = [(552.490, "A_t2mm_h3_hr1_fixed_b8_M1kg"), (882.490, BASE["A"]), (1552.490, "A_t2mm_h3_hr1_fixed_b8_M2kg")]
    types = ["lateral", "torsion", "axial", "panel"]
    f = {t: [] for t in types}
    for m, case in cases:
        cls = classify(load(case))
        for t in types:
            p = pick(cls, t)
            if p is None:
                sys.exit("ABORT: no %s mode for %s" % (t, case))
            f[t].append(p[0])
            add("mass_sensitivity", t, "%.3f g" % m, "frequency_Hz", p[0])
    check("lateral 1.0 kg", f["lateral"][0], 152.2)
    check("lateral 2.0 kg", f["lateral"][2], 91.3)
    ratio = {t: [v / f[t][1] for v in f[t]] for t in types}
    for t, tol in (("axial", (1.1661, 0.7922)), ("panel", (1.0, 1.0))):
        for got, exp in zip((ratio[t][0], ratio[t][2]), tol):
            if abs(got - exp) > 1.5e-4:
                sys.exit("ABORT: %s ratio %.4f but %.4f was reported earlier" % (t, got, exp))
    xs = [m / m0 for m, _ in cases]
    for t in types:
        for x, val in zip(xs, ratio[t]):
            add("mass_sensitivity", t, "%.4f" % x, "ratio_to_baseline", val)

    style = {"lateral": ("o", True, "payload lateral pair"), "torsion": ("D", False, "payload z-torsion"),
             "axial": ("s", True, "payload axial"), "panel": ("^", False, "lowest panel-dominated mode")}
    fig, ax = plt.subplots(figsize=(6.8, 4.6))
    xr = [0.55, 1.95]
    ax.plot(xr, [x ** -0.5 for x in xr], linestyle="--", color=GREY, linewidth=1.2,
            label="reference: frequency proportional to m^(-1/2)")
    for t in types:
        mk, filled, lab = style[t]
        size = {"lateral": 6.0, "torsion": 11.0, "axial": 7.5, "panel": 8.5}[t]
        ax.plot(xs, ratio[t], marker=mk, ms=size, color=COL["A"], mec=COL["A"], mew=1.6,
                mfc=COL["A"] if filled else "none", linewidth=1.6, label=lab)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlim(0.55, 1.95)
    ax.set_ylim(0.7, 1.3)
    tidy_log_axis(ax, xt=[0.6, 0.8, 1.0, 1.25, 1.5, 1.75], yt=[0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.3])
    ax.minorticks_off()
    ax.set_xlabel("Payload mass / baseline payload mass (882.5 g)")
    ax.set_ylabel("Frequency / baseline frequency")
    ax.grid(color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    ax.legend(loc="lower left", frameon=False, fontsize=8.5)
    ax.set_title("Variant A: payload-mass sensitivity (fixed base, h3 mesh)", loc="left", fontsize=10)
    path = os.path.join(FIG, "summary_mass_sensitivity.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("written:", path)


def fig_participation():
    rows = list(csv.DictReader(open(os.path.join(RES, "participation.csv"))))

    def part(case, mode, col):
        m = [r for r in rows if r["case"] == case and int(r["mode"]) == mode]
        if len(m) != 1:
            sys.exit("ABORT: participation.csv has %d rows for %s mode %d" % (len(m), case, mode))
        return float(m[0][col])

    cls = {v: classify(load(BASE[v])) for v in "ABC"}
    groups = ["lateral", "torsion"]
    modes = {t: {pick(cls[v], t)[1][0] for v in "ABC"} for t in groups}
    for t in groups:
        if len(modes[t]) != 1:
            sys.exit("ABORT: the %s mode number differs between variants: %s" % (t, modes[t]))
    gl = ["payload lateral\n(mode %d)" % list(modes["lateral"])[0], "payload z-torsion\n(mode %d)" % list(modes["torsion"])[0]]

    fig, axes = plt.subplots(1, 2, figsize=(8.8, 4.3), sharey=True)
    for ax, (col, title) in zip(axes, [("top_plate", "Top end plate"), ("rails", "Rails between the plates")]):
        for j, v in enumerate("ABC"):
            for g, t in enumerate(groups):
                mode = pick(cls[v], t)[1][0]
                val = part(BASE[v], mode, col)
                x = g + (j - 1) * 0.27
                ax.bar(x, val, width=0.25, color=COL[v], edgecolor="white", linewidth=1.5,
                       label=LABEL[v] if g == 0 else None)
                ax.text(x, val + 0.008, "%.3f" % val, ha="center", va="bottom", fontsize=7.5, color=INK)
                add("participation", v, "%s_%s" % (t, col), "mean_u_over_max_u", val)
        ax.set_xticks([0, 1])
        ax.set_xticklabels(gl, fontsize=8.5)
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylim(0, 0.42)
        ax.set_title(title, loc="left", fontsize=10)
        ax.grid(axis="y", color=GRID, linewidth=0.8)
        ax.set_axisbelow(True)
    axes[0].set_ylabel("Mean displacement / mode maximum")
    axes[0].legend(loc="upper right", frameon=False, fontsize=8.5)
    fig.suptitle("Participation of the structure in the payload modes (fixed base, h3 mesh)", x=0.01, ha="left",
                 fontsize=10)
    path = os.path.join(FIG, "summary_participation.png")
    fig.savefig(path, dpi=200, bbox_inches="tight")
    plt.close(fig)
    print("written:", path)


def main():
    fig_architecture()
    fig_panel_sweep()
    fig_mass_sensitivity()
    fig_participation()
    out = os.path.join(RES, "summary_figure_data.csv")
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["figure", "series", "x", "quantity", "value"])
        w.writerows(ROWS)
    print("written:", out)


if __name__ == "__main__":
    main()
