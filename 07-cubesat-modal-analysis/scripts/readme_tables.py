#!/usr/bin/env python3
"""Markdown tables for the Project 07 README, generated from results/ (no number is typed by hand).

    /usr/bin/python3 scripts/readme_tables.py

Prints the tables and writes them to results/readme_tables.md. Mode types follow scripts/variant_table.py
(lateral: hypot(payload x, y) >= 0.8; axial: |payload z| > 0.2 and not lateral).
"""
import csv
import glob
import json
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RES = os.path.join(ROOT, "results")

LABELS = {
    "lateral": "Payload lateral pair (mean of the two)",
    "torsion": "Payload z-torsion",
    "rocking": "Payload rocking pair (mean of the two)",
    "axial": "Payload axial (plate-controlled)",
    "panel": "Lowest panel-dominated mode",
    "other": "Lowest other mode (not a payload mode)",
}
TYPES = list(LABELS)
BASE_CASES = ["A_t2mm_h3_hr1_fixed_b8", "B_h3_hr1_fixed_b8", "C_t2mm_m13_h3_hr1_fixed_b8"]


def rows_of(name):
    path = os.path.join(RES, name)
    if not os.path.isfile(path):
        sys.exit("ABORT: missing %s" % path)
    with open(path) as f:
        return list(csv.DictReader(f))


def table(headers, rows):
    out = ["| " + " | ".join(headers) + " |", "|" + "|".join("---" for _ in headers) + "|"]
    out += ["| " + " | ".join(str(c) for c in r) + " |" for r in rows]
    return out


def num(v, fmt):
    return "-" if v is None else fmt % v


def dedupe(items):
    seen, out = set(), []
    for i in items:
        if i not in seen:
            seen.add(i)
            out.append(i)
    return out


def t_mesh():
    rows = []
    for p in sorted(glob.glob(os.path.join(RES, "mesh_*.json"))):
        d = json.load(open(p))
        fc = d["failed_checks"]
        fc = len(fc) if isinstance(fc, (list, tuple, dict)) else fc
        rows.append([d["name"], d["variant"], num(d["panel_t_mm"], "%g"), "%g / %g" % (d["h_mm"], d["h_rod_mm"]),
                     "{:,}".format(d["nodes"]), "{:,}".format(d["tetrahedra"]),
                     "%.3f" % d["min_sicn"], "%.3f" % d["median_sicn"], fc])
    hdr = ["Mesh", "Variant", "Panel t (mm)", "h / rod h (mm)", "Nodes", "Tetrahedra", "Min SICN", "Median SICN", "Failed checks"]
    return ["### Mesh statistics (quadratic tetrahedra; SICN = signed inverse condition number)", ""] + table(hdr, rows)


def t_mass():
    rows = []
    for p in sorted(glob.glob(os.path.join(RES, "case_*_h3_hr1_fixed_b8*.json"))):
        d = json.load(open(p))
        rows.append([d["case"], "%.2f" % d["total_mass_kg"], "%.2f" % d["structure_mass_g"], "%.2f" % d["payload_mass_g"]])
    return ["### Mass bookkeeping (h = 3 mm cases; payload mass = total minus structure and rods)", ""] + \
        table(["Case", "Total (kg)", "Structure and rods (g)", "Payload (g)"], rows)


def load_fig():
    data, order = {}, {}
    for r in rows_of("summary_figure_data.csv"):
        data[(r["figure"], r["series"], r["x"], r["quantity"])] = float(r["value"])
        order.setdefault((r["figure"], r["series"], r["quantity"]), []).append(r["x"])
    return data, order


def t_arch(data):
    def g(s, x):
        return data.get(("architecture", s, x, "frequency_Hz"))

    rows = []
    for x in TYPES:
        a, b, c = g("A", x), g("B", x), g("C", x)
        f = lambda v: "n/a" if v is None else "%.1f" % v
        r = lambda v: "n/a" if (v is None or a is None) else "%.3f" % (v / a)
        rows.append([LABELS[x], f(a), f(b), f(c), r(b), r(c)])
    return ["### Frequencies by architecture (h = 3 mm, fixed base, 1.33 kg, Hz)", ""] + \
        table(["Mode type", "A", "B", "C", "B / A", "C / A"], rows)


def t_sweep(data, order):
    xs = dedupe(order[("panel_sweep", "lateral", "frequency_Hz")])
    rows = []
    for x in xs:
        rows.append([x,
                     "%.1f" % data[("panel_sweep", "lateral", x, "frequency_Hz")],
                     "%.4f" % data[("panel_sweep", "lateral", x, "ratio_to_2mm")],
                     "%.1f" % data[("panel_sweep", "panel", x, "frequency_Hz")],
                     "%.4f" % data[("panel_sweep", "panel", x, "ratio_to_2mm")]])
    return ["### Panel thickness sweep, variant A (frequency in Hz; ratio to the 2 mm panel)", ""] + \
        table(["Panel thickness (mm)", "Payload lateral", "Ratio", "Lowest panel mode", "Ratio"], rows)


def t_mass_sens(data, order):
    series = ["lateral", "torsion", "axial", "panel"]
    xs = dedupe(order[("mass_sensitivity", "lateral", "frequency_Hz")])
    rs = dedupe(order[("mass_sensitivity", "lateral", "ratio_to_baseline")])
    rows = []
    for x, rx in zip(xs, rs):
        cells = [x]
        for s in series:
            cells.append("%.1f (%.4f)" % (data[("mass_sensitivity", s, x, "frequency_Hz")],
                                         data[("mass_sensitivity", s, rx, "ratio_to_baseline")]))
        rows.append(cells)
    return ["### Payload-mass sensitivity, variant A (total mass 1.0, 1.33 and 2.0 kg; frequency in Hz; ratio to the 1.33 kg baseline in brackets)", ""] + \
        table(["Payload mass"] + series, rows)


def t_part(data, order):
    xs = dedupe(order[("participation", "A", "mean_u_over_max_u")])
    rows = [[x.replace("_", " ")] + ["%.3f" % data[("participation", s, x, "mean_u_over_max_u")] for s in ("A", "B", "C")] for x in xs]
    return ["### Structure participation (mean displacement of a group divided by the largest displacement of the mode)", ""] + \
        table(["Mode and group", "A", "B", "C"], rows)


def t_conv():
    rows = []
    for r in rows_of("convergence_A_t2mm_fixed_b8.csv"):
        m = int(r["mode"])
        if m > 6:
            continue
        flag = r.get("p_assumed_flag", "") or ""
        rows.append([m, "%.2f" % float(r["f_coarse"]), "%.2f" % float(r["f_medium"]), "%.2f" % float(r["f_fine"]),
                     "%+.3f" % float(r["d_medium_fine_pct"]), "%.2f%s" % (float(r["p_used"]), flag),
                     "%.2f" % float(r["f_extrapolated"]), "%.2f" % float(r["GCI_fine_pct"])])
    return ["### Mesh convergence, variant A (h = 4, 3 and 2.5 mm; frequencies in Hz; * = assumed order 2)", ""] + \
        table(["Mode", "f (4 mm)", "f (3 mm)", "f (2.5 mm)", "Change 3 to 2.5 mm (%)", "Order used", "f extrapolated", "GCI fine (%)"], rows)


def t_effective():
    rows = []
    for case in BASE_CASES:
        modes = rows_of("modes_%s.csv" % case)
        eff = rows_of("effective_mass_%s.csv" % case)
        cj = json.load(open(os.path.join(RES, "case_%s.json" % case)))
        total_g = cj["total_mass_kg"] * 1000.0
        lat = [i for i, r in enumerate(modes) if math.hypot(float(r["pay_x"]), float(r["pay_y"])) >= 0.8][:2]
        if len(lat) != 2:
            sys.exit("ABORT: %s has no lateral pair" % case)
        ax = [i for i, r in enumerate(modes)
              if abs(float(r["pay_z"])) > 0.2 and math.hypot(float(r["pay_x"]), float(r["pay_y"])) < 0.8]
        if not ax:
            sys.exit("ABORT: %s has no axial mode" % case)
        ax = ax[0]
        sx = sum(float(eff[i]["frac_x"]) for i in lat)
        sy = sum(float(eff[i]["frac_y"]) for i in lat)
        cum = [sum(float(r[k]) for r in eff) for k in ("frac_x", "frac_y", "frac_z")]
        rows.append([case.split("_fixed")[0],
                     "%.4f" % (cj["payload_mass_g"] / total_g),
                     "%d, %d" % (int(modes[lat[0]]["mode"]), int(modes[lat[1]]["mode"])),
                     "%.4f" % sx, "%.4f" % sy,
                     "%d (%.1f Hz)" % (int(modes[ax]["mode"]), float(modes[ax]["f_Hz"])),
                     "%.4f" % float(eff[ax]["frac_z"]),
                     "%.3f / %.3f / %.3f" % tuple(cum)])
    return ["### Effective modal mass (own computation, fixed base, 1.33 kg; fractions of the total mass)", ""] + \
        table(["Case", "Payload mass fraction", "Lateral pair (modes)", "Pair sum x", "Pair sum y",
               "Axial mode", "Axial z fraction", "Cumulative x / y / z over 20 modes"], rows)


def main():
    data, order = load_fig()
    blocks = [t_mesh(), t_mass(), t_arch(data), t_sweep(data, order), t_mass_sens(data, order),
              t_part(data, order), t_conv(), t_effective()]
    text = "\n\n".join("\n".join(b) for b in blocks) + "\n"
    print(text)
    out = os.path.join(RES, "readme_tables.md")
    with open(out, "w") as f:
        f.write(text)
    print("written %s" % os.path.relpath(out, ROOT))


if __name__ == "__main__":
    main()
