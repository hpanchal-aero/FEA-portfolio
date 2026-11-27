"""Sensitivity of the optimum mass to the constraint limits (Amendment 61, spec section 8 part 2).
Reads only stored result files; no evaluations. Every row carries its method (grid or DE) and its own baseline;
rows are never compared across methods.
Outputs: printed table, results/constraint_sensitivity.csv.
Usage (project root): python3 scripts/constraint_sensitivity.py
"""
import csv
import os
import re
import sys

R = "results"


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
        sys.exit("no optimum line %d in %s" % (index, fn))
    return float(m[index][0])


def pareto_mass(material, limit):
    with open(os.path.join(R, "v5_pareto_grid.csv")) as f:
        for row in csv.DictReader(f):
            if row["material"] == material and abs(float(row["limit_mm"]) - limit) < 1e-9:
                return float(row["mass_g"])
    sys.exit("no Pareto row for %s at %g mm" % (material, limit))


rows = []


def add(group, label, method, mass, base):
    rows.append((group, label, method, mass, base, 100.0 * (mass / base - 1.0)))


G0 = grid_best("v5_grid_Al2024T3_typ_N0-10.txt")
D0 = de_opt("v5_optimizer_v2_typ.txt", 0)

checks = []
checks.append(("grid baseline Al2024T3 typical = 210.380 g", abs(G0 - 210.380) < 5e-4))
checks.append(("DE baseline Al2024T3 = 204.640 g", abs(D0 - 204.640) < 5e-4))
checks.append(("Pareto limit 50 mm = grid baseline", abs(pareto_mass("Al2024T3", 50) - G0) < 5e-4))

for lim in (30, 20, 15, 12, 10):
    add("deflection limit", "tip deflection <= %d mm (baseline 50 mm)" % lim, "grid", pareto_mass("Al2024T3", lim), G0)

for mat in ("Al2024T3", "Al7075T6"):
    t = grid_best("v5_grid_%s_typ_N0-10.txt" % mat)
    m = grid_best("v5_grid_%s_min_N0-10.txt" % mat)
    add("yield basis", "%s minimum instead of typical yield" % mat, "grid", m, t)

for lab, fn in (("web >= 0.8 mm", "v5_gauge_tw0.8_tc1.0.txt"), ("caps >= 1.5 mm", "v5_gauge_tw0.5_tc1.5.txt"),
                ("web >= 0.8 and caps >= 1.5 mm", "v5_gauge_tw0.8_tc1.5.txt")):
    add("minimum gauge", lab + " (baseline 0.5 / 1.0)", "DE", de_opt(fn), D0)

for k in ("1.5", "2.0", "2.3", "2.5"):
    add("LTB credit", "K = %s (baseline 1.0)" % k, "grid", grid_best("v5_grid_Al2024T3_typ_ltb%s.txt" % k), G0)
add("LTB credit", "K = 2.3 (baseline 1.0)", "DE", de_opt("v5_optimizer_ltb2.3_Al2024T3.txt"), D0)

print("Sensitivity of the optimum mass to the constraint limits (Al2024T3 unless stated; typical yield unless stated)")
print("%-17s %-46s %-5s %10s %10s %9s" % ("group", "limit changed", "meth.", "mass[g]", "base[g]", "dmass[%]"))
for g, lab, meth, mass, base, d in rows:
    print("%-17s %-46s %-5s %10.3f %10.3f %+9.2f" % (g, lab, meth, mass, base, d))
print("Baselines: grid %.3f g, DE %.3f g; rows are compared only against the baseline of their own method." % (G0, D0))
print("Footnote: LTB-credit rows include designs outside the verified D10 domain (146,487 of 392,040 grid designs unverified); model sensitivities, not verified designs.")

with open(os.path.join(R, "constraint_sensitivity.csv"), "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["group", "limit_changed", "method", "mass_g", "baseline_g", "dmass_pct"])
    for g, lab, meth, mass, base, d in rows:
        w.writerow([g, lab, meth, "%.3f" % mass, "%.3f" % base, "%.3f" % d])

ok = True
for name, passed in checks:
    print("check: %-45s %s" % (name, "ok" if passed else "FAIL"))
    ok = ok and passed
print("RESULT: %s" % ("PASS" if ok else "FAIL"))
sys.exit(0 if ok else 1)
