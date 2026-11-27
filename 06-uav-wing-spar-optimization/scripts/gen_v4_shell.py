"""V4 shell model of the tapered I-spar (Amendment 36, decision D12): write a CalculiX input of S8R shells.

Axes: z = span (root z = 0 clamped, tip z = SPAN), y = vertical (lift acts in +y), x = chordwise.
Web in the plane x = 0 between the flange mid-planes y = -hs/2 .. +hs/2; hs(z) = H(z) - tc(z) is the
distance between the cap mid-planes (H = airfoil depth at the spar line, tc = cap thickness, linear in z).
Flanges (width bc, thickness tc(z)) in the planes y = +-hs/2; the web joins them at x = 0 (the number of
elements across a flange must be even). Flange thickness: one *SHELL SECTION per spanwise row, thickness at
the row mid-span (exact for the linear taper).
Loads: elliptical lift (half-wing lift LIFT, N) as consistent nodal forces on the web mid-height nodes
(no torque, as in the beam model); spar self-weight as gravity N_LOAD * 9810 mm/s2 in -y (rib mass is not
applied, D3). Supports: root z = 0 all section nodes clamped (UX, UY, UZ); at the rib stations
z = r SPAN / (N + 1), r = 1..N + 1 (the last is the tip) UX = 0 at all section nodes (forked ends).
Units: mm, N, tonne, s, MPa (density in t/mm3). Material constants below are Al 2024-T3 and must equal
materials.py (checked by the V4 run scripts).
Output requests: static mode prints U on the web mid-height nodes (set WMID) and S on the top-flange
elements (set FTOP); buckle mode prints U of all nodes (set NALL) for every mode (Amendment 40).
Usage (project root):
  python3 scripts/gen_v4_shell.py <design> <static|buckle> <nz> <nxf> <nyw> <outfile.inp> [frd]
  designs: baseline, opt204, gauge242. nz must be a multiple of N + 1; nxf and nyw even.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beam

E, NU, RHO = 73100.0, 0.33, 2.78e-9
LIFT, N_LOAD = 186.39, 3.8

DESIGNS = {
    "baseline": dict(tw=2.0, bc=8.0, tcr=3.0, tct=3.0, xc=0.30, n=4),
    "opt204": dict(tw=0.5, bc=18.511, tcr=1.0, tct=1.0, xc=0.20, n=2),
    "gauge242": dict(tw=0.8, bc=9.039, tcr=3.390, tct=1.5, xc=0.20, n=2),
}


def tc_of(z, d):
    return d["tcr"] + (d["tct"] - d["tcr"]) * z / beam.SPAN


def hs_of(z, d):
    h_env = 2.0 * beam.naca0012_half_thickness(d["xc"]) * beam.chord(z)
    return h_env - tc_of(z, d)


def build(d, nz, nxf, nyw):
    if nz % (d["n"] + 1):
        raise ValueError("nz = %d is not a multiple of N + 1 = %d" % (nz, d["n"] + 1))
    if nxf % 2 or nyw % 2:
        raise ValueError("nxf and nyw must be even")
    nodes, coords = {}, []

    def nid(p):
        key = (round(p[0], 6), round(p[1], 6), round(p[2], 6))
        if key not in nodes:
            coords.append(p)
            nodes[key] = len(coords)
        return nodes[key]

    def z_of(i):
        return beam.SPAN * i / (2.0 * nz)

    def web_pos(i, j):
        z = z_of(i)
        hs = hs_of(z, d)
        return (0.0, -hs / 2.0 + j * hs / (2.0 * nyw), z)

    def fl_pos(sign):
        def f(i, k):
            z = z_of(i)
            hs = hs_of(z, d)
            return (-d["bc"] / 2.0 + k * d["bc"] / (2.0 * nxf), sign * hs / 2.0, z)
        return f

    def quad(pos, i, j):
        return [nid(pos(i, j)), nid(pos(i + 2, j)), nid(pos(i + 2, j + 2)), nid(pos(i, j + 2)),
                nid(pos(i + 1, j)), nid(pos(i + 2, j + 1)), nid(pos(i + 1, j + 2)), nid(pos(i, j + 1))]

    web, ft, fb = [], [[] for _ in range(nz)], [[] for _ in range(nz)]
    thick = {}     # row -> flange thickness
    for ez in range(nz):
        for ey in range(nyw):
            web.append(quad(web_pos, 2 * ez, 2 * ey))
    for ez in range(nz):
        zm = 0.5 * (z_of(2 * ez) + z_of(2 * ez + 2))
        thick[ez] = tc_of(zm, d)
        for ex in range(nxf):
            ft[ez].append(quad(fl_pos(+1.0), 2 * ez, 2 * ex))
            fb[ez].append(quad(fl_pos(-1.0), 2 * ez, 2 * ex))
    return dict(coords=coords, nid=nid, z_of=z_of, web_pos=web_pos, web=web, ft=ft, fb=fb,
                thick=thick, nz=nz, nxf=nxf, nyw=nyw)


def lift_forces(m, d):
    gp = [(-math.sqrt(0.6), 5.0 / 9.0), (0.0, 8.0 / 9.0), (math.sqrt(0.6), 5.0 / 9.0)]
    f = {}
    for ez in range(m["nz"]):
        za, zb = m["z_of"](2 * ez), m["z_of"](2 * ez + 2)
        dz = zb - za
        ids = [m["nid"](m["web_pos"](2 * ez + s, m["nyw"])) for s in (0, 1, 2)]
        for t, w in gp:
            z = 0.5 * (za + zb) + 0.5 * dz * t
            q = float(beam.elliptical_load(np.array([z]), LIFT)[0])
            shape = (t * (t - 1.0) / 2.0, 1.0 - t * t, t * (t + 1.0) / 2.0)
            for a in range(3):
                f[ids[a]] = f.get(ids[a], 0.0) + w * q * shape[a] * 0.5 * dz
    return f


def quad_area(coords, conn):
    p = [np.array(coords[c - 1]) for c in conn[:4]]
    return 0.5 * float(np.linalg.norm(np.cross(p[2] - p[0], p[3] - p[1])))


def fe_mass_tonne(m, d):
    coords = m["coords"]
    tot = sum(quad_area(coords, c) * d["tw"] for c in m["web"])
    for ez in range(m["nz"]):
        for c in m["ft"][ez] + m["fb"][ez]:
            tot += quad_area(coords, c) * m["thick"][ez]
    return tot * RHO


def analytic_mass_tonne(d):
    z = np.linspace(0.0, beam.SPAN, 20001)
    area = 2.0 * d["bc"] * tc_of(z, d) + d["tw"] * hs_of(z, d)
    return float(np.trapz(area, z) if hasattr(np, "trapz") else np.trapezoid(area, z)) * RHO


def rib_stations(d):
    return [r * beam.SPAN / (d["n"] + 1) for r in range(1, d["n"] + 2)]


def write(d, nz, nxf, nyw, path, mode, frd=False, nmodes=6):
    m = build(d, nz, nxf, nyw)
    f = lift_forces(m, d)
    coords = m["coords"]
    ribs = rib_stations(d)
    root = [k + 1 for k, p in enumerate(coords) if abs(p[2]) < 1e-6]
    rib_nodes = sorted(k + 1 for k, p in enumerate(coords) if any(abs(p[2] - zr) < 1e-6 for zr in ribs))
    wmid = [m["nid"](m["web_pos"](i, nyw)) for i in range(2 * nz + 1)]
    g = beam.G * N_LOAD
    with open(path, "w") as o:
        o.write("** V4 shell spar %s (generated by gen_v4_shell.py) nz=%d nxf=%d nyw=%d mode=%s\n"
                % (sorted(d.items()), nz, nxf, nyw, mode))
        o.write("*NODE\n")
        for k, p in enumerate(coords, 1):
            o.write("%d, %.10g, %.10g, %.10g\n" % (k, p[0], p[1], p[2]))
        eid = 0
        o.write("*ELEMENT, TYPE=S8R, ELSET=WEB\n")
        for c in m["web"]:
            eid += 1
            o.write("%d, %s\n" % (eid, ", ".join(str(x) for x in c)))
        names_t, names_b = [], []
        for ez in range(nz):
            for tag, rows, names in (("FT", m["ft"], names_t), ("FB", m["fb"], names_b)):
                name = "%s%03d" % (tag, ez)
                names.append(name)
                o.write("*ELEMENT, TYPE=S8R, ELSET=%s\n" % name)
                for c in rows[ez]:
                    eid += 1
                    o.write("%d, %s\n" % (eid, ", ".join(str(x) for x in c)))

        def write_set(kind, name, items):
            o.write("*%s, %s=%s\n" % (kind, kind, name))
            for k in range(0, len(items), 8):
                o.write(", ".join(str(x) for x in items[k:k + 8]) + "\n")
        write_set("ELSET", "FTOP", names_t)
        write_set("ELSET", "EALL", ["WEB"] + names_t + names_b)
        write_set("NSET", "WMID", wmid)
        o.write("*NSET, NSET=NALL, GENERATE\n1, %d, 1\n" % len(coords))
        o.write("*MATERIAL, NAME=AL\n*ELASTIC\n%g, %g\n*DENSITY\n%.6e\n" % (E, NU, RHO))
        o.write("*SHELL SECTION, ELSET=WEB, MATERIAL=AL\n%g\n" % d["tw"])
        for ez in range(nz):
            for name in ("FT%03d" % ez, "FB%03d" % ez):
                o.write("*SHELL SECTION, ELSET=%s, MATERIAL=AL\n%.8g\n" % (name, m["thick"][ez]))
        o.write("*BOUNDARY\n")
        for k in root:
            o.write("%d, 1, 3\n" % k)
        for k in rib_nodes:
            if k not in root:
                o.write("%d, 1, 1\n" % k)
        o.write("*STEP\n")
        o.write("*STATIC\n" if mode == "static" else "*BUCKLE\n%d\n" % nmodes)
        o.write("*CLOAD\n")
        for k in sorted(f):
            o.write("%d, 2, %.10g\n" % (k, f[k]))
        o.write("*DLOAD\nEALL, GRAV, %.6f, 0., -1., 0.\n" % g)
        if mode == "static":
            o.write("*NODE PRINT, NSET=WMID\nU\n*EL PRINT, ELSET=FTOP\nS\n")
        else:
            o.write("*NODE PRINT, NSET=NALL\nU\n")
        if frd:
            o.write("*NODE FILE\nU\n")
        o.write("*END STEP\n")
    return m, f, ribs, rib_nodes


if __name__ == "__main__":
    name, mode = sys.argv[1], sys.argv[2]
    nz, nxf, nyw = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    path = sys.argv[6]
    frd = len(sys.argv) > 7 and sys.argv[7] == "frd"
    d = DESIGNS[name]
    m, f, ribs, rib_nodes = write(d, nz, nxf, nyw, path, mode, frd)
    n_el = len(m["web"]) + sum(len(r) for r in m["ft"]) + sum(len(r) for r in m["fb"])
    print("design %s (%s), mode %s, mesh nz %d, nxf %d, nyw %d" % (name, sorted(d.items()), mode, nz, nxf, nyw))
    print("nodes %d, elements %d (web %d, flanges %d)" % (len(m["coords"]), n_el, len(m["web"]), n_el - len(m["web"])))
    print("rib stations z = %s mm; laterally restrained nodes %d" % (", ".join("%g" % z for z in ribs), len(rib_nodes)))
    tot = sum(f.values())
    print("applied lift %.6f N (target %.6f), error %.4f %%" % (tot, LIFT, 100.0 * (tot / LIFT - 1.0)))
    mfe, man = fe_mass_tonne(m, d) * 1.0e6, analytic_mass_tonne(d) * 1.0e6
    print("shell mass from the element list %.4f g, analytic idealised mass %.4f g, difference %.4f %%"
          % (mfe, man, 100.0 * (mfe / man - 1.0)))
    print("wrote %s" % path)
