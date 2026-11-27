"""V4 solid model (Amendment 47, S3): C3D20 hexahedral model of the tapered I-spar on the REAL (trimmed) section
used by beam.spar_section(trim=True), for the cross-check of the baseline against the beam and the shell models.

Axes as in gen_v4_shell: z = span (root z = 0 clamped, tip z = SPAN), y = vertical (lift in +y), x = chordwise.
Section at z: H = 2 h(xc) c(z) (airfoil depth at the spar line), tc(z) linear cap thickness, yin = H/2 - tc.
Web: |x| <= tw/2, |y| <= yin (clear web, hw = 2 yin). Caps: |x| <= bc/2, yin <= |y| <= yenv(x), with
yenv(x) = h(xc + x/c) c the NACA 0012 half-thickness (caps trimmed to the envelope, as in the beam model).
Mesh: structured. Cap columns: nxo elements across each outstand and 1 element under the web (breaks at
x = +-tw/2); nt elements through the cap thickness; nyw (even) elements through the clear web; nz along the span.
Node ids come from rounded coordinates, so web and cap blocks share the nodes on their interfaces.
Loads and supports as in the shell model: elliptical lift (gen_v4_shell.lift_forces, consistent nodal forces) at the
web mid-height, applied half on each web face line (x = -+tw/2) because the mid-plane x = 0 has no nodes at the
mid-element planes (symmetric, no torque); spar self-weight as gravity N_LOAD * 9810 mm/s2 in -y (rib mass not
applied, D3). Root z = 0: all nodes clamped (UX, UY, UZ); at the rib stations and the tip: UX = 0 at all nodes.
Units: mm, N, tonne, s, MPa. Output requests: U on the web mid-height face line (set WMID, x = -tw/2) and S on all
cap elements (set CAPS). Element type C3D20 (full integration, 27 points).
Usage (project root):
  python3 scripts/gen_v4_solid.py <design> <nz> <nxo> <nt> <nyw> <outfile.inp>
  nz must be a multiple of N + 1; nyw must be even.
"""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beam
import gen_v4_shell as gs

E, NU, RHO = gs.E, gs.NU, gs.RHO
LIFT, N_LOAD = gs.LIFT, gs.N_LOAD
DESIGNS = gs.DESIGNS

_S = np.array([(-1, -1, -1), (1, -1, -1), (1, 1, -1), (-1, 1, -1),
               (-1, -1, 1), (1, -1, 1), (1, 1, 1), (-1, 1, 1)], dtype=float)
_EDGES = ((0, 1), (1, 2), (2, 3), (3, 0), (4, 5), (5, 6), (6, 7), (7, 4), (0, 4), (1, 5), (2, 6), (3, 7))
_HEX20 = ((0, 0, 0), (2, 0, 0), (2, 2, 0), (0, 2, 0), (0, 0, 2), (2, 0, 2), (2, 2, 2), (0, 2, 2),
          (1, 0, 0), (2, 1, 0), (1, 2, 0), (0, 1, 0), (1, 0, 2), (2, 1, 2), (1, 2, 2), (0, 1, 2),
          (0, 0, 1), (2, 0, 1), (2, 2, 1), (0, 2, 1))


def hex_volume(c):
    """Volume of the trilinear hexahedron through the 8 corner coordinates c (8 x 3); 2 x 2 x 2 Gauss rule."""
    g = 1.0 / math.sqrt(3.0)
    vol = 0.0
    for a in (-g, g):
        for b in (-g, g):
            for t in (-g, g):
                dn = np.empty((8, 3))
                dn[:, 0] = _S[:, 0] * (1 + b * _S[:, 1]) * (1 + t * _S[:, 2]) / 8.0
                dn[:, 1] = _S[:, 1] * (1 + a * _S[:, 0]) * (1 + t * _S[:, 2]) / 8.0
                dn[:, 2] = _S[:, 2] * (1 + a * _S[:, 0]) * (1 + b * _S[:, 1]) / 8.0
                vol += float(np.linalg.det(dn.T @ c))
    return vol


def edge_ratio(c):
    lengths = [float(np.linalg.norm(c[a] - c[b])) for a, b in _EDGES]
    return max(lengths) / min(lengths)


def build(d, nz, nxo, nt, nyw):
    if nz % (d["n"] + 1):
        raise ValueError("nz = %d is not a multiple of N + 1 = %d" % (nz, d["n"] + 1))
    if nyw % 2:
        raise ValueError("nyw must be even (a node line at web mid-height is required)")
    tw, bc, xc = d["tw"], d["bc"], d["xc"]
    nodes, coords = {}, []

    def nid(p):
        key = (round(p[0], 6), round(p[1], 6), round(p[2], 6))
        if key not in nodes:
            coords.append(p)
            nodes[key] = len(coords)
        return nodes[key]

    def z_of(k):
        return beam.SPAN * k / (2.0 * nz)

    def sect(k):
        z = z_of(k)
        c = beam.chord(z)
        h_env = 2.0 * float(beam.naca0012_half_thickness(xc)) * c
        return z, c, 0.5 * h_env - gs.tc_of(z, d)

    segs = (nxo, 1, nxo)
    breaks = (-bc / 2.0, -tw / 2.0, tw / 2.0, bc / 2.0)
    half = [0]
    for n in segs:
        half.append(half[-1] + 2 * n)
    nxc = sum(segs)

    def x_cap(i):
        for s in range(3):
            if i <= half[s + 1]:
                f = (i - half[s]) / float(half[s + 1] - half[s])
                return breaks[s] + f * (breaks[s + 1] - breaks[s])
        raise ValueError("cap x index %d out of range" % i)

    def pos_web(i, j, k):
        z, c, yin = sect(k)
        return (-tw / 2.0 + tw * i / 2.0, -yin + 2.0 * yin * j / (2.0 * nyw), z)

    def pos_cap(sign):
        def f(i, j, k):
            z, c, yin = sect(k)
            x = x_cap(i)
            yenv = float(beam.naca0012_half_thickness(xc + x / c)) * c
            s = j / (2.0 * nt)
            y = yin + s * (yenv - yin) if sign > 0 else -yenv + s * (yenv - yin)
            return (x, y, z)
        return f

    def hexn(pos, i, j, k):
        return [nid(pos(i + a, j + b, k + c)) for a, b, c in _HEX20]

    top, bot = pos_cap(+1.0), pos_cap(-1.0)
    parts = {"WEB": [], "CAPT": [], "CAPB": []}
    for ez in range(nz):
        for ey in range(nyw):
            parts["WEB"].append((ez, hexn(pos_web, 0, 2 * ey, 2 * ez)))
        for ec in range(nxc):
            for et in range(nt):
                parts["CAPT"].append((ez, hexn(top, 2 * ec, 2 * et, 2 * ez)))
                parts["CAPB"].append((ez, hexn(bot, 2 * ec, 2 * et, 2 * ez)))
    els, eid = [], 0
    for kind in ("WEB", "CAPT", "CAPB"):
        for ez, conn in parts[kind]:
            eid += 1
            els.append((eid, kind, ez, conn))
    keys4 = {(round(p[0], 4), round(p[1], 4), round(p[2], 4)) for p in coords}
    if len(keys4) != len(coords):
        raise RuntimeError("nodes closer than 1e-4 mm were not merged (%d distinct against %d)" % (len(keys4), len(coords)))
    return dict(coords=coords, nid=nid, z_of=z_of, pos_web=pos_web, els=els, nz=nz, nxo=nxo, nt=nt, nyw=nyw, nxc=nxc)


def element_centroid(m, conn):
    c = np.array([m["coords"][i - 1] for i in conn[:8]])
    return c.mean(axis=0)


def lift_forces(m, d):
    """Shell lift_forces applied on both web face lines (x = -tw/2 and +tw/2), half of the force on each."""
    f = {}
    for ic in (0, 2):
        mm = dict(nz=m["nz"], nyw=m["nyw"], z_of=m["z_of"], nid=m["nid"],
                  web_pos=lambda i, j, ic=ic: m["pos_web"](ic, j, i))
        for k, v in gs.lift_forces(mm, d).items():
            f[k] = f.get(k, 0.0) + 0.5 * v
    return f


def analytic_mass_tonne(d):
    z = np.linspace(0.0, beam.SPAN, 20001)
    sec = beam.spar_section(z, d["tw"], d["bc"], d["tcr"], d["tct"], d["xc"], trim=True)
    return float(beam._trapz(sec["A"], z)) * RHO


def write(d, nz, nxo, nt, nyw, path):
    m = build(d, nz, nxo, nt, nyw)
    f = lift_forces(m, d)
    coords = m["coords"]
    ribs = gs.rib_stations(d)
    root = [k + 1 for k, p in enumerate(coords) if abs(p[2]) < 1e-6]
    rib_nodes = sorted(k + 1 for k, p in enumerate(coords) if any(abs(p[2] - zr) < 1e-6 for zr in ribs))
    wmid = [m["nid"](m["pos_web"](0, nyw, 2 * k)) for k in range(nz + 1)]
    g = beam.G * N_LOAD
    with open(path, "w") as o:
        o.write("** V4 solid spar %s (generated by gen_v4_solid.py) nz=%d nxo=%d nt=%d nyw=%d\n"
                % (sorted(d.items()), nz, nxo, nt, nyw))
        o.write("*NODE\n")
        for k, p in enumerate(coords, 1):
            o.write("%d, %.10g, %.10g, %.10g\n" % (k, p[0], p[1], p[2]))
        for kind in ("WEB", "CAPT", "CAPB"):
            o.write("*ELEMENT, TYPE=C3D20, ELSET=%s\n" % kind)
            for eid, kd, ez, conn in m["els"]:
                if kd == kind:
                    o.write("%d, %s,\n%s\n" % (eid, ", ".join(str(x) for x in conn[:15]),
                                              ", ".join(str(x) for x in conn[15:])))

        def write_set(kind, name, items):
            o.write("*%s, %s=%s\n" % (kind, kind, name))
            for k in range(0, len(items), 8):
                o.write(", ".join(str(x) for x in items[k:k + 8]) + "\n")
        write_set("ELSET", "CAPS", ["CAPT", "CAPB"])
        write_set("ELSET", "EALL", ["WEB", "CAPT", "CAPB"])
        write_set("NSET", "WMID", wmid)
        o.write("*MATERIAL, NAME=AL\n*ELASTIC\n%g, %g\n*DENSITY\n%.6e\n" % (E, NU, RHO))
        o.write("*SOLID SECTION, ELSET=EALL, MATERIAL=AL\n")
        o.write("*BOUNDARY\n")
        for k in root:
            o.write("%d, 1, 3\n" % k)
        for k in rib_nodes:
            if k not in set(root):
                o.write("%d, 1, 1\n" % k)
        o.write("*STEP\n*STATIC\n*CLOAD\n")
        for k in sorted(f):
            o.write("%d, 2, %.10g\n" % (k, f[k]))
        o.write("*DLOAD\nEALL, GRAV, %.6f, 0., -1., 0.\n" % g)
        o.write("*NODE PRINT, NSET=WMID\nU\n*EL PRINT, ELSET=CAPS\nS\n*END STEP\n")
    return m, f, ribs, rib_nodes, root


if __name__ == "__main__":
    name = sys.argv[1]
    nz, nxo, nt, nyw = (int(x) for x in sys.argv[2:6])
    path = sys.argv[6]
    d = DESIGNS[name]
    m, f, ribs, rib_nodes, root = write(d, nz, nxo, nt, nyw, path)
    kinds = {}
    for eid, kd, ez, conn in m["els"]:
        kinds[kd] = kinds.get(kd, 0) + 1
    vols, ratios = [], []
    for eid, kd, ez, conn in m["els"]:
        c = np.array([m["coords"][i - 1] for i in conn[:8]])
        vols.append(hex_volume(c))
        ratios.append(edge_ratio(c))
    print("design %s (%s), solid mesh nz %d, nxo %d, nt %d, nyw %d" % (name, sorted(d.items()), nz, nxo, nt, nyw))
    print("nodes %d, elements %d (%s)" % (len(m["coords"]), len(m["els"]), ", ".join("%s %d" % (k, kinds[k]) for k in sorted(kinds))))
    print("clamped root nodes %d; rib stations z = %s mm; laterally restrained nodes %d"
          % (len(root), ", ".join("%g" % z for z in ribs), len(rib_nodes)))
    tot = sum(f.values())
    print("applied lift %.6f N (target %.6f), error %.5f %%" % (tot, LIFT, 100.0 * (tot / LIFT - 1.0)))
    print("element volumes: min %.4e mm3, all positive: %s" % (min(vols), "yes" if min(vols) > 0.0 else "NO"))
    mfe, man = sum(vols) * RHO * 1.0e6, analytic_mass_tonne(d) * 1.0e6
    print("solid mass from the element list %.4f g, analytic trimmed-section mass %.4f g, difference %.5f %%"
          % (mfe, man, 100.0 * (mfe / man - 1.0)))
    print("edge-length ratio (longest/shortest edge): max %.3f, mean %.3f" % (max(ratios), float(np.mean(ratios))))
    print("wrote %s" % path)
