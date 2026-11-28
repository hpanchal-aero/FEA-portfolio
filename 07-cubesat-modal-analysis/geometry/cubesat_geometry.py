#!/usr/bin/env python3
"""
Baseline 1U CubeSat geometry for Project 07 (docs/specification.md, section 3).

Builds the structure with the Gmsh OpenCASCADE kernel, checks it and exports STEP.
Run from the project root with the system interpreter:

    /usr/bin/python3 geometry/cubesat_geometry.py --variant A --panel-t 2.0
    /usr/bin/python3 geometry/cubesat_geometry.py --variant B

Variant A has four closed side panels, variant B has none. Variant C is added later.
All lengths are in mm, densities in tonne/mm3.
"""
import argparse
import json
import os
import sys

import gmsh

# ---- dimensions (specification section 3) ----
ENV_XY = 100.0     # envelope across the rails
RAIL_LEN = 113.5   # overall length in Z (CDS drawing CDS-14-001)
RAIL_W = 8.5       # square rail section
RAIL_FILLET = 1.0  # radius on the outer corner long edge of each rail
STANDOFF = 3.75    # rail end to end-plate outer face
PLATE_T = 3.0      # end-plate thickness
ROD_D = 3.0        # tie-rod diameter (M3)
ROD_XY = 35.0      # tie-rod positions (+/-35, +/-35)
RHO_AL = 2.7e-9    # aluminium 6061-T6
RHO_SS = 8.0e-9    # stainless steel 304
EPS = 1.0e-3

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)


def build(variant, panel_t):
    """Build the model in the current Gmsh session (must be initialised)."""
    occ = gmsh.model.occ
    h = ENV_XY / 2.0        # 50.0, rail outer faces
    zr = RAIL_LEN / 2.0     # 56.75, rail ends
    zo = zr - STANDOFF      # 53.0, end-plate outer faces
    zi = zo - PLATE_T       # 50.0, end-plate inner faces
    if variant == "A" and not (0.0 < panel_t <= RAIL_W):
        raise ValueError("panel thickness must be in (0, rail width]")

    parts = []

    # four rails, outer corner long edge rounded
    for sx in (-1, 1):
        for sy in (-1, 1):
            x0 = h - RAIL_W if sx > 0 else -h
            y0 = h - RAIL_W if sy > 0 else -h
            box = occ.addBox(x0, y0, -zr, RAIL_W, RAIL_W, RAIL_LEN)
            occ.synchronize()
            cx, cy = sx * h, sy * h
            edges = gmsh.model.getEntitiesInBoundingBox(
                cx - EPS, cy - EPS, -zr - EPS, cx + EPS, cy + EPS, zr + EPS, 1)
            if len(edges) != 1:
                raise RuntimeError("expected 1 corner edge, found %d" % len(edges))
            out = occ.fillet([box], [edges[0][1]], [RAIL_FILLET])
            occ.synchronize()
            parts.append(out[0])

    # two end plates with the four rail corners notched out
    for sz in (-1, 1):
        z0 = zi if sz > 0 else -zo
        plate = occ.addBox(-h, -h, z0, ENV_XY, ENV_XY, PLATE_T)
        notches = []
        for sx in (-1, 1):
            for sy in (-1, 1):
                nx0 = h - RAIL_W if sx > 0 else -h - 1.0
                nx1 = h + 1.0 if sx > 0 else -h + RAIL_W
                ny0 = h - RAIL_W if sy > 0 else -h - 1.0
                ny1 = h + 1.0 if sy > 0 else -h + RAIL_W
                notches.append((3, occ.addBox(nx0, ny0, z0 - 1.0,
                                              nx1 - nx0, ny1 - ny0, PLATE_T + 2.0)))
        out, _ = occ.cut([(3, plate)], notches)
        if len(out) != 1:
            raise RuntimeError("end plate cut gave %d volumes" % len(out))
        parts.append(out[0])

    # four side panels, flush with the rail outer faces (variant A only)
    if variant == "A":
        w = h - RAIL_W          # 41.5, half-width between the rails
        length = 2.0 * zi       # 100.0, between the end-plate inner faces
        for s in (-1, 1):
            x0 = h - panel_t if s > 0 else -h
            parts.append((3, occ.addBox(x0, -w, -zi, panel_t, 2.0 * w, length)))
            y0 = h - panel_t if s > 0 else -h
            parts.append((3, occ.addBox(-w, y0, -zi, 2.0 * w, panel_t, length)))

    # one fused aluminium body
    body, _ = occ.fuse([parts[0]], parts[1:])
    if len(body) != 1:
        raise RuntimeError("fusing the structure gave %d volumes" % len(body))

    # eight rod halves (split at z = 0), sharing faces with the end plates
    rods = []
    for sx in (-1, 1):
        for sy in (-1, 1):
            for z0 in (-zi, 0.0):
                rods.append((3, occ.addCylinder(sx * ROD_XY, sy * ROD_XY, z0,
                                                0.0, 0.0, zi, ROD_D / 2.0)))
    occ.fragment(body, rods)
    occ.synchronize()


def classify():
    """Split the volumes into the aluminium body and the rod halves."""
    body, rods = [], []
    for _, tag in gmsh.model.getEntities(3):
        x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(3, tag)
        (rods if (x1 - x0) < 10.0 else body).append(tag)
    return body, rods


def report(variant, panel_t, step_path, json_path):
    occ = gmsh.model.occ
    zr = RAIL_LEN / 2.0
    body, rods = classify()
    v_al = sum(occ.getMass(3, t) for t in body)
    v_ss = sum(occ.getMass(3, t) for t in rods)
    g_al = v_al * RHO_AL * 1.0e6
    g_ss = v_ss * RHO_SS * 1.0e6

    mt = mx = my = mz = 0.0
    for tags, rho in ((body, RHO_AL), (rods, RHO_SS)):
        for t in tags:
            m = occ.getMass(3, t) * rho
            c = occ.getCenterOfMass(3, t)
            mt += m
            mx += m * c[0]
            my += m * c[1]
            mz += m * c[2]
    com = (mx / mt, my / mt, mz / mt)

    x0, y0, z0, x1, y1, z1 = gmsh.model.getBoundingBox(-1, -1)
    ext = (x1 - x0, y1 - y0, z1 - z0)
    base = gmsh.model.getEntitiesInBoundingBox(
        -ENV_XY, -ENV_XY, -zr - EPS, ENV_XY, ENV_XY, -zr + EPS, 2)
    lim = ROD_XY + ROD_D
    mid = gmsh.model.getEntitiesInBoundingBox(-lim, -lim, -EPS, lim, lim, EPS, 2)

    side = "panel thickness %g mm" % panel_t if variant == "A" else "no side panels"
    print("variant %s, %s (gmsh %s)" % (variant, side, gmsh.__version__))
    print("volumes: %d aluminium body, %d rod halves" % (len(body), len(rods)))
    print("aluminium volume %.1f mm3 -> %.1f g" % (v_al, g_al))
    print("rod volume       %.1f mm3 -> %.1f g" % (v_ss, g_ss))
    print("structure + rods %.1f g" % (g_al + g_ss))
    print("bounding box extents %.4f x %.4f x %.4f mm" % ext)
    print("centre of mass (density weighted) %.2e, %.2e, %.2e mm" % com)
    print("faces at the -Z rail ends: %d | rod mid-height faces: %d" % (len(base), len(mid)))

    fails = 0

    def chk(name, ok):
        nonlocal fails
        print("%-5s %s" % ("OK" if ok else "FAIL", name))
        if not ok:
            fails += 1

    chk("one aluminium body", len(body) == 1)
    chk("eight rod halves", len(rods) == 8)
    chk("envelope 100.0 x 100.0 x 113.5 mm",
        abs(ext[0] - ENV_XY) < 1e-6 and abs(ext[1] - ENV_XY) < 1e-6 and abs(ext[2] - RAIL_LEN) < 1e-6)
    chk("centre of mass at the origin (1e-6 mm)", max(abs(c) for c in com) < 1e-6)
    chk("four faces at the -Z rail ends", len(base) == 4)
    chk("four rod mid-height faces", len(mid) == 4)

    gmsh.write(step_path)
    print("STEP written:", step_path)
    data = {"variant": variant, "panel_t_mm": panel_t, "gmsh": gmsh.__version__,
            "aluminium_volume_mm3": v_al, "aluminium_mass_g": g_al,
            "rod_volume_mm3": v_ss, "rod_mass_g": g_ss,
            "extents_mm": ext, "centre_of_mass_mm": com,
            "failed_checks": fails}
    with open(json_path, "w") as f:
        json.dump(data, f, indent=2)
    print("report written:", json_path)
    return fails


def main():
    ap = argparse.ArgumentParser(description="Baseline 1U CubeSat geometry (Project 07)")
    ap.add_argument("--variant", default="A", choices=["A", "B"])
    ap.add_argument("--panel-t", type=float, default=2.0, help="side panel thickness in mm (variant A)")
    args = ap.parse_args()

    panel_t = args.panel_t if args.variant == "A" else 0.0
    name = "A_t%gmm" % panel_t if args.variant == "A" else "B"
    step_path = os.path.join(HERE, "cubesat_%s.step" % name)
    json_path = os.path.join(ROOT, "results", "geometry_%s.json" % name)

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    try:
        gmsh.model.add("cubesat")
        build(args.variant, panel_t)
        fails = report(args.variant, panel_t, step_path, json_path)
    finally:
        gmsh.finalize()
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
