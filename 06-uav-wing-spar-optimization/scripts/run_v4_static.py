"""V4 static check of the shell models (Amendments 36, 38, 39): run CalculiX on the shell spar of each design
with two meshes, read the web mid-height displacements and the top-flange stresses, and compare with the
beam model on the idealised shell section (I = 2 bc tc (hs/2)^2 + 2 bc tc^3/12 + tw hs^3/12, A = 2 bc tc + tw hs).
Also prints the beam on the design section for reference (S4, no criterion).
Stress: CalculiX reports shell stresses in the element axes; the normal component szz is about zero and
syy is the span-direction stress (checked by the ratios printed below). Per row of top-flange elements the
stress is the mean over the elements of the row and their 8 integration points; the beam value is
-M(z) (hs/2) / I_ideal at the row mid-span.
Usage (project root): python3 scripts/run_v4_static.py [baseline opt204 gauge242]
Pass (S1): fine-mesh tip deflection within 3 % of the idealised beam; cap stress at rows with
200 <= z <= 800 mm within 5 % of the beam; coarse and fine meshes within 2 % (tip, and mean stress).
Environment variable CCX overrides the solver path.
"""
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beam
import gen_v4_shell as gen
import materials

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
FOLDER = os.path.join("simulation", "v4_shell")
MESHES = ((150, 4, 4), (300, 6, 6))
STATIONS = (200.0, 400.0, 600.0, 800.0, 1000.0)
ZMIN, ZMAX = 200.0, 800.0
KEY_U = "displacements (vx,vy,vz) for set WMID"
KEY_S = "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set FTOP"


def beam_results(d, ideal):
    z = np.linspace(0.0, beam.SPAN, 2001)
    sec = beam.spar_section(z, d["tw"], d["bc"], d["tcr"], d["tct"], d["xc"], trim=not ideal)
    if ideal:
        hs = sec["hw"] + sec["tc"]
        tc, bc, tw = sec["tc"], sec["bc"], sec["tw"]
        sec["I"] = 2.0 * bc * tc * (hs / 2.0)**2 + 2.0 * bc * tc**3 / 12.0 + tw * hs**3 / 12.0
        sec["A"] = 2.0 * bc * tc + tw * hs
    mat = materials.MATERIALS["Al2024T3"]
    return z, beam.solve(z, sec, mat["E"], mat["rho"], gen.LIFT, gen.N_LOAD), sec


def read_block(path, key, nint, nfloat):
    with open(path) as fh:
        lines = fh.read().splitlines()
    rows = []
    for k, line in enumerate(lines):
        if key in line:
            k += 1
            while k < len(lines):
                parts = lines[k].split()
                if not parts:
                    k += 1
                    if rows:
                        break
                    continue
                try:
                    ints = [int(x) for x in parts[:nint]]
                    vals = [float(x) for x in parts[nint:nint + nfloat]]
                except ValueError:
                    break
                if len(vals) < nfloat:
                    break
                rows.append(ints + vals)
                k += 1
            break
    return rows


def run_case(d, name, nz, nxf, nyw):
    job = "%s_static_nz%d" % (name, nz)
    m, f, ribs, rib_nodes = gen.write(d, nz, nxf, nyw, os.path.join(FOLDER, job + ".inp"), "static")
    with open(os.path.join(FOLDER, job + ".log"), "w") as log:
        rc = subprocess.run([CCX, job], cwd=FOLDER, stdout=log, stderr=subprocess.STDOUT).returncode
    if rc != 0:
        raise RuntimeError("ccx exit code %d for %s (see %s.log)" % (rc, job, job))
    dat = os.path.join(FOLDER, job + ".dat")
    u = read_block(dat, KEY_U, 1, 3)
    s = read_block(dat, KEY_S, 2, 6)
    if not u or not s:
        raise RuntimeError("no displacement or stress block found in %s.dat" % job)
    return m, u, s


def analyse_mesh(d, m, u, s, nz, nxf, zi, ri, seci):
    co = m["coords"]
    uu = sorted((co[int(r[0]) - 1][2], r[2], r[1]) for r in u)          # (z, uy, ux)
    zs, uy, ux = (np.array(x) for x in zip(*uu))
    per_elem = {}
    for r in s:
        per_elem.setdefault(int(r[0]), []).append(r[2:5])               # sxx, syy, szz
    nweb = len(m["web"])
    rows = []
    for ez in range(nz):
        zm = 0.5 * (m["z_of"](2 * ez) + m["z_of"](2 * ez + 2))
        if not ZMIN <= zm <= ZMAX:
            continue
        first = nweb + 1 + ez * 2 * nxf
        vals = np.array([v for e in range(first, first + nxf) for v in per_elem[e]])
        sxx, syy, szz = vals.mean(axis=0)
        M = float(np.interp(zm, zi, ri["M"]))
        iz = float(np.interp(zm, zi, seci["I"]))
        sb = -M * 0.5 * gen.hs_of(zm, d) / iz
        rows.append((zm, syy, sb, sxx, szz))
    return zs, uy, ux, np.array(rows)


if __name__ == "__main__":
    mat = materials.MATERIALS["Al2024T3"]
    assert abs(gen.E - mat["E"]) < 1e-9 and abs(gen.NU - mat["nu"]) < 1e-12 and abs(gen.RHO - mat["rho"]) < 1e-15, \
        "generator material constants differ from materials.py"
    names = [a for a in sys.argv[1:]] or ["baseline", "opt204", "gauge242"]
    ok_all = True
    for name in names:
        d = gen.DESIGNS[name]
        zi, ri, seci = beam_results(d, True)
        zd, rd, _ = beam_results(d, False)
        print("=" * 100)
        print("design %s %s" % (name, sorted(d.items())))
        print("beam tip deflection: design section %.4f mm, idealised shell section %.4f mm (ratio %.4f)"
              % (rd["tip_deflection"], ri["tip_deflection"], ri["tip_deflection"] / rd["tip_deflection"]))
        res = {}
        for nz, nxf, nyw in MESHES:
            m, u, s = run_case(d, name, nz, nxf, nyw)
            zs, uy, ux, rows = analyse_mesh(d, m, u, s, nz, nxf, zi, ri, seci)
            res[nz] = (uy[-1], rows)
            rel = rows[:, 1] / rows[:, 2] - 1.0
            print("\nmesh nz %d, nxf %d, nyw %d: FE tip deflection %.4f mm, tip ux %.3e mm" % (nz, nxf, nyw, uy[-1], ux[-1]))
            print("  deflection  z[mm]  FE uy[mm]  beam(ideal)  diff[percent]")
            for zq in STATIONS:
                i = int(np.argmin(abs(zs - zq)))
                vb = float(np.interp(zs[i], zi, ri["v"]))
                print("             %6.1f %10.4f %11.4f %8.3f" % (zs[i], uy[i], vb, 100.0 * (uy[i] / vb - 1.0)))
            print("  top-flange stress  z[mm]  FE syy[MPa]  beam[MPa]  diff[percent]   (rows with %g <= z <= %g mm: %d)"
                  % (ZMIN, ZMAX, len(rows)))
            for zq in (200.0, 400.0, 600.0, 800.0):
                i = int(np.argmin(abs(rows[:, 0] - zq)))
                print("                    %6.1f %11.3f %10.3f %8.3f" % (rows[i, 0], rows[i, 1], rows[i, 2], 100.0 * rel[i]))
            print("  stress over all rows: max |diff| %.3f %%, mean diff %+.3f %%; mean |sxx|/|syy| %.3f, mean |szz|/|syy| %.3f"
                  % (100.0 * np.abs(rel).max(), 100.0 * rel.mean(),
                     np.mean(np.abs(rows[:, 3]) / np.abs(rows[:, 1])), np.mean(np.abs(rows[:, 4]) / np.abs(rows[:, 1]))))
        (tf, rf), (tc_, rc) = res[MESHES[1][0]], res[MESHES[0][0]]
        vi = ri["tip_deflection"]
        d_tip = 100.0 * (tf / vi - 1.0)
        d_mesh_tip = 100.0 * (tc_ / tf - 1.0)
        d_stress = 100.0 * (np.abs(rf[:, 1]).mean() / np.abs(rf[:, 2]).mean() - 1.0)
        max_stress = 100.0 * np.abs(rf[:, 1] / rf[:, 2] - 1.0).max()
        d_mesh_stress = 100.0 * (np.abs(rc[:, 1]).mean() / np.abs(rf[:, 1]).mean() - 1.0)
        ok = abs(d_tip) <= 3.0 and max_stress <= 5.0 and abs(d_mesh_tip) <= 2.0 and abs(d_mesh_stress) <= 2.0
        ok_all = ok_all and ok
        print("\n%s summary: fine-mesh tip vs idealised beam %+.3f %% (3 %%); max stress diff %.3f %% (5 %%); "
              "mesh tip %+.3f %%, mesh mean stress %+.3f %% (2 %%); mean stress vs beam %+.3f %% -> %s"
              % (name, d_tip, max_stress, d_mesh_tip, d_mesh_stress, d_stress, "PASS" if ok else "FAIL"))
    print("\nRESULT S1 (static): %s" % ("PASS" if ok_all else "FAIL"))
    sys.exit(0 if ok_all else 1)
