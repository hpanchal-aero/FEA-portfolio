"""V4 S3 (Amendments 36, 46, 47, 48): CalculiX static run of the C3D20 solid spar (baseline) on two meshes and the
comparison with the beam on the real (trimmed) section and with the shell model.
Metrics (Amendments 46 and 47):
 (a) fine-mesh solid tip within 3 % of the design-section beam tip;
 (b) solid tip within 5 % of the shell tip (fine mesh, simulation/v4_shell/<design>_static_nz300.dat) multiplied by
     (beam real-section tip / beam idealised-section tip); the raw solid/shell ratio is also printed;
 (c) per z-row of cap elements with 200 <= z <= 800 mm: mean |szz| of the elements (each the mean over its 27
     integration points) divided by the mean |sigma_beam| at the element centroids, sigma_beam = -M y_c / I (beam on
     the real section); every row within 5 % of 1; element-level deviations are reported without criterion;
 (d) coarse and fine meshes: tip and mean row ratio within 2 %.
Usage (project root): python3 scripts/run_v4_solid.py [baseline]
Environment: CCX overrides the solver path; REUSE=1 re-analyses existing .dat files without running the solver.
"""
import os
import subprocess
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gen_v4_shell as gs
import gen_v4_solid as gen
import materials
import run_v4_static as rs

CCX = os.environ.get("CCX", "/home/harsh/miniconda3/envs/ccx223/bin/ccx")
REUSE = os.environ.get("REUSE", "0") == "1"
FOLDER = os.path.join("simulation", "v4_solid")
SHELL_FOLDER = os.path.join("simulation", "v4_shell")
MESHES = ((100, 2, 1, 4), (200, 4, 2, 8))
KEY_U = "displacements (vx,vy,vz) for set WMID"
KEY_S = "stresses (elem, integ.pnt.,sxx,syy,szz,sxy,sxz,syz) for set CAPS"
ZMIN, ZMAX = 200.0, 800.0
STATIONS = (200.0, 400.0, 600.0, 800.0, 1000.0)
NIP = 27


def run_case(d, name, mesh):
    nz, nxo, nt, nyw = mesh
    job = "%s_solid_nz%d" % (name, nz)
    m, f, ribs, rib_nodes, root = gen.write(d, nz, nxo, nt, nyw, os.path.join(FOLDER, job + ".inp"))
    dat = os.path.join(FOLDER, job + ".dat")
    if REUSE and os.path.exists(dat):
        print("  (REUSE=1: existing %s.dat used, solver not run)" % job)
    else:
        with open(os.path.join(FOLDER, job + ".log"), "w") as log:
            rc = subprocess.run([CCX, job], cwd=FOLDER, stdout=log, stderr=subprocess.STDOUT).returncode
        if rc != 0:
            raise RuntimeError("ccx exit code %d for %s (see %s.log)" % (rc, job, job))
    u = rs.read_block(dat, KEY_U, 1, 3)
    s = rs.read_block(dat, KEY_S, 2, 6)
    if not u or not s:
        raise RuntimeError("no displacement or stress block found in %s.dat" % job)
    return m, u, s


def analyse(m, u, s, zr, rr, secr):
    co = m["coords"]
    srt = sorted((co[int(r[0]) - 1][2], r[2], r[1]) for r in u)      # (z, uy, ux)
    zs = np.array([x[0] for x in srt])
    uy = np.array([x[1] for x in srt])
    ux = np.array([x[2] for x in srt])
    per = {}
    for r in s:
        per.setdefault(int(r[0]), []).append(r[4])                    # szz
    for eid, lst in per.items():
        if len(lst) != NIP:
            raise RuntimeError("element %d has %d integration points in the stress block (expected %d)" % (eid, len(lst), NIP))
    rows, elem = {}, []
    for eid, kd, ez, conn in m["els"]:
        if kd == "WEB":
            continue
        c = gen.element_centroid(m, conn)
        yc, zc = float(c[1]), float(c[2])
        if not ZMIN <= zc <= ZMAX:
            continue
        sfe = float(np.mean(per[eid]))
        sb = -float(np.interp(zc, zr, rr["M"])) * yc / float(np.interp(zc, zr, secr["I"]))
        rows.setdefault(ez, []).append((zc, sfe, sb))
        elem.append((sfe, sb))
    out = []
    for ez in sorted(rows):
        a = np.array(rows[ez])
        out.append((a[:, 0].mean(), np.abs(a[:, 1]).mean() / np.abs(a[:, 2]).mean(), len(a)))
    e = np.array(elem)
    rel = e[:, 0] / e[:, 1] - 1.0
    sign_ok = float(np.mean(np.sign(e[:, 0]) == np.sign(e[:, 1])))
    return zs, uy, ux, np.array(out), rel, sign_ok


if __name__ == "__main__":
    mat = materials.MATERIALS["Al2024T3"]
    assert abs(gen.E - mat["E"]) < 1e-9 and abs(gen.NU - mat["nu"]) < 1e-12 and abs(gen.RHO - mat["rho"]) < 1e-15, \
        "generator material constants differ from materials.py"
    names = [a for a in sys.argv[1:]] or ["baseline"]
    ok_all = True
    for name in names:
        d = gen.DESIGNS[name]
        zr, rr, secr = rs.beam_results(d, False)
        zi, ri, seci = rs.beam_results(d, True)
        tip_real, tip_ideal = rr["tip_deflection"], ri["tip_deflection"]
        shell_dat = os.path.join(SHELL_FOLDER, "%s_static_nz300.dat" % name)
        shell_tip = max(r[2] for r in rs.read_block(shell_dat, rs.KEY_U, 1, 3))
        print("=" * 100)
        print("design %s %s" % (name, sorted(d.items())))
        print("beam tip deflection: real section %.4f mm, idealised section %.4f mm (ratio %.4f); shell tip (fine mesh) %.4f mm"
              % (tip_real, tip_ideal, tip_ideal / tip_real, shell_tip))
        res = {}
        for mesh in MESHES:
            m, u, s = run_case(d, name, mesh)
            zs, uy, ux, rows, rel, sign_ok = analyse(m, u, s, zr, rr, secr)
            res[mesh[0]] = (uy[-1], rows)
            print("\nmesh nz %d, nxo %d, nt %d, nyw %d: nodes %d, solid tip deflection %.4f mm, tip ux %.3e mm"
                  % (mesh + (len(m["coords"]), uy[-1], ux[-1])))
            print("  deflection  z[mm]  FE uy[mm]  beam(real)  diff[percent]")
            for zq in STATIONS:
                i = int(np.argmin(abs(zs - zq)))
                vb = float(np.interp(zs[i], zr, rr["v"]))
                print("             %6.1f %10.4f %11.4f %8.3f" % (zs[i], uy[i], vb, 100.0 * (uy[i] / vb - 1.0)))
            print("  cap stress rows (%g <= z <= %g mm: %d rows)   z[mm]  mean|szz FE| / mean|beam|  elements" % (ZMIN, ZMAX, len(rows)))
            for zq in (200.0, 400.0, 600.0, 800.0):
                i = int(np.argmin(abs(rows[:, 0] - zq)))
                print("                                     %6.1f %14.4f %14d" % (rows[i, 0], rows[i, 1], int(rows[i, 2])))
            print("  row ratio: min %.4f, max %.4f, mean %.4f; element level: max |diff| %.2f %%, mean diff %+.2f %%, sign agreement %.1f %%"
                  % (rows[:, 1].min(), rows[:, 1].max(), rows[:, 1].mean(), 100.0 * np.abs(rel).max(), 100.0 * rel.mean(), 100.0 * sign_ok))
        (tf, rf), (tc_, rc) = res[MESHES[1][0]], res[MESHES[0][0]]
        d_a = 100.0 * (tf / tip_real - 1.0)
        shell_corr = shell_tip * tip_real / tip_ideal
        d_b = 100.0 * (tf / shell_corr - 1.0)
        raw = tf / shell_tip
        max_row = 100.0 * np.abs(rf[:, 1] - 1.0).max()
        d_mesh_tip = 100.0 * (tc_ / tf - 1.0)
        d_mesh_stress = 100.0 * (rc[:, 1].mean() / rf[:, 1].mean() - 1.0)
        ok = abs(d_a) <= 3.0 and abs(d_b) <= 5.0 and max_row <= 5.0 and abs(d_mesh_tip) <= 2.0 and abs(d_mesh_stress) <= 2.0
        ok_all = ok_all and ok
        print("\n%s summary: (a) tip vs beam(real) %+.3f %% (3 %%); (b) tip vs shell x section ratio %+.3f %% (5 %%), raw solid/shell %.4f; "
              "(c) max row deviation %.3f %% (5 %%); (d) mesh tip %+.3f %%, mesh mean row ratio %+.3f %% (2 %%) -> %s"
              % (name, d_a, d_b, raw, max_row, d_mesh_tip, d_mesh_stress, "PASS" if ok else "FAIL"))
    print("\nRESULT S3 (solid): %s" % ("PASS" if ok_all else "FAIL"))
    sys.exit(0 if ok_all else 1)
