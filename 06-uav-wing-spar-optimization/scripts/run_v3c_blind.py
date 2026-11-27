"""V3c blind test of the 0.92 LTB knock-down (Amendments 17, 18). Three sections not used to
derive the bound, lengths 100, 200, 400 mm, meshes n = 4 and 6, same model as run_v3c_ltb.py.
Criteria: (1) |M_cr(n=4)/M_cr(n=6) - 1| <= 2 %; (2) CalculiX M_cr (n = 6) >= 0.92 * B_hw
(ltb_design.mcr_design, clear web) in all nine cases.
All 18 input files are generated first (pre-flight) so generator constraints fail before any solver run.
Run from simulation/v3c. Environment variable CCX overrides the solver path.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import run_v3c_ltb as r
import ltb_design as d

# sections (tw, hw, tc, bc) [mm]; bc/2 must divide every length (generator needs L/h integer)
BLIND = {"B1": (1.5, 25.0, 2.0, 20.0), "B2": (1.0, 20.0, 1.5, 8.0), "B3": (3.0, 30.0, 5.0, 10.0)}
LENGTHS = (100.0, 200.0, 400.0)
MESHES = (4, 6)

if __name__ == "__main__":
    E, NU = r.gen.E, r.gen.NU
    for name, sec in BLIND.items():
        for L in LENGTHS:
            for n in MESHES:
                tmp = "dry_%s_L%d_n%d.inp" % (name, round(L), n)
                r.gen.write(L, n, *sec, tmp)
                os.remove(tmp)
    print("pre-flight: all %d inputs generated" % (len(BLIND) * len(LENGTHS) * len(MESHES)))
    print("%4s %5s %11s %11s %7s %11s %11s %8s %8s %9s %7s" % (
        "sec", "L", "FE n=4", "FE n=6", "mesh%", "B hs-var", "B clear", "FE/B_hs", "FE/B_hw", "FE/design", "m2/m1"))
    ok1 = True
    ok2 = True
    worst = 1e9
    for name, sec in BLIND.items():
        tw, hw, tc, bc = sec
        for L in LENGTHS:
            _, b_hs = r.formulas(sec, L)
            res = {n: r.run_case(name, sec, L, n) for n in MESHES}
            fe = {n: min(x for x in res[n] if x > 0.0) for n in MESHES}
            mesh = 100.0 * (fe[4] / fe[6] - 1.0)
            b_hw = d.mcr_uniform(E, NU, tw, hw, tc, bc, L)
            des = d.mcr_design(E, NU, tw, hw, tc, bc, L)
            pos = sorted(x for x in res[6] if x > 0.0)
            ok1 = ok1 and abs(mesh) <= 2.0
            ok2 = ok2 and fe[6] >= des
            worst = min(worst, fe[6] / des)
            print("%4s %5.0f %11.2f %11.2f %7.3f %11.2f %11.2f %8.4f %8.4f %9.4f %7.2f" % (
                name, L, fe[4], fe[6], mesh, b_hs, b_hw, fe[6] / b_hs, fe[6] / b_hw, fe[6] / des, pos[1] / pos[0]))
            sys.stdout.flush()
    print()
    print("worst FE/design = %.4f" % worst)
    print("criteria: (1) mesh %s  (2) FE >= 0.92 B_hw %s" % ("ok" if ok1 else "FAIL", "ok" if ok2 else "FAIL"))
    print("RESULT: %s" % ("PASS" if (ok1 and ok2) else "FAIL"))
