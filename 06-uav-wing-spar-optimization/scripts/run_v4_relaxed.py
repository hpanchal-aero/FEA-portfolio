"""D13-A (Amendment 54): shell FE check of the relaxed optimum (LTB credit K = 2.3, Al 2024-T3, N = 1; the DE result
of results/v5_optimizer_ltb2.3_Al2024T3.txt, printed three-decimal values). Static run (sanity and the static-block
check) and *BUCKLE on two meshes with the verified V4 machinery (gen_v4_shell, run_v4_static, run_v4_buckle; none of
those files is changed). The design is registered under the name relaxed23 at run time.
Acceptance (Amendment 54): fine-mesh FE lambda_1 >= 1.5 (the buckling requirement of the study) and coarse and fine
lambda_1 within 2 %. The FE/beam ratio is reported against the raw beam LTB factor and against the credit K = 2.3.
Usage (project root): python3 scripts/run_v4_relaxed.py
Environment: CCX overrides the solver path.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import evaluate as ev
import gen_v4_shell as gs
import run_v4_buckle as rb
import run_v4_static as rs

NAME = "relaxed23"
DESIGN = dict(tw=0.5, bc=8.228, tcr=3.085, tct=1.0, xc=0.20, n=1)
gs.DESIGNS[NAME] = DESIGN
K = 2.3
REQ = 1.5

if __name__ == "__main__":
    d = gs.DESIGNS[NAME]
    r = ev.evaluate(dict(tw=d["tw"], bc=d["bc"], tcr=d["tcr"], tct=d["tct"], xc=d["xc"], n_ribs=d["n"]), "Al2024T3")
    fw, fc, fl = (float(np.min(r[k])) for k in ("f_web", "f_cap", "f_ltb"))
    print("design %s %s" % (NAME, sorted(d.items())))
    print("beam factors (raw): web %.4f, cap %.4f, LTB %.4f (ltb_domain %s, flags %s); tc/bc %.5f; "
          "ltb margin with credit %.1f: %.4f (evaluator credit in this process %g)"
          % (fw, fc, fl, r["ltb_domain"], r["flags"], d["tcr"] / d["bc"], K, fl * K / REQ, ev.LTB_CREDIT))
    zi, ri, seci = rs.beam_results(d, True)
    lam1, lam_ltb = {}, {}
    for nz, nxf, nyw in rb.MESHES:
        m, u, s = rs.run_case(d, NAME, nz, nxf, nyw)
        tip = max(x[2] for x in u)
        print("\nmesh nz %d, nxf %d, nyw %d: static FE tip %.4f mm, beam (idealised section) %.4f mm, diff %+.3f %%"
              % (nz, nxf, nyw, tip, ri["tip_deflection"], 100.0 * (tip / ri["tip_deflection"] - 1.0)))
        m, lam, blocks, chk = rb.run_case(d, NAME, nz, nxf, nyw)
        print("  static-block check: cosine %.6f, norm ratio %.6f (%d nodes)" % (chk[0], chk[1], chk[2]))
        print("  mode  lambda   m_junction  m_web  m_tip  z(max |u|)  type")
        first_ltb = None
        for k, lk in enumerate(lam[:rb.NMODES]):
            mj, mw, mt, zmax = rb.classify(d, m, blocks[k])
            typ = "LTB" if mj >= 0.8 else "local"
            if typ == "LTB" and first_ltb is None:
                first_ltb = lk
            print("  %4d %8.4f %10.3f %7.3f %6.3f %10.1f   %s" % (k + 1, lk, mj, mw, mt, zmax, typ))
        lam1[nz] = min(x for x in lam if x > 0.0)
        lam_ltb[nz] = first_ltb
        print("  lambda_1 %.4f; lowest LTB-type mode %s" % (
            lam1[nz], "%.4f" % first_ltb if first_ltb else "none in the first %d modes" % rb.NMODES))
    cf, ff = rb.MESHES[0][0], rb.MESHES[1][0]
    d_mesh = 100.0 * (lam1[cf] / lam1[ff] - 1.0)
    ok1 = lam1[ff] >= REQ
    ok2 = abs(d_mesh) <= 2.0
    print("\nsummary: fine-mesh lambda_1 %.4f against the requirement %.1f -> %s; mesh difference %+.3f %% -> %s"
          % (lam1[ff], REQ, "ok" if ok1 else "FAIL", d_mesh, "ok" if ok2 else "FAIL"))
    print("FE lambda_1 / raw beam LTB factor %.3f (credit used in the study %.1f; headroom %+.1f %%)"
          % (lam1[ff] / fl, K, 100.0 * (lam1[ff] / fl / K - 1.0)))
    if lam_ltb[ff]:
        print("lowest LTB-type FE mode / raw beam LTB factor %.3f" % (lam_ltb[ff] / fl))
    print("\nRESULT relaxed-optimum shell check: %s" % ("PASS" if (ok1 and ok2) else "FAIL"))
    sys.exit(0 if (ok1 and ok2) else 1)
