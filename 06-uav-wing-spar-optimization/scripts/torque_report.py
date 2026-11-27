"""A1 (Amendment 56): torque about the spar axis from the lift line, reported, not constrained.
Lift line at the quarter chord (symmetric NACA 0012: aerodynamic moment about 0.25 c is zero); spar axis at xc c.
Per unit span t(z) = q(z) (xc - 0.25) c(z) [N], q = elliptical lift (LIFT = 186.39 N, as in the structural model);
T(z) = integral of t from z to the tip [N mm]; T > 0 when the lift line is ahead of the spar (xc > 0.25).
Spar self-weight acts at the spar (no torque); skin and rib weights are not applied (D3).
Open-section estimate (spar alone carrying the torque, an unphysical upper bound: the skin torque box carries it in a
real wing and is not modelled): J = sum(b t^3 / 3) over the two caps and the clear web, tau = T t_max / J, twist =
integral of T / (G J) dz, with G = E / (2 (1 + nu)) of Al 2024-T3.
Designs: baseline, opt204, gauge242 (gen_v4_shell) and relaxed23 (run_v4_relaxed).
Self-checks: numerical T_root equals the closed form within 0.1 %; T = 0 for xc = 0.25.
Usage (project root): python3 scripts/torque_report.py
Writes results/a1_torque_distribution.csv.
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import beam
import evaluate as ev
import gen_v4_shell as gs
import materials
import run_v4_relaxed  # noqa: F401  (registers the design relaxed23 in gen_v4_shell.DESIGNS)

ORDER = ["baseline", "opt204", "gauge242", "relaxed23"]
LIFT = ev.LIFT
X_LIFT = 0.25


def torque_distribution(xc, nz=2001):
    z = np.linspace(0.0, beam.SPAN, nz)
    q = beam.elliptical_load(z, LIFT)
    t = q * (xc - X_LIFT) * beam.chord(z)
    return z, beam.cum_from_tip(t, z)


def analytic_root(xc):
    q0 = 4.0 * LIFT / (np.pi * beam.SPAN)
    bracket = beam.C_ROOT * np.pi / 4.0 - (beam.C_ROOT - beam.C_TIP) / 3.0
    return (xc - X_LIFT) * q0 * beam.SPAN * bracket


if __name__ == "__main__":
    mat = materials.MATERIALS["Al2024T3"]
    G = mat["E"] / (2.0 * (1.0 + mat["nu"]))
    q0 = 4.0 * LIFT / (np.pi * beam.SPAN)
    m0 = q0 * beam.SPAN ** 2 / 3.0
    z0, t0 = torque_distribution(X_LIFT)
    if np.max(np.abs(t0)) != 0.0:
        raise RuntimeError("torque is not zero for xc = 0.25")
    print("lift %.2f N (elliptical), lift line at %.2f c, lift-only root bending moment %.1f N mm (q0 L^2 / 3), G %.0f MPa"
          % (LIFT, X_LIFT, m0, G))
    print("self-check: T = 0 for xc = 0.25: ok")
    cols, names = [], []
    for name in ORDER:
        d = gs.DESIGNS[name]
        z, T = torque_distribution(d["xc"])
        ta = analytic_root(d["xc"])
        err = 100.0 * (T[0] / ta - 1.0)
        if abs(err) > 0.1:
            raise RuntimeError("numerical root torque differs from the closed form by %.4f %%" % err)
        sec = beam.spar_section(z, d["tw"], d["bc"], d["tcr"], d["tct"], d["xc"])
        J = (2.0 * sec["bc"] * sec["tc"] ** 3 + sec["hw"] * sec["tw"] ** 3) / 3.0
        tmax = np.maximum(sec["tc"], sec["tw"])
        tau = np.abs(T) * tmax / J
        twist = beam.cum_from_root(T / (G * J), z)
        i = int(np.argmax(tau))
        print("\ndesign %s %s" % (name, sorted(d.items())))
        print("  T_root %+.1f N mm (closed form %+.1f, difference %+.4f %%), T_root / lift-only root moment %.2f %%"
              % (T[0], ta, err, 100.0 * abs(T[0]) / m0))
        print("  torque at z = 0, 250, 500, 750, 1000 mm: %s N mm" % ", ".join("%+.1f" % np.interp(s, z, T) for s in (0, 250, 500, 750, 1000)))
        print("  open-section estimate (unphysical if the spar alone carried torsion): J_root %.2f mm4, tau_root %.1f MPa, "
              "max tau %.1f MPa at z = %.0f mm, tip twist %.3f rad (%.1f deg)"
              % (J[0], tau[0], tau[i], z[i], twist[-1], np.degrees(twist[-1])))
        cols.append(T)
        names.append(name)
    out = os.path.join("results", "a1_torque_distribution.csv")
    np.savetxt(out, np.column_stack([z] + cols), delimiter=",", header="z_mm," + ",".join("T_%s_Nmm" % n for n in names), comments="")
    print("\nwrote %s" % out)
    print("RESULT A1: torque reported (not constrained); self-checks ok")
