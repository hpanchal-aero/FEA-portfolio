"""V1: beam solver against closed forms for a prismatic cantilever.

Cases (E I constant, no taper):
  (a) elliptical lift L, no self-weight:
        V_root = L, M_root = 4 L b / (3 pi),
        v_tip = (1/8 - 4/(45 pi)) L b^3 / (E I)
  (b) uniform self-weight only (lift = 0): w = A rho g n,
        M_root = w b^2 / 2 (hogging sign: magnitude compared), v_tip = -w b^4 / (8 E I)
Independent numerical route for (a): Gauss-Legendre quadrature of
  M(z) = int_z^b q(s)(s - z) ds,  v_tip = int_0^b M(z)(b - z) dz / (E I).
Pass criteria: docs/specification.md, Amendment 2.
"""
import sys
import numpy as np
import beam

E, I0, A0, RHO = 73100.0, 10000.0, 100.0, 2.78e-9
L, NLOAD, B = 186.39, 3.8, beam.SPAN


def prismatic(z):
    n = len(z)
    return dict(H=np.full(n, 30.0), tc=np.full(n, 3.0), hw=np.full(n, 24.0),
                I=np.full(n, I0), A=np.full(n, A0),
                bc=np.full(n, 8.0), tw=np.full(n, 2.0))


def closed_a():
    m_root = 4.0 * L * B / (3.0 * np.pi)
    v_tip = (1.0 / 8.0 - 4.0 / (45.0 * np.pi)) * L * B**3 / (E * I0)
    return m_root, v_tip


def closed_b():
    w = A0 * RHO * beam.G * NLOAD
    return w * B**2 / 2.0, -w * B**4 / (8.0 * E * I0)


def quad_route():
    """Independent route: Gauss-Legendre with trigonometric substitutions
    (s = b sin(phi), z = b sin(psi)), which remove the square-root end point.
    """
    xg, wg = np.polynomial.legendre.leggauss(80)

    def gl(f, a, b):
        t = 0.5 * (b - a) * xg + 0.5 * (b + a)
        return 0.5 * (b - a) * np.sum(wg * f(t))
    q0 = 4.0 * L / (np.pi * B)

    def moment(z):
        return gl(lambda p: q0 * np.cos(p)**2 * B * (B * np.sin(p) - z),
                  np.arcsin(z / B), np.pi / 2.0)

    def integrand(psi):
        return np.array([moment(B * np.sin(x)) * (B - B * np.sin(x))
                         * B * np.cos(x) for x in psi])
    return gl(integrand, 0.0, np.pi / 2.0) / (E * I0)


def err(a, b):
    return 100.0 * (a - b) / b


rows = []
for npts in (501, 1001, 2001, 4001):
    z = np.linspace(0.0, B, npts)
    ra = beam.solve(z, prismatic(z), E, RHO, L, 0.0)
    rb = beam.solve(z, prismatic(z), E, RHO, 0.0, NLOAD)
    rows.append((npts, ra, rb))

m_a, v_a = closed_a()
m_b, v_b = closed_b()
v_quad = quad_route()
print("closed form (a): M_root %.4f N*mm, v_tip %.6f mm" % (m_a, v_a))
print("quadrature route (a): v_tip %.6f mm, differs from closed form by %.2e %%"
      % (v_quad, err(v_quad, v_a)))
print("closed form (b): M_root %.5f N*mm, v_tip %.6e mm" % (m_b, v_b))
print()
print("%6s %12s %12s %12s %12s %12s" % ("N", "V_root[%]", "M_root_a[%]",
                                        "v_tip_a[%]", "M_root_b[%]", "v_tip_b[%]"))
errs = []
for npts, ra, rb in rows:
    e = (err(ra["V"][0], L), err(ra["M"][0], m_a), err(ra["tip_deflection"], v_a),
         err(abs(rb["M"][0]), m_b), err(rb["tip_deflection"], v_b))
    errs.append(e)
    print("%6d %12.3e %12.3e %12.3e %12.3e %12.3e" % ((npts,) + e))

ea = [abs(e[2]) for e in errs]
order = np.log(ea[0] / ea[2]) / np.log(2000.0 / 500.0)   # N-1: 500 -> 2000
print("\nobserved order of v_tip (a), N = 501 -> 2001: %.2f" % order)

e2001 = errs[2]
ok = (all(abs(x) < 0.05 for x in e2001)
      and abs(err(v_quad, v_a)) < 1e-6
      and 1.0 <= order <= 2.5)
print("criteria: all errors at N = 2001 below 0.05 %; quadrature route within 1e-6 %; order in [1.0, 2.5]")
print("RESULT:", "PASS" if ok else "FAIL")
sys.exit(0 if ok else 1)
