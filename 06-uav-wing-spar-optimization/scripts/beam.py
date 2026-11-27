"""Tapered I-spar Euler-Bernoulli beam model for Project 06.

Units: mm, N, MPa, tonne, s (density in t/mm3, gravity 9810 mm/s2).
z runs from the root (z = 0, clamped) to the tip (z = SPAN, free).
"""
import numpy as np

_trapz = getattr(np, "trapezoid", None) or getattr(np, "trapz")

SPAN = 1000.0       # half-span b [mm]
C_ROOT = 300.0      # root chord [mm]
C_TIP = 150.0       # tip chord [mm]
G = 9810.0          # gravity [mm/s2]


def chord(z):
    return C_ROOT - (C_ROOT - C_TIP) * z / SPAN


def naca0012_half_thickness(xc):
    """NACA 0012 half-thickness as a fraction of the chord at x/c = xc."""
    return 0.6 * (0.2969 * np.sqrt(xc) - 0.1260 * xc - 0.3516 * xc**2
                  + 0.2843 * xc**3 - 0.1015 * xc**4)


def spar_section(z, tw, bc, tc_root, tc_tip, xc, trim=True, nx=41):
    """I-section with caps on the airfoil envelope (depth = airfoil depth).

    The cap inner faces are flat at y = H/2 - tc (H = envelope depth at the
    spar line, tc = cap thickness at the spar line). With trim=True the cap
    outer face follows the airfoil envelope across the cap width bc (caps
    trimmed to the envelope, as in the CAD of Project 03); with trim=False
    the cap is a flat rectangle bc x tc.

    Returns a dict of arrays: H (depth), tc (cap thickness), hw (web height),
    I (second moment about the neutral axis), A (area), bc, tw, ymax (outer
    fibre distance) and Qj (first moment of one cap about the neutral axis).
    """
    z = np.asarray(z, dtype=float)
    c = chord(z)
    H = 2.0 * naca0012_half_thickness(xc) * c
    tc = tc_root + (tc_tip - tc_root) * z / SPAN
    hw = H - 2.0 * tc
    if np.any(hw <= 0.0):
        raise ValueError("web height <= 0: caps too thick for the local depth")
    if trim:
        xp = np.linspace(-bc / 2.0, bc / 2.0, nx)
        yenv = naca0012_half_thickness(xc + xp[None, :] / c[:, None]) * c[:, None]
        yin = (H / 2.0 - tc)[:, None]
        area_cap = _trapz(yenv - yin, xp, axis=1)
        i_cap = _trapz((yenv**3 - yin**3) / 3.0, xp, axis=1)
        Qj = _trapz((yenv**2 - yin**2) / 2.0, xp, axis=1)
        ymax = yenv.max(axis=1)
    else:
        area_cap = bc * tc
        i_cap = bc * ((H / 2.0)**3 - (H / 2.0 - tc)**3) / 3.0
        Qj = bc * tc * (hw / 2.0 + tc / 2.0)
        ymax = H / 2.0
    I = 2.0 * i_cap + tw * hw**3 / 12.0
    A = 2.0 * area_cap + tw * hw
    return dict(H=H, tc=tc, hw=hw, I=I, A=A,
                bc=np.full_like(z, bc), tw=np.full_like(z, tw),
                ymax=ymax, Qj=Qj)


def elliptical_load(z, lift):
    """Elliptical spanwise load q(z) [N/mm] with integral equal to lift [N]."""
    q0 = 4.0 * lift / (np.pi * SPAN)
    return q0 * np.sqrt(np.clip(1.0 - (z / SPAN)**2, 0.0, None))


def cum_from_tip(f, z):
    """Integral of f from z to the tip, at every station (trapezoid rule)."""
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(z)
    out = np.zeros_like(f)
    out[:-1] = np.cumsum(seg[::-1])[::-1]
    return out


def cum_from_root(f, z):
    """Integral of f from the root to z, at every station (trapezoid rule)."""
    seg = 0.5 * (f[1:] + f[:-1]) * np.diff(z)
    out = np.zeros_like(f)
    out[1:] = np.cumsum(seg)
    return out


def solve(z, sec, E, rho, lift, n_load):
    """Solve the clamped-free beam under lift and spar self-weight.

    lift   : half-wing lift [N] (elliptical)
    n_load : load factor applied to the spar self-weight (weight = A rho g n)
    Returns a dict with V, M, theta, v, stresses, mass and the loads.
    """
    q = elliptical_load(z, lift)
    w = sec["A"] * rho * G * n_load
    qnet = q - w
    V = cum_from_tip(qnet, z)
    M = cum_from_tip(V, z)
    theta = cum_from_root(M / (E * sec["I"]), z)
    v = cum_from_root(theta, z)
    I, H, hw, tc, bc, tw = (sec[k] for k in ("I", "H", "hw", "tc", "bc", "tw"))
    sig_outer = np.abs(M) * sec.get("ymax", H / 2.0) / I
    sig_j = np.abs(M) * (hw / 2.0) / I
    Qj = sec["Qj"] if "Qj" in sec else bc * tc * (hw / 2.0 + tc / 2.0)
    tau_j = np.abs(V) * Qj / (I * tw)
    vm_j = np.sqrt(sig_j**2 + 3.0 * tau_j**2)
    Qna = Qj + tw * (hw / 2.0)**2 / 2.0
    vm_na = np.sqrt(3.0) * np.abs(V) * Qna / (I * tw)
    mass = _trapz(sec["A"], z) * rho
    return dict(q=q, w=w, V=V, M=M, theta=theta, v=v,
                sig_outer=sig_outer, vm_j=vm_j, vm_na=vm_na,
                max_vm=max(sig_outer.max(), vm_j.max(), vm_na.max()),
                tip_deflection=v[-1], mass=mass)
