#!/usr/bin/env python3
"""SFM-1B -- Nonconstant Transverse Initial-Data and Constraint Compatibility Audit.

CONSTRAINT-COMPATIBILITY AUDIT ONLY: no evolution, no added interactions,
no action change, no matter-model change.

Equations from SFM-1A (sfm1a_results.json / sfm1a-action-audit.md), corrected
stress-energy T_mn = d_m Psi* d_n Psi + d_n Psi* d_m Psi + g_mn L:
  S = int d^4x sqrt(-g) [R/2 + L_Psi], minimal coupling, (-,+,+,+), 8 pi G = 1.
  ds^2 = -dt^2 + a(th,t)^2 [A(th)^2 dph^2 + dth^2] + b(th,t)^2 dz^2,
  A(th) = sin th (1 - 0.2 sin^2 th), z open.
  (H) [K - DLap_A(ln a)]/a^2 - DLap_A(b)/(a^2 b) + Ha^2 + 2 Ha Hb = rho_Psi
  (M) d_th(Ha) + (d_t d_th b - Ha d_th b)/b = -2 (Xt Xth + Yt Yth)
  (D) -[b'' - (A'/A) b' - 2 (a'/a) b']/(a^2 b) = 2 |Psi'|^2 / a^2
  (Z) -2 Had - 3 Ha^2 - [K - DLap_A(ln a)]/a^2 = Lsc
  (T1) -(Had+Hbd+Ha^2+Hb^2+Ha Hb) + (a'/a)(b'/b)/a^2 + (A'/A) b'/(a^2 b)
        = 2|Psi'|^2/a^2 + Lsc
  (T2) -(Had+Hbd+Ha^2+Hb^2+Ha Hb) - (a'/a)(b'/b)/a^2 + b''/(a^2 b) = Lsc
  KG: box Psi = -Psi_tt - (2 Ha + Hb) Psi_t
        + (1/a^2)[Psi'' + ((A'/A) + (b'/b)) Psi'], EOM box Psi - m^2 Psi - lam|Psi|^2 Psi = 0
  DLap_A(f) = f'' + (A'/A) f', K = -A''/A = (11 - 9 sin^2 th)/(5 - sin^2 th),
  rho_Psi = |Psi_t|^2 + |Psi'|^2/a^2 + V, Lsc = |Psi_t|^2 - |Psi'|^2/a^2 - V,
  V = m^2|Psi|^2 + (lam/2)|Psi|^4, Psi = rho exp(i phi).

Stated ansatz for the initial-data construction (t = 0 slice):
  a(th,0) = 1 identically (homogeneous section at the instant; Ha, Hb th-dependent).
  b(th) = 1 + eps sin^2 th, eps stated per run (nonconstant, smooth, b'(0)=b'(pi)=0).
  phi(th) = phi1 sin^2 th (smooth phase, phi'(0)=phi'(pi)=0; phi1 = 0 is the real case).
  rho_dot(th) = r1 sin^2 th, phi_dot(th) = w0 sin^2 th (stated temporal data).
Free data: b, phi, rho_dot, phi_dot, and Ha(0) = Ha0. Solved: rho from (D),
(Ha, Hb) from the coupled (M)+(H) DAE. (H) is algebraic in Hb; differentiating
(H) and combining with (M) gives a 2x2 linear system for (Ha', Hb') whose
determinant is -Hb: the DAE is singular where Hb = 0 (reported if encountered).
"""
import json
import numpy as np

MASS = 1.0
LAM = 0.5
NGRID = 4001
THETA = np.linspace(0.0, np.pi, NGRID)
DTH = THETA[1] - THETA[0]
SIN = np.sin(THETA)
COS = np.cos(THETA)


def A_prof(th):
    return np.sin(th) * (1.0 - 0.2 * np.sin(th) ** 2)


def K_prof(th):
    return (11.0 - 9.0 * np.sin(th) ** 2) / (5.0 - np.sin(th) ** 2)


def b_prof(th, eps):
    return 1.0 + eps * np.sin(th) ** 2


def bp_prof(th, eps):
    return 2.0 * eps * np.sin(th) * np.cos(th)


def bpp_prof(th, eps):
    return 2.0 * eps * np.cos(2.0 * th)


def ApA_times_bp(th, eps):
    """(A'/A) * b' for b = 1 + eps sin^2 th -- regular analytic form.
    A'/A = cot th - 0.4 sin th cos th / (1 - 0.2 sin^2 th); the cot th * b'
    piece is 2 eps cos^2 th, finite at the poles."""
    return (2.0 * eps * np.cos(th) ** 2
            - 0.8 * eps * np.sin(th) ** 2 * np.cos(th) ** 2
            / (1.0 - 0.2 * np.sin(th) ** 2))


def Dlap_b(th, eps):
    """DLap_A(b) = b'' + (A'/A) b' -- regular analytic form."""
    return bpp_prof(th, eps) + ApA_times_bp(th, eps)


def f_D(th, eps):
    """|Psi'|^2 required by (D) with a = 1: -[b'' - (A'/A) b'] / (2 b)."""
    return -(bpp_prof(th, eps) - ApA_times_bp(th, eps)) / (2.0 * b_prof(th, eps))


def cot_times(uprime, udouble_at_0, udouble_at_pi, th):
    """cot(th) * u'(th) for a smooth u with u'(0) = u'(pi) = 0.
    Near a pole u' ~ u''(pole) * (th - pole) and cot th ~ +/- 1/(th - pole),
    so the product tends to u''(0) at th = 0 and to +u''(pi) at th = pi."""
    out = np.empty_like(uprime)
    s = np.sin(th)
    interior = (np.abs(s) > 1e-6)
    out[interior] = np.cos(th[interior]) * uprime[interior] / s[interior]
    out[~interior] = 0.0
    out[0] = udouble_at_0
    # near th = pi: u' ~ u''(pi)(th - pi), cot th ~ -1/(pi - th),
    # so cot th * u' -> +u''(pi)
    out[-1] = udouble_at_pi
    return out


def ApA_times(uprime, udouble_at_0, udouble_at_pi, th):
    """(A'/A) * u'(th) = cot th * u' - 0.4 sin th cos th u' / (1 - 0.2 sin^2 th)."""
    return (cot_times(uprime, udouble_at_0, udouble_at_pi, th)
            - 0.4 * np.sin(th) * np.cos(th) * uprime
            / (1.0 - 0.2 * np.sin(th) ** 2))


def V_of(rho):
    return MASS ** 2 * rho ** 2 + 0.5 * LAM * rho ** 4


def dV_of(rho):
    return 2.0 * MASS ** 2 * rho + 2.0 * LAM * rho ** 3


def grad(f):
    """d/dth on the uniform grid (2nd-order central AND 2nd-order one-sided
    ends -- edge_order=1 would corrupt S_H'(0) and the pole regularity)."""
    return np.gradient(f, DTH, edge_order=2)


def solve_rho(eps, phi1, rho0):
    """Integrate rho' = sqrt(f_D - rho^2 phi'^2) from rho(0) = rho0 (RK4).
    phi(th) = phi1 sin^2 th. Returns rho, rho', phi, phi', f, min_arg."""
    th = THETA

    def phi_of(t):
        return phi1 * np.sin(t) ** 2

    def phip_of(t):
        return 2.0 * phi1 * np.sin(t) * np.cos(t)

    def rhs(t, r):
        arg = f_D(t, eps) - r ** 2 * phip_of(t) ** 2
        return np.sqrt(max(arg, 0.0))

    rho = np.empty_like(th)
    rho[0] = rho0
    min_arg = np.inf
    for i in range(NGRID - 1):
        t = th[i]
        h = DTH
        # track the smallest radicand encountered (negativity check)
        arg = f_D(t, eps) - rho[i] ** 2 * phip_of(t) ** 2
        min_arg = min(min_arg, arg)
        k1 = rhs(t, rho[i])
        k2 = rhs(t + 0.5 * h, rho[i] + 0.5 * h * k1)
        k3 = rhs(t + 0.5 * h, rho[i] + 0.5 * h * k2)
        k4 = rhs(t + h, rho[i] + h * k3)
        rho[i + 1] = rho[i] + (h / 6.0) * (k1 + 2 * k2 + 2 * k3 + k4)
    rho_p = grad(rho)
    phi = phi_of(th)
    phip = phip_of(th)
    f = f_D(th, eps)
    return rho, rho_p, phi, phip, f, min_arg


def solve_Ha_Hb(eps, rho, rho_p, phi, phip, rho_dot, phi_dot, Ha0):
    """Solve the coupled (M)+(H) DAE for (Ha, Hb) by RK4 in theta.
    (M): Ha' + Hb' = -2 S_m + (b'/b)(Ha - Hb)  [= R1]
    d(H)/dth: (Ha+Hb) Ha' + Ha Hb' = S_H'/2           [= R2]
    with S_m = rho_dot rho' + rho^2 phi_dot phi',
    S_H = rho_Psi - K + DLap_A(b)/b  (a = 1).
    Determinant of the 2x2 system is -Hb; singular where Hb = 0.
    Initial data: Ha(0) = Ha0 (stated); Hb(0) from (H) at th = 0.
    Returns Ha, Hb, S_H, S_m, and diagnostics (min |Hb|, crossing flag)."""
    th = THETA
    b = b_prof(th, eps)
    bp = bp_prof(th, eps)
    b_over = bp / b
    K = K_prof(th)
    rho_Psi = (rho_dot ** 2 + rho ** 2 * phi_dot ** 2
               + rho_p ** 2 + rho ** 2 * phip ** 2 + V_of(rho))
    S_H = rho_Psi - K + Dlap_b(th, eps) / b
    S_m = rho_dot * rho_p + rho ** 2 * phi_dot * phip
    S_Hp = grad(S_H)

    def rhs(t, Ha, Hb):
        # interpolate the th-dependent coefficients at stage point t
        sm = np.interp(t, th, S_m)
        shp = np.interp(t, th, S_Hp)
        bov = np.interp(t, th, b_over)
        r1 = -2.0 * sm + bov * (Ha - Hb)
        r2 = 0.5 * shp
        det = -Hb
        # solve [[1,1],[Ha+Hb, Ha]] [Ha', Hb'] = [r1, r2]
        Hap = (r1 * Ha - r2) / det
        Hbp = (r2 - r1 * (Ha + Hb)) / det
        return Hap, Hbp

    Ha = np.empty_like(th)
    Hb = np.empty_like(th)
    Ha[0] = Ha0
    Hb[0] = (S_H[0] - Ha0 ** 2) / (2.0 * Ha0)
    min_abs_Hb = abs(Hb[0])
    stopped = False
    stop_theta = None
    stop_index = NGRID - 1
    # Stop CLEANLY when |Hb| falls below the threshold: the DAE coefficient
    # matrix (det = -Hb) is singular at Hb = 0, and a fixed-step integrator
    # blundering through the near-singular region produces garbage.
    # Crossing Hb = 0 requires S_H' = 2 Ha (-2 S_m + (b'/b) Ha) there
    # (from (M) + d(H)/dth at Hb = 0); generically that condition fails,
    # so the singular surface is a genuine obstruction for the trajectory.
    for i in range(NGRID - 1):
        t = th[i]
        h = DTH
        if abs(Hb[i]) < 1e-3 or not np.isfinite(Hb[i]):
            stopped = True
            stop_theta = t
            stop_index = i
            Ha[i + 1:] = np.nan
            Hb[i + 1:] = np.nan
            break
        k1a, k1b = rhs(t, Ha[i], Hb[i])
        k2a, k2b = rhs(t + 0.5 * h, Ha[i] + 0.5 * h * k1a, Hb[i] + 0.5 * h * k1b)
        k3a, k3b = rhs(t + 0.5 * h, Ha[i] + 0.5 * h * k2a, Hb[i] + 0.5 * h * k2b)
        k4a, k4b = rhs(t + h, Ha[i] + h * k3a, Hb[i] + h * k3b)
        Ha[i + 1] = Ha[i] + (h / 6.0) * (k1a + 2 * k2a + 2 * k3a + k4a)
        Hb[i + 1] = Hb[i] + (h / 6.0) * (k1b + 2 * k2b + 2 * k3b + k4b)
        min_abs_Hb = min(min_abs_Hb, abs(Hb[i + 1]))
        # Sign-change detector: Hb can cross zero BETWEEN grid points
        # without ever landing within the |Hb| < 1e-3 band at a grid point;
        # such a crossing is equally singular (det = -Hb vanishes there).
        if Hb[i] * Hb[i + 1] < 0.0:
            stopped = True
            stop_theta = th[i + 1]
            stop_index = i + 1
            Ha[i + 1:] = np.nan
            Hb[i + 1:] = np.nan
            break
    diag = {"min_abs_Hb": min_abs_Hb, "Hb_singular_stop": stopped,
            "stop_theta": stop_theta, "stop_index": stop_index,
            "Hb0": Hb[0], "S_H0": S_H[0]}
    return Ha, Hb, S_H, S_m, diag


def check_residuals(eps, th, rho, rho_p, phi, phip, rho_dot, phi_dot, Ha, Hb):
    """INDEPENDENT residual check: recompute (H), (M), (D) from the final
    stored profiles using fresh finite differences (not the construction's
    internal ODE relations). Returns max |residual| on the interior grid
    th in [0.02*pi, 0.98*pi] of the passed (possibly truncated) grid, and
    on the full passed grid. Scales are max-over-terms of each equation."""
    b = b_prof(th, eps)
    bp = bp_prof(th, eps)
    K = K_prof(th)
    rho_Psi = (rho_dot ** 2 + rho ** 2 * phi_dot ** 2
               + rho_p ** 2 + rho ** 2 * phip ** 2 + V_of(rho))
    S_H = rho_Psi - K + Dlap_b(th, eps) / b
    # (H): Ha^2 + 2 Ha Hb - S_H = 0
    R_H = Ha ** 2 + 2.0 * Ha * Hb - S_H
    # (M): Ha' + (bdot' - Ha b')/b + 2 S_m = 0, bdot = b Hb
    Hap = grad(Ha)
    bdot = b * Hb
    bdotp = grad(bdot)
    S_m = rho_dot * rho_p + rho ** 2 * phi_dot * phip
    term_M2 = (bdotp - Ha * bp) / b
    R_M = Hap + term_M2 + 2.0 * S_m
    # (D): -[b'' - (A'/A) b']/b - 2|Psi'|^2 = 0  (a = 1)
    term_D1 = -(bpp_prof(th, eps) - ApA_times_bp(th, eps)) / b
    term_D2 = 2.0 * (rho_p ** 2 + rho ** 2 * phip ** 2)
    R_D = term_D1 - term_D2
    n = len(th)
    sl = slice(int(0.02 * n), int(0.98 * n))
    return {
        "R_H_max_interior": float(np.max(np.abs(R_H[sl]))),
        "R_H_max_full": float(np.max(np.abs(R_H))),
        "R_M_max_interior": float(np.max(np.abs(R_M[sl]))),
        "R_M_max_full": float(np.max(np.abs(R_M))),
        "R_D_max_interior": float(np.max(np.abs(R_D[sl]))),
        "R_D_max_full": float(np.max(np.abs(R_D))),
        "R_H_scale": float(max(np.max(np.abs(Ha ** 2 + 2.0 * Ha * Hb)),
                               np.max(np.abs(S_H)), 1e-12)),
        "R_M_scale": float(max(np.max(np.abs(Hap)), np.max(np.abs(term_M2)),
                               np.max(np.abs(2.0 * S_m)), 1e-12)),
        "R_D_scale": float(max(np.max(np.abs(term_D1)),
                               np.max(np.abs(term_D2)), 1e-12)),
    }


def d_end(f):
    """Endpoint derivatives via 3-point one-sided differences (2nd order):
    f'(0) ~ (-3 f0 + 4 f1 - f2)/(2h), f'(pi) ~ (3 f[-1] - 4 f[-2] + f[-3])/(2h)."""
    d0 = (-3.0 * f[0] + 4.0 * f[1] - f[2]) / (2.0 * DTH)
    d1 = (3.0 * f[-1] - 4.0 * f[-2] + f[-3]) / (2.0 * DTH)
    return d0, d1


def check_regularity(eps, rho, rho_p, phi, phip, Ha, Hb):
    """Pole regularity: b', rho', phi', Ha', Hb' must vanish at th = 0, pi.
    Endpoint derivatives use 3-point one-sided differences of the stored
    profiles (2nd order); b' values are analytic."""
    rho_p0, rho_p1 = d_end(rho)
    phi_p0, phi_p1 = d_end(phi)
    Ha_p0, Ha_p1 = d_end(Ha)
    Hb_p0, Hb_p1 = d_end(Hb)
    return {
        "bp_at_0": float(bp_prof(0.0, eps)),
        "bp_at_pi": float(bp_prof(np.pi, eps)),
        "rho_p_at_0": float(rho_p0),
        "rho_p_at_pi": float(rho_p1),
        "phi_p_at_0": float(phi_p0),
        "phi_p_at_pi": float(phi_p1),
        "Ha_p_at_0": float(Ha_p0),
        "Ha_p_at_pi": float(Ha_p1),
        "Hb_p_at_0": float(Hb_p0),
        "Hb_p_at_pi": float(Hb_p1),
        "rho_at_0": float(rho[0]),
        "rho_at_pi": float(rho[-1]),
        "b_at_0": float(b_prof(0.0, eps)),
        "b_at_pi": float(b_prof(np.pi, eps)),
        "Ha_at_0": float(Ha[0]),
        "Ha_at_pi": float(Ha[-1]),
        "Hb_at_0": float(Hb[0]),
        "Hb_at_pi": float(Hb[-1]),
    }


def evolution_rates(eps, th, rho, rho_p, phi, phip, rho_dot, phi_dot, Ha, Hb):
    """Second time derivatives at t = 0 from the evolution equations
    (Z), (T1), (T2), KG (a = 1 at the instant). Shared by the propagation
    check and by the Taylor-step verification of that check."""
    b = b_prof(th, eps)
    bp = bp_prof(th, eps)
    bpp = bpp_prof(th, eps)
    K = K_prof(th)
    rho2 = rho ** 2
    mod_p2 = rho_p ** 2 + rho2 * phip ** 2          # |Psi'|^2
    mod_t2 = rho_dot ** 2 + rho2 * phi_dot ** 2     # |Psi_t|^2
    Lsc = mod_t2 - mod_p2 - V_of(rho)
    Hadot = -0.5 * (3.0 * Ha ** 2 + K + Lsc)                       # from (Z), a = 1
    ApA_bp = ApA_times_bp(th, eps)                                # (A'/A) b'
    Hbdot_T1 = -Hadot - Ha ** 2 - Hb ** 2 - Ha * Hb + ApA_bp / b - 2.0 * mod_p2 - Lsc
    Hbdot_T2 = -Hadot - Ha ** 2 - Hb ** 2 - Ha * Hb + bpp / b - Lsc
    rho_pp = grad(rho_p)
    phi_pp = grad(phip)
    ApA_rhop = ApA_times(rho_p, rho_pp[0], rho_pp[-1], th)
    ApA_phip = ApA_times(phip, phi_pp[0], phi_pp[-1], th)
    b_over = bp / b
    # (A'/A) rho' term enters via ApA_rhop; (b'/b) rho' likewise:
    rho_ddot = (-(2.0 * Ha + Hb) * rho_dot + rho * phi_dot ** 2
                + rho_pp - rho * phip ** 2 + ApA_rhop + b_over * rho_p
                - rho * (1.0 + 0.5 * rho2))
    phi_ddot = (-(2.0 * Ha + Hb) * phi_dot - 2.0 * rho_dot * phi_dot / rho
                + (2.0 * rho_p * phip + rho * phi_pp + ApA_phip + b_over * rho * phip) / rho)
    return {"Hadot": Hadot, "Hbdot_T1": Hbdot_T1, "Hbdot_T2": Hbdot_T2,
            "rho_ddot": rho_ddot, "phi_ddot": phi_ddot,
            "Lsc": Lsc, "mod_p2": mod_p2, "mod_t2": mod_t2}


def check_propagation(eps, th, rho, rho_p, phi, phip, rho_dot, phi_dot, Ha, Hb):
    """Constraint-propagation test WITHOUT evolution: evaluate the evolution
    equations (Z), (T1), (T2), KG at t = 0 to obtain Hadot, Hbdot, rho_ddot,
    phi_ddot, then differentiate each constraint residual (H), (M), (D)
    in time and check the rates vanish. Also cross-checks Hbdot from (T1)
    vs (T2) (they agree iff (D) holds). No time-stepping anywhere.
    Scales are max-over-terms of each rate expression."""
    rates = evolution_rates(eps, th, rho, rho_p, phi, phip, rho_dot, phi_dot,
                            Ha, Hb)
    Hadot = rates["Hadot"]
    Hbdot_T1 = rates["Hbdot_T1"]
    Hbdot_T2 = rates["Hbdot_T2"]
    rho_ddot = rates["rho_ddot"]
    phi_ddot = rates["phi_ddot"]
    b = b_prof(th, eps)
    bp = bp_prof(th, eps)
    bpp = bpp_prof(th, eps)
    K = K_prof(th)
    rho2 = rho ** 2
    mod_p2 = rho_p ** 2 + rho2 * phip ** 2          # |Psi'|^2
    mod_t2 = rho_dot ** 2 + rho2 * phi_dot ** 2     # |Psi_t|^2
    Lsc = mod_t2 - mod_p2 - V_of(rho)
    ApA_bp = ApA_times_bp(th, eps)                                # (A'/A) b'
    # --- d/dt of (H) ---
    rho_dot_p = grad(rho_dot)
    phi_dot_p = grad(phi_dot)
    dt_mod_t2 = 2.0 * (rho_dot * rho_ddot + rho2 * phi_dot * phi_ddot
                       + rho * rho_dot * phi_dot ** 2)
    dt_mod_p2 = 2.0 * (rho_p * rho_dot_p + rho * rho_dot * phip ** 2
                       + rho2 * phip * phi_dot_p)
    dt_rho_Psi = dt_mod_t2 + dt_mod_p2 - 2.0 * Ha * mod_p2 + dV_of(rho) * rho_dot
    bdot = b * Hb
    bdot_p = grad(bdot)
    bdot_pp = grad(bdot_p)
    Dlap_bdot = bdot_pp + ApA_times(bdot_p, bdot_pp[0], bdot_pp[-1], th)
    Dlap_b_prof = Dlap_b(th, eps)
    Ha_pp = grad(grad(Ha))
    Dlap_Ha = Ha_pp + ApA_times(grad(Ha), Ha_pp[0], Ha_pp[-1], th)
    dt_S_H = (dt_rho_Psi + Dlap_Ha + 2.0 * Ha * K
              + Dlap_bdot / b - Dlap_b_prof * (2.0 * Ha + Hb) / b)
    Cdot_H = 2.0 * Ha * Hadot + 2.0 * Hadot * Hb + 2.0 * Ha * Hbdot_T1 - dt_S_H
    # --- d/dt of (M) ---
    Hadot_p = grad(Hadot)
    bddot = bdot * Hb + b * Hbdot_T1
    bddot_p = grad(bddot)
    N_M = bdot_p - Ha * bp
    dt_N_M = bddot_p - Hadot * bp - Ha * bdot_p
    dt_S_m = (rho_ddot * rho_p + rho_dot * rho_dot_p
              + 2.0 * rho * rho_dot * phi_dot * phip
              + rho2 * phi_ddot * phip + rho2 * phi_dot * phi_dot_p)
    Cdot_M = Hadot_p + dt_N_M / b - N_M * Hb / b + 2.0 * dt_S_m
    # --- d/dt of (D) ---
    dt_f = dt_mod_p2  # d/dt |Psi'|^2
    term_D1 = -(bdot_pp - ApA_times(bdot_p, bdot_pp[0], bdot_pp[-1], th)) / b
    term_D2 = (bpp - ApA_bp) * Hb / b
    Cdot_D = term_D1 + term_D2 - 2.0 * dt_f
    n = len(th)
    sl = slice(int(0.02 * n), int(0.98 * n))
    term_H1 = 2.0 * Ha * Hadot
    term_H2 = 2.0 * Hadot * Hb
    term_H3 = 2.0 * Ha * Hbdot_T1
    term_M1 = Hadot_p
    term_M2 = dt_N_M / b - N_M * Hb / b
    return {
        "Hbdot_T1_minus_T2_max_interior": float(np.max(np.abs((Hbdot_T1 - Hbdot_T2)[sl]))),
        "Hbdot_T1_minus_T2_max_full": float(np.max(np.abs(Hbdot_T1 - Hbdot_T2))),
        "Cdot_H_max_interior": float(np.max(np.abs(Cdot_H[sl]))),
        "Cdot_H_max_full": float(np.max(np.abs(Cdot_H))),
        "Cdot_M_max_interior": float(np.max(np.abs(Cdot_M[sl]))),
        "Cdot_M_max_full": float(np.max(np.abs(Cdot_M))),
        "Cdot_D_max_interior": float(np.max(np.abs(Cdot_D[sl]))),
        "Cdot_D_max_full": float(np.max(np.abs(Cdot_D))),
        "Cdot_H_scale": float(max(np.max(np.abs(term_H1)), np.max(np.abs(term_H2)),
                                  np.max(np.abs(term_H3)), np.max(np.abs(dt_S_H)), 1e-12)),
        "Cdot_M_scale": float(max(np.max(np.abs(term_M1)), np.max(np.abs(term_M2)),
                                  np.max(np.abs(2.0 * dt_S_m)), 1e-12)),
        "Cdot_D_scale": float(max(np.max(np.abs(term_D1)), np.max(np.abs(term_D2)),
                                  np.max(np.abs(2.0 * dt_f)), 1e-12)),
        "Hadot_range": [float(np.min(Hadot)), float(np.max(Hadot))],
        "Hbdot_range": [float(np.min(Hbdot_T1)), float(np.max(Hbdot_T1))],
    }


def run_construction(name, eps, phi1, r1, w0, Ha0, rho0=1.0):
    """One full initial-data construction + checks. Returns a results dict."""
    rho, rho_p, phi, phip, f, min_arg = solve_rho(eps, phi1, rho0)
    rho_dot = r1 * SIN ** 2
    phi_dot = w0 * SIN ** 2
    res = {"name": name, "eps": eps, "phi1": phi1, "r1": r1, "w0": w0,
           "Ha0": Ha0, "rho0": rho0, "a": "a(th,0) = 1",
           "b_profile": "b = 1 + eps sin^2 th",
           "phi_profile": "phi = phi1 sin^2 th",
           "rho_dot_profile": "rho_dot = r1 sin^2 th",
           "phi_dot_profile": "phi_dot = w0 sin^2 th",
           "f_D_min": float(np.min(f)), "f_D_max": float(np.max(f)),
           "rho_min": float(np.min(rho)), "rho_max": float(np.max(rho)),
           "radicand_min_arg": float(min_arg)}
    if np.min(f) < -1e-12:
        res["status"] = "FAILED: (D) requires |Psi'|^2 < 0 somewhere (f_min < 0)"
        return res
    if min_arg < -1e-12:
        res["status"] = "FAILED: rho ODE radicand negative (phase too large for f)"
        return res
    Ha, Hb, S_H, S_m, diag = solve_Ha_Hb(eps, rho, rho_p, phi, phip,
                                         rho_dot, phi_dot, Ha0)
    def _clean(v):
        if isinstance(v, (int, float, np.floating)):
            f = float(v)
            return f if np.isfinite(f) else None
        return v
    res["dae_diag"] = {k: _clean(v) for k, v in diag.items()}
    stopped = bool(diag["Hb_singular_stop"])
    n_valid = int(diag["stop_index"]) + 1 if stopped else NGRID
    res["n_valid"] = n_valid
    res["completed_interval"] = bool(not stopped)
    # Truncate every profile to the valid prefix (stopping point excluded);
    # checks run only where the DAE solution exists.
    th_v = THETA[:n_valid]
    rho_v, rho_p_v = rho[:n_valid], rho_p[:n_valid]
    phi_v, phip_v = phi[:n_valid], phip[:n_valid]
    rho_dot_v, phi_dot_v = rho_dot[:n_valid], phi_dot[:n_valid]
    Ha_v, Hb_v = Ha[:n_valid], Hb[:n_valid]
    res["Ha_range"] = [float(np.min(Ha_v)), float(np.max(Ha_v))]
    res["Hb_range"] = [float(np.min(Hb_v)), float(np.max(Hb_v))]
    res["residuals"] = check_residuals(eps, th_v, rho_v, rho_p_v, phi_v, phip_v,
                                        rho_dot_v, phi_dot_v, Ha_v, Hb_v)
    res["regularity"] = check_regularity(eps, rho_v, rho_p_v, phi_v, phip_v,
                                         Ha_v, Hb_v)
    res["propagation"] = check_propagation(eps, th_v, rho_v, rho_p_v, phi_v,
                                           phip_v, rho_dot_v, phi_dot_v,
                                           Ha_v, Hb_v)
    # verdict for this run: residuals small relative to their scales,
    # regularity holds (at th = 0 always; at th = pi only if completed),
    # propagation rates small relative to their scales.
    r = res["residuals"]
    p = res["propagation"]
    g = res["regularity"]
    reg_keys_0 = ["bp_at_0", "rho_p_at_0", "phi_p_at_0", "Ha_p_at_0", "Hb_p_at_0"]
    reg_keys_pi = ["bp_at_pi", "rho_p_at_pi", "phi_p_at_pi", "Ha_p_at_pi",
                   "Hb_p_at_pi"]
    reg_ok = all(abs(g[k]) < 1e-5 for k in reg_keys_0)
    if not stopped:
        reg_ok = reg_ok and all(abs(g[k]) < 1e-5 for k in reg_keys_pi)
    res_ok = (r["R_H_max_interior"] / max(r["R_H_scale"], 1e-12) < 1e-5
              and r["R_M_max_interior"] / max(r["R_M_scale"], 1e-12) < 1e-5
              and r["R_D_max_interior"] / max(r["R_D_scale"], 1e-12) < 1e-5)
    prop_ok = (p["Cdot_H_max_interior"] / max(p["Cdot_H_scale"], 1e-12) < 1e-4
               and p["Cdot_M_max_interior"] / max(p["Cdot_M_scale"], 1e-12) < 1e-4
               and p["Cdot_D_max_interior"] / max(p["Cdot_D_scale"], 1e-12) < 1e-4)
    res["regularity_ok"] = bool(reg_ok)
    res["residuals_ok"] = bool(res_ok)
    # Propagation is reported SEPARATELY from the initial-data verdict:
    # (H) and (M) are the Bianchi-propagated constraints; (D) is the
    # difference of two evolution equations, and its preservation is a
    # separate question about the fixed-A ansatz (see note).
    prop_HM_ok = (p["Cdot_H_max_interior"] / max(p["Cdot_H_scale"], 1e-12) < 1e-4
                  and p["Cdot_M_max_interior"] / max(p["Cdot_M_scale"], 1e-12) < 1e-4)
    prop_D_ok = (p["Cdot_D_max_interior"] / max(p["Cdot_D_scale"], 1e-12) < 1e-4)
    res["propagation_ok"] = bool(prop_HM_ok and prop_D_ok)
    res["propagation_HM_ok"] = bool(prop_HM_ok)
    res["propagation_D_ok"] = bool(prop_D_ok)
    if stopped:
        res["status"] = ("DAE SINGULAR: trajectory stopped at th = %.4f "
                         "(|Hb| < 1e-3 or sign change; det = -Hb vanishes at "
                         "Hb = 0; crossing requires S_H' = 2 Ha (-2 S_m + "
                         "(b'/b) Ha) there). Prefix checks: regularity_ok=%s "
                         "residuals_ok=%s propagation_HM_ok=%s "
                         "propagation_D_ok=%s -- see numbers"
                         % (diag["stop_theta"], reg_ok, res_ok, prop_HM_ok,
                            prop_D_ok))
    elif reg_ok and res_ok:
        res["status"] = ("VALID INITIAL DATA: regular nonconstant-b solution of "
                         "(H)+(M)+(D) with small residuals -- NOT yet a "
                         "cosmological solution. Propagation reported "
                         "separately: (H),(M) propagate=%s, (D) propagates=%s"
                         % (prop_HM_ok, prop_D_ok))
    else:
        res["status"] = ("NOT VALIDATED: regularity_ok=%s residuals_ok=%s "
                         "propagation_HM_ok=%s propagation_D_ok=%s -- see numbers"
                         % (reg_ok, res_ok, prop_HM_ok, prop_D_ok))
    return res


def main():
    cases = [
        ("main_eps0.2_real_Ha0_1.0", 0.2, 0.0, 0.3, 0.0, 1.0),
        ("eps0.2_real_Ha0_0.5", 0.2, 0.0, 0.3, 0.0, 0.5),
        ("eps0.2_real_Ha0_2.0", 0.2, 0.0, 0.3, 0.0, 2.0),
        ("eps0.2_real_Ha0_3.0", 0.2, 0.0, 0.3, 0.0, 3.0),
        ("eps0.2_real_Ha0_4.0", 0.2, 0.0, 0.3, 0.0, 4.0),
        ("eps0.2_real_Ha0_5.0", 0.2, 0.0, 0.3, 0.0, 5.0),
        ("eps0.2_real_Ha0_6.0", 0.2, 0.0, 0.3, 0.0, 6.0),
        ("eps0.2_real_Ha0_8.0", 0.2, 0.0, 0.3, 0.0, 8.0),
        ("eps0.2_real_Ha0_10.0", 0.2, 0.0, 0.3, 0.0, 10.0),
        ("eps0.2_real_Ha0_-0.5", 0.2, 0.0, 0.3, 0.0, -0.5),
        ("eps0.2_real_Ha0_-1.0", 0.2, 0.0, 0.3, 0.0, -1.0),
        ("eps0.2_real_Ha0_-2.0", 0.2, 0.0, 0.3, 0.0, -2.0),
        ("eps0.2_real_Ha0_1.0_r1_0", 0.2, 0.0, 0.0, 0.0, 1.0),
        ("eps0.2_real_Ha0_1.0_r1_1.0", 0.2, 0.0, 1.0, 0.0, 1.0),
        ("eps0.1_real", 0.1, 0.0, 0.3, 0.0, 1.0),
        ("eps0.3_real", 0.3, 0.0, 0.3, 0.0, 1.0),
        ("eps0.5_real", 0.5, 0.0, 0.3, 0.0, 1.0),
        ("eps0.2_phase", 0.2, 0.1, 0.3, 0.5, 1.0),
        ("eps0.2_phase_Ha0_5.0", 0.2, 0.1, 0.3, 0.5, 5.0),
        ("eps0.2_phase_Ha0_6.0", 0.2, 0.1, 0.3, 0.5, 6.0),
        ("control_eps0_constant_b", 0.0, 0.0, 0.3, 0.0, 1.0),
        ("control_eps0_constant_b_Ha0_3.0", 0.0, 0.0, 0.3, 0.0, 3.0),
    ]
    out = {
        "program": "SFM-1B",
        "scope": ("constraint-compatibility audit only: full coupled initial-data "
                  "system (H)+(M)+(D); no evolution, no added interactions, "
                  "no action change, no matter-model change"),
        "action": "S = int d^4x sqrt(-g) [R/2 + L_Psi], minimal coupling, "
                  "(-,+,+,+), 8 pi G = 1, m = 1, lam = 0.5",
        "metric": ("ds^2 = -dt^2 + a^2 [A^2 dph^2 + dth^2] + b^2 dz^2, "
                   "A = sin th (1 - 0.2 sin^2 th), a(th,0) = 1"),
        "grid": "uniform th grid, N = %d, dth = %.3e" % (NGRID, DTH),
        "runs": {},
    }
    for case in cases:
        print("running", case[0], flush=True)
        out["runs"][case[0]] = run_construction(*case)
        print("  ->", out["runs"][case[0]]["status"], flush=True)
    n_valid = sum(1 for v in out["runs"].values()
                  if v["status"].startswith("VALID INITIAL DATA"))
    n_prop_HM = sum(1 for v in out["runs"].values()
                    if v.get("propagation_HM_ok"))
    n_prop_D = sum(1 for v in out["runs"].values()
                   if v.get("propagation_D_ok"))
    out["summary"] = {
        "n_runs": len(cases),
        "n_valid_initial_data": n_valid,
        "n_propagation_HM_ok": n_prop_HM,
        "n_propagation_D_ok": n_prop_D,
        "decision": ("VALID INITIAL-DATA CONSTRUCTION(S) FOUND"
                     if n_valid > 0 else
                     "NO VALID NONCONSTANT-b INITIAL DATA IN TESTED ANSATZ"),
        "propagation": ("(H),(M) propagate in %d/%d runs; (D) propagates in "
                        "%d/%d runs -- (D) non-propagation is a separate "
                        "finding about the fixed-A ansatz, not a failure of "
                        "the initial data" % (n_prop_HM, len(cases),
                                              n_prop_D, len(cases))),
        "expansion_from_rest": "KEPT SEPARATE -- not addressed by this audit",
    }
    with open("sfm1b_results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(out["summary"], indent=1))


if __name__ == "__main__":
    main()
