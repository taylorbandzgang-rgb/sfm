#!/usr/bin/env python3
"""SFM-1D -- Authorized Initial-Data Evolution Test.

Evolve EXACTLY the approved SFM-1B initial data: eps = 0.2, real scalar
field, H_a0 = 5.0. SFM-1C equations and matter model unchanged -- no new
matter terms, no altered initial conditions, no parameter tuning to rescue
an unsuccessful trajectory.

Action S = int d^4x sqrt(-g) [R/2 + L_Psi], minimal coupling, (-,+,+,+),
natural units, 8 pi G = 1, m = 1, lam = 0.5.
Metric ds^2 = -dt^2 + a(th,t)^2 [A(th,t)^2 dph^2 + dth^2] + b(th,t)^2 dz^2,
A dynamical, z open. A = sin th * F(th,t); F is the smooth even variable
stored on the grid (A itself is odd across the poles).

Evolution system from SFM-1C (closed forms, verified to ~1e-15 vs symbolic G):
  (Z)  G^z_z = -2u - v - Ha^2 - 3 Ha HA - K2 = Lsc
  (T1) G^th_th = -u - v - w - (Ha Hb + HA Hb + 2 HA Ha) + S1 = 2|Psi'|^2/a^2 + Lsc
  (T2) G^ph_ph = -u - w - Ha Hb - (a'/a)(b'/b)/a^2 + b''/(a^2 b) = Lsc
  with u = addot/a, v = Addot/A, w = bddot/b,
  S1 = [(a'/a) + (A'/A)] (b'/b)/a^2, K2 = [K - DLap_A(ln a)]/a^2,
  K = -A''/A, DLap_A(f) = f'' + (A'/A) f'.
  Evolution matrix (rows T1,T2,Z; cols u,v,w) has det = -2 (constant);
  its inverse is [[1/2,-1/2,-1/2],[-1,1,0],[-1/2,-1/2,1/2]] (verified
  numerically below against np.linalg.solve). (D) = (T1)-(T2) is the
  (ph-ph) evolution equation for A, not a constraint to propagate.
  KG: box Psi = -Psi_tt - (2 Ha + HA + Hb) Psi_t
        + (1/a^2)[Psi'' + ((A'/A) + (b'/b)) Psi'],
        box Psi - m^2 Psi - lam |Psi|^2 Psi = 0.
  Corrected stress-energy (SFM-1A correction to BTR-1):
  T_mn = d_m Psi* d_n Psi + d_n Psi* d_m Psi + g_mn L.
  rho_Psi = |Psi_t|^2 + |Psi'|^2/a^2 + V, Lsc = |Psi_t|^2 - |Psi'|^2/a^2 - V,
  V = m^2|Psi|^2 + (lam/2)|Psi|^4, Psi = rho exp(i phi).
Constraints monitored (SFM-1C Part C propagation, remainders exactly 0):
  C_H = G^t_t - T^t_t, C_M = G^t_th - T^t_th.
  G^t_t = -K2 + DLap_A(b)/(a^2 b) - (Ha^2 + Ha HA + 2 Ha Hb + HA Hb)
  G^t_th = d_th(Ha+Hb+HA) + (Hb-Ha)(b'/b) + HA (a'/a + A'/A)
  T^t_t = -rho_Psi, T^t_th = -2 (rhod rho' + rho^2 phid phi').

KG check is FINITE-DIFFERENCE evidence only (SFM-1C limitation: the
symbolic KG simplification timed out; not a completed symbolic
verification). The first G^z_z closed form in SFM-1C was wrong (omitted
dynamical-A terms -Addot/A - 3 Ha HA); the corrected form is used here.

SEPARATION: SFM is Scalar Field Matter on a Spherical Universe -- its
minimal scalar coupling is a distinct matter model from SR&CT's string
source; success here does NOT retroactively close the SR&CT
matter-sector problem.

Numerics: cell-centred uniform th grid (no grid point at a pole),
4th-order central differences with even-extension ghost cells (all stored
variables are smooth even functions of th), RK4 in time with CFL-limited
adaptive dt = 0.2 * h * min(a). Two resolutions (N = 200, 400) compared.
"""
import importlib.util
import json

import numpy as np
from scipy.interpolate import CubicSpline

MASS = 1.0
LAM = 0.5
EPS = 0.2
PHI1 = 0.0
R1 = 0.3
W0 = 0.0
HA0 = 5.0
RHO0 = 1.0
T_MAX = 1.0
DT_OUT = 0.01
CFL = 0.2
DT_CAP = 0.005

# ----------------------------------------------------------------------
# reconstruct the SFM-1B representative initial data on its fine grid
# ----------------------------------------------------------------------
_spec = importlib.util.spec_from_file_location(
    "sfm1b", "/home/hatch/workspace/sfm/sfm1b_constraint_compatibility.py")
sfm1b = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(sfm1b)

THF = sfm1b.THETA
SIN = np.sin(THF)


def V_of(rho):
    return MASS ** 2 * rho ** 2 + 0.5 * LAM * rho ** 4


def dV_of(rho):
    return 2.0 * MASS ** 2 * rho + 2.0 * LAM * rho ** 3


# ----------------------------------------------------------------------
# spatial derivatives on a cell-centred grid (even extension, 4th order)
# ----------------------------------------------------------------------
def _ext(f):
    return np.concatenate(([f[1], f[0]], f, [f[-1], f[-2]]))


def d1(f, h):
    fe = _ext(f)
    return (-fe[4:] + 8.0 * fe[3:-1] - 8.0 * fe[1:-3] + fe[0:-4]) / (12.0 * h)


def d2(f, h):
    fe = _ext(f)
    return (-fe[4:] + 16.0 * fe[3:-1] - 30.0 * fe[2:-2]
            + 16.0 * fe[1:-3] - fe[0:-4]) / (12.0 * h * h)


# state vector: (a, F, b, Ha, HA, Hb, rho, rhod, phi, phid), each (N,)
def unpack(Y):
    return Y[0], Y[1], Y[2], Y[3], Y[4], Y[5], Y[6], Y[7], Y[8], Y[9]


def pack(a, F, b, Ha, HA, Hb, rho, rhod, phi, phid):
    return np.array([a, F, b, Ha, HA, Hb, rho, rhod, phi, phid])


def geometry(Y, th, h):
    """Geometric quantities from the state. Returns a dict."""
    a, F, b, Ha, HA, Hb, rho, rhod, phi, phid = unpack(Y)
    s = np.sin(th)
    c = np.cos(th)
    ap, app = d1(a, h), d2(a, h)
    Fp, Fpp = d1(F, h), d2(F, h)
    bp, bpp = d1(b, h), d2(b, h)
    A = s * F
    ApA = c / s + Fp / F
    K = 1.0 - 2.0 * (c / s) * (Fp / F) - Fpp / F
    lna_p = ap / a
    lna_pp = app / a - (ap / a) ** 2
    Dlap_lna = lna_pp + ApA * lna_p
    Dlap_b = bpp + ApA * bp
    K2 = (K - Dlap_lna) / a ** 2
    return {"a": a, "F": F, "b": b, "Ha": Ha, "HA": HA, "Hb": Hb,
            "rho": rho, "rhod": rhod, "phi": phi, "phid": phid,
            "s": s, "c": c, "A": A, "ApA": ApA, "K": K, "K2": K2,
            "ap": ap, "app": app, "Fp": Fp, "Fpp": Fpp,
            "bp": bp, "bpp": bpp, "Dlap_lna": Dlap_lna, "Dlap_b": Dlap_b}


def matter(Y, th, h, g):
    """Stress-energy components from the state."""
    a, rho, rhod, phi, phid = g["a"], g["rho"], g["rhod"], g["phi"], g["phid"]
    rp, rpp = d1(rho, h), d2(rho, h)
    pp, ppp = d1(phi, h), d2(phi, h)
    V = V_of(rho)
    mod_p2 = rp ** 2 + rho ** 2 * pp ** 2
    mod_t2 = rhod ** 2 + rho ** 2 * phid ** 2
    rhoPsi = mod_t2 + mod_p2 / a ** 2 + V
    Lsc = mod_t2 - mod_p2 / a ** 2 - V
    return {"rp": rp, "rpp": rpp, "pp": pp, "ppp": ppp, "V": V,
            "mod_p2": mod_p2, "mod_t2": mod_t2, "rhoPsi": rhoPsi, "Lsc": Lsc}


def rhs(Y, th, h):
    """Time derivatives of the state from (Z),(T1),(T2),KG."""
    g = geometry(Y, th, h)
    m = matter(Y, th, h, g)
    a, F, b = g["a"], g["F"], g["b"]
    Ha, HA, Hb = g["Ha"], g["HA"], g["Hb"]
    rho, rhod, phi, phid = g["rho"], g["rhod"], g["phi"], g["phid"]
    ApA, K2 = g["ApA"], g["K2"]
    ap, bp, bpp = g["ap"], g["bp"], g["bpp"]
    rp, rpp, pp, ppp = m["rp"], m["rpp"], m["pp"], m["ppp"]
    mod_p2, Lsc = m["mod_p2"], m["Lsc"]
    # evolution-equation RHSs (rows T1, T2, Z; -u-v-w=R1, -u-w=R2, -2u-v=R3)
    S1 = ((ap / a) + ApA) * (bp / b) / a ** 2
    R1 = (2.0 * mod_p2 / a ** 2 + Lsc
          + (Ha * Hb + HA * Hb + 2.0 * HA * Ha) - S1)
    R2 = (Lsc + Ha * Hb + (ap / a) * (bp / b) / a ** 2
          - bpp / (a ** 2 * b))
    R3 = Lsc + Ha ** 2 + 3.0 * Ha * HA + K2
    # inverse of [[-1,-1,-1],[-1,0,-1],[-2,-1,0]] (det = -2)
    u = 0.5 * (R1 - R2 - R3)
    v = -R1 + R2
    w = 0.5 * (-R1 - R2 + R3)
    # Klein-Gordon (real + phase parts)
    rhodd = (-(2.0 * Ha + HA + Hb) * rhod + rho * phid ** 2
             + (rpp - rho * pp ** 2 + ApA * rp + (bp / b) * rp) / a ** 2
             - MASS ** 2 * rho - LAM * rho ** 3)
    phidd = (-(2.0 * Ha + HA + Hb) * phid - 2.0 * rhod * phid / rho
             + (2.0 * rp * pp + rho * ppp + ApA * rho * pp
                + (bp / b) * rho * pp) / (a ** 2 * rho))
    return pack(a * Ha, F * HA, b * Hb, u - Ha ** 2, v - HA ** 2,
                w - Hb ** 2, rhod, rhodd, phid, phidd)


def constraints(Y, th, h):
    """C_H, C_M, (D) residual and components at the current state."""
    g = geometry(Y, th, h)
    m = matter(Y, th, h, g)
    a, F, b = g["a"], g["F"], g["b"]
    Ha, HA, Hb = g["Ha"], g["HA"], g["Hb"]
    rho, rhod, phi, phid = g["rho"], g["rhod"], g["phi"], g["phid"]
    ApA, K2, Dlap_b = g["ApA"], g["K2"], g["Dlap_b"]
    ap, bp, bpp = g["ap"], g["bp"], g["bpp"]
    rp, pp = m["rp"], m["pp"]
    mod_p2, rhoPsi = m["mod_p2"], m["rhoPsi"]
    Gtt = (-K2 + Dlap_b / (a ** 2 * b)
           - (Ha ** 2 + Ha * HA + 2.0 * Ha * Hb + HA * Hb))
    C_H = Gtt + rhoPsi
    Hap, Hbp, HAp = d1(Ha, h), d1(Hb, h), d1(HA, h)
    Gtth = ((Hap + Hbp + HAp) + (Hb - Ha) * (bp / b)
            + HA * (ap / a + ApA))
    Ttth = -2.0 * (rhod * rp + rho ** 2 * phid * pp)
    C_M = Gtth - Ttth
    # (D) residual: -v - [b'' - (A'/A) b' - 2(a'/a) b']/(a^2 b)
    #               - HA (Hb + 2 Ha) - 2|Psi'|^2/a^2, with v from the solve
    S1 = ((ap / a) + ApA) * (bp / b) / a ** 2
    R1 = (2.0 * mod_p2 / a ** 2 + m["Lsc"]
          + (Ha * Hb + HA * Hb + 2.0 * HA * Ha) - S1)
    R2 = (m["Lsc"] + Ha * Hb + (ap / a) * (bp / b) / a ** 2
          - bpp / (a ** 2 * b))
    R3 = m["Lsc"] + Ha ** 2 + 3.0 * Ha * HA + K2
    v = -R1 + R2
    D_res = (-v - (bpp - ApA * bp - 2.0 * (ap / a) * bp) / (a ** 2 * b)
             - HA * (Hb + 2.0 * Ha) - 2.0 * mod_p2 / a ** 2)
    return {"C_H": C_H, "C_M": C_M, "D_res": D_res, "Gtt": Gtt,
            "Gtth": Gtth, "Ttth": Ttth, "rhoPsi": rhoPsi,
            "Tthth": 2.0 * mod_p2 / a ** 2 + m["Lsc"],
            "Tphph": m["Lsc"], "Tzz": m["Lsc"], "Lsc": m["Lsc"]}


def kg_spatial_check(Y, th, h):
    """Divergence-form vs closed-form spatial KG operator (FD evidence
    ONLY -- the symbolic KG check timed out in SFM-1C; this is not a
    symbolic verification). Compares
      (1/(a^2 s F b)) d_th(s F b rho')  vs  (1/a^2)[rho'' + ((A'/A)+(b'/b)) rho']
    and the same for the phase part. Interior only."""
    g = geometry(Y, th, h)
    m = matter(Y, th, h, g)
    a, F, b = g["a"], g["F"], g["b"]
    s, ApA = g["s"], g["ApA"]
    bp, rp, rpp, pp, ppp = g["bp"], m["rp"], m["rpp"], m["pp"], m["ppp"]
    rho = g["rho"]
    flux_r = s * F * b * rp
    flux_p = s * F * b * rho * pp
    dflux_r = d1(flux_r, h)
    dflux_p = d1(flux_p, h)
    div_r = dflux_r / (a ** 2 * s * F * b)
    div_p = dflux_p / (a ** 2 * s * F * b)
    cf_r = (rpp + (ApA + bp / b) * rp) / a ** 2
    cf_p = (2.0 * rp * pp + rho * ppp + (ApA + bp / b) * rho * pp) / (a ** 2 * rho)
    n = len(th)
    sl = slice(int(0.05 * n), int(0.95 * n))
    scale = max(np.max(np.abs(cf_r[sl])), np.max(np.abs(cf_p[sl])), 1e-12)
    return {"div_minus_cf_rho_max_interior": float(np.max(np.abs((div_r - cf_r)[sl]))),
            "div_minus_cf_phi_max_interior": float(np.max(np.abs((div_p - cf_p)[sl]))),
            "kg_spatial_scale": float(scale)}


def propagation_prediction(Y, th, h, con):
    """SFM-1C Part C: predicted Cdot_H, Cdot_M from the propagation system
    (evolution equations imposed, E_1 = E_2 = E_Z = 0)."""
    g = geometry(Y, th, h)
    a, b = g["a"], g["b"]
    Ha, HA, Hb = g["Ha"], g["HA"], g["Hb"]
    ApA, ap, bp = g["ApA"], g["ap"], g["bp"]
    C_H, C_M = con["C_H"], con["C_M"]
    dCM = d1(C_M, h)
    Cdot_H = (-(2.0 * Ha + HA + Hb) * C_H
              + (bp / (a ** 2 * b) + ApA / (a ** 2)) * C_M
              + (1.0 / a ** 2) * dCM)
    Cdot_M = -(2.0 * Ha + HA + Hb) * C_M
    return Cdot_H, Cdot_M


# ----------------------------------------------------------------------
# initial data: reconstruct the SFM-1B representative run, interpolate
# ----------------------------------------------------------------------
def reconstruct_fine():
    rho, rho_p, phi, phip, fD, min_arg = sfm1b.solve_rho(EPS, PHI1, RHO0)
    rho_dot = R1 * SIN ** 2
    phi_dot = W0 * SIN ** 2
    Ha, Hb, S_H, S_m, diag = sfm1b.solve_Ha_Hb(
        EPS, rho, rho_p, phi, phip, rho_dot, phi_dot, HA0)
    return {"rho": rho, "rho_p": rho_p, "phi": phi, "phip": phip,
            "rho_dot": rho_dot, "phi_dot": phi_dot,
            "Ha": Ha, "Hb": Hb, "diag": diag}


def make_initial_state(N):
    """Cell-centred grid, initial state interpolated from the fine
    SFM-1B construction. Returns (th, h, Y0)."""
    h = np.pi / N
    th = (np.arange(N) + 0.5) * h
    fine = reconstruct_fine()
    cs = lambda f: CubicSpline(THF, f, bc_type="natural")
    a0 = np.ones(N)
    F0 = 1.0 - 0.2 * np.sin(th) ** 2
    b0 = 1.0 + EPS * np.sin(th) ** 2
    Ha0a = cs(fine["Ha"])(th)
    Hb0a = cs(fine["Hb"])(th)
    rho0a = cs(fine["rho"])(th)
    rhod0a = cs(fine["rho_dot"])(th)
    phi0a = cs(fine["phi"])(th)
    phid0a = cs(fine["phi_dot"])(th)
    HA0a = np.zeros(N)
    Y0 = pack(a0, F0, b0, Ha0a, HA0a, Hb0a, rho0a, rhod0a, phi0a, phid0a)
    return th, h, Y0, fine


def interior(th):
    n = len(th)
    return slice(int(0.02 * n), int(0.98 * n))


def polar_mask(th):
    return (th < 0.1) | (th > np.pi - 0.1)


def diagnostics(Y, th, h):
    """One output-time diagnostic record."""
    g = geometry(Y, th, h)
    con = constraints(Y, th, h)
    kg = kg_spatial_check(Y, th, h)
    a, F, b = g["a"], g["F"], g["b"]
    Ha, HA, Hb = g["Ha"], g["HA"], g["Hb"]
    rho, rhoPsi = g["rho"], con["rhoPsi"]
    sl = interior(th)
    pm = polar_mask(th)
    Cdot_H, Cdot_M = propagation_prediction(Y, th, h, con)
    return {
        "a_min": float(np.min(a)), "a_max": float(np.max(a)),
        "a_mean": float(np.mean(a)),
        "F_min": float(np.min(F)), "F_max": float(np.max(F)),
        "b_min": float(np.min(b)), "b_max": float(np.max(b)),
        "b_mean": float(np.mean(b)),
        "Ha_min": float(np.min(Ha)), "Ha_max": float(np.max(Ha)),
        "Ha_mean": float(np.mean(Ha)),
        "HA_min": float(np.min(HA)), "HA_max": float(np.max(HA)),
        "Hb_min": float(np.min(Hb)), "Hb_max": float(np.max(Hb)),
        "Hb_mean": float(np.mean(Hb)),
        "rho_min": float(np.min(rho)), "rho_max": float(np.max(rho)),
        "rhoPsi_min": float(np.min(rhoPsi)), "rhoPsi_max": float(np.max(rhoPsi)),
        "Tthth_max": float(np.max(np.abs(con["Tthth"]))),
        "Tphph_max": float(np.max(np.abs(con["Tphph"]))),
        "Tzz_max": float(np.max(np.abs(con["Tzz"]))),
        "C_H_max": float(np.max(np.abs(con["C_H"]))),
        "C_H_max_interior": float(np.max(np.abs(con["C_H"][sl]))),
        "C_M_max": float(np.max(np.abs(con["C_M"]))),
        "C_M_max_interior": float(np.max(np.abs(con["C_M"][sl]))),
        "C_H_max_polar": float(np.max(np.abs(con["C_H"][pm]))),
        "C_M_max_polar": float(np.max(np.abs(con["C_M"][pm]))),
        "D_res_max": float(np.max(np.abs(con["D_res"]))),
        "D_res_max_interior": float(np.max(np.abs(con["D_res"][sl]))),
        "kg_div_cf_rho": kg["div_minus_cf_rho_max_interior"],
        "kg_div_cf_phi": kg["div_minus_cf_phi_max_interior"],
        "kg_spatial_scale": kg["kg_spatial_scale"],
        "Cdot_H_pred_max": float(np.max(np.abs(Cdot_H))),
        "Cdot_M_pred_max": float(np.max(np.abs(Cdot_M))),
        "K_min": float(np.min(g["K"])), "K_max": float(np.max(g["K"])),
        "K2_min": float(np.min(g["K2"])), "K2_max": float(np.max(g["K2"])),
    }


def rk4_step(Y, th, h, dt):
    k1 = rhs(Y, th, h)
    k2 = rhs(Y + 0.5 * dt * k1, th, h)
    k3 = rhs(Y + 0.5 * dt * k2, th, h)
    k4 = rhs(Y + dt * k3, th, h)
    return Y + (dt / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)


def run_evolution(N, t_max=T_MAX):
    """Evolve one resolution. Returns (th, h, history, stop)."""
    th, h, Y, fine = make_initial_state(N)
    t = 0.0
    hist = [{"t": 0.0, **diagnostics(Y, th, h)}]
    n_steps = 0
    stop = {"reason": "completed interval", "t": t_max}
    t_next_out = DT_OUT
    while t < t_max - 1e-12:
        dt_cfl = CFL * h * float(np.min(Y[0]))
        dt = min(dt_cfl, DT_CAP, t_next_out - t, t_max - t)
        if dt <= 0.0:
            dt = min(dt_cfl, DT_CAP, t_max - t)
        Y = rk4_step(Y, th, h, dt)
        t += dt
        n_steps += 1
        if not np.all(np.isfinite(Y)):
            stop = {"reason": "numerical breakdown: non-finite state",
                    "t": float(t)}
            break
        a, F, b = Y[0], Y[1], Y[2]
        if float(np.min(a)) < 0.05:
            stop = {"reason": "approaching singular: min(a) < 0.05",
                    "t": float(t), "min_a": float(np.min(a))}
            break
        if float(np.min(b)) < 0.05:
            stop = {"reason": "approaching singular: min(b) < 0.05",
                    "t": float(t), "min_b": float(np.min(b))}
            break
        if float(np.min(F)) < 0.02:
            stop = {"reason": "approaching singular: min(F) < 0.02",
                    "t": float(t), "min_F": float(np.min(F))}
            break
        if float(np.max(np.abs(Y[3:6]))) > 1e5:
            stop = {"reason": "breakdown: |H| > 1e5",
                    "t": float(t)}
            break
        if t >= t_next_out - 1e-9:
            hist.append({"t": float(t), **diagnostics(Y, th, h)})
            t_next_out += DT_OUT
    if stop["reason"] == "completed interval":
        stop["t"] = float(t)
    return th, h, Y, hist, stop, n_steps


def profiles_snapshot(Y, th, h, n_out=101):
    """Downsampled profiles for the record."""
    idx = np.linspace(0, len(th) - 1, n_out).astype(int)
    a, F, b, Ha, HA, Hb, rho, rhod, phi, phid = unpack(Y)
    return {"theta": [float(x) for x in th[idx]],
            "a": [float(x) for x in a[idx]],
            "F": [float(x) for x in F[idx]],
            "b": [float(x) for x in b[idx]],
            "Ha": [float(x) for x in Ha[idx]],
            "HA": [float(x) for x in HA[idx]],
            "Hb": [float(x) for x in Hb[idx]],
            "rho": [float(x) for x in rho[idx]],
            "rho_dot": [float(x) for x in rhod[idx]]}


def main():
    out = {
        "program": "SFM-1D",
        "scope": ("Authorized Initial-Data Evolution Test: evolve exactly the "
                  "approved SFM-1B initial data (eps=0.2, real scalar, "
                  "H_a0=5.0) with the SFM-1C closed evolution system; no new "
                  "matter terms, no altered initial conditions, no parameter "
                  "tuning to rescue an unsuccessful trajectory."),
        "action": "S = int d^4x sqrt(-g) [R/2 + L_Psi], minimal coupling, "
                  "(-,+,+,+), natural units, 8 pi G = 1, m = 1, lam = 0.5",
        "metric": ("ds^2 = -dt^2 + a(th,t)^2 [A(th,t)^2 dph^2 + dth^2] "
                   "+ b(th,t)^2 dz^2, A = sin th * F(th,t), z open"),
        "initial_data": {
            "source": "SFM-1B representative run eps0.2_real_Ha0_5.0",
            "eps": EPS, "phi1": PHI1, "r1": R1, "w0": W0, "Ha0": HA0,
            "rho0": RHO0,
            "a(th,0)": "1 identically", "A(th,0)": "sin th (1 - 0.2 sin^2 th)",
            "b(th,0)": "1 + 0.2 sin^2 th",
            "rho_dot(th,0)": "0.3 sin^2 th", "phi(th,0)": "0",
            "H_A(th,0)": "0",
            "sfm1b_residuals": "R_H 6.4e-07, R_M 9.1e-07, R_D 9.1e-08",
        },
        "corrections_preserved": [
            "First G^z_z closed form in SFM-1C was wrong (omitted dynamical-A "
            "terms -Addot/A - 3 Ha HA); the corrected form is used here.",
            "KG check is FINITE-DIFFERENCE evidence only -- the symbolic KG "
            "simplification timed out in SFM-1C; not a completed symbolic "
            "verification.",
        ],
        "separation": ("SFM is Scalar Field Matter on a Spherical Universe -- "
                       "its minimal scalar coupling is a distinct matter model "
                       "from SR&CT's string source; success here does NOT "
                       "retroactively close the SR&CT matter-sector problem."),
    }
    with open("sfm1d_results.json", "w") as fh:
        json.dump(out, fh, indent=1)

    # ---- verification 1: evolution-matrix inverse vs np.linalg.solve ----
    rng = np.random.default_rng(0)
    Minv = np.array([[0.5, -0.5, -0.5], [-1.0, 1.0, 0.0],
                     [-0.5, -0.5, 0.5]])
    M = np.array([[-1.0, -1.0, -1.0], [-1.0, 0.0, -1.0],
                  [-2.0, -1.0, 0.0]])
    ver = {}
    err_inv = 0.0
    for _ in range(200):
        r = rng.normal(size=3)
        err_inv = max(err_inv, float(np.max(np.abs(Minv @ r - np.linalg.solve(M, r)))))
    ver["evolution_matrix_inverse_max_err_200_random"] = err_inv
    ver["det_M"] = float(np.linalg.det(M))
    # det in (addot, Addot, bddot) variables = -2/(a A b): check numerically
    for (av, Av, bv) in [(1.0, 0.5, 1.2), (2.0, 1.0, 0.7), (0.4, 2.0, 3.0)]:
        Mm = M @ np.diag([1.0 / av, 1.0 / Av, 1.0 / bv])
        ver["det_check_a%.1f_A%.1f_b%.1f" % (av, Av, bv)] = {
            "numeric": float(np.linalg.det(Mm)),
            "formula_-2_over_aAb": -2.0 / (av * Av * bv)}
    out["verification_matrix"] = ver
    print("matrix verification:", json.dumps(ver, indent=1), flush=True)

    # ---- verification 2: t=0 RHS vs SFM-1B evolution_rates ----
    th200, h200, Y200, fine = make_initial_state(200)
    rates = rhs(Y200, th200, h200)
    a, F, b, Ha, HA, Hb, rho, rhod, phi, phid = unpack(Y200)
    # SFM-1B evolution_rates on the fine grid, interpolated to th200
    rates1b = sfm1b.evolution_rates(
        EPS, THF, fine["rho"], fine["rho_p"], fine["phi"], fine["phip"],
        fine["rho_dot"], fine["phi_dot"], fine["Ha"], fine["Hb"])
    cs = lambda f: CubicSpline(THF, f, bc_type="natural")
    ver2 = {
        "Hadot_max_diff_vs_sfm1b": float(np.max(np.abs(
            rates[3] - cs(rates1b["Hadot"])(th200)))),
        "Hbdot_T1_max_diff_vs_sfm1b": float(np.max(np.abs(
            rates[5] - cs(rates1b["Hbdot_T1"])(th200)))),
        "Hbdot_T2_max_diff_vs_sfm1b": float(np.max(np.abs(
            rates[5] - cs(rates1b["Hbdot_T2"])(th200)))),
        "rhodd_max_diff_vs_sfm1b": float(np.max(np.abs(
            rates[7] - cs(rates1b["rho_ddot"])(th200)))),
        "v_Addot_over_A_max_abs_at_t0": float(np.max(np.abs(rates[4] + HA ** 2))),
    }
    out["verification_t0_rhs"] = ver2
    print("t=0 RHS verification:", json.dumps(ver2, indent=1), flush=True)

    # ---- verification 3: t=0 constraints on each evolution grid ----
    out["verification_t0_constraints"] = {}
    for N in (200, 400):
        thN, hN, YN, _ = make_initial_state(N)
        con = constraints(YN, thN, hN)
        sl = interior(thN)
        out["verification_t0_constraints"]["N%d" % N] = {
            "C_H_max_interior": float(np.max(np.abs(con["C_H"][sl]))),
            "C_M_max_interior": float(np.max(np.abs(con["C_M"][sl]))),
            "D_res_max_interior": float(np.max(np.abs(con["D_res"][sl]))),
        }
    print("t=0 constraints:", json.dumps(out["verification_t0_constraints"], indent=1), flush=True)
    with open("sfm1d_results.json", "w") as fh:
        json.dump(out, fh, indent=1)

    # ---- evolution runs: two resolutions ----
    out["resolutions"] = []
    runs = {}
    for N in (200, 400):
        print("running evolution N=%d" % N, flush=True)
        th, h, Yf, hist, stop, n_steps = run_evolution(N)
        runs[N] = {"th": th, "h": h, "Y": Yf, "hist": hist,
                   "stop": stop, "n_steps": n_steps}
        out["resolutions"].append({
            "N": N, "dth": float(h),
            "dt_rule": "adaptive CFL: dt = min(0.2*h*min(a), 0.005), "
                       "landed on output times",
            "t_end": stop["t"], "stop_reason": stop["reason"],
            "n_steps": n_steps, "n_outputs": len(hist)})
        print("  N=%d stopped: %s at t=%.4f, steps=%d" % (N, stop["reason"], stop["t"], n_steps), flush=True)
        with open("sfm1d_results.json", "w") as fh:
            json.dump(out, fh, indent=1)
    out["history"] = {str(N): runs[N]["hist"] for N in (200, 400)}
    out["final_profiles"] = {str(N): profiles_snapshot(runs[N]["Y"], runs[N]["th"], runs[N]["h"])
                             for N in (200, 400)}
    with open("sfm1d_results.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print("evolution runs done", flush=True)


if __name__ == "__main__":
    main()
