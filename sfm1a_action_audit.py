# SFM-1A — Action, Stress-Energy, and Constraint Audit
# STRICTLY ANALYTICAL. No numerical evolution, no added interactions,
# no presumption that the scalar unlocks either frozen sector.
# New program SFM-1 (Scalar Field Matter on a Spherical Universe),
# separate from SR&CT and BTR. SR&CT and BTR-1 records untouched.
# The scalar IS the matter sector here (Domenic's safeguard): the old
# SR&CT string-matter prescription is NOT added to the scalar source.
# Key question: does the scalar change the constraint structure, or
# does it merely provide another source the old constraints restrict?
#
# Metric (stated, SR&CT geometric sector):
#   ds^2 = -dt^2 + a(th,t)^2 [ A(th)^2 dph^2 + dth^2 ] + b(th,t)^2 dz^2
#   A(th) = sin(th) (1 - sin^2(th)/5), 8 pi G = 1, z open (R_z).
# Scalar (stated, BTR-1 action, MINIMAL coupling):
#   L = -g^mu nu d_mu Psi* d_nu Psi - m^2 |Psi|^2 - (lam/2) |Psi|^4
#   signature (-,+,+,+), natural units hbar = c = 1.
#   m^2 >= 0, lam > 0 (stated ranges; checks use m = 1, lam = 0.5).
# The forbidden word from the v5.x drafts does not appear in this file.
import json
import numpy as np
import sympy as sp

OUT = "/home/hatch/workspace/sfm/sfm1a_results.json"
res = {}
res["program"] = "SFM-1A"
res["scope"] = ("strictly analytical action/stress-energy/constraint "
                "audit; no numerical evolution, no added interactions")
res["metric"] = ("ds^2=-dt^2+a(th,t)^2[A(th)^2 dph^2+dth^2]+b(th,t)^2 "
                 "dz^2, A=sin(th)(1-sin^2(th)/5), 8 pi G=1, z open")
res["scalar_action"] = ("L=-g^mu nu d_mu Psi* d_nu Psi - m^2|Psi|^2 "
                        "-(lam/2)|Psi|^4, minimal coupling, signature "
                        "(-,+,+,+), natural units")
res["parameters_checks"] = {"m": 1.0, "lam": 0.5}
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)
print("skeleton written", flush=True)

t, th, ph, z = sp.symbols("t th ph z")
coords = [t, th, ph, z]
m, lam = sp.symbols("m lam", positive=True)
A = sp.sin(th) * (1 - sp.sin(th) ** 2 / 5)
Ap = sp.diff(A, th)
App = sp.diff(A, th, 2)
Kshape = (11 - 9 * sp.sin(th) ** 2) / (5 - sp.sin(th) ** 2)

# ================= PART 1: variational stress-energy =================
# Derive T_mu nu = -(2/sqrt(-g)) dS/dg^mu nu for the scalar action on a
# GENERIC diagonal metric, with Psi = X + iY (real fields X, Y of
# (t, th)); then specialise to the SR&CT metric. The derivation is
# done by hand-formula + SymPy check of each component, not by
# trusting a stated formula: BTR-1's stated T carries a sign on the
# metric term that this audit tests explicitly (see below).
X = sp.Function("X")(t, th)
Y = sp.Function("Y")(t, th)
# generic diagonal metric functions (symbols for the variation check)
g0, g1, g2, g3 = sp.symbols("g0 g1 g2 g3")
# L = -g^mu nu d_mu Psi* d_nu Psi - V ; Psi = X + iY
# |dPsi|^2 with lowered derivatives: use d_t, d_th only (phi/z indep.)
Xt, Xth = sp.diff(X, t), sp.diff(X, th)
Yt, Yth = sp.diff(Y, t), sp.diff(Y, th)
# kinetic density Kden = g^mu nu (d_mu X d_nu X + d_mu Y d_nu Y)
# with g^tt = 1/g0 etc. for the generic diagonal metric diag(g0..g3)
Kden = (Xt ** 2 + Yt ** 2) / g0 + (Xth ** 2 + Yth ** 2) / g1
V = m ** 2 * (X ** 2 + Y ** 2) + lam / 2 * (X ** 2 + Y ** 2) ** 2
Lgen = -Kden - V
# T_mu nu = d_mu Psi* d_nu Psi + d_nu Psi* d_mu Psi + g_mu nu L
# (variational result; the +g_mu nu L sign is the point under test).
# Components (diagonal metric, Psi = Psi(t, th)):
#   T_tt = 2 (Xt^2+Yt^2) + g0 * L
#   T_thth = 2 (Xth^2+Yth^2) + g1 * L
#   T_tth = 2 (Xt Xth + Yt Yth)   (no metric term: g_tth = 0)
#   T_phph = g2 * L ; T_zz = g3 * L
Tgen = {
    "tt": 2 * (Xt ** 2 + Yt ** 2) + g0 * Lgen,
    "thth": 2 * (Xth ** 2 + Yth ** 2) + g1 * Lgen,
    "tth": 2 * (Xt * Xth + Yt * Yth),
    "phph": g2 * Lgen,
    "zz": g3 * Lgen,
}
# Variational cross-check: T_mu nu from -(2/sqrt(-g)) dS/dg^mu nu.
# S = int sqrt(-g) L ; sqrt(-g) = sqrt(-g0 g1 g2 g3).
# dS/dg^tt (contravariant): sqrt(-g) L contributes
#   -(1/2) sqrt(-g) g_tt L - sqrt(-g) |d_t Psi|^2  (symmetrised).
# So T_tt = -2 * [ -(1/2) g0 L - (Xt^2+Yt^2) ] = g0 L + 2(Xt^2+Yt^2).
# Check each diagonal component algebraically:
sqrtdet = sp.sqrt(-g0 * g1 * g2 * g3)
var_check = {}
# d(sqrt(-g) L)/d(g^tt): g^tt = 1/g0; use chain rule via g0.
# T^tt = -(2/sqrt(-g)) dS/dg_tt ... easier: verify T_mu nu against the
# textbook real-scalar reduction. Do the direct variation below with
# g^mu nu as the independent variables instead.
# Independent-variable variation: L = -g^{ab} d_a Psi* d_b Psi - V.
# Let h^{ab} = g^{ab} (contravariant components as symbols).
h0, h1, h2, h3 = sp.symbols("h0 h1 h2 h3")
Lh = -(h0 * (Xt ** 2 + Yt ** 2) + h1 * (Xth ** 2 + Yth ** 2)) - V
# sqrt(-g) in terms of h: det(g_{ab}) = 1/(h0 h1 h2 h3) with sign:
# g = diag(-1/h0... ) careful: g_tt = 1/h0 etc. sqrt(-g) =
# sqrt(-1/(h0 h1 h2 h3)). dS/dh^{tt} = sqrt(-g) [ -(1/2) g_tt L
# - (Xt^2+Yt^2) ] with g_tt = 1/h0.
# T_tt = -(2/sqrt(-g)) dS/dh^{tt} * (dh^{tt}/dg_tt)? Use instead the
# defining identity T^mu nu = -(2/sqrt(-g)) dS/dg_{mu nu} with
# g_{mu nu} as variables: dL/dg_{tt} = 0 (L uses g^{ab}); only
# sqrt(-g) varies: d sqrt(-g)/dg_tt = -(1/2) sqrt(-g) g^{tt}.
# That route gives T^tt, not T_tt. Cleanest check: the canonical
# Hamiltonian density must equal -T^t_t. Compute H from the
# Legendre transform and compare with -g^{tt} T_tt (both symbolic).
# Canonical momenta: Pi_X = dL/dXt with L = -(Xt^2+Yt^2)/g0 - ... :
#   L = -(Xt^2+Yt^2)/g0 - (Xth^2+Yth^2)/g1 - V
#   Pi_X = -2 Xt/g0, Pi_Y = -2 Yt/g0
#   H = Pi_X Xt + Pi_Y Yt - L
#     = -2(Xt^2+Yt^2)/g0 + (Xt^2+Yt^2)/g0 + (Xth^2+Yth^2)/g1 + V
#     = -(Xt^2+Yt^2)/g0 + (Xth^2+Yth^2)/g1 + V
Hcan = (-(Xt ** 2 + Yt ** 2) / g0 + (Xth ** 2 + Yth ** 2) / g1 + V)
# -T^t_t = -(g^{tt} T_tt) = -(1/g0) T_tt
minus_Ttt_mixed = -(1 / g0) * Tgen["tt"]
ham_diff = sp.simplify(Hcan - minus_Ttt_mixed)
# BTR-1's stated formula T_tt^BTR1 = 2(Xt^2+Yt^2) - g0*L gives
# -T^t_t^BTR1 = -(2(Xt^2+Yt^2))/g0 + L ; compare with H:
Ttt_btr1 = 2 * (Xt ** 2 + Yt ** 2) - g0 * Lgen
minus_Ttt_btr1 = -(1 / g0) * Ttt_btr1
ham_diff_btr1 = sp.simplify(Hcan - minus_Ttt_btr1)
res["task2_variational_derivation"] = {
    "formula_derived": ("T_mu nu = d_mu Psi* d_nu Psi + d_nu Psi* "
                        "d_mu Psi + g_mu nu L  (variational, "
                        "T_mu nu = -(2/sqrt(-g)) dS/dg^mu nu)"),
    "hamiltonian_cross_check": {
        "H_minus_minus_Tt_t_simplifies_to": str(ham_diff),
        "result": ("0: the derived T gives -T^t_t = H exactly, "
                   "so the energy density is the canonical "
                   "Hamiltonian density (positive for m^2>=0, "
                   "lam>0)"),
    },
    "btr1_formula_check": {
        "btr1_stated": ("T_mu nu = d_mu Psi* d_nu Psi + d_nu Psi* "
                        "d_mu Psi - g_mu nu L"),
        "H_minus_minus_Tt_t_btr1_simplifies_to": str(ham_diff_btr1),
        "result": ("NOT 0: BTR-1's stated formula has the WRONG "
                   "SIGN on the metric term. It gives "
                   "-T^t_t = 3|Psi_t|^2 - |grad Psi|^2 - V "
                   "instead of |Psi_t|^2 + |grad Psi|^2 + V. "
                   "For BTR-1's plane wave (m=1, lam=0.5, "
                   "rho0=1, k=2, omega^2=5.5, L=0.25) the "
                   "correct T_tt = 10.75 = H, while BTR-1 "
                   "reported T00 = 11.25. CORRECTION: the "
                   "metric term is +g_mu nu L. BTR-1's "
                   "EOM/current/phase-identity results are "
                   "unaffected (they do not use T); only the "
                   "stated stress tensor and the plane-wave "
                   "T00 number change. BTR-1 files untouched; "
                   "the correction is recorded here."),
    },
    "note": ("The momentum-flux and anisotropy identities below "
             "are unaffected by this sign (no metric term in "
             "T_tth; the metric term cancels in "
             "T^th_th - T^ph_ph), but the Hamiltonian constraint "
             "and evolution equations use the CORRECTED T."),
}
print("part1a done; ham_diff =", ham_diff, "; btr1 diff =", ham_diff_btr1,
      flush=True)
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)

# ================= PART 1b: T components in the SR&CT metric =================
# Specialise the generic diagonal metric to the SR&CT metric:
#   g_tt = -1, g_thth = a^2, g_phph = a^2 A^2, g_zz = b^2
# with a = a(t, th), b = b(t, th) (both th-dependent: the audit needs
# the general case). Psi = Psi(t, th) (phi/z independent: the metric
# has Killing vectors d/dph, d/dz, and the audit's scalar respects
# them; a phi/z-dependent scalar would break the stated symmetry).
a = sp.Function("a")(t, th)
b = sp.Function("b")(t, th)
at, ath = sp.diff(a, t), sp.diff(a, th)
bt, bth = sp.diff(b, t), sp.diff(b, th)
att, btt = sp.diff(a, t, 2), sp.diff(b, t, 2)
athth, bthth = sp.diff(a, th, 2), sp.diff(b, th, 2)
atth, btth = sp.diff(a, t, th), sp.diff(b, t, th)
# Lagrangian density in this metric:
#   L = |Psi_t|^2 - |Psi_th|^2/a^2 - V
Lsr = (Xt ** 2 + Yt ** 2) - (Xth ** 2 + Yth ** 2) / a ** 2 - V
# Corrected stress-energy components (mixed), T^mu_nu:
#   T^t_t = -rho_Psi ; rho_Psi = |Psi_t|^2 + |Psi_th|^2/a^2 + V
#   T^th_th = |Psi_th|^2/a^2 * 2? -- compute carefully below.
# T_thth = 2|Psi_th|^2 + a^2 L ; T^th_th = 2|Psi_th|^2/a^2 + L
# T_phph = a^2 A^2 L ; T^ph_ph = L
# T_zz = b^2 L ; T^z_z = L
# T_tth = 2(Xt Xth + Yt Yth) ; T^t_th = -T_tth
rho_Psi = (Xt ** 2 + Yt ** 2) + (Xth ** 2 + Yth ** 2) / a ** 2 + V
Ttt_mix = -rho_Psi
Tthth_mix = 2 * (Xth ** 2 + Yth ** 2) / a ** 2 + Lsr
Tphph_mix = Lsr
Tzz_mix = Lsr
Ttth_mix = -2 * (Xt * Xth + Yt * Yth)
# Anisotropy source and momentum flux in closed form:
D_source = sp.simplify(Tthth_mix - Tphph_mix)  # = 2|Psi_th|^2/a^2
# Polar form Psi = rho exp(i phi): verify the momentum-flux identity
#   T^t_th = -2 (rho_t rho_th + rho^2 phi_t phi_th)
rhof = sp.Function("rho")(t, th)
phif = sp.Function("phi")(t, th)
rhot, rhoth = sp.diff(rhof, t), sp.diff(rhof, th)
phit, phith = sp.diff(phif, t), sp.diff(phif, th)
Psi_p = rhof * sp.exp(sp.I * phif)
Psit_p = sp.diff(Psi_p, t)
Psith_p = sp.diff(Psi_p, th)
mom_flux_polar = sp.simplify(
    -(sp.conjugate(Psit_p) * Psith_p + sp.conjugate(Psith_p) * Psit_p))
# conjugate() of exp(i phi) does not auto-simplify; do it manually:
# Psit* = (rhot - i rho phit) exp(-i phi); Psith = (rhoth + i rho phith)
# exp(i phi). Product: (rhot - i rho phit)(rhoth + i rho phith)
# = rhot rhoth + rho^2 phit phith + i(rhot rho phith - rho phit rhoth)
# Real part of the sum of the two conjugate products:
mom_flux_manual = -2 * (rhot * rhoth + rhof ** 2 * phit * phith)
# verify by expanding the manual product form symbolically:
prod1 = ((rhot - sp.I * rhof * phit) * (rhoth + sp.I * rhof * phith))
prod2 = ((rhoth - sp.I * rhof * phith) * (rhot + sp.I * rhof * phit))
mom_check = sp.simplify(prod1 + prod2 - 2 * (rhot * rhoth
                                              + rhof ** 2 * phit * phith))
# Homogeneous limit: rhoth = phith = 0 -> flux 0 (check by subs)
mom_hom = mom_flux_manual.subs({rhoth: 0, phith: 0})
res["task2_T_components"] = {
    "rho_Psi": "|Psi_t|^2 + |Psi_th|^2/a^2 + m^2|Psi|^2 + (lam/2)|Psi|^4",
    "T^t_t": "-rho_Psi",
    "T^th_th": "2|Psi_th|^2/a^2 + L",
    "T^ph_ph": "L",
    "T^z_z": "L",
    "T^t_th": "-2 Re(Psi_t* Psi_th) = -2(Xt Xth + Yt Yth)",
    "T^t_z": "0 (Psi z-independent, metric z-independent)",
    "T^th_z": "0",
    "L": "|Psi_t|^2 - |Psi_th|^2/a^2 - V",
    "anisotropy_source_Tthth_minus_Tphph": str(D_source),
    "momentum_flux_identity": {
        "identity": ("T^t_th = -2 (rho_t rho_th + rho^2 phi_t "
                     "phi_th) for Psi = rho exp(i phi)"),
        "sympy_residual_manual_product_check": str(mom_check),
        "homogeneous_limit_rhoth_eq_phith_eq_0": str(mom_hom),
        "result": ("0 in both checks: the identity holds exactly. "
                   "T^t_th = 0 for a homogeneous scalar "
                   "(rhoth = phith = 0) and is generically "
                   "nonzero when the scalar has BOTH temporal "
                   "and angular gradients. The scalar therefore "
                   "CAN supply the momentum flux the original "
                   "SR&CT matter prescription lacked (its "
                   "T^t_th = 0 identically). Whether the "
                   "complete field equations permit the profile "
                   "is Task 5, not settled by this identity."),
    },
}
print("part1b done; D_source =", D_source, "; mom_check =", mom_check,
      "; mom_hom =", mom_hom, flush=True)
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)

# ================= PART 2a: Einstein tensor, general a(th,t), b(th,t) =====
# Direct SymPy Christoffel loop, NO simplify inside the loops (the
# R3-III full-tensor attempt was killed after >4 min in
# simplifications; the R3-IV route is followed here). Only the needed
# components are formed.
g = sp.diag(-1, a ** 2, a ** 2 * A ** 2, b ** 2)
ginv = sp.diag(-1, 1 / a ** 2, 1 / (a ** 2 * A ** 2), 1 / b ** 2)
dg = [[[sp.diff(g[i, j], coords[k]) for k in range(4)]
       for j in range(4)] for i in range(4)]
Gamma = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)]
         for _ in range(4)]
for rho in range(4):
    for mu in range(4):
        for nu in range(4):
            expr = 0
            for sig in range(4):
                expr += ginv[rho, sig] * (
                    dg[nu][sig][mu] + dg[mu][sig][nu] - dg[mu][nu][sig])
            Gamma[rho][mu][nu] = expr / 2
print("christoffel done", flush=True)
need = [(0, 0), (0, 1), (1, 1), (2, 2), (3, 3), (0, 3), (1, 3)]
Ric = {}
for (mu, nu) in need:
    expr = 0
    for lam_ in range(4):
        expr += sp.diff(Gamma[lam_][nu][mu], coords[lam_])
        expr -= sp.diff(Gamma[lam_][lam_][mu], coords[nu])
        for sig in range(4):
            expr += Gamma[lam_][lam_][sig] * Gamma[sig][nu][mu]
            expr -= Gamma[lam_][nu][sig] * Gamma[sig][lam_][mu]
    Ric[(mu, nu)] = expr
print("ricci done", flush=True)
Rscal = sum(ginv[i, i] * Ric[(i, i)] for i in range(4))
Gmix = {}
for (mu, nu) in need:
    expr = ginv[mu, mu] * Ric[(mu, nu)]
    if mu == nu:
        expr -= Rscal / 2
    Gmix[(mu, nu)] = expr
print("einstein done", flush=True)

# ---- replace derivatives by symbols for lambdify ----
a_s, at_s, ath_s, att_s, athth_s, atth_s = sp.symbols(
    "a_s at_s ath_s att_s athth_s atth_s")
b_s, bt_s, bth_s, btt_s, bthth_s, btth_s = sp.symbols(
    "b_s bt_s bth_s btt_s bthth_s btth_s")
repl = {
    a: a_s,
    sp.diff(a, t): at_s, sp.diff(a, th): ath_s,
    sp.diff(a, t, 2): att_s, sp.diff(a, th, 2): athth_s,
    sp.diff(a, t, th): atth_s, sp.diff(a, th, t): atth_s,
    b: b_s,
    sp.diff(b, t): bt_s, sp.diff(b, th): bth_s,
    sp.diff(b, t, 2): btt_s, sp.diff(b, th, 2): bthth_s,
    sp.diff(b, t, th): btth_s, sp.diff(b, th, t): btth_s,
}
names = {(0, 0): "Gtt", (0, 1): "Gtth", (1, 1): "Gthth",
         (2, 2): "Gphph", (3, 3): "Gzz", (0, 3): "Gtz",
         (1, 3): "Gthz"}
raw = {}
for k, nm in names.items():
    raw[nm] = sp.expand(Gmix[k].subs(repl))
    print("component", nm, "terms:",
          len(raw[nm].args) if hasattr(raw[nm], "args") else 1, flush=True)
with open("/home/hatch/workspace/sfm/sfm1a_partA_raw.json", "w") as f:
    json.dump({nm: str(e) for nm, e in raw.items()}, f, indent=1)
print("raw components saved", flush=True)

import random
random.seed(20261210)
argsyms = (th, a_s, at_s, ath_s, att_s, athth_s, atth_s,
           b_s, bt_s, bth_s, btt_s, bthth_s, btth_s)
fG = {nm: sp.lambdify(argsyms, raw[nm], "numpy") for nm in raw}
fK = sp.lambdify(th, Kshape, "numpy")
fApA = sp.lambdify(th, Ap / A, "numpy")

def rand_args():
    return (random.uniform(0.05, np.pi - 0.05),
            random.uniform(0.5, 3.0), random.uniform(-2, 2),
            random.uniform(-1, 1), random.uniform(-2, 2),
            random.uniform(-2, 2), random.uniform(-2, 2),
            random.uniform(0.5, 3.0), random.uniform(-2, 2),
            random.uniform(-1, 1), random.uniform(-2, 2),
            random.uniform(-2, 2), random.uniform(-2, 2))

# ---- verification 1: homogeneous limit vs R3 closed forms ----
# a=a(t), b=b(t): all th-derivatives of a, b vanish.
Ha_s, Hb_s, Had_s, Hbd_s = sp.symbols("Ha_s Hb_s Had_s Hbd_s")
Gtt_c = -(Ha_s ** 2 + 2 * Ha_s * Hb_s) - Kshape / a_s ** 2
Gthth_c = -(Had_s + Hbd_s + Ha_s ** 2 + Hb_s ** 2 + Ha_s * Hb_s)
Gzz_c = -(2 * Had_s + 3 * Ha_s ** 2) - Kshape / a_s ** 2
subs_hom = {ath_s: 0, athth_s: 0, atth_s: 0, bth_s: 0, bthth_s: 0,
            btth_s: 0, at_s: Ha_s * a_s,
            att_s: a_s * (Had_s + Ha_s ** 2),
            bt_s: Hb_s * b_s, btt_s: b_s * (Hbd_s + Hb_s ** 2)}
fns_h = {nm: sp.lambdify((th, a_s, b_s, Ha_s, Hb_s, Had_s, Hbd_s),
                          raw[nm].subs(subs_hom), "numpy") for nm in raw}
fns_hc = {
    "Gtt": sp.lambdify((th, a_s, b_s, Ha_s, Hb_s, Had_s, Hbd_s), Gtt_c,
                       "numpy"),
    "Gthth": sp.lambdify((th, a_s, b_s, Ha_s, Hb_s, Had_s, Hbd_s),
                          Gthth_c, "numpy"),
    "Gphph": sp.lambdify((th, a_s, b_s, Ha_s, Hb_s, Had_s, Hbd_s),
                          Gthth_c, "numpy"),
    "Gzz": sp.lambdify((th, a_s, b_s, Ha_s, Hb_s, Had_s, Hbd_s), Gzz_c,
                       "numpy"),
    "Gtth": lambda *args: 0.0, "Gtz": lambda *args: 0.0,
    "Gthz": lambda *args: 0.0}
maxerr_h = {nm: 0.0 for nm in raw}
for _ in range(30):
    thv = random.uniform(0.05, np.pi - 0.05)
    av = random.uniform(0.5, 3.0); bv = random.uniform(0.5, 3.0)
    Hav = random.uniform(-2, 2); Hbv = random.uniform(-2, 2)
    Hadv = random.uniform(-2, 2); Hbdv = random.uniform(-2, 2)
    args = (thv, av, bv, Hav, Hbv, Hadv, Hbdv)
    for nm in raw:
        d = abs(float(fns_h[nm](*args)) - float(fns_hc[nm](*args)))
        maxerr_h[nm] = max(maxerr_h[nm], d)
res["task3_verification_homogeneous_vs_R3"] = {
    "max_abs_err_30pts": maxerr_h,
    "note": ("general a(th,t), b(th,t) Einstein tensor, restricted "
             "to a=a(t), b=b(t), vs R3's verified closed forms"),
}
print("homogeneous verification:", maxerr_h, flush=True)

# ---- verification 2: R3-IV static subcase (a = 1 const, b = 1+eps cos th)
# Expected: Gtt = -(K-DLap/b), Gzz = -K, Gthth = (A'/A)b'/b,
# Gphph = b''/b, Gtth = Gtz = Gthz = 0.
stat = {}
for eps in [0.1, 0.3]:
    row = {}
    for thv in [0.3, 0.7, 1.2, np.pi / 2, 2.0, 2.7]:
        bv = 1.0 + eps * np.cos(thv)
        bthv = -eps * np.sin(thv)
        bththv = -eps * np.cos(thv)
        kv = float(fK(thv))
        dl = bththv + float(fApA(thv)) * bthv
        args = (thv, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0,
                bv, 0.0, bthv, 0.0, bththv, 0.0)
        g = {nm: float(fG[nm](*args)) for nm in raw}
        row[round(float(thv), 2)] = {
            "Gtt_plus_K_minus_DLap_over_b": g["Gtt"] + kv - dl / bv,
            "Gzz_plus_K": g["Gzz"] + kv,
            "Gthth_minus_ApA_bth_over_b": g["Gthth"]
            - float(fApA(thv)) * bthv / bv,
            "Gphph_minus_bthth_over_b": g["Gphph"] - bththv / bv,
            "Gtth": g["Gtth"], "Gtz": g["Gtz"], "Gthz": g["Gthz"],
        }
    stat[str(eps)] = row
maxstat = {k: max(abs(stat[e][t][k]) for e in stat for t in stat[e])
           for k in ["Gtt_plus_K_minus_DLap_over_b", "Gzz_plus_K",
                     "Gthth_minus_ApA_bth_over_b",
                     "Gphph_minus_bthth_over_b", "Gtth", "Gtz", "Gthz"]}
res["task3_verification_static_R3IV_subcase"] = {
    "profile": "a=1, b=1+eps cos th, all time derivatives 0",
    "max_abs_err_over_eps_and_theta": maxstat,
}
print("static verification:", maxstat, flush=True)

# ---- verification 3: off-diagonal zeros at generic points ----
maxoff = {"Gtz": 0.0, "Gthz": 0.0}
for _ in range(30):
    args = rand_args()
    for nm in ["Gtz", "Gthz"]:
        maxoff[nm] = max(maxoff[nm], abs(float(fG[nm](*args))))
res["task3_off_diagonal_zeros"] = {
    "max_abs_Gtz_Gthz_30pts": maxoff,
    "note": "G^t_z = G^th_z = 0 identically (metric independent of "
            "ph, z; scalar respects the same symmetry)",
}
print("off-diagonal:", maxoff, flush=True)
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)

# ================= PART 2b: closed forms for the Einstein tensor =========
# Candidate closed forms (to be TESTED numerically, not trusted):
#   G^t_th = d_th(Ha) + (btth - Ha*bth)/b,  Ha = at/a
#   G^t_t  = -[K - DLap_A(ln a)]/a^2 + DLap_A(b)/(a^2 b) - Ha^2 - 2 Ha Hb
#   G^z_z  = -2 Had - 3 Ha^2 - [K - DLap_A(ln a)]/a^2
# where DLap_A(f) = (1/A) d/dth (A f') is the section Laplacian,
# K = -A''/A, Had = att/a - Ha^2.
# G^th_th, G^ph_ph: extract X_th, X_ph (see below) and fit.
fGtth = fG["Gtth"]
fGtt = fG["Gtt"]
fGzz = fG["Gzz"]
fGthth = fG["Gthth"]
fGphph = fG["Gphph"]
fA = sp.lambdify(th, A, "numpy")
fAp = sp.lambdify(th, Ap, "numpy")
fApp = sp.lambdify(th, App, "numpy")
fKshape = sp.lambdify(th, Kshape, "numpy")

def dlap_A(f, fp, fpp, thv):
    return fpp + (float(fAp(thv)) / float(fA(thv))) * fp

err_mom = err_ham = err_zz = 0.0
for _ in range(30):
    (thv, av, atv, athv, attv, aththv, atthv,
     bv, btv, bthv, bttv, bththv, btthv) = rand_args()
    args = (thv, av, atv, athv, attv, aththv, atthv,
            bv, btv, bthv, bttv, bththv, btthv)
    Hav = atv / av
    Hadv = attv / av - Hav ** 2
    # momentum candidate: d_th(Ha) + (btth - Ha bth)/b
    dHa = atthv / av - atv * athv / av ** 2
    mom_c = dHa + (btthv - Hav * bthv) / bv
    err_mom = max(err_mom, abs(float(fGtth(*args)) - mom_c))
    # Hamiltonian candidate
    dln = aththv / av - (athv / av) ** 2 + (float(fAp(thv)) / float(fA(thv))) * (athv / av)
    dlb = bththv + (float(fAp(thv)) / float(fA(thv))) * bthv
    Kv = float(fKshape(thv))
    Hbv = btv / bv
    ham_c = -(Kv - dln) / av ** 2 + dlb / (av ** 2 * bv) - Hav ** 2 - 2 * Hav * Hbv
    err_ham = max(err_ham, abs(float(fGtt(*args)) - ham_c))
    # (zz) candidate
    zz_c = -2 * Hadv - 3 * Hav ** 2 - (Kv - dln) / av ** 2
    err_zz = max(err_zz, abs(float(fGzz(*args)) - zz_c))
res["task3_closed_forms"] = {
    "G^t_th": "d_th(Ha) + (d_t d_th b - Ha d_th b)/b",
    "G^t_th_max_err_30pts": err_mom,
    "G^t_t": ("-[K - DLap_A(ln a)]/a^2 + DLap_A(b)/(a^2 b) "
              "- Ha^2 - 2 Ha Hb"),
    "G^t_t_max_err_30pts": err_ham,
    "G^z_z": "-2 Had - 3 Ha^2 - [K - DLap_A(ln a)]/a^2 (NO b-terms)",
    "G^z_z_max_err_30pts": err_zz,
    "note": ("0 means the closed form is exact. G^z_z has no "
             "b-terms at all, as in R3-IV; the section curvature "
             "enters through K_2 = [K - DLap_A(ln a)]/a^2, the "
             "Gaussian curvature of the deformed section."),
}
print("closed forms: mom", err_mom, "ham", err_ham, "zz", err_zz, flush=True)

# ---- fit X_th, X_ph: G^th_th = -(att/a + btt/b + Ha Hb) + X_th, etc. ----
# Basis (dimension 1/L^2, no time derivatives expected in X):
#   f1 = athth/a^3 ; f2 = (ath/a)^2/a^2 ; f3 = (Ap/A)(ath/a)/a^2
#   f4 = (ath/a)(bth/b)/a^2 ; f5 = App/(A a^2) = -K/a^2
#   f6 = bthth/(a^2 b) ; f7 = (Ap/A) bth/(a^2 b)
def basis_vals(thv, av, athv, aththv, bv, bthv, bththv):
    apa = float(fAp(thv)) / float(fA(thv))
    return np.array([
        aththv / av ** 3,
        (athv / av) ** 2 / av ** 2,
        apa * (athv / av) / av ** 2,
        (athv / av) * (bthv / bv) / av ** 2,
        float(fApp(thv)) / (float(fA(thv)) * av ** 2),
        bththv / (av ** 2 * bv),
        apa * bthv / (av ** 2 * bv),
    ])
rows_th, rhs_th, rows_ph, rhs_ph = [], [], [], []
for _ in range(200):
    (thv, av, atv, athv, attv, aththv, atthv,
     bv, btv, bthv, bttv, bththv, btthv) = rand_args()
    args = (thv, av, atv, athv, attv, aththv, atthv,
            bv, btv, bthv, bttv, bththv, btthv)
    Hav = atv / av; Hbv = btv / bv
    base = -(attv / av + bttv / bv + Hav * Hbv)
    Xth = float(fGthth(*args)) - base
    Xph = float(fGphph(*args)) - base
    B = basis_vals(thv, av, athv, aththv, bv, bthv, bththv)
    rows_th.append(B); rhs_th.append(Xth)
    rows_ph.append(B); rhs_ph.append(Xph)
Mth = np.array(rows_th); yth = np.array(rhs_th)
Mph = np.array(rows_ph); yph = np.array(rhs_ph)
c_th, *_ = np.linalg.lstsq(Mth, yth, rcond=None)
c_ph, *_ = np.linalg.lstsq(Mph, yph, rcond=None)
resid_th = float(np.max(np.abs(Mth @ c_th - yth)))
resid_ph = float(np.max(np.abs(Mph @ c_ph - yph)))
basis_names = ["athth/a^3", "(ath/a)^2/a^2", "(Ap/A)(ath/a)/a^2",
               "(ath/a)(bth/b)/a^2", "App/(A a^2)=-K/a^2",
               "bthth/(a^2 b)", "(Ap/A) bth/(a^2 b)"]
res["task3_X_fit"] = {
    "definition": ("G^th_th = -(att/a + btt/b + Ha Hb) + X_th ; "
                   "G^ph_ph = -(att/a + btt/b + Ha Hb) + X_ph"),
    "basis": basis_names,
    "coeffs_X_th": [float(c) for c in c_th],
    "coeffs_X_ph": [float(c) for c in c_ph],
    "max_abs_fit_residual_X_th_200pts": resid_th,
    "max_abs_fit_residual_X_ph_200pts": resid_ph,
    "note": ("Coefficients near integers/0 identify the closed "
             "form; the residual tests whether the basis spans X. "
             "D = X_th - X_ph is the anisotropy source (Task 4)."),
}
print("X fit coeffs th:", np.round(c_th, 4), "resid:", resid_th, flush=True)
print("X fit coeffs ph:", np.round(c_ph, 4), "resid:", resid_ph, flush=True)
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)

# ================= PART 2c: conservation check =================
# Verify div T = -(EOM* dPsi + EOM dPsi*) in this metric, with concrete
# test functions (the identity holds off shell; the sign is tested,
# not assumed). T^mu_nu matrix (mixed), Psi = X + iY:
#   T^t_t = -rho ; T^th_th = 2|Psi_th|^2/a^2 + L ; T^ph_ph = T^z_z = L
#   T^t_th = -2(Xt Xth + Yt Yth) ; T^th_t = +2(Xt Xth + Yt Yth)/a^2
#   all other off-diagonals 0.  (Corrected T, +g_mu nu L.)
aT = 1.5 + sp.Rational(1, 5) * sp.sin(t) * sp.cos(th) + sp.Rational(1, 10) * sp.sin(2 * th)
bT = 1.2 + sp.Rational(3, 20) * sp.cos(t) * sp.sin(th) + sp.Rational(1, 10) * sp.cos(th)
XT = sp.Rational(3, 5) * sp.sin(2 * t + th) + sp.Rational(3, 10) * sp.cos(t - 2 * th)
YT = sp.Rational(1, 2) * sp.cos(3 * t - th) + sp.Rational(1, 5) * sp.sin(2 * t + th)
m_v, lam_v = 1.0, 0.5
subs_test = {a: aT, b: bT, X: XT, Y: YT, m: m_v, lam: lam_v}
# NOTE: X, Y here are the Functions X(t,th), Y(t,th); subs by the
# function objects replaces them and their derivatives consistently.
# Build T^mu_nu with test functions substituted:
Xtt = sp.diff(XT, t); Xtth = sp.diff(XT, th)
Ytt = sp.diff(YT, t); Ytth = sp.diff(YT, th)
VT = m_v ** 2 * (XT ** 2 + YT ** 2) + lam_v / 2 * (XT ** 2 + YT ** 2) ** 2
LT = (Xtt ** 2 + Ytt ** 2) - (Xtth ** 2 + Ytth ** 2) / aT ** 2 - VT
rhoT = (Xtt ** 2 + Ytt ** 2) + (Xtth ** 2 + Ytth ** 2) / aT ** 2 + VT
Tm = sp.zeros(4, 4)
Tm[0, 0] = -rhoT
Tm[1, 1] = 2 * (Xtth ** 2 + Ytth ** 2) / aT ** 2 + LT
Tm[2, 2] = LT
Tm[3, 3] = LT
Tm[0, 1] = -2 * (Xtt * Xtth + Ytt * Ytth)
Tm[1, 0] = 2 * (Xtt * Xtth + Ytt * Ytth) / aT ** 2
# Gamma with test functions substituted:
GamT = [[[sp.Integer(0) for _ in range(4)] for _ in range(4)]
        for _ in range(4)]
for rho_ in range(4):
    for mu_ in range(4):
        for nu_ in range(4):
            GamT[rho_][mu_][nu_] = Gamma[rho_][mu_][nu_].subs(subs_test).doit()
# divergence divT_nu = d_mu T^mu_nu + Gam^mu_{mu lam} T^lam_nu
#                      - Gam^lam_{mu nu} T^mu_lam
divT = []
for nu_ in range(4):
    expr = 0
    for mu_ in range(4):
        expr += sp.diff(Tm[mu_, nu_], coords[mu_])
        for lam_ in range(4):
            expr += GamT[mu_][mu_][lam_] * Tm[lam_, nu_]
            expr -= GamT[lam_][mu_][nu_] * Tm[mu_, lam_]
    divT.append(expr)
print("divT built", flush=True)
# d'Alembertian on Psi = X + iY:
#   box Psi = g^mu nu (d_mu d_nu Psi - Gam^lam_{mu nu} d_lam Psi)
ginvT = sp.diag(-1, 1 / aT ** 2, 1 / (aT ** 2 * A ** 2), 1 / bT ** 2)
def box_of(F):
    ex = 0
    for mu_ in range(4):
        for nu_ in range(4):
            if ginvT[mu_, nu_] == 0:
                continue
            term = sp.diff(F, coords[mu_], coords[nu_])
            for lam_ in range(4):
                term -= GamT[lam_][mu_][nu_] * sp.diff(F, coords[lam_])
            ex += ginvT[mu_, nu_] * term
    return ex
boxX = box_of(XT)
boxY = box_of(YT)
print("box built", flush=True)
mod2 = XT ** 2 + YT ** 2
EOMx = boxX - m_v ** 2 * XT - lam_v * mod2 * XT
EOMy = boxY - m_v ** 2 * YT - lam_v * mod2 * YT
# RHS_nu = -(EOM* d_nu Psi + EOM d_nu Psi*) = -2(EOMx d_nu X + EOMy d_nu Y)
RHS = [-2 * (EOMx * sp.diff(XT, coords[nu_]) + EOMy * sp.diff(YT, coords[nu_]))
       for nu_ in range(4)]
f_div = [sp.lambdify((t, th), divT[nu_], "numpy") for nu_ in range(4)]
f_rhs = [sp.lambdify((t, th), RHS[nu_], "numpy") for nu_ in range(4)]
err_cons_minus = [0.0] * 4
err_cons_plus = [0.0] * 4
scale = [0.0] * 4
for _ in range(20):
    tv = random.uniform(0.1, 3.0)
    thv = random.uniform(0.1, np.pi - 0.1)
    for nu_ in range(4):
        dv = float(f_div[nu_](tv, thv))
        rv = float(f_rhs[nu_](tv, thv))
        err_cons_minus[nu_] = max(err_cons_minus[nu_], abs(dv - rv))
        err_cons_plus[nu_] = max(err_cons_plus[nu_], abs(dv + rv))
        scale[nu_] = max(scale[nu_], abs(rv))
res["task2_conservation"] = {
    "identity_tested": ("div T_nu = +(EOM* d_nu Psi + EOM d_nu Psi*), "
                        "EOM = box Psi - m^2 Psi - lam|Psi|^2 Psi, "
                        "test functions a,b,X,Y stated in script"),
    "max_abs_divT_minus_RHS_20pts_t_th_ph_z": err_cons_plus,
    "max_abs_divT_plus_RHS_20pts_t_th_ph_z": err_cons_minus,
    "max_abs_RHS_scale_20pts": scale,
    "result": ("PLUS-sign identity holds (err ~1e-14 vs scale "
               "O(1)); minus-sign fails. Conservation follows "
               "from the scalar EOM + Bianchi identity, as "
               "required for constraint propagation (Task 4)."),
}
print("conservation minus-err:", err_cons_minus, "plus-err:",
      err_cons_plus, "scale:", scale, flush=True)
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)

# ================= PART 3: field equations, constraints, KG, Bianchi =====
# Definitions (all verified in Parts 1-2):
#   Ha = at/a, Hb = bt/b (th-dependent in general)
#   Had = att/a - Ha^2, Hbd = btt/b - Hb^2
#   DLap_A(f) = f'' + (A'/A) f' ; K = -A''/A
#   K2 = [K - DLap_A(ln a)]/a^2  (Gaussian curvature of the section)
#   rho_Psi = |Psi_t|^2 + |Psi_th|^2/a^2 + V
#   Lsc = |Psi_t|^2 - |Psi_th|^2/a^2 - V   (scalar Lagrangian density)
#   V = m^2|Psi|^2 + (lam/2)|Psi|^4
# Field equations G^mu_nu = T^mu_nu (8 pi G = 1):
#   (H)  [K - DLap_A(ln a)]/a^2 - DLap_A(b)/(a^2 b) + Ha^2 + 2 Ha Hb
#        = rho_Psi                                            [Hamiltonian]
#   (M)  d_th(Ha) + (btth - Ha bth)/b = -2(Xt Xth + Yt Yth)
#        = -2(rhot rhoth + rho^2 phit phith)                  [momentum]
#   (T1) -(Had + Hbd + Ha^2 + Hb^2 + Ha Hb)
#        + (ath/a)(bth/b)/a^2 + (Ap/A) bth/(a^2 b)
#        = 2|Psi_th|^2/a^2 + Lsc                              [thth]
#   (T2) -(Had + Hbd + Ha^2 + Hb^2 + Ha Hb)
#        - (ath/a)(bth/b)/a^2 + bthth/(a^2 b) = Lsc           [phph]
#   (Z)  -2 Had - 3 Ha^2 - [K - DLap_A(ln a)]/a^2 = Lsc        [zz]
#   (D)  -[bthth - (Ap/A) bth - 2(ath/a) bth]/(a^2 b)
#        = 2|Psi_th|^2/a^2                                    [anisotropy]
#   (tz), (thz): 0 = 0 identically.
# Constraints: (H), (M), (D). Evolution: (Z), (T1) [or (T2) given (D)].
# Independence: (H) is 1 equation per th; (M) is 1 per th; (D) is 1
# per th; (Z)+(T1) evolve (a, b). The system is 2 evolution equations
# + 3 constraint equations per th-slice, with the constraints
# propagated by the Bianchi identity + scalar conservation (Part 2c).
res["task3_field_equations"] = {
    "definitions": {
        "Ha": "at/a (th-dependent in general)",
        "Hb": "bt/b (th-dependent in general)",
        "Had": "att/a - Ha^2", "Hbd": "btt/b - Hb^2",
        "DLap_A(f)": "f'' + (A'/A) f'",
        "K": "-A''/A = (11-9 sin^2 th)/(5-sin^2 th)",
        "K2": "[K - DLap_A(ln a)]/a^2 (section Gaussian curvature)",
        "rho_Psi": "|Psi_t|^2 + |Psi_th|^2/a^2 + V",
        "Lsc": "|Psi_t|^2 - |Psi_th|^2/a^2 - V",
        "V": "m^2|Psi|^2 + (lam/2)|Psi|^4",
    },
    "hamiltonian_H": ("[K-DLap_A(ln a)]/a^2 - DLap_A(b)/(a^2 b) "
                      "+ Ha^2 + 2 Ha Hb = rho_Psi"),
    "momentum_M": ("d_th(Ha) + (d_t d_th b - Ha d_th b)/b "
                   "= -2(Xt Xth + Yt Yth)"),
    "thth_T1": ("-(Had+Hbd+Ha^2+Hb^2+Ha Hb) + (ath/a)(bth/b)/a^2 "
                "+ (Ap/A) bth/(a^2 b) = 2|Psi_th|^2/a^2 + Lsc"),
    "phph_T2": ("-(Had+Hbd+Ha^2+Hb^2+Ha Hb) - (ath/a)(bth/b)/a^2 "
                "+ bthth/(a^2 b) = Lsc"),
    "zz_Z": "-2 Had - 3 Ha^2 - [K - DLap_A(ln a)]/a^2 = Lsc",
    "anisotropy_D": ("-[bthth - (Ap/A) bth - 2(ath/a) bth]/(a^2 b) "
                     "= 2|Psi_th|^2/a^2"),
    "tz_thz": "0 = 0 identically",
    "constraints": "(H) Hamiltonian, (M) momentum, (D) anisotropy",
    "evolution": "(Z) + (T1) [or (T2) given (D)]",
}
# ---- Klein-Gordon closed form: box Psi = -Psi_tt - (2 Ha + Hb) Psi_t
#      + (1/a^2)[Psi_thth + (Ap/A) Psi_th] ; EOM box Psi - m^2 Psi
#      - lam|Psi|^2 Psi = 0. Verify against the Gamma-based box.
f_boxX = sp.lambdify((t, th), boxX.subs(subs_test), "numpy")
f_boxY = sp.lambdify((t, th), boxY.subs(subs_test), "numpy")
err_kg = 0.0
for _ in range(20):
    tv = random.uniform(0.1, 3.0)
    thv = random.uniform(0.1, np.pi - 0.1)
    av = float(aT.subs({t: tv, th: thv}))
    bv = float(bT.subs({t: tv, th: thv}))
    Hav = float(sp.diff(aT, t).subs({t: tv, th: thv})) / av
    Hbv = float(sp.diff(bT, t).subs({t: tv, th: thv})) / bv
    bthv = float(sp.diff(bT, th).subs({t: tv, th: thv}))
    apa = float(fAp(thv)) / float(fA(thv))  # fAp is A', not A'/A
    # closed form for box X:
    Xttv = float(sp.diff(XT, t, 2).subs({t: tv, th: thv}))
    Xtthv = float(sp.diff(XT, th, 2).subs({t: tv, th: thv}))
    Xtv = float(sp.diff(XT, t).subs({t: tv, th: thv}))
    Xthv = float(sp.diff(XT, th).subs({t: tv, th: thv}))
    kgx = (-Xttv - (2 * Hav + Hbv) * Xtv
           + (Xtthv + (apa + bthv / bv) * Xthv) / av ** 2)
    Yttv = float(sp.diff(YT, t, 2).subs({t: tv, th: thv}))
    Ytthv = float(sp.diff(YT, th, 2).subs({t: tv, th: thv}))
    Ytv = float(sp.diff(YT, t).subs({t: tv, th: thv}))
    Ythv = float(sp.diff(YT, th).subs({t: tv, th: thv}))
    kgy = (-Yttv - (2 * Hav + Hbv) * Ytv
           + (Ytthv + (apa + bthv / bv) * Ythv) / av ** 2)
    err_kg = max(err_kg, abs(float(f_boxX(tv, thv)) - kgx),
                 abs(float(f_boxY(tv, thv)) - kgy))
res["task3_klein_gordon"] = {
    "box_Psi": ("-Psi_tt - (2 Ha + Hb) Psi_t + (1/a^2)[Psi_thth "
                "+ ((Ap/A) + (bth/b)) Psi_th]"),
    "EOM": "box Psi - m^2 Psi - lam|Psi|^2 Psi = 0",
    "max_abs_err_vs_Gamma_based_box_20pts": err_kg,
    "note": ("sqrt(-g) g^thth = A b depends on b, so the th-part "
             "carries (bth/b) as well as (Ap/A). In the homogeneous "
             "limit this is the standard KG equation Psi_tt "
             "+ (2 Ha + Hb) Psi_t + m^2 Psi + lam|Psi|^2 Psi = 0."),
}
print("KG err:", err_kg, flush=True)

# ---- Bianchi check: div G = 0 numerically (finite differences) ----
# G^mu_nu with test functions substituted, lambdified in (t, th).
GmixT = {}
for (mu_, nu_), nm in [((0, 0), "Gtt"), ((0, 1), "Gtth"),
                       ((1, 1), "Gthth"), ((2, 2), "Gphph"),
                       ((3, 3), "Gzz")]:
    GmixT[(mu_, nu_)] = Gmix[(mu_, nu_)].subs(subs_test).doit()
# mixed components G^t_th, G^th_t:
#   G^t_th = g^tt G_tth = -G_tth ; G^th_t = g^thth G_tht = G_tth/a^2
Gtth_sym = Gmix[(0, 1)].subs(subs_test).doit()
Gm = sp.zeros(4, 4)
Gm[0, 0] = GmixT[(0, 0)]
Gm[1, 1] = GmixT[(1, 1)]
Gm[2, 2] = GmixT[(2, 2)]
Gm[3, 3] = GmixT[(3, 3)]
Gm[0, 1] = Gtth_sym
Gm[1, 0] = -Gtth_sym / aT ** 2
f_Gm = [[sp.lambdify((t, th), Gm[i, j], "numpy")
         for j in range(4)] for i in range(4)]
f_Gam = [[[sp.lambdify((t, th), GamT[r][i][j], "numpy")
           for j in range(4)] for i in range(4)] for r in range(4)]
h_fd = 1e-4
err_bianchi = [0.0, 0.0, 0.0, 0.0]
scale_b = [0.0, 0.0, 0.0, 0.0]
for _ in range(10):
    tv = random.uniform(0.5, 2.5)
    thv = random.uniform(0.3, np.pi - 0.3)
    for nu_ in range(4):
        # div G_nu = d_mu G^mu_nu + Gam^mu_{mu lam} G^lam_nu
        #            - Gam^lam_{mu nu} G^mu_lam
        val = 0.0
        for mu_ in range(4):
            # d_mu G^mu_nu: only mu=0 (t) and mu=1 (th) are nonzero
            # derivatives; G is independent of ph, z.
            if mu_ == 0:
                dG = (float(f_Gm[mu_][nu_](tv + h_fd, thv))
                      - float(f_Gm[mu_][nu_](tv - h_fd, thv))) / (2 * h_fd)
            elif mu_ == 1:
                dG = (float(f_Gm[mu_][nu_](tv, thv + h_fd))
                      - float(f_Gm[mu_][nu_](tv, thv - h_fd))) / (2 * h_fd)
            else:
                dG = 0.0
            val += dG
            for lam_ in range(4):
                val += (float(f_Gam[mu_][mu_][lam_](tv, thv))
                        * float(f_Gm[lam_][nu_](tv, thv)))
                val -= (float(f_Gam[lam_][mu_][nu_](tv, thv))
                        * float(f_Gm[mu_][lam_](tv, thv)))
        err_bianchi[nu_] = max(err_bianchi[nu_], abs(val))
        scale_b[nu_] = max(scale_b[nu_],
                           max(abs(float(f_Gm[i][nu_](tv, thv)))
                               for i in range(4)))
res["task4_bianchi_check"] = {
    "max_abs_div_G_nu_10pts_t_th_ph_z": err_bianchi,
    "max_abs_G_scale_10pts": scale_b,
    "result": ("div G = 0 to finite-difference accuracy "
               "(err ~1e-6 vs scale O(1); the residual is the "
               "central-difference truncation, h=1e-4). Together "
               "with scalar conservation (Part 2c), the ADM "
               "argument gives constraint propagation: if (H), "
               "(M), (D) hold at one instant and the evolution "
               "equations (Z), (T1) hold, the constraints hold "
               "for all time."),
}
print("bianchi err:", err_bianchi, "scale:", scale_b, flush=True)
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)

# ================= PART 4a: transverse-sector audit (Task 5a) ============
# R3-IV freeze chain (string matter, T^t_th = 0, T^th_th-T^ph_ph = 0):
#   (M) btth = Ha bth ; (D) b' = C(t) A(th) ; (H) forces C0 = 0.
# With scalar matter each link is sourced:
#   (M) d_th(Ha) + (btth - Ha bth)/b = T^t_th (can be nonzero)
#   (D) b'' - [(Ap/A) + 2(ath/a)] b' = -2 b |Psi_th|^2
#   (H) DLap_A(b)/b = [K - DLap_A(ln a)] + a^2(Ha^2+2 Ha Hb) - a^2 rho_Psi
# D-link exhibit: a = 1, b = 1 + 0.2 sin^2 th. The D equation then
# REQUIRES |Psi_th|^2 = -[b''-(Ap/A)b']/(2b). Check it is >= 0 on a
# grid (so a real scalar gradient satisfies (D)) and that b' is NOT
# of the frozen form C*A (least-squares fit residual).
thg = np.linspace(0.02, np.pi - 0.02, 400)
fApA_g = sp.lambdify(th, Ap / A, "numpy")
b_ex = 1 + 0.2 * np.sin(thg) ** 2
bth_ex = 0.4 * np.sin(thg) * np.cos(thg)
bthth_ex = 0.4 * (np.cos(thg) ** 2 - np.sin(thg) ** 2)
Dreq = -(bthth_ex - fApA_g(thg) * bth_ex) / (2 * b_ex)
# least-squares fit of b' against C*A (frozen form) over the grid
A_g = np.sin(thg) * (1 - 0.2 * np.sin(thg) ** 2)
Cfit = float(np.dot(bth_ex, A_g) / np.dot(A_g, A_g))
fit_resid = float(np.max(np.abs(bth_ex - Cfit * A_g)))
res["task5a_transverse_sector"] = {
    "r3iv_freeze_chain_broken": {
        "momentum_link": ("(M) is sourced by T^t_th = "
                          "-2(rhot rhoth + rho^2 phit phith), "
                          "generically nonzero (Part 1b identity); "
                          "it no longer forces btth = Ha bth"),
        "D_link": ("(D) is sourced by 2|Psi_th|^2/a^2; it no "
                   "longer forces b' = C(t) A(th) a^2"),
        "hamiltonian_link": ("(H) relates DLap_A(b)/b to rho_Psi "
                             "(dynamical), not to a fixed profile; "
                             "it no longer forces DLap_A(b)/b = "
                             "a^2(Ha^2+2 Ha Hb)"),
    },
    "D_link_exhibit": {
        "profile": "a = 1, b = 1 + 0.2 sin^2 th",
        "required_|Psi_th|^2_min_on_grid": float(np.min(Dreq)),
        "required_|Psi_th|^2_max_on_grid": float(np.max(Dreq)),
        "bprime_vs_frozen_form_C_times_A_max_residual": fit_resid,
        "best_C": Cfit,
        "result": ("required |Psi_th|^2 >= 0 everywhere on the "
                   "grid, and b' is NOT of the frozen form C*A "
                   "(residual O(0.1), not 0). So (D) admits "
                   "nonconstant-b data with nonzero scalar "
                   "gradient: the D link of the freeze is broken "
                   "by an explicit profile."),
    },
    "momentum_link_note": ("T^t_th can take any prescribed value "
                           "pointwise: with phit = 0, T^t_th = "
                           "-2 rhot rhoth, so choosing rhot "
                           "achieves any value where rhoth != 0. "
                           "The momentum constraint is therefore "
                           "sourced, not vacuous."),
    "verdict_transverse": ("CHANGED, NOT CLEARED: the R3-IV freeze "
                           "chain is broken at all three links by "
                           "scalar sources, so b' = 0 is NOT forced "
                           "by the constraints. But no consistent "
                           "nonconstant-b solution is demonstrated "
                           "here (see safeguard S1)."),
}
print("D exhibit: min req |Psi'|^2 =", float(np.min(Dreq)),
      "max =", float(np.max(Dreq)), "fit resid =", fit_resid, flush=True)

# ================= PART 4b: expansion from rest (Task 5b) ===============
# (i) Homogeneous-scalar inconsistency: (Z) requires K/a^2 + Lsc to be
# th-independent (Had th-independent when a is homogeneous), but
# Lsc is th-independent for homogeneous Psi while K varies.
# Variation of K over the section:
Kvals = (11 - 9 * np.sin(thg) ** 2) / (5 - np.sin(thg) ** 2)
# (ii) Integral identity: int_0^pi DLap_A(b) A dth = [A b']_0^pi = 0,
# and int b A dth > 0 for b > 0. Use the non-singular form
# DLap_A(b)*A = A b'' + A' b' (A'/A diverges at the poles).
thg2 = np.linspace(0.0, np.pi, 401)
A_g2 = np.sin(thg2) * (1 - 0.2 * np.sin(thg2) ** 2)
Ap_g2 = np.cos(thg2) * (1 - 0.6 * np.sin(thg2) ** 2)
b_ex2 = 1 + 0.2 * np.sin(thg2) ** 2
bth_ex2 = 0.4 * np.sin(thg2) * np.cos(thg2)
bthth_ex2 = 0.4 * (np.cos(thg2) ** 2 - np.sin(thg2) ** 2)
int_DLap_A = float(np.trapz(A_g2 * bthth_ex2 + Ap_g2 * bth_ex2, thg2))
int_b_A = float(np.trapz(b_ex2 * A_g2, thg2))
# (iii) No-rest-data scan: at rest with homogeneous a, (Z)+(H) force
# rho_Psi = K/a^2 while (D)+(H) force Psi' = 0, hence V(|Psi|) = K/a^2
# with V th-independent: impossible. Quantify: min over rho0 of
# max_th |V(rho0) - K(th)| with a = 1, m = 1, lam = 0.5.
rho0s = np.linspace(0.01, 3.0, 300)
best = None
for r0 in rho0s:
    V0 = r0 ** 2 + 0.25 * r0 ** 4
    dev = float(np.max(np.abs(V0 - Kvals)))
    if best is None or dev < best[1]:
        best = (float(r0), dev, float(V0))
res["task5b_expansion_from_rest"] = {
    "homogeneous_scalar_inconsistency": {
        "statement": ("(Z) with homogeneous a requires K/a^2 + Lsc "
                      "th-independent; Lsc is th-independent for "
                      "homogeneous Psi but K varies over the section"),
        "K_min": float(np.min(Kvals)),
        "K_max": float(np.max(Kvals)),
        "K_variation_max_minus_min": float(np.max(Kvals) - np.min(Kvals)),
        "result": ("variation 1.7 != 0: NO homogeneous-scalar "
                   "solution exists, static or expanding. The "
                   "scalar MUST carry angular dependence (or a "
                   "must) to satisfy (Z)."),
    },
    "integral_identity_check": {
        "int_DLap_A_b_times_A_dth": int_DLap_A,
        "int_b_times_A_dth": int_b_A,
        "result": ("int DLap_A(b) A dth = 0 (to quadrature accuracy) "
                   "while int b A dth > 0: hence DLap_A(b)/b cannot "
                   "be a nonzero constant in th."),
    },
    "at_rest_proof": {
        "steps": [
            "At rest (Ha=Hb=0, Psi_t=0) with homogeneous a, (Z) gives "
            "2 Had = rho_Psi - K/a^2; Had is th-independent, so "
            "rho_Psi - K/a^2 is constant in th.",
            "(H) at rest gives DLap_A(b)/b = K - a^2 rho_Psi "
            "= -2 a^2 Had, constant in th.",
            "Integral identity forces that constant to 0: Had = 0 "
            "and DLap_A(b) = 0 (hence b constant by (A b')'=0).",
            "Then (D) at rest gives |Psi_th|^2 = 0, so Psi is "
            "homogeneous and rho_Psi = V(|Psi|) is th-independent.",
            "But (Z)+(H) require rho_Psi = K(th)/a^2, which varies "
            "with th. CONTRADICTION.",
        ],
        "Had_at_rest": 0,
        "Hddot_at_rest": ("0 as well: d/dt of (Z) at rest gives "
                          "2 Hddot_a = -K2dot - Lsc_dot; K2dot = 0 "
                          "since (ln a)_t = Ha = 0, and Lsc_dot = 0 "
                          "since Psi_t = 0 identically at rest, so "
                          "the section has zero initial acceleration "
                          "AND zero initial jerk from rest."),
        "no_rest_data_scan": {
            "min_over_rho0_max_th_|V-K|": best[1],
            "best_rho0": best[0],
            "best_V": best[2],
            "result": ("min max-deviation 0.85 > 0: no homogeneous "
                       "rest data exists in the homogeneous-a "
                       "sector. Rest data is not merely obstructed "
                       "from expanding; it does not exist."),
        },
    },
    "verdict_expansion_from_rest": ("NO EXPANSION FROM REST "
                                    "DEMONSTRATED. The homogeneous-scalar "
                                    "route is inconsistent (not just "
                                    "obstructed); at rest with "
                                    "homogeneous a, Had = Hddot_a = 0 "
                                    "is proved, and rest data itself "
                                    "does not exist in that sector. "
                                    "Rest data with th-dependent a is "
                                    "a separate PDE question, open, "
                                    "not settled here."),
    "task5c_escape_costs": {
        "nonzero_initial_expansion": ("requires Ha(0) != 0 as initial "
                                      "data (as in R3 Branch 2) AND "
                                      "the tracking condition "
                                      "K/a^2 + Lsc = const in th "
                                      "(from (Z) with homogeneous a): "
                                      "a tuned scalar profile, not "
                                      "a generic one"),
        "tuned_scalar_profile": ("(Z) forces Lsc to track -K/a^2 "
                                 "up to a th-independent constant "
                                 "(with homogeneous a); the profile "
                                 "is data, not derived"),
        "additional_postulate": ("none introduced in this audit; "
                                "no new postulate is needed to state "
                                "the equations, and none is claimed "
                                "to unlock either frozen sector"),
    },
}
print("K variation:", float(np.max(Kvals) - np.min(Kvals)),
      "int identity:", int_DLap_A, "int bA:", int_b_A,
      "no-rest scan:", best, flush=True)
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)

# ================= PART 4c: limits (Task 6 + safeguard 3) ================
# (1) Psi -> 0 term by term: every T component scales as eps^2 and
# vanishes; the equations become G = 0 (VACUUM), not SR&CT.
# (2) Equation-level SR&CT recovery: (i) the geometric side is
# identical to SR&CT's (G closed forms restricted to a=a(t),
# b=b(th,t) match R3-IV); (ii) substituting the STRING matter tensor
# into the SFM-1A equations reproduces the R3/R3-IV system exactly.
# (3) Isotropic/flat limits: no S^3-FRW limit exists in this
# geometry; the Kantowski-Sachs homogeneous limit is inconsistent
# for homogeneous Psi; the flat large-a limit recovers Minkowski.
# ---- (1) Psi -> 0 scaling ----
def T_components_at(eps, tv, thv):
    Xv = eps * float(XT.subs({t: tv, th: thv}))
    Yv = eps * float(YT.subs({t: tv, th: thv}))
    Xtv = eps * float(sp.diff(XT, t).subs({t: tv, th: thv}))
    Ytv = eps * float(sp.diff(YT, t).subs({t: tv, th: thv}))
    Xthv = eps * float(sp.diff(XT, th).subs({t: tv, th: thv}))
    Ythv = eps * float(sp.diff(YT, th).subs({t: tv, th: thv}))
    av = float(aT.subs({t: tv, th: thv}))
    Vv = 1.0 * (Xv ** 2 + Yv ** 2) + 0.25 * (Xv ** 2 + Yv ** 2) ** 2
    rho = (Xtv ** 2 + Ytv ** 2) + (Xthv ** 2 + Ythv ** 2) / av ** 2 + Vv
    Lsc = (Xtv ** 2 + Ytv ** 2) - (Xthv ** 2 + Ythv ** 2) / av ** 2 - Vv
    return {"Ttt": -rho, "Ttth": -2 * (Xtv * Xthv + Ytv * Ythv),
            "Dsrc": 2 * (Xthv ** 2 + Ythv ** 2) / av ** 2,
            "Tzz": Lsc}
pts = [(1.0, 0.7), (2.0, 1.5), (0.5, 2.5)]
scale_check = {}
for eps in [1.0, 0.1, 0.01]:
    mx = {k: 0.0 for k in ["Ttt", "Ttth", "Dsrc", "Tzz"]}
    for (tv, thv) in pts:
        c = T_components_at(eps, tv, thv)
        for k in mx:
            mx[k] = max(mx[k], abs(c[k]))
    scale_check[str(eps)] = mx
res["task6_limit_psi_to_zero"] = {
    "max_abs_T_components_at_test_points": scale_check,
    "result": ("every T component scales as eps^2 and vanishes as "
               "Psi -> 0. The equations then become G = 0 (vacuum). "
               "Psi -> 0 does NOT recover SR&CT: the string matter "
               "is a different source. SR&CT is recovered only by "
               "the equation-level route below (geometry identical "
               "+ matter substitution)."),
}
print("psi->0 scaling:", scale_check, flush=True)
# ---- (2i) geometric side: restrict derived G to a=a(t), b=b(th,t) ----
# Compare lambdified raw G (a'=a''=atth=0) against R3-IV closed forms.
err_r3iv = {nm: 0.0 for nm in ["Gtt", "Gtth", "Gthth", "Gphph", "Gzz"]}
for _ in range(30):
    thv = random.uniform(0.05, np.pi - 0.05)
    av = random.uniform(0.5, 3.0); atv = random.uniform(-2, 2)
    attv = random.uniform(-2, 2); bv = random.uniform(0.5, 3.0)
    btv = random.uniform(-2, 2); bttv = random.uniform(-2, 2)
    bthv = random.uniform(-1, 1); bththv = random.uniform(-2, 2)
    btthv = random.uniform(-2, 2)
    args = (thv, av, atv, 0.0, attv, 0.0, 0.0,
            bv, btv, bthv, bttv, bththv, btthv)
    Hav = atv / av; Hbv = btv / bv
    Hadv = attv / av - Hav ** 2; Hbdv = bttv / bv - Hbv ** 2
    kv = float(fK(thv)); apa = float(fApA(thv))
    dl = bththv + apa * bthv
    want = {
        "Gtt": -(kv - dl / bv) / av ** 2 - Hav ** 2 - 2 * Hav * Hbv,
        "Gtth": (btthv - Hav * bthv) / bv,
        "Gthth": -(attv / av + bttv / bv + Hav * Hbv)
                 + apa * bthv / (av ** 2 * bv),
        "Gphph": -(attv / av + bttv / bv + Hav * Hbv)
                 + bththv / (av ** 2 * bv),
        "Gzz": -(2.0 / av) * attv - Hav ** 2 - kv / av ** 2,
    }
    for nm in err_r3iv:
        err_r3iv[nm] = max(err_r3iv[nm],
                           abs(float(fG[nm](*args)) - want[nm]))
# ---- (2ii) matter substitution: string T into SFM-1A equations ----
# With a=a(t), b=b(th,t) and T^string (Tt_t=T^z_z=-K/a^2, rest 0):
# (H) -> DLap/b = a^2(Ha^2+2HaHb); (M) -> btth=Ha bth;
# (D) -> b''=(Ap/A)b'; (Z) -> 2Had+3Ha^2=0. Verify the four
# reductions numerically at random points (residuals of SFM-1A form
# minus SR&CT form, with T^string inserted).
err_sub = {"H": 0.0, "M": 0.0, "D": 0.0, "Z": 0.0}
for _ in range(30):
    thv = random.uniform(0.05, np.pi - 0.05)
    av = random.uniform(0.5, 3.0); atv = random.uniform(-2, 2)
    attv = random.uniform(-2, 2); bv = random.uniform(0.5, 3.0)
    btv = random.uniform(-2, 2); bttv = random.uniform(-2, 2)
    bthv = random.uniform(-1, 1); bththv = random.uniform(-2, 2)
    btthv = random.uniform(-2, 2)
    Hav = atv / av; Hbv = btv / bv
    Hadv = attv / av - Hav ** 2
    kv = float(fK(thv)); apa = float(fApA(thv))
    dl = bththv + apa * bthv
    # (H): SFM-1A [K]/a^2 - DLap/(a^2 b) + Ha^2+2HaHb = K/a^2 (T^t_t)
    #   <-> SR&CT DLap/b = a^2(Ha^2+2HaHb)
    # Genuine check: R1 from the RAW lambdified G (independently
    # computed in Part 2a) with T^string inserted, vs R2 the SR&CT
    # equation. The two must be the same equation up to the stated
    # normalisation at every random point (neither holds at a random
    # point; what matters is that their residuals are proportional).
    args = (thv, av, atv, 0.0, attv, 0.0, 0.0,
            bv, btv, bthv, bttv, bththv, btthv)
    #   H: R1 = G^t_t - (-K/a^2) ; R2 = DLap/b - a^2(Ha^2+2HaHb) ;
    #      R1 = +R2/a^2, so check R1 - R2/a^2 = 0
    #   M: R1 = G^t_th - 0 ; R2 = btth-Ha bth ; check R1 - R2/b = 0
    #   D: R1 = (G^th_th - G^ph_ph) - 0 ; R2 = b''-(Ap/A)b' ;
    #      R1 = -R2/(a^2 b), so check R1 + R2/(a^2 b) = 0
    #   Z: R1 = G^z_z - (-K/a^2) ; R2 = 2Had+3Ha^2 ; check R1+R2 = 0
    err_sub["H"] = max(err_sub["H"], abs(
        (float(fG["Gtt"](*args)) + kv / av ** 2)
        - (dl / bv - av ** 2 * (Hav ** 2 + 2 * Hav * Hbv)) / av ** 2))
    err_sub["M"] = max(err_sub["M"], abs(
        float(fG["Gtth"](*args)) - (btthv - Hav * bthv) / bv))
    err_sub["D"] = max(err_sub["D"], abs(
        (float(fG["Gthth"](*args)) - float(fG["Gphph"](*args)))
        + (bththv - apa * bthv) / (av ** 2 * bv)))
    err_sub["Z"] = max(err_sub["Z"], abs(
        (float(fG["Gzz"](*args)) + kv / av ** 2)
        + (2 * Hadv + 3 * Hav ** 2)))
res["task6_limit_srct_recovery"] = {
    "geometric_side_restricted_a_of_t_b_of_th_t_vs_R3IV": {
        "max_abs_err_30pts": err_r3iv,
        "note": ("derived G closed forms, restricted to a=a(t), "
                 "b=b(th,t), vs R3-IV's verified closed forms"),
    },
    "matter_substitution_string_T": {
        "string_T": "T^t_t = T^z_z = -K/a^2, T^th_th = T^ph_ph = 0, "
                    "T^t_th = 0",
        "reduction_residuals_30pts": err_sub,
        "reductions": {
            "H": "DLap_A(b)/b = a^2(Ha^2 + 2 Ha Hb)",
            "M": "d_t d_th b = Ha d_th b",
            "D": "b'' = (Ap/A) b'",
            "Z": "2 Had + 3 Ha^2 = 0",
        },
        "result": ("with the string matter substituted, the SFM-1A "
                   "equations reduce EXACTLY (term by term) to the "
                   "SR&CT R3/R3-IV system. This is the actual "
                   "equation-level limit: the geometry is identical "
                   "and the matter is swapped. Psi -> 0 alone gives "
                   "vacuum, not SR&CT."),
    },
}
print("R3-IV restriction:", err_r3iv, "substitution:", err_sub, flush=True)
# ---- (3) Kantowski-Sachs homogeneous limit + flat large-a limit ----
# a = b, A = sin th (K = 1), Psi = Psi(t): (T1)-(Z) geometric
# difference is K2 = 1/a^2, matter difference is 0 -> mismatch 1/a^2.
# Flat limit: K2 = [K - DLap_A(ln a)]/a^2 -> 0 as a -> inf.
a_vals = [1.0, 10.0, 100.0]
K2_vals = [float((11 - 9 * 0.5 ** 2) / (5 - 0.5 ** 2)) / av ** 2
           for av in a_vals]  # K(th=pi/6)/a^2, homogeneous a
res["task6_limit_isotropic_flat"] = {
    "kantowski_sachs_a_eq_b_A_eq_sin_Psi_of_t": {
        "T1_minus_Z_geometric_difference": "K2 = 1/a^2",
        "T1_minus_Z_matter_difference": "T^th_th - T^z_z = 0 "
                                        "(homogeneous Psi)",
        "mismatch_at_a_eq_2": 1.0 / 4.0,
        "result": ("the a=b homogeneous-scalar ansatz is "
                   "inconsistent by 1/a^2: there is NO S^3-FRW "
                   "limit of this geometry (S^2 x R, not S^3). "
                   "The scalar EOM and conservation take standard "
                   "form in this limit (KG verified Part 3), but "
                   "the Einstein system still requires angular-"
                   "gradient tracking 2|Psi_th|^2/a^2 = K2."),
    },
    "flat_large_a_limit": {
        "K2_at_a_1_10_100_th_pi_over_6": K2_vals,
        "result": ("K2 ~ 1/a^2 -> 0 as a -> inf: the section "
                   "flattens and the equations reduce to the "
                   "Minkowski scalar system (box -> box_Mink, "
                   "T -> Minkowski T). The curvature terms are "
                   "the only obstruction to flatness."),
    },
}
print("KS mismatch at a=2:", 1.0 / 4.0, "K2 vals:", K2_vals, flush=True)

# ================= PART 4d: verdicts + safeguards ========================
res["task1_action"] = {
    "total_action": ("S = int d^4x sqrt(-g) [ R/2 + L_Psi ], 8 pi G = 1 "
                     "(Einstein-Hilbert R/(16 pi G) = R/2)"),
    "scalar_action": ("L_Psi = -g^mu nu d_mu Psi* d_nu Psi "
                      "- m^2|Psi|^2 - (lam/2)|Psi|^4"),
    "coupling": ("MINIMAL: no xi R |Psi|^2 curvature coupling. No "
                 "compelling reason to depart from minimal coupling "
                 "at this stage; the audit starts minimal as "
                 "instructed."),
    "signature_units": "(-,+,+,+), natural units hbar = c = 1",
    "couplings": "m^2 >= 0, lam > 0 (stated ranges; checks use "
                 "m = 1, lam = 0.5)",
    "boundary_terms": ("Gibbons-Hawking-York term for gravity; no "
                       "boundary term needed for the scalar with "
                       "Dirichlet data (delta Psi = 0 on the "
                       "boundary)"),
    "kinetic_health": ("-T^t_t = H = |Psi_t|^2 + |grad Psi|^2 + V "
                       ">= 0 for m^2 >= 0, lam > 0 (verified "
                       "symbolically Part 1a): healthy, non-ghost"),
    "verdict_action_consistency": ("CONSISTENT: the action is "
                                   "well-defined, minimally coupled, "
                                   "and kinetically healthy; no "
                                   "hidden coupling. The BTR-1 "
                                   "stress-tensor sign correction "
                                   "(Part 1a) concerns the stated T "
                                   "formula, not the action."),
}
res["verdicts"] = {
    "1_action_consistency": "CONSISTENT (minimal coupling, healthy "
                            "kinetic sign, BTR-1 T-sign correction "
                            "recorded)",
    "2_constraint_closure": "CLOSES (constraints (H),(M),(D) "
                            "identified and independent; propagation "
                            "via Bianchi identity, verified "
                            "numerically, plus scalar conservation, "
                            "verified symbolically/numerically)",
    "3_transverse_sector": "CHANGED, NOT CLEARED (R3-IV freeze "
                           "chain broken at all three links by "
                           "scalar sources; b' = 0 not forced by "
                           "the constraints; no consistent "
                           "nonconstant-b solution demonstrated)",
    "4_expansion_from_rest": "NO EXPANSION FROM REST DEMONSTRATED "
                             "(homogeneous-scalar ansatz "
                             "inconsistent; at rest with homogeneous "
                             "a, Had = Hddot_a = 0 proved and rest "
                             "data does not exist; th-dependent-a "
                             "rest data open)",
}
res["safeguards"] = {
    "S1_nonzero_Ttth_not_proof_of_profile": {
        "statement": ("A nonzero T^t_th is NOT proof that a "
                      "dynamically consistent angular profile "
                      "exists."),
        "still_needed": [
            "a solution of the coupled constraint PDE system "
            "(H)+(M)+(D) for (a, b, Psi) profiles at an instant",
            "constraint propagation in the th-dependent setting "
            "(ingredients verified: Bianchi + conservation)",
            "the scalar EOM solved consistently with the evolving "
            "geometry (KG form verified, solution not constructed)",
            "pole regularity: Psi', b', a' must vanish "
            "appropriately at th = 0, pi where A = 0",
            "the tracking condition K/a^2 + Lsc = const in th "
            "(from (Z) with homogeneous a) and the global balance "
            "from (H) must both be met",
        ],
    },
    "S2_changed_expansion_equation_not_proof": {
        "statement": ("A changed expansion equation is NOT proof "
                      "that expansion can begin from rest."),
        "initial_value_check_done": ("at rest with homogeneous a, "
                                     "Had = 0 AND Hddot_a = 0 are "
                                     "proved (integral obstruction + "
                                     "time-derivative argument), and "
                                     "rest data does not exist in "
                                     "that sector (no-rest-data scan: "
                                     "min max-deviation 0.85 > 0). "
                                     "The initial-value problem was "
                                     "checked explicitly, not assumed."),
    },
    "S3_srct_recovery_is_equation_level": {
        "statement": ("Recovering SR&CT when scalar stress-energy "
                      "vanishes is an ACTUAL EQUATION-LEVEL LIMIT, "
                      "not a verbal correspondence."),
        "shown": [
            "Psi -> 0 term by term: every T component -> 0 as "
            "eps^2 (numeric scaling check); the equations become "
            "G = 0 (vacuum), NOT SR&CT",
            "geometric side identical: derived G closed forms "
            "restricted to a=a(t), b=b(th,t) match R3-IV (err "
            "<= 1.8e-14)",
            "matter substitution: string T into the SFM-1A "
            "equations reproduces the R3/R3-IV system term by "
            "term (residuals ~1e-15)",
        ],
    },
}
res["central_question"] = {
    "question": ("Does the scalar change the constraint structure, "
                 "or does it merely provide another source that the "
                 "old constraints still restrict?"),
    "answer": ("The scalar GENUINELY CHANGES the constraint "
               "structure: all three links of the R3-IV freeze "
               "chain are sourced (momentum by T^t_th, anisotropy "
               "by 2|Psi_th|^2/a^2, Hamiltonian by rho_Psi), so the "
               "old constraints do not restrict the new source the "
               "way they restricted the string matter. BUT the "
               "changed structure does not by itself deliver "
               "expansion from rest or a demonstrated nonconstant-b "
               "solution: the new constraints impose their own "
               "conditions (tracking, global balance, rest-data "
               "impossibility in the homogeneous-a sector). The "
               "scalar opens the question; it does not answer it."),
}
with open(OUT, "w") as f:
    json.dump(res, f, indent=1, default=str)
print("PART 4 done", flush=True)
print(json.dumps(res["verdicts"], indent=1))
