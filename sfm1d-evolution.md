# SFM-1D — Authorized Initial-Data Evolution Test

**Program:** Scalar Field Matter on a Spherical Universe (SFM-1). Separate program
from SR&CT: its minimal scalar coupling is a distinct matter model from SR&CT's
string source. Success here does **not** retroactively close the SR&CT
matter-sector problem.

**Action:** S = ∫d⁴x√−g[R/2 + ℒ_Ψ], minimal coupling, signature (−,+,+,+),
natural units, 8πG = 1, m = 1, λ = 0.5.
Metric: ds² = −dt² + a(θ,t)²[A(θ,t)²dφ² + dθ²] + b(θ,t)²dz², A dynamical, z open.

**Initial data (approved, from SFM-1B):** ε = 0.2, real scalar, H_a0 = 5.0.
b = 1 + 0.2 sin²θ, ρ ∈ [1.0, 1.774], H_a ∈ [3.82, 7.93], H_b ∈ [−3.84, −1.36],
residuals ~1e-6, pole regularity ~1e-9.

**Evolution system (SFM-1C, unchanged):** (Z), (T1), (T2), Klein–Gordon, with
(H),(M) propagating by the derived system. (D) is the (φφ) evolution equation
for A, not a constraint. Evolution matrix det = −2/(A·a·b) ≠ 0.

**Numerics:** method of lines, cell-centred θ grid, 4th-order central differences
with even-extension ghost cells, A = sinθ·F with F the stored smooth variable,
RK4, adaptive CFL dt = min(0.2·h·min(a), 0.005), output every 0.01.
Resolutions: N = 200 (h = 0.0157, 219 steps) and N = 400 (h = 0.00785, 320 steps).
Interval: t ∈ [0, 1.0]. Both runs: stop_reason "completed interval".

**Corrections preserved from SFM-1C:** (1) the first G^z_z closed form was wrong
(omitted dynamical-A terms −Ä/A − 3H_aH_A); the corrected form is used.
(2) The KG check is FINITE-DIFFERENCE evidence only — the symbolic
simplification timed out, not a completed symbolic verification.

## 1. Evolution existence — REGULAR over [0, 1.0]

No breakdown at either resolution. a ∈ [1.0, 6.521], b ∈ [0.6695, 1.613],
F ∈ [0.795, 1.000] — all nonzero and finite. H_A ∈ [−0.0088, 0.0003].
K ∈ [0.488, 2.562], K₂ ∈ [0.026, 2.200]. Pole regularity preserved:
polar C_H max 6.49e-7, polar C_M max 2.01e-7 (N=400, over history,
at/below initial values).

## 2. Constraint preservation — residuals decay from initial values

N=400 over the full history: max|C_H| = 6.49e-7 (at t = 0) → 2.8e-8 at t = 1;
max|C_M| = 3.77e-7 (at t = 0) → 4.5e-8 at t = 1. D residual ≤ 9.1e-15
throughout. N=200: max|C_H| = 6.61e-7; max|C_M| = 1.60e-6, polar-dominated,
interior 3.87e-7.
Propagation check vs the SFM-1C derived system (predicted rates ≤ 1.09e-5 (H),
≤ 3.63e-6 (M)): the integrated check over [0, 0.1] agrees to 4.2e-7 (H) and
1.0e-7 (M) — within the ~1e-6 spatial-FD noise floor in C. A pointwise FD
check agrees within 7% at t = 0.01 and degrades later as the signal falls below
that noise floor; the discrepancy is Δt-independent and grows with t, the
signature of spatial-FD noise in C amplified by time-differencing, not a
propagation failure. The direct evidence is decisive: residuals decay, no O(1)
growth — unlike (D) in SFM-1B, whose rate was O(1).

## 3. Numerical convergence — profile agreement ~1e-6

Final profiles at t = 1, max |N=200 − N=400|: a 1.0e-6 (rel 1.5e-7),
F 2.0e-7, b 1.2e-7, H_a 8.3e-8, H_A 9.0e-8, H_b 7.8e-8, ρ 3.0e-8,
ρ̇ 7.3e-9. Diagnostic scalars agree to ≤ 8e-5 absolute in min/max over history;
those differences are grid-sampling effects at the pole-adjacent extremum
(a_min at θ → 0): interpolated minima agree to 4.4e-8. H_a mean agrees to
3.1e-8, H_b mean to 1.5e-8. KG spatial check 4.66e-8 (N=200) vs 2.94e-9
(N=400), ratio ~16 — clean 4th-order. C_M polar max 1.6e-6 vs 2.0e-7, ratio ~8.

## 4. Matter consistency — KG finite-difference only

KG spatial residual (divergence-form vs closed-form operator, interior only):
max 4.66e-8 (N=200), 2.94e-9 (N=400) vs scale ~0.55. This is FD evidence
only, explicitly NOT symbolic proof; the SFM-1C KG limitation stands.
ρ: [1.0, 1.774] → [0.700, 1.055] at t = 1. ρ_Ψ max: 5.62 (t ≈ 0) → 2.04
(t = 1). Pressures at t = 1: T^θ_θ = T^φ_φ = 0.812 max (anisotropy
2|Ψ′|²/a² small at large a). φ stays 0 exactly (real scalar preserved).

## 5. Physical outcome — section expands, transverse direction bounces

Section a: monotonic expansion over [0, 1], 1 → 4.45–6.52; H_a mean 6.10 → 0.79;
H_a min over history 0.685 > 0 — NO turnaround in the section within the
interval. H_a·t rises 0.32 (t = 0.1) → 0.79 (t = 1.0): decelerating expansion,
still expanding; no asymptotic state established within the interval.
Transverse b: BOUNCE. H_b mean crosses zero at t ≈ 0.34; b_min bottoms at
0.6695 at t ≈ 0.60, then expands to 0.705–1.613 at t = 1; H_b mean +0.48 at
t = 1. Shape A: nearly static — F ∈ [0.795, 1.000], H_A ∈ [−0.0088, 0.0003];
the section's shape changes <1% in F while a grows 4–6×. Curvature dilutes:
K₂ 2.20 → 0.026 (min). No singularity within [0, 1]; no bounce in a.

## Verdict

The specified initial data (ε = 0.2, real scalar, H_a0 = 5.0) generate a
REGULAR SOLUTION of the closed SFM equations over the tested interval
[0, 1.0], with controlled constraint drift (residuals decaying from ~1e-6
initial values) and numerical convergence (profile agreement ~1e-6).
This does NOT yet establish global regularity, stability to general
perturbations, a realistic cosmological history, or observational agreement.
Verdict limited to the interval actually evolved.

Files: `sfm1d_evolution.py` (550 lines), `sfm1d_results.json`, `sfm1d-evolution.md`.
SFM-1A/1B/1C files untouched. No GitHub push.
