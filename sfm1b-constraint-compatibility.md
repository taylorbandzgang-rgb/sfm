# SFM-1B — Nonconstant Transverse Initial-Data and Constraint Compatibility Audit

SFM-1: scalar field matter on the spherical SR&CT universe. Separate program;
SR&CT and BTR-1 records untouched; SFM-1A files unchanged. Audit only: no
evolution runs, no added interactions, no action change, no matter-model change.
Expansion from rest kept separate throughout.

## 1. Ansatz and construction

Action S = ∫d⁴x√−g[R/2 + ℒ_Ψ], minimal coupling, (−,+,+,+), 8πG = 1, m = 1,
λ = 0.5. Metric ds² = −dt² + a²[A²dφ² + dθ²] + b²dz², A = sinθ(1 − 0.2 sin²θ).
Initial slice t = 0 with a(θ,0) ≡ 1 (stated). Free data: b(θ) = 1 + ε sin²θ,
φ(θ) = φ₁ sin²θ, ρ̇ = r₁ sin²θ, φ̇ = w₀ sin²θ, and H_a(0) = H_a0. Solved:
ρ(θ) from (D) (RK4, ρ(0) = 1); (H_a, H_b) from the coupled (M)+(H) system,
a DAE whose 2×2 coefficient matrix has determinant −H_b. Grid: uniform θ,
N = 4001. 22 runs: ε ∈ {0, 0.1, 0.2, 0.3, 0.5}, H_a0 ∈ {−2, −1, −0.5, 0.5,
1, 2, 3, 4, 5, 6, 8, 10}, r₁ ∈ {0, 0.3, 1.0}, real and phase (φ₁ = 0.1,
w₀ = 0.5) cases.

## 2. Decision — VALID INITIAL-DATA CONSTRUCTION(S) FOUND

7 of 22 runs are regular, nonconstant-b solutions of (H)+(M)+(D) with
independently verified residuals ~10⁻⁶ and pole regularity ~10⁻⁹. This is
a valid initial-data construction — NOT yet a cosmological solution.

Representative (ε = 0.2, real, H_a0 = 5.0): R_H = 6.4e-07, R_M = 9.1e-07,
R_D = 9.1e-08 (scales 4.22 / 3.83 / 0.33); pole derivatives ≤ 2e-09;
b = 1 + 0.2 sin²θ; ρ: 1.0 → 1.774; H_a: 3.82 → 7.93; H_b: −3.84 → −1.36;
min|H_b| = 1.36. Phase cases (H_a0 = 5, 6) also valid: R_H = 8.2e-07,
R_M ≈ 1e-06, R_D = 1.2e-07. Control (ε = 0, H_a0 = 3.0): R_H = 1.1e-06,
R_M = 2.8e-13, R_D = 0. (D) requires |Ψ′|² ≥ 0 everywhere (min −0.0,
max 0.167 for ε = 0.2); the scalar gradient needed is positive and smooth.

## 3. DAE singular surface — 15 of 22 runs stop there

The (M)+(H) system is singular where H_b = 0. Crossing requires
S_H′ = 2H_a(−2S_m + (b′/b)H_a) at the crossing; generically false, so the
surface is a genuine obstruction for the trajectory, not a solver failure.
Stop points θ_stop ∈ [0.50, 3.04]. Verified analytically in the control
(b ≡ 1): (M) forces H_a + H_b = const = C, and (H) then requires
H_a² − 2CH_a + S_H = 0, whose discriminant 4(C² − S_H) goes negative when
S_H exceeds C² (control H_a0 = 1: C = 0.025, max S_H = 0.84). Completed
runs are those with H_a0 large enough that H_b stays away from zero
(min|H_b| ≥ 0.98). A sign-change detector catches crossings between grid
points; two early runs that blundered through the surface (R_H = 2.1, 4.1)
were discarded as integration artifacts, not results.

## 4. Propagation — (H),(M) propagate; (D) does not

Rates from the evolution equations (Z), (T1), (T2), KG evaluated at t = 0;
no time-stepping. (H) and (M) propagate in the real-scalar runs
(Ċ_H, Ċ_M ≲ 3.4e-05 absolute, relative < 1e-4). In the phase runs (M) shows a small genuine drift
(Ċ_M = 2.7e-02, relative 4.3e-04), consistent with (D) non-propagation
feeding into (M) via Bianchi. (D) propagates in 0/22 runs: Ċ_D = 2.35
(control) to 8.41 (H_a0 = 10); it grows with H_a0 and never approaches
zero in the scan. (T1)/(T2) cross-check: Ḣ_b agrees to ≤ 9.1e-08, as
expected given (D) holds at t = 0.

Taylor-step verification (independent method): advance the t = 0 data by δ
and finite-difference the residuals. Control: formula Ċ_D = 2.352 vs
2.351/2.352 (δ = 1e-4/5e-5); main H_a0 = 5.0: 4.079 vs 4.073/4.079;
phase H_a0 = 5.0: Ċ_H 4.25e-02 vs 3.13e-02/3.51e-02, Ċ_M 2.66e-02 vs
4.23e-02/3.38e-02, Ċ_D 3.667 vs 3.609/3.614. Ċ_H/Ċ_M finite differences
halve with δ (tending to ~0 in real runs); Ċ_D stays constant. The
(D) non-propagation is confirmed, not a formula error.

## 5. Interpretation

(D) is the difference of the (θθ) and (φφ) Einstein equations, not a
Bianchi-propagated constraint: the Bianchi identities govern (H) and (M)
only. (D) contains no second time derivatives, so it must hold at every
instant for the evolution to satisfy both (T1) and (T2); its preservation
is an additional requirement on the ansatz. The fixed-A ansatz is
therefore not dynamically closed for θ-dependent data: a consistent
evolution would require a dynamical A(θ,t) (third scale factor, with (T2)
as its evolution equation) or initial data with Ċ_D = 0 (not found in
this scan). For homogeneous data (D) is trivially 0 = 0, consistent with
R3 closing. This is a finding about evolution within the stated ansatz,
not a failure of the initial data above.

## 6. Limits of this audit

Stated ansatz only: a(θ,0) ≡ 1, b = 1 + ε sin²θ, φ = φ₁ sin²θ,
ρ̇ = r₁ sin²θ, φ̇ = w₀ sin²θ, ρ(0) = 1, H_a0 as listed. No evolution was
run; no claim is made about any cosmological solution, stability, or
observational viability. Expansion from rest remains a separate branch.

Files: `sfm1b_constraint_compatibility.py`, `sfm1b_results.json`.
No push to GitHub.
