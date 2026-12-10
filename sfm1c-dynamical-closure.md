# SFM-1C — Dynamical Closure Audit

**Verdict: DYNAMICALLY CLOSED — EVOLUTION TEST AUTHORIZED.**
Evolution may now be tested from the SFM-1B initial data (ε = 0.2, real, H_a0 = 5.0).

## Stated background

Action S = ∫d⁴x√−g[R/2 + ℒ_Ψ], minimal coupling, signature (−,+,+,+),
natural units, 8πG = 1, m = 1, λ = 0.5.
Metric ds² = −dt² + a(θ,t)²[A(θ,t)²dφ² + dθ²] + b(θ,t)²dz², z open.
A is dynamical here: A = A(θ,t). Corrected stress-energy
T_μν = ∇_μΨ*∇_νΨ + ∇_νΨ*∇_μΨ + g_μνℒ (SFM-1A correction to BTR-1).
Rates H_a = ȧ/a, H_A = Ȧ/A, H_b = ḃ/b; K = −A′′/A; Δ_A f = f′′ + (A′/A)f′; K₂ = [K − Δ_A ln a]/a².

## Part A — second-derivative structure (symbolic, direct SymPy)

G^t_t and G^t_θ contain no second time derivatives (constraints).
G^t_z = G^θ_z = 0 exactly. Evolution matrix M, rows (G^θ_θ, G^φ_φ,
G^z_z), cols (ä, Ä, b̈): G^θ_θ = (−1/a, −1/A, −1/b);
G^φ_φ = (−1/a, 0, −1/b); G^z_z = (−2/a, −1/A, 0).
**det M = −2/(A·a·b) ≠ 0** for a, A, b > 0: the three evolution equations
solve uniquely for (ä, Ä, b̈). (D) = G^θ_θ − G^φ_φ carries Ä with
coefficient −1/A (att and btt coefficients 0).

## Part B/B2 — closed forms (verified to ~1e-15 vs symbolic G)

- G^t_t = −[K − Δ_A ln a]/a² + Δ_Ab/(a²b) − (H_a² + H_aH_A + 2H_aH_b + H_AH_b). Err 8.9e-16.
- G^t_θ = ∂_θ(H_a+H_b+H_A) + (H_b−H_a)(b′/b) + H_A(a′/a + A′/A).
  Least-squares fit coeffs all 1, resid 6.7e-15.
- (Z) G^z_z = −2ä/a − Ä/A − H_a² − 3H_aH_A − K₂. Err 3.6e-15.
- (T1) G^θ_θ = −ä/a − Ä/A − b̈/b − (H_aH_b + H_AH_b + 2H_AH_a) + [(a′/a)+(A′/A)](b′/b)/a². Err 1.1e-15.
- (T2) G^φ_φ = −ä/a − b̈/b − H_aH_b − (a′/a)(b′/b)/a² + b′′/(a²b).
  Err 8.9e-16.
- (D) = (T1)−(T2): −Ä/A − [b′′ − (A′/A)b′ − 2(a′/a)b′]/(a²b) − H_A(H_b + 2H_a) = 2|Ψ′|²/a². Err 3.6e-15.
- □Ψ = −Ψ̈ − (2H_a+H_A+H_b)Ψ̇ + (1/a²)[Ψ′′ + ((A′/A)+(b′/b))Ψ′].
  Divergence check 5.75e-05 vs scale 0.55 (FD, interior only).
  Fixed-A limit recovers the SFM-1A closed forms to ≤ 5.3e-15.
- ∇_μT^μ_ν = EOM·∂_νΨ + c.c.: 8.4e-05 (ν=t), 3.4e-04 (ν=θ) vs scale
  0.96 (FD). ∇_μG^μ_ν = 0: 5.95e-04, 2.58e-04 vs G scale 1.32 (FD).

## Part C — propagation conditions (derived, symbolic, remainders 0)

With C_H = G^t_t − T^t_t, C_M = G^t_θ − T^t_θ, E_1 = G^θ_θ − T^θ_θ,
E_2 = G^φ_φ − T^φ_φ, E_Z = G^z_z − T^z_z, the contracted Bianchi
identities give exactly:
∂_tC_H = −(2H_a+H_A+H_b)C_H + (b′/(a²b) + A′/(Aa²))C_M + (1/a²)∂_θC_M
  + H_aE_1 + (H_a+H_A)E_2 + H_bE_Z.
∂_tC_M = −(2H_a+H_A+H_b)C_M − (b′/b + a′/a + A′/A)E_1
  + (a′/a + A′/A)E_2 + (b′/b)E_Z − ∂_θE_1.
When the evolution equations hold (E_1 = E_2 = E_Z = 0), both are
**linear homogeneous in (C_H, C_M, ∂_θC_M)**: C_H = C_M = 0 initially
implies they remain zero. **(D) has no separate propagation condition**:
with A dynamical, (D) = E_1 − E_2 is identically zero when (T1) and
(T2) are both imposed. It is the (φφ) evolution equation for A, not a
constraint to propagate. A is promoted only through (T2); no evolution
law was imposed.

## Part D/F — test against the SFM-1B representative data

Dynamical (H),(M) at H_A = 0 reduce to the SFM-1A forms:
C_H max 6.48e-07, C_M max 1.18e-06 (SFM-1B: 6.4e-07, 9.1e-07).
Evolution solve (u = ä/a, v = Ä/A, w = b̈/b): min |det M| interior
2.08; evolution residual max 1.7e-14; v from the raw solve vs the
closed-form v_D agree to 3.7e-15. u ∈ [−30.38, −5.58],
w ∈ [16.78, 63.19], v ∈ [−8.9e-16, 9.1e-08]. v ≈ 0 at t = 0 because
the SFM-1B data satisfy (D) with H_A = 0, so (D) gives Ä = 0
initially; A acquires nonzero Ä as the other fields evolve.
Propagation-equation RHS at the data: |Ċ_H| ≤ 1.69e-05, |Ċ_M| ≤ 5.63e-06
— proportional to the residuals, not O(1). Taylor-step finite differences
halve with δ (C_H: 1.16 → 0.59; C_M: 0.078 → 0.048 for δ = 1e-4 → 5e-5),
tending to 0: consistent with the above but not resolving the ~1e-5 rates.

## Part E — DAE compatibility (dynamical A)

(H) gives H_b = (S_H − H_a² − H_aH_A)/(2H_a + H_A); denominator
2H_a + H_A, min 7.64 at the data. Differentiating (H) and combining
with (M) gives a 2×2 system for (H_a′, H_b′) with determinant
**−2H_b** (symbolic; numeric check det + 2H_b max 4.4e-15) — the
same singular surface H_b = 0 as SFM-1B, up to row scaling.
Generalized crossing condition at H_b = 0: R2 = (2H_a + H_A)R1, reducing
to SFM-1B's S_H′ = 2H_a(−2S_m + (b′/b)H_a) at H_A = 0. H_b = 0 remains an
initial-data construction obstruction, not an evolution obstruction.

## Pole regularity

For generic regular data (A = sinθ·F, F smooth, F ≠ 0 at the poles),
v = Ä/A tends to finite limits: −0.018044 at θ = 0, +0.022053 at θ = π
(symbolic; numeric at θ = 0.001 is −0.018044). K₂ is likewise finite;
Ä = v·A → 0 at the poles. At the SFM-1B data, v → 0 at both poles.

## What the SFM-1B obstruction was, and its scope

SFM-1B found Ċ_D = 2.35–8.41 (O(1)) with A fixed: (D) was imposed as a
constraint on data while (T1) alone evolved the θθ sector, so (D) was
the difference of two evolution equations, not a Bianchi-propagated
constraint. Promoting A resolves it: (D) becomes the (φφ) evolution
equation determining Ä/A, and no separate (D) constraint remains to
propagate. No change to the action, metric conventions, or matter
content; only the restriction A = A(θ) is lifted. The evolution system
is (Z), (T1), (T2), and Klein–Gordon, with (H) and (M) propagating by Part C.

## Caveats

- The Taylor-step check is consistent with but does not resolve the
  ~1e-5 propagation rates: O(δ) truncation from first-order rate
  advancement swamps the signal, and θ-FD noise ~1e-6 in C sets the
  floor. The propagation verification rests on the exact symbolic
  derivation (Part C, remainders 0), the machine-precision evolution
  solve (1.7e-14), and the ~1e-6 initial residuals.
- The Bianchi numerical residual (6e-4) is finite-difference truncation
  (h² scaling; the same machinery improved 0.0049 → 5.75e-05 on the
  edge-order fix). The substantive check is the closed forms matching
  the symbolic Einstein tensor to ~1e-15.

## Files

- `sfm1c_dynamical_closure.py` — all parts, runs clean (~107 s)
- `sfm1c_results.json` — every number above, saved by the script
- `sfm1c_partA_raw.json` — raw symbolic Einstein-tensor components
