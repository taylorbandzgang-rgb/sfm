# SFM-1A — Action, Stress-Energy, and Constraint Audit
SFM-1: scalar field matter on the spherical SR&CT universe. Separate program; SR&CT and BTR-1 records untouched. Strictly analytical: no numerical evolution, no added interactions. The scalar IS the matter sector (the string matter is not added alongside it).
## 1. Action (Task 1)
Metric: ds² = −dt² + a(θ,t)²[A(θ)²dφ² + dθ²] + b(θ,t)²dz², A(θ) = sinθ(1 − 0.2 sin²θ), z open. Signature (−,+,+,+), 8πG = 1.
S = ∫d⁴x √−g [ R/2 + ℒ_Ψ ], ℒ_Ψ = −g^μν ∂_μΨ*∂_νΨ − m²|Ψ|² − (λ/2)|Ψ|⁴.
MINIMAL coupling (no ξℛ|Ψ|² term). Boundary terms: Gibbons–Hawking–York for gravity; none needed for the scalar with Dirichlet data. Checks use m = 1, λ = 0.5, stated ranges m² ≥ 0, λ > 0.
## 2. Stress-energy (Task 2)
Variational derivation (SymPy), T_μν = −(2/√−g) δS/δg^μν: T_μν = ∂_μΨ*∂_νΨ + ∂_νΨ*∂_μΨ + g_μν ℒ. Cross-check: −T^t_t = H = |Ψ̇|² + |∇Ψ|² + V ≥ 0 exactly (residual 0).
BTR-1 CORRECTION (recorded here; BTR-1 files untouched): BTR-1 stated T_μν = … − g_μνℒ, the WRONG SIGN on the metric term, giving −T^t_t = 3|Ψ̇|² − |∇Ψ|² − V. Correct T_tt = 10.75 = H for BTR-1's plane wave (m = 1, λ = 0.5, ρ₀ = 1, k = 2, ω² = 5.5, ℒ = 0.25), not 11.25. BTR-1's EOM/current/phase-identity results are unaffected.
Components: ρ_Ψ = |Ψ̇|² + |Ψ′|²/a² + V, T^t_t = −ρ_Ψ; T^θ_θ = 2|Ψ′|²/a² + ℒ, T^φ_φ = ℒ, T^z_z = ℒ; T^t_θ = −2 Re(Ψ̇*Ψ′) = −2(ẊX′ + ẎY′), T^t_z = T^θ_z = 0; ℒ = |Ψ̇|² − |Ψ′|²/a² − V. Anisotropy: T^θ_θ − T^φ_φ = 2|Ψ′|²/a².
Momentum-flux identity (SymPy residual 0): for Ψ = ρe^{iφ}, T^t_θ = −2(ρ̇ρ′ + ρ²φ̇φ′). Homogeneous (ρ′ = φ′ = 0) gives 0; with both temporal and angular gradients it is generically nonzero. The scalar CAN supply the momentum flux the string matter lacked (its T^t_θ = 0 identically). Whether the field equations permit the profile is Task 5, not settled by this identity.
Conservation: ∇_μT^μ_ν = +(EOM*·∂_νΨ + EOM·∂_νΨ*), EOM = □Ψ − m²Ψ − λ|Ψ|²Ψ. PLUS-sign holds (err 1.3e-14 / 2.7e-15, 20 pts, scale O(1)); minus-sign fails (17.7 / 11.3). Conservation follows from the scalar EOM + Bianchi identity.
## 3. Field equations (Tasks 3–4)
Einstein tensor for general a(θ,t), b(θ,t), direct SymPy Christoffel loop; homogeneous limit vs R3 closed forms err ≤ 1.8e-14 (30 pts); static R3-IV subcase err ≤ 3.6e-15; G^t_z = G^θ_z = 0.
Closed forms (max err, 30 pts): G^t_θ = ∂_θH_a + (ḃ′ − H_a·b′)/b, err 2.2e-16; G^t_t = −[K − Δ_A ln a]/a² + Δ_Ab/(a²b) − H_a² − 2H_aH_b, err 5.8e-15; G^z_z = −2Ḣ_a − 3H_a² − [K − Δ_A ln a]/a² (NO b-terms), err 6.8e-15; D = G^θ_θ − G^φ_φ = −[b′′ − (A′/A)b′ − 2(a′/a)b′]/(a²b) (X-fit, 200 pts, residuals 9.1e-14 / 9.5e-14). Δ_A f = f′′ + (A′/A)f′, K = −A′′/A = (11 − 9 sin²θ)/(5 − sin²θ), K₂ = [K − Δ_A ln a]/a² the section Gaussian curvature.
Field equations G^μ_ν = T^μ_ν (H_a = ȧ/a, H_b = ḃ/b, θ-dependent):
(H) [K − Δ_A ln a]/a² − Δ_Ab/(a²b) + H_a² + 2H_aH_b = ρ_Ψ
(M) ∂_θH_a + (ḃ′ − H_a·b′)/b = −2(ẊX′ + ẎY′)
(T1) −(Ḣ_a + Ḣ_b + H_a² + H_b² + H_aH_b) + (a′/a)(b′/b)/a² + (A′/A)b′/(a²b) = 2|Ψ′|²/a² + ℒ
(T2) −(Ḣ_a + Ḣ_b + H_a² + H_b² + H_aH_b) − (a′/a)(b′/b)/a² + b′′/(a²b) = ℒ
(Z) −2Ḣ_a − 3H_a² − [K − Δ_A ln a]/a² = ℒ
(D) −[b′′ − (A′/A)b′ − 2(a′/a)b′]/(a²b) = 2|Ψ′|²/a²; (tz),(θz): 0 = 0 identically.
Constraints: (H) Hamiltonian, (M) momentum, (D) anisotropy — three independent equations per θ-slice. Evolution: (Z) + (T1) [or (T2) given (D)]. Klein–Gordon: □Ψ = −Ψ̈ − (2H_a + H_b)Ψ̇ + (1/a²)[Ψ′′ + ((A′/A) + (b′/b))Ψ′], err 7.3e-15 vs Γ-based □ (the (b′/b) term is required: √−g g^θθ = Ab depends on b).
Constraint propagation: div G = 0 to finite-difference accuracy, err [9.4e-10, 1.2e-8, 0, 0] vs scale O(1) (h = 1e-4). With scalar conservation, the ADM argument gives propagation: if (H), (M), (D) hold at one instant and (Z), (T1) hold, the constraints hold for all time.
## 4. Frozen-sector audit (Task 5)
### (a) Transverse sector — CHANGED, NOT CLEARED
The R3-IV freeze chain is broken at all three links by scalar sources: (M) sourced by T^t_θ (no longer forces ḃ′ = H_a·b′); (D) sourced by 2|Ψ′|²/a² (no longer forces b′ = C(t)·A(θ)); (H) relates Δ_Ab/b to the dynamical ρ_Ψ (no longer a fixed profile). b′ = 0 is NOT forced.
D-link exhibit (a = 1, b = 1 + 0.2 sin²θ, 400-pt grid): (D) requires |Ψ′|² ≥ 0 everywhere (min 4.8e-05, max 0.167), and b′ is NOT of the frozen form C·A (least-squares fit residual 0.20, best C ≈ 0). Momentum link: with φ̇ = 0, T^t_θ = −2ρ̇ρ′ takes any prescribed value pointwise. No consistent nonconstant-b solution is demonstrated here (see S1).
### (b) Expansion from rest — NO EXPANSION FROM REST DEMONSTRATED
(i) Homogeneous-scalar inconsistency: (Z) with homogeneous a requires K/a² + ℒ θ-independent, but K varies (0.500 → 2.199, variation 1.699 ≠ 0). NO homogeneous-scalar solution exists, static or expanding; the scalar MUST carry angular dependence (or a must). (ii) Integral identity: ∫₀^π Δ_Ab·A dθ = 0 (−8.2e-06 numerically) while ∫b·A dθ = 1.957 > 0, so Δ_Ab/b cannot be a nonzero constant in θ. (iii) At-rest proof (homogeneous a): (Z) gives 2Ḣ_a = ρ_Ψ − K/a²; (H) gives Δ_Ab/b = −2a²Ḣ_a, constant in θ; the integral identity forces Ḣ_a = 0 and Δ_Ab = 0 (hence b constant); then (D) gives |Ψ′|² = 0, so Ψ is homogeneous and ρ_Ψ = V(|Ψ|); but (Z)+(H) require ρ_Ψ = K(θ)/a², which varies — CONTRADICTION. Also Ḧ_a = 0 at rest (K̇₂ = 0 since (ln a)˙ = H_a = 0; ℒ̇ = 0 since Ψ̇ = 0). No-rest-data scan: min over ρ₀ of max_θ|V(ρ₀) − K(θ)| = 0.857 > 0 (best ρ₀ = 1.03, V = 1.342). Rest data does not exist in the homogeneous-a sector. Rest data with θ-dependent a is a separate PDE question, open.
### (c) Escape costs
Nonzero initial expansion requires H_a(0) ≠ 0 as initial data AND the tracking condition K/a² + ℒ = const in θ (a tuned scalar profile, not a generic one). Tuned profile: (Z) forces ℒ to track −K/a² up to a θ-independent constant (with homogeneous a); the profile is data, not derived. Additional postulate: none introduced.
## 5. Limits (Task 6)
Ψ → 0 term by term: every T component scales as ε² and vanishes (|T^t_t| 4.47 → 0.0446 → 0.000446 for ε = 1, 0.1, 0.01). The equations then become G = 0 (vacuum), NOT SR&CT.
SR&CT recovery is an actual equation-level limit: (i) the geometric side is identical — derived G closed forms restricted to a = a(t), b = b(θ,t) match R3-IV (err ≤ 5.2e-14, 30 pts); (ii) substituting the string matter (T^t_t = T^z_z = −K/a², T^θ_θ = T^φ_φ = 0, T^t_θ = 0) into the SFM-1A equations reproduces the R3/R3-IV system term by term (residuals ≤ 9.1e-14, 30 pts): (H) Δ_Ab/b = a²(H_a² + 2H_aH_b); (M) ḃ′ = H_a·b′; (D) b′′ = (A′/A)b′; (Z) 2Ḣ_a + 3H_a² = 0.
Isotropic/flat limits: there is NO S³-FRW limit of this geometry (S² × ℝ, not S³). Kantowski–Sachs (a = b, A = sinθ, Ψ = Ψ(t)): (T1) − (Z) geometric difference is K₂ = 1/a², matter difference 0 — mismatch 0.25 at a = 2; the homogeneous scalar is inconsistent there too and requires 2|Ψ′|²/a² = K₂. Flat limit: K₂ → 0 as a → ∞ (1.842 / 0.0184 / 0.000184 at a = 1 / 10 / 100); the equations reduce to the Minkowski scalar system.
## Safeguards
S1: A nonzero T^t_θ is NOT proof that a dynamically consistent angular profile exists. Still needed: a solution of the coupled constraint PDE system (H)+(M)+(D) for (a, b, Ψ) at an instant; constraint propagation in the θ-dependent setting (ingredients verified); the scalar EOM solved consistently with the evolving geometry (KG form verified, solution not constructed); pole regularity (Ψ′, b′, a′ vanishing appropriately at θ = 0, π where A = 0); the tracking condition K/a² + ℒ = const in θ and the global balance from (H).
S2: A changed expansion equation is NOT proof that expansion can begin from rest. The initial-value problem was checked explicitly: at rest with homogeneous a, Ḣ_a = Ḧ_a = 0 are proved, and rest data does not exist in that sector (scan 0.857 > 0).
S3: SR&CT recovery is equation-level, not verbal: Ψ → 0 gives vacuum (ε² scaling); the geometric side matches R3-IV (≤ 5.2e-14); the string-matter substitution reproduces R3/R3-IV term by term (≤ 9.1e-14).
## Central question
Does the scalar change the constraint structure, or does it merely provide another source that the old constraints still restrict? The scalar GENUINELY CHANGES the constraint structure: all three links of the R3-IV freeze chain are sourced, so the old constraints do not restrict the new source the way they restricted the string matter. BUT the changed structure does not by itself deliver expansion from rest or a demonstrated nonconstant-b solution: the new constraints impose their own conditions (tracking, global balance, rest-data impossibility in the homogeneous-a sector). The scalar opens the question; it does not answer it.
## Verdicts
1. ACTION CONSISTENCY: CONSISTENT — minimal coupling, healthy kinetic sign, BTR-1 T-sign correction recorded.
2. CONSTRAINT CLOSURE: CLOSES — constraints (H), (M), (D) identified and independent; propagation via Bianchi identity (verified numerically) plus scalar conservation (verified symbolically and numerically).
3. TRANSVERSE-SECTOR STATUS: CHANGED, NOT CLEARED — R3-IV freeze chain broken at all three links by scalar sources; b′ = 0 not forced; no consistent nonconstant-b solution demonstrated.
4. EXPANSION-FROM-REST STATUS: NO EXPANSION FROM REST DEMONSTRATED — homogeneous-scalar route inconsistent; at rest with homogeneous a, Ḣ_a = Ḧ_a = 0 proved and rest data does not exist; θ-dependent-a rest data open.
Files: `sfm1a_action_audit.py`, `sfm1a_results.json`, `sfm1a_partA_raw.json` (raw Einstein components). No push to GitHub.
