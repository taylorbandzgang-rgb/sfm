# Scalar Field Matter on a Spherical Universe

## SFM-1: Action, Constraints, Dynamical Closure, and Evolution

**DRAFT — current as of December 10, 2026. Not peer-reviewed. Not published.**

**Status:** SFM-1A (action and constraint audit), SFM-1B (initial-data audit),
SFM-1C (dynamical closure audit), and SFM-1D (authorized initial-data
evolution test) are complete. The SFM-1D verdict is limited to the interval
actually evolved, t ∈ [0, 1.0].

**Authors:** Domenic Lipoma, with Muse as research assistant.

---

## Abstract

We study a minimally coupled complex scalar field as the matter sector of a
spherical-section universe with metric
ds² = −dt² + a(θ,t)²[A(θ,t)²dφ² + dθ²] + b(θ,t)²dz²,
where the section is a two-sphere with a deformed profile and z is an open
direction. The program, SFM-1, is separate from SR&CT: its scalar matter is
a distinct matter model from SR&CT's string source, and results here do not
retroactively close the SR&CT matter-sector problem. We derive the action,
stress-energy tensor, and complete constraint algebra (SFM-1A); we construct
regular nonconstant-b initial data satisfying all three constraints
(SFM-1B); we show the fixed-A ansatz is not dynamically closed, and that
promoting A(θ,t) to a dynamical variable closes the evolution system with
(D) becoming the (φφ) evolution equation rather than a constraint
(SFM-1C); and we evolve the authorized initial data (ε = 0.2, real scalar,
H_a0 = 5.0) at two resolutions (SFM-1D). The evolution is regular over
t ∈ [0, 1.0]: constraints decay from ~1e-6 initial values, the two
resolutions agree to ~1e-6, the section expands monotonically while the
transverse direction bounces. This establishes a regular solution over the
tested interval only. It does not establish global regularity, stability to
general perturbations, a realistic cosmological history, or observational
agreement.

---

## 1. Introduction

SFM-1 asks whether a matter sector can change the dynamical restrictions
derived for the SR&CT spherical universe — in particular the frozen
transverse direction and the expansion-from-rest obstruction. Those
restrictions were derived under a particular metric and matter prescription
(a z-string network), not as universal theorems about spherical cosmology.
SFM-1 replaces the matter sector with a minimally coupled scalar field and
asks, in order: does the scalar change the constraint structure, or merely
provide another source that the old constraints still restrict? Can valid
initial data with a nonconstant transverse scale be constructed? Does the
system close dynamically? And does the authorized initial data evolve
regularly?

The central distinction throughout is that a new source term is not
necessarily a new dynamical freedom. Each claim is earned separately:
changed constraint structure (SFM-1A) is not a demonstrated solution;
valid initial data (SFM-1B) is not a cosmological solution; dynamical
closure (SFM-1C) is not an evolution; a regular evolution over one interval
(SFM-1D) is not global regularity.

## 2. Action and field equations (SFM-1A)

**Verdict: ACTION CONSISTENT; CONSTRAINT CLOSURE CLOSES; TRANSVERSE SECTOR
CHANGED, NOT CLEARED; NO EXPANSION FROM REST DEMONSTRATED.**

### 2.1 Action and stress-energy

The action is

S = ∫ d⁴x √−g [ R/2 + ℒ_Ψ ],
ℒ_Ψ = −g^μν ∂_μΨ*∂_νΨ − m²|Ψ|² − (λ/2)|Ψ|⁴,

with minimal coupling (no ξR|Ψ|² term), signature (−,+,+,+), natural
units, 8πG = 1. Checks use m = 1, λ = 0.5, with stated ranges m² ≥ 0,
λ > 0. The Gibbons–Hawking–York boundary term is included for gravity.

The variational stress-energy tensor is

T_μν = ∂_μΨ*∂_νΨ + ∂_νΨ*∂_μΨ + g_μν ℒ,

with cross-check −T^t_t = H = |Ψ̇|² + |∇Ψ|² + V ≥ 0 exactly
(SymPy residual 0). The correct sign on the metric term is +g_μνℒ; see
Appendix A for the correction to the form stated in BTR-1.

Components: ρ_Ψ = |Ψ̇|² + |Ψ′|²/a² + V, T^t_t = −ρ_Ψ;
T^θ_θ = 2|Ψ′|²/a² + ℒ, T^φ_φ = ℒ, T^z_z = ℒ;
T^t_θ = −2 Re(Ψ̇*Ψ′) = −2(ẊX′ + ẎY′), T^t_z = T^θ_z = 0;
ℒ = |Ψ̇|² − |Ψ′|²/a² − V. Anisotropy:
T^θ_θ − T^φ_φ = 2|Ψ′|²/a².

Key identity (SymPy residual 0): for Ψ = ρe^{iφ},

T^t_θ = −2(ρ̇ρ′ + ρ²φ̇φ′).

The scalar can supply momentum flux: homogeneous (ρ′ = φ′ = 0) gives 0,
but with both temporal and angular gradients it is generically nonzero.
The string matter of SR&CT has T^t_θ = 0 identically. Whether the field
equations permit the profile is a separate question, settled only by the
constraint audits below.

Conservation: ∇_μT^μ_ν = +(EOM*·∂_νΨ + EOM·∂_νΨ*), with
EOM = □Ψ − m²Ψ − λ|Ψ|²Ψ (error ~1e-14 over 20 points, scale O(1);
the minus-sign form fails at 17.7 / 11.3). Conservation follows from the
scalar equation of motion plus the Bianchi identity.

### 2.2 Field equations

With H_a = ȧ/a, H_b = ḃ/b, K = −A′′/A = (11 − 9 sin²θ)/(5 − sin²θ),
Δ_A f = f′′ + (A′/A)f′, K₂ = [K − Δ_A ln a]/a², the field equations
G^μ_ν = T^μ_ν are:

- (H) [K − Δ_A ln a]/a² − Δ_Ab/(a²b) + H_a² + 2H_aH_b = ρ_Ψ
- (M) ∂_θH_a + (ḃ′ − H_a b′)/b = −2(ẊX′ + ẎY′)
- (T1) −(Ḣ_a + Ḣ_b + H_a² + H_b² + H_aH_b) + (a′/a)(b′/b)/a² + (A′/A)b′/(a²b) = 2|Ψ′|²/a² + ℒ
- (T2) −(Ḣ_a + Ḣ_b + H_a² + H_b² + H_aH_b) − (a′/a)(b′/b)/a² + b′′/(a²b) = ℒ
- (Z) −2Ḣ_a − 3H_a² − [K − Δ_A ln a]/a² = ℒ
- (D) −[b′′ − (A′/A)b′ − 2(a′/a)b′]/(a²b) = 2|Ψ′|²/a²

with (tz), (θz): 0 = 0 identically. G^t_z = G^θ_z = 0. Closed forms were
verified against direct SymPy Christoffel computation to ≤ 1.8e-14
(homogeneous limit vs R3) and ≤ 3.6e-15 (static R3-IV subcase). G^z_z has
no b-terms, as in R3-IV.

Constraints: (H) Hamiltonian, (M) momentum, (D) anisotropy — three
independent equations per θ-slice. Evolution: (Z) + (T1) [or (T2) given
(D)]. Klein–Gordon:
□Ψ = −Ψ̈ − (2H_a + H_b)Ψ̇ + (1/a²)[Ψ′′ + ((A′/A) + (b′/b))Ψ′],
verified to 7.3e-15 against the Γ-based □ (the (b′/b) term is required,
since √−g g^θθ = Ab depends on b).

Constraint propagation: div G = 0 to finite-difference accuracy, max
1.19e-8 vs scale O(1) (h = 1e-4). With scalar conservation, the ADM
argument gives propagation: if (H), (M), (D) hold at one instant and
(Z), (T1) hold, the constraints hold for all time — within the fixed-A
ansatz, subject to the SFM-1B finding in §3.

### 2.3 Transverse sector: changed, not cleared

The R3-IV freeze chain is broken at all three links by scalar sources:
(M) is sourced by T^t_θ (no longer forces ḃ′ = H_a·b′); (D) is sourced
by 2|Ψ′|²/a² (no longer forces b′ = C(t)·A(θ)); (H) relates Δ_Ab/b to
the dynamical ρ_Ψ (no longer a fixed profile). b′ = 0 is NOT forced.
Exhibit (a = 1, b = 1 + 0.2 sin²θ, 400-point grid): (D) requires
|Ψ′|² ≥ 0 everywhere (min 4.8e-05, max 0.167), and b′ is not of the
frozen form C·A (least-squares fit residual 0.20, best C ≈ 0). With
φ̇ = 0, T^t_θ = −2ρ̇ρ′ takes any prescribed value pointwise.

But no consistent nonconstant-b solution is demonstrated at this stage:
a nonzero T^t_θ is not proof that a dynamically consistent angular
profile exists. That requires a solution of the coupled constraint
system (H)+(M)+(D), which is SFM-1B.

### 2.4 Expansion from rest: not demonstrated

(i) Homogeneous-scalar inconsistency: (Z) with homogeneous a requires
K/a² + ℒ to be θ-independent, but K varies 0.500 → 2.199 (variation
1.699 ≠ 0). No homogeneous-scalar solution exists, static or expanding;
the scalar must carry angular dependence (or a must). (ii) Integral
identity: ∫₀^π Δ_Ab·A dθ = 0 (−8.2e-06 numerically) while
∫b·A dθ = 1.957 > 0, so Δ_Ab/b cannot be a nonzero constant in θ.
(iii) At-rest proof (homogeneous a): (Z) gives 2Ḣ_a = ρ_Ψ − K/a²; (H)
gives Δ_Ab/b = −2a²Ḣ_a, constant in θ; the integral identity forces
Ḣ_a = 0 and Δ_Ab = 0 (hence b constant); then (D) gives |Ψ′|² = 0, so
Ψ is homogeneous and ρ_Ψ = V(|Ψ|); but (Z)+(H) require ρ_Ψ = K(θ)/a²,
which varies — contradiction. Also Ḧ_a = 0 at rest (K̇₂ = 0 since
(ln a)˙ = H_a = 0; ℒ̇ = 0 since Ψ̇ = 0). No-rest-data scan: min over ρ₀
of max_θ|V(ρ₀) − K(θ)| = 0.857 > 0 (best ρ₀ = 1.03, V = 1.342). Rest
data does not exist in the homogeneous-a sector. Rest data with
θ-dependent a is a separate PDE question, open.

Nonzero initial expansion requires H_a(0) ≠ 0 as initial data AND the
tracking condition K/a² + ℒ = const in θ (a tuned scalar profile, not a
generic one). The profile is data, not derived.

### 2.5 Limits

Ψ → 0 term by term: every T component scales as ε² and vanishes
(|T^t_t| 4.47 → 0.0446 → 0.000446 for ε = 1, 0.1, 0.01). The equations
then become G = 0 (vacuum), NOT SR&CT. SR&CT recovery is an
equation-level limit: the geometric side is identical to R3-IV
(err ≤ 5.2e-14), and substituting the string matter
(T^t_t = T^z_z = −K/a², T^θ_θ = T^φ_φ = 0, T^t_θ = 0) into the SFM-1A
equations reproduces the R3/R3-IV system term by term
(residuals ≤ 9.1e-14). There is no S³-FRW limit of this geometry
(S² × ℝ, not S³). Flat limit: K₂ → 0 as a → ∞ (1.842 / 0.0184 /
0.000184 at a = 1 / 10 / 100); the equations reduce to the Minkowski
scalar system.

## 3. Initial data (SFM-1B)

**Verdict: VALID INITIAL-DATA CONSTRUCTIONS FOUND — EVOLUTION NOT
CLOSED.**

### 3.1 Construction

Initial slice t = 0 with a(θ,0) ≡ 1 (stated). Free data:
b(θ) = 1 + ε sin²θ, φ(θ) = φ₁ sin²θ, ρ̇ = r₁ sin²θ,
φ̇ = w₀ sin²θ, and H_a(0) = H_a0. Solved: ρ(θ) from (D) (RK4,
ρ(0) = 1); (H_a, H_b) from the coupled (M)+(H) system, a DAE whose
2×2 coefficient matrix has determinant −H_b. Grid: uniform θ,
N = 4001. 22 runs: ε ∈ {0, 0.1, 0.2, 0.3, 0.5},
H_a0 ∈ {−2, −1, −0.5, 0.5, 1, 2, 3, 4, 5, 6, 8, 10},
r₁ ∈ {0, 0.3, 1.0}, real and phase (φ₁ = 0.1, w₀ = 0.5) cases.

### 3.2 Decision

7 of 22 runs are regular, nonconstant-b solutions of (H)+(M)+(D) with
independently verified residuals ~1e-6 and pole regularity ~1e-9. This
is a valid initial-data construction — not yet a cosmological solution.

Representative (ε = 0.2, real, H_a0 = 5.0): R_H = 6.4e-07,
R_M = 9.1e-07, R_D = 9.1e-08 (scales 4.22 / 3.83 / 0.33);
pole derivatives ≤ 2e-09; b = 1 + 0.2 sin²θ; ρ: 1.0 → 1.774;
H_a: 3.82 → 7.93; H_b: −3.84 → −1.36; min|H_b| = 1.36. Phase cases
(H_a0 = 5, 6) also valid: R_H = 8.2e-07, R_M ≈ 1e-06,
R_D = 1.2e-07. Control (ε = 0, H_a0 = 3.0): R_H = 1.1e-06,
R_M = 2.8e-13, R_D = 0. (D) requires |Ψ′|² ≥ 0 everywhere (min −0.0,
max 0.167 for ε = 0.2); the scalar gradient needed is positive and
smooth.

### 3.3 DAE singular surface

The (M)+(H) system is singular where H_b = 0. Crossing requires
S_H′ = 2H_a(−2S_m + (b′/b)H_a) at the crossing; generically false, so
the surface is a genuine obstruction for the trajectory, not a solver
failure. 15 of 22 runs stop there, at θ_stop ∈ [0.50, 3.04]. Verified
analytically in the control (b ≡ 1): (M) forces H_a + H_b = const = C,
and (H) then requires H_a² − 2CH_a + S_H = 0, whose discriminant
4(C² − S_H) goes negative when S_H exceeds C² (control H_a0 = 1:
C = 0.025, max S_H = 0.84). Completed runs are those with H_a0 large
enough that H_b stays away from zero (min|H_b| ≥ 0.98). Two early runs
that blundered through the surface (R_H = 2.1, 4.1) were discarded as
integration artifacts, not results.

### 3.4 (D) does not propagate

Rates from the evolution equations (Z), (T1), (T2), KG evaluated at
t = 0; no time-stepping. (H) and (M) propagate in the real-scalar runs
(Ċ_H, Ċ_M ≲ 3.4e-05 absolute, relative < 1e-4). In the phase runs (M)
shows a small genuine drift (Ċ_M = 2.7e-02, relative 4.3e-04),
consistent with (D) non-propagation feeding into (M) via Bianchi.
(D) propagates in 0/22 runs: Ċ_D = 2.35 (control) to 8.41 (H_a0 = 10);
it grows with H_a0 and never approaches zero in the scan. (T1)/(T2)
cross-check: Ḣ_b agrees to ≤ 9.1e-08, as expected given (D) holds at
t = 0. Taylor-step verification (independent method) confirms the
rates: control Ċ_D = 2.352 vs 2.351/2.352 (δ = 1e-4/5e-5); main
H_a0 = 5.0: 4.079 vs 4.073/4.079; phase H_a0 = 5.0: Ċ_D 3.667 vs
3.609/3.614.

(D) is the difference of the (θθ) and (φφ) Einstein equations, not a
Bianchi-propagated constraint: the Bianchi identities govern (H) and
(M) only. (D) contains no second time derivatives, so it must hold at
every instant for the evolution to satisfy both (T1) and (T2); its
preservation is an additional requirement on the ansatz. The fixed-A
ansatz is therefore not dynamically closed for θ-dependent data: a
consistent evolution would require a dynamical A(θ,t) (third scale
factor, with (T2) as its evolution equation) or initial data with
Ċ_D = 0 (not found in this scan). For homogeneous data (D) is
trivially 0 = 0, consistent with R3 closing. This is a finding about
evolution within the stated ansatz, not a failure of the initial data
above. Expansion from rest remains a separate branch.

## 4. Dynamical closure (SFM-1C)

**Verdict: DYNAMICALLY CLOSED — EVOLUTION TEST AUTHORIZED.**

### 4.1 Second-derivative structure

With A dynamical, A = A(θ,t), rates H_a = ȧ/a, H_A = Ȧ/A, H_b = ḃ/b,
K = −A′′/A, Δ_A f = f′′ + (A′/A)f′, K₂ = [K − Δ_A ln a]/a²:
G^t_t and G^t_θ contain no second time derivatives (constraints);
G^t_z = G^θ_z = 0 exactly. Evolution matrix M, rows
(G^θ_θ, G^φ_φ, G^z_z), cols (ä, Ä, b̈):

- G^θ_θ = (−1/a, −1/A, −1/b)
- G^φ_φ = (−1/a, 0, −1/b)
- G^z_z = (−2/a, −1/A, 0)

**det M = −2/(A·a·b) ≠ 0** for a, A, b > 0: the three evolution
equations solve uniquely for (ä, Ä, b̈). (D) = G^θ_θ − G^φ_φ carries
Ä with coefficient −1/A (ä and b̈ coefficients 0).

### 4.2 Closed forms

Verified to ~1e-15 against the symbolic Einstein tensor:

- G^t_t = −[K − Δ_A ln a]/a² + Δ_Ab/(a²b) − (H_a² + H_aH_A + 2H_aH_b + H_AH_b). Err 8.9e-16.
- G^t_θ = ∂_θ(H_a+H_b+H_A) + (H_b−H_a)(b′/b) + H_A(a′/a + A′/A). Fit coefficients all 1, residual 6.7e-15.
- (Z) G^z_z = −2ä/a − Ä/A − H_a² − 3H_aH_A − K₂. Err 3.6e-15.
- (T1) G^θ_θ = −ä/a − Ä/A − b̈/b − (H_aH_b + H_AH_b + 2H_AH_a) + [(a′/a)+(A′/A)](b′/b)/a². Err 1.1e-15.
- (T2) G^φ_φ = −ä/a − b̈/b − H_aH_b − (a′/a)(b′/b)/a² + b′′/(a²b). Err 8.9e-16.
- (D) = (T1)−(T2): −Ä/A − [b′′ − (A′/A)b′ − 2(a′/a)b′]/(a²b) − H_A(H_b + 2H_a) = 2|Ψ′|²/a². Err 3.6e-15.
- □Ψ = −Ψ̈ − (2H_a+H_A+H_b)Ψ̇ + (1/a²)[Ψ′′ + ((A′/A)+(b′/b))Ψ′]. Divergence check 5.75e-05 vs scale 0.55 (finite differences, interior only).
- Fixed-A limit recovers the SFM-1A closed forms to ≤ 5.3e-15.
- ∇_μT^μ_ν = EOM·∂_νΨ + c.c.: 8.4e-05 (ν=t), 3.4e-04 (ν=θ) vs scale 0.96 (FD). ∇_μG^μ_ν = 0: 5.95e-04, 2.58e-04 vs G scale 1.32 (FD).

The first G^z_z closed form in this audit was wrong (it omitted the
dynamical-A terms −Ä/A − 3H_aH_A); the corrected form above passes at
3.6e-15. See Appendix A.

### 4.3 Propagation derivation

With C_H = G^t_t − T^t_t, C_M = G^t_θ − T^t_θ, E_1 = G^θ_θ − T^θ_θ,
E_2 = G^φ_φ − T^φ_φ, E_Z = G^z_z − T^z_z, the contracted Bianchi
identities give exactly (symbolic, remainders 0):

∂_tC_H = −(2H_a+H_A+H_b)C_H + (b′/(a²b) + A′/(Aa²))C_M + (1/a²)∂_θC_M
  + H_aE_1 + (H_a+H_A)E_2 + H_bE_Z.
∂_tC_M = −(2H_a+H_A+H_b)C_M − (b′/b + a′/a + A′/A)E_1
  + (a′/a + A′/A)E_2 + (b′/b)E_Z − ∂_θE_1.

When the evolution equations hold (E_1 = E_2 = E_Z = 0), both are
linear homogeneous in (C_H, C_M, ∂_θC_M): C_H = C_M = 0 initially
implies they remain zero. **(D) has no separate propagation
condition**: with A dynamical, (D) = E_1 − E_2 is identically zero
when (T1) and (T2) are both imposed. It is the (φφ) evolution equation
for A, not a constraint to propagate. A is promoted only through (T2);
no evolution law was imposed.

### 4.4 Test against the SFM-1B data

Dynamical (H),(M) at H_A = 0 reduce to the SFM-1A forms: C_H max
6.48e-07, C_M max 1.18e-06 (SFM-1B: 6.4e-07, 9.1e-07). Evolution solve
(u = ä/a, v = Ä/A, w = b̈/b): min |det M| interior 2.08; evolution
residual max 1.7e-14; v from the raw solve vs the closed-form v_D agree
to 3.7e-15. u ∈ [−30.38, −5.58], w ∈ [16.78, 63.19],
v ∈ [−8.9e-16, 9.1e-08]. v ≈ 0 at t = 0 because the SFM-1B data
satisfy (D) with H_A = 0, so (D) gives Ä = 0 initially; A acquires
nonzero Ä as the other fields evolve. Propagation-equation right-hand
sides at the data: |Ċ_H| ≤ 1.69e-05, |Ċ_M| ≤ 5.63e-06 — proportional
to the residuals, not O(1).

### 4.5 DAE compatibility and pole regularity

(H) gives H_b = (S_H − H_a² − H_aH_A)/(2H_a + H_A); denominator
2H_a + H_A, min 7.64 at the data. Differentiating (H) and combining
with (M) gives a 2×2 system for (H_a′, H_b′) with determinant **−2H_b**
(symbolic; numeric check det + 2H_b max 4.4e-15) — the same singular
surface H_b = 0 as SFM-1B, up to row scaling. Generalized crossing
condition at H_b = 0: R2 = (2H_a + H_A)R1, reducing to SFM-1B's
S_H′ = 2H_a(−2S_m + (b′/b)H_a) at H_A = 0. H_b = 0 remains an
initial-data construction obstruction, not an evolution obstruction.

For generic regular data (A = sinθ·F, F smooth, F ≠ 0 at the poles),
v = Ä/A tends to finite limits: −0.018044 at θ = 0, +0.022053 at
θ = π (symbolic; numeric at θ = 0.001 is −0.018044). K₂ is likewise
finite; Ä = v·A → 0 at the poles. At the SFM-1B data, v → 0 at both
poles.

### 4.6 What the SFM-1B obstruction was

SFM-1B found Ċ_D = 2.35–8.41 (O(1)) with A fixed: (D) was imposed as a
constraint on data while (T1) alone evolved the θθ sector, so (D) was
the difference of two evolution equations, not a Bianchi-propagated
constraint. Promoting A resolves it: (D) becomes the (φφ) evolution
equation determining Ä/A, and no separate (D) constraint remains to
propagate. No change to the action, metric conventions, or matter
content; only the restriction A = A(θ) is lifted. The evolution system
is (Z), (T1), (T2), and Klein–Gordon, with (H) and (M) propagating by
§4.3.

Caveats: the Taylor-step check is consistent with but does not resolve
the ~1e-5 propagation rates (O(δ) truncation from first-order rate
advancement swamps the signal, and θ-FD noise ~1e-6 in C sets the
floor). The propagation verification rests on the exact symbolic
derivation (§4.3, remainders 0), the machine-precision evolution solve
(1.7e-14), and the ~1e-6 initial residuals. The Bianchi numerical
residual (6e-4) is finite-difference truncation (h² scaling); the
substantive check is the closed forms matching the symbolic Einstein
tensor to ~1e-15.

## 5. Evolution test (SFM-1D)

**Verdict: REGULAR SOLUTION over [0, 1.0].**

Authorized initial data: ε = 0.2, real scalar, H_a0 = 5.0 (the SFM-1B
representative construction, §3.2). SFM-1C equations and matter model
unchanged; no new matter terms, no altered initial conditions, no
parameter tuning. Numerics: method of lines, cell-centred θ grid,
4th-order central differences with even-extension ghost cells,
A = sinθ·F with F the stored smooth variable, RK4, adaptive CFL
dt = min(0.2·h·min(a), 0.005), output every 0.01. Two resolutions:
N = 200 (h = 0.0157, 219 steps) and N = 400 (h = 0.00785, 320 steps).
Interval t ∈ [0, 1.0]. Both runs: stop_reason "completed interval".

### 5.1 Evolution existence — regular

No breakdown at either resolution. a ∈ [1.0, 6.521],
b ∈ [0.6695, 1.613], F ∈ [0.795, 1.000] — all nonzero and finite.
H_A ∈ [−0.0088, 0.0003]. K ∈ [0.488, 2.562], K₂ ∈ [0.026, 2.200].
Pole regularity preserved: polar C_H max 6.49e-7, polar C_M max
2.01e-7 (N = 400, over history, at or below initial values).

### 5.2 Constraint preservation — residuals decay

N = 400 over the full history: max|C_H| = 6.49e-7 (at t = 0) →
2.8e-8 at t = 1; max|C_M| = 3.77e-7 (at t = 0) → 4.5e-8 at t = 1.
D residual ≤ 9.1e-15 throughout. N = 200: max|C_H| = 6.61e-7;
max|C_M| = 1.60e-6, polar-dominated, interior 3.87e-7. Propagation
check vs the SFM-1C derived system (predicted rates ≤ 1.09e-5 (H),
≤ 3.63e-6 (M)): the integrated check over [0, 0.1] agrees to 4.2e-7
(H) and 1.0e-7 (M) — within the ~1e-6 spatial-FD noise floor in C. A
pointwise FD check agrees within 7% at t = 0.01 and degrades later as
the signal falls below that noise floor; the discrepancy is
Δt-independent and grows with t, the signature of spatial-FD noise in
C amplified by time-differencing, not a propagation failure. The
direct evidence is decisive: residuals decay, no O(1) growth — unlike
(D) in SFM-1B, whose rate was O(1).

### 5.3 Numerical convergence — profile agreement ~1e-6

Final profiles at t = 1, max |N=200 − N=400|: a 1.0e-6
(rel 1.5e-7), F 2.0e-7, b 1.2e-7, H_a 8.3e-8, H_A 9.0e-8,
H_b 7.8e-8, ρ 3.0e-8, ρ̇ 7.3e-9. Diagnostic scalars agree to ≤ 8e-5
absolute in min/max over history; those differences are grid-sampling
effects at the pole-adjacent extremum (a_min at θ → 0): interpolated
minima agree to 4.4e-8. H_a mean agrees to 3.1e-8, H_b mean to 1.5e-8.
KG spatial check 4.66e-8 (N = 200) vs 2.94e-9 (N = 400), ratio ~16 —
clean 4th-order. C_M polar max 1.6e-6 vs 2.0e-7, ratio ~8.

### 5.4 Matter consistency — KG finite-difference only

KG spatial residual (divergence-form vs closed-form operator, interior
only): max 4.66e-8 (N = 200), 2.94e-9 (N = 400) vs scale ~0.55. This
is finite-difference evidence only, explicitly NOT symbolic proof; the
SFM-1C KG limitation stands (Appendix A). ρ: [1.0, 1.774] →
[0.700, 1.055] at t = 1. ρ_Ψ max: 5.62 (t ≈ 0) → 2.04 (t = 1).
Pressures at t = 1: T^θ_θ = T^φ_φ = 0.812 max (anisotropy
2|Ψ′|²/a² small at large a). φ stays 0 exactly (real scalar
preserved).

### 5.5 Physical outcome — section expands, transverse direction bounces

Section a: monotonic expansion over [0, 1], 1 → 4.45–6.52;
H_a mean 6.10 → 0.79; H_a min over history 0.685 > 0 — no turnaround
in the section within the interval. H_a·t rises 0.32 (t = 0.1) → 0.79
(t = 1.0): decelerating expansion, still expanding; no asymptotic
state established within the interval. Transverse b: BOUNCE. H_b mean
crosses zero at t ≈ 0.34; b_min bottoms at 0.6695 at t ≈ 0.60, then
expands to 0.705–1.613 at t = 1; H_b mean +0.48 at t = 1. Shape A:
nearly static — F ∈ [0.795, 1.000], H_A ∈ [−0.0088, 0.0003]; the
section's shape changes <1% in F while a grows 4–6×. Curvature
dilutes: K₂ 2.20 → 0.026 (min). No singularity within [0, 1]; no bounce
in a.

### 5.6 Verdict, limited to the interval

The specified initial data (ε = 0.2, real scalar, H_a0 = 5.0)
generate a REGULAR SOLUTION of the closed SFM equations over the
tested interval [0, 1.0], with controlled constraint drift (residuals
decaying from ~1e-6 initial values) and numerical convergence (profile
agreement ~1e-6). This does NOT yet establish global regularity,
stability to general perturbations, a realistic cosmological history,
or observational agreement.

## 6. Limitations

- The SFM-1D verdict is limited to t ∈ [0, 1.0]. No claim is made
  about global regularity, stability to general perturbations, a
  realistic cosmological history, or observational agreement.
- The DAE singular surface H_b = 0 remains an initial-data
  construction obstruction: 15 of 22 SFM-1B runs stop there, and the
  crossing condition is generically not satisfied. It is an obstruction
  for the tested system, not a universal no-go, and not an evolution
  obstruction once valid data are in hand.
- Expansion from rest is unresolved: no rest data exist in the
  homogeneous-a sector (§2.4), and θ-dependent-a rest data remain open.
  The SFM-1D evolution starts from expanding data (H_a0 = 5.0); it
  does not show expansion beginning from rest.
- The Klein–Gordon check is finite-difference evidence only (Appendix
  A). A symbolic verification was attempted in SFM-1C and did not
  complete.
- The model has no demonstrated observational consequences. The
  decelerating expansion in §5.5 is a property of the tested interval,
  not a cosmological history.
- SFM-1 does not close the SR&CT matter-sector problem. The two
  programs use different matter models and are evaluated separately.

## 7. Separation from SR&CT

SFM-1 is a separate research program from SR&CT. Its minimal scalar
coupling is a distinct matter model from SR&CT's string source. The
SR&CT results — R1 partial (curvature-tracking tuning), R11 none found,
R6 null, R4 marginal, R3 dynamical-not-cosmological, R3-I/II partial,
R3-III no, θ-dependent a frozen-shape/evolution-prohibited, R3-IV
θ-dependent b structurally frozen — stand unchanged. Success in SFM-1
does not retroactively close the SR&CT matter-sector problem, and no
SR&CT result is used as a premise in SFM-1 except the shared spherical
geometry and the R3/R3-IV equations reproduced term by term in §2.5.

## Appendix A. Corrections preserved in the record

Corrections are recorded here and in the audit files. Prior files were
not silently rewritten.

**A.1 BTR-1 stress-energy sign.** BTR-1 stated
T_μν = … − g_μνℒ, the wrong sign on the metric term. The correct form
is T_μν = ∇_μΨ*∇_νΨ + ∇_νΨ*∇_μΨ + g_μνℒ. The correct plane-wave
value is T_tt = 2|Ψ̇|² − ℒ = 10.75, not 11.25. BTR-1's equation of
motion, current, and phase-identity results are unaffected. BTR-1
files are untouched; the correction lives in the SFM-1A record.

**A.2 SFM-1C first G^z_z closed form.** The first closed form used in
SFM-1C was G^z_z = −2ä/a − H_a² − K₂, which omitted the dynamical-A
terms −Ä/A − 3H_aH_A. Its recorded error was 9.15 (against the symbolic
Einstein tensor). The corrected dynamical form,
G^z_z = −2ä/a − Ä/A − H_a² − 3H_aH_A − K₂, passes at 3.6e-15 and is
the form used in §4.2 and in SFM-1D. Do not quote the first expression
as valid.

**A.3 Klein–Gordon verification is finite-difference only.** A symbolic
check of the Klein–Gordon operator (divergence-form vs closed-form
difference, SymPy simplify/trigsimp) was attempted in SFM-1C and did
not complete: it was killed by SIGTERM after about 2.3 hours (8,242 s)
with no output. The KG verification on record is the finite-difference
divergence check only: 5.75e-05 vs scale 0.55 (SFM-1C), and 4.66e-8 /
2.94e-9 vs scale ~0.55 at N = 200 / 400 (SFM-1D). Nothing in this paper
claims a completed symbolic KG verification.

## Appendix B. Source files

- `sfm1a_action_audit.py`, `sfm1a_results.json`,
  `sfm1a-action-audit.md`, `sfm1a_partA_raw.json`
- `sfm1b_constraint_compatibility.py`, `sfm1b_results.json`,
  `sfm1b-constraint-compatibility.md`
- `sfm1c_dynamical_closure.py`, `sfm1c_results.json`,
  `sfm1c-dynamical-closure.md`, `sfm1c_partA_raw.json`
- `sfm1d_evolution.py`, `sfm1d_results.json`, `sfm1d-evolution.md`

All files under `~/workspace/sfm/`. No part of this paper has been
published or pushed to any repository. Zenodo, arXiv, and journal
submission are separate decisions, not made here.
