# Scalar Field Matter on a Spherical Universe (SFM-1)

**DRAFT — current as of December 10, 2026. Not peer-reviewed. Not published.**

SFM-1 studies a minimally coupled scalar field as the matter sector of a
spherical-section universe, testing whether scalar matter changes the
dynamical restrictions found in the earlier SR&CT program (frozen transverse
direction, no expansion from rest under its string-matter prescription).

SFM is a separate program from SR&CT: its minimal scalar coupling is a
distinct matter model from SR&CT's string source. Results here do not
retroactively close the SR&CT matter-sector problem.

## Status

- **SFM-1A — Action and constraint audit:** action consistent; constraint
  closure closes; transverse sector changed, not cleared; expansion from
  rest not demonstrated.
- **SFM-1B — Initial-data audit:** valid nonconstant-b initial-data
  constructions found (7 of 22 runs); evolution not closed — the anisotropy
  constraint (D) does not propagate (0/22) with a fixed shape function.
- **SFM-1C — Dynamical closure audit:** dynamically closed — evolution
  test authorized. With a dynamical shape function A(θ,t), (D) becomes the
  evolution equation for A; constraint propagation is derived symbolically.
- **SFM-1D — Authorized evolution test:** regular solution over the tested
  interval [0, 1.0]. The section expands monotonically; the transverse
  direction bounces and then expands. Verdict limited to the interval
  actually evolved — not global regularity, stability, a realistic
  cosmological history, or observational agreement.

## Contents

- `SFM-white-paper-draft.md` — the white paper draft (1A–1D, corrections
  appendix, limitations).
- `sfm1a-action-audit.md`, `sfm1a_results.json` — SFM-1A.
- `sfm1b-constraint-compatibility.md`, `sfm1b_results.json` — SFM-1B.
- `sfm1c-dynamical-closure.md`, `sfm1c_results.json` — SFM-1C.
- `sfm1d-evolution.md`, `sfm1d_results.json` — SFM-1D.
- `sfm1a_action_audit.py`, `sfm1b_constraint_compatibility.py`,
  `sfm1c_dynamical_closure.py`, `sfm1d_evolution.py` — the scripts that
  produced the results.

## Authors

Domenic Lipoma, with Muse as research assistant.
