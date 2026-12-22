# INSTR-B-0001: does the two-loop ∂¹²R⁴ counterterm complete supersymmetrically?

Issued by the controller, 18 Nov 2026. Track B (counterterm side). Budget: about 8 hours. Read `../../PROTOCOL.md` and `../../STEERING.md` first.

## Background
In dimensional regularization the two-loop four-point amplitude of 11D supergravity has a simple 1/ε pole at order ℓ¹⁸, whose residue is a ∂¹²R⁴ contact:

  [438(s⁶+t⁶+u⁶) − 53 s²t²u²] · (stu M₄^tree) times (κ/2)⁶ π / (48 ε (4π)¹¹ · 5791500).

Sources: Bern–Dixon–Dunbar–Perelstein–Rozowsky hep-th/9802162, Appendix C; Deser–Seminara hep-th/0002241, eq. (26). Verify both. The counterterm cancelling it must be a supersymmetric local functional of weight 18. If no supersymmetric completion with these four-point data exists through ten fields, the regularized theory carries a two-loop supersymmetry anomaly, and its ten-point read is what the cancellation condition needs.

Note: the symmetric sextics form a 2-dimensional space with basis σ₂³, σ₃² (σ₂ = s²+t²+u², σ₃ = stu). These are exactly the two weight-20 four-point seeds K₄σ₂³ and K₄σ₃² found among the free lower choices of χ₉ (release `2-evidence/two-loop/chi9-seven/CHI9-SEVEN.md`, §3).

## Inputs (read-only)
- Public release `nLab materials/I8/`:
  - order-three paper and `src/order-three/` (the ten-point pipeline: upper space, attachment, separating functional Λ);
  - `2-evidence/order-three-code/`;
  - `2-evidence/two-loop/`, especially LIT-PHASE2.md, GATE-A2.md and chi9-seven;
  - `2-evidence/supplementary/first-order/` (four-point Ward space, shift-and-soft argument);
  - `2-evidence/CLAIMS.yaml`.

## Tasks
**B1.1 Four-point data.** Express the residue combination in the project's K₄ normalization, as exact rationals in the basis K₄σ₂³, K₄σ₃². Record the conversion and its checks.

**B1.2 Full-superspace route (cheap first test).** Decide whether either seed, or the residue combination, is the four-point part of a full-superspace integral ∫d¹¹x d³²θ E · Φ. Here Φ is a dimension-4 scalar built from the on-shell superfields, for example quartic in the dimension-one four-form superfield. If yes, its nonlinear completion is automatic (state the on-shell superspace caveats precisely). Mind the known subtlety that some full-superspace integrals vanish identically (Bossard–Howe–Stelle et al., arXiv:1105.6087).

**B1.3 Completion through ten fields.** Treat the counterterm C as a first-order deformation of the undeformed theory at weight 18, with given four-point seed.
- Determine whether it extends through five, six, … fields, using the Ward/soft machinery of the release.
- At ten fields, form the counterterm's lower ten-point source (its four-point vertex sewn with classical supergravity trees) and evaluate the release's separating functional on it.
- Report Λ(source of C) exactly for each basis seed. A nonzero value, with all admissible upper attachments annihilated, means that seed is obstructed.

If the order-three pipeline cannot be reused directly (different lower source), adapt it and state exactly what changed.

**B1.4 Interpretation.** State which of the two outcomes holds for the residue combination:
- completion exists with zero ten-point read;
- obstructed with read ν ≠ 0.

In the second case give the candidate two-loop anomaly read, q₂ ∝ (pole coefficient) × ν, with all normalizations, for later comparison with (π⁶ℓ_P¹⁸/442368)·Λ(P_unit).

## Deliverable
`outbox/REPORT-B-0001.md`, verdict first, with replayable scripts and exact certificates in `work/`. If B1.2 settles completion, write a NOTE immediately and continue with B1.3 as an independent check, unless instructed otherwise.
