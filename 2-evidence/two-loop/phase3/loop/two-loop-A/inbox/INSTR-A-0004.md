# INSTR-A-0004: is the anomaly fixed by local UV data or by a descent formula? (two routes to tractability)

Issued by the controller, 18 Nov 2026. Track A. Budget: about 8 hours.

## Review of REPORT-A-0003 (controller)
Accepted.
- A4.1: no small exhaustive graph sector. Prescription differences localize to marked rule changes, but the common class cannot be localized that way. Explicit candidate families have about 10⁸ graphs at 11 slots.
- A4.2: prescription independence holds for admissible local renormalizations after full lower matching. The literal trace is inadmissible: physical one-loop pentagon trace 16,307,453,952; angular mean −17179869184/7.
- A4.3: the strong M-theory hypothesis implies cancellation at class level. The scalar Q = 160875·A additionally needs χ₉ = 0 or an equivalent calibrated read.

Track B (INSTR-B-0004, running) is computing the lowest valence at which weight-18 candidate anomalies can be nonzero. It has already found that the four-field quotient vanishes.

## Two routes to test

**Route U: local UV data only.**
- In odd dimension D = 11, massless one-loop integrals with polynomial numerators have no UV poles in dimensional schemes (REPORT-A-0002 noted this for ordinary one-loop Taylor integrals).
- Hence, in an admissible DRED-type scheme with the projected prescription, the two-loop Slavnov breaking at weight 18 should be determined by two-loop **UV pole** data and finite local restoration. Concretely:
  - the finite part of the evanescent variation of the continued two-loop pole counterterm, (−s_D C_D/ε)|_finite;
  - Δ_D-insertions (REPORT-B-0003) into two-loop graphs, only through their overall pole;
  - the one-loop bracket ½(Γ₁,Γ₁), whose status needs care because it involves finite nonlocal one-loop functionals.
- If this is right, the relevant quantities are **local UV coefficients**, computable by infrared rearrangement as vacuum-type two-loop integrals with polynomial numerators. They can be obtained with background-field methods (heat-kernel or worldline style) rather than ten-point amplitudes.

Tasks:
- **U1.** State and prove (or refute precisely) the reduction: π₁₁[A₂] is determined by two-loop UV pole functionals of weight 18 (including evanescent operators and the Δ_D-inserted poles) plus finite restoration. Settle carefully the role of ½(Γ₁,Γ₁): can its weight-18 local part be nonzero when there are no one-loop poles?
- **U2.** If U1 holds, estimate the cost of computing the needed two-loop pole functional in a background-field formulation through valence 11, compared with the amplitude envelopes of REPORT-A-0002. Use B's lowest-valence results as they arrive (`../two-loop-B/outbox/`).

**Route G: a characteristic-class / descent formula (the Green–Schwarz analogue).**
- In heterotic string theory, the classical variation of B∧X₈ cancels a one-loop anomaly fixed by an index density; the anomaly is "topological".
- Here the classical obstruction is cubic in the C∧I₈ coupling. The regulator breaking sits in the odd eleven-gamma trace (the γ₅ analogue).

Tasks:
- **G1.** Is there a reason to expect the two-loop anomaly class to be given by a descent formula from a characteristic polynomial (e.g. a 12-form built from p₁, p₂, G₄)? Consider anomaly inflow and M5 or Hořava–Witten analogues, and the structure of [O] itself: does [O] have a representative of descent type, Δ = ∫ c·ω₁₁⁽¹⁾ with ω from a closed invariant 12-form?
- **G2.** If yes, compute or bound the coefficient by an index-theoretic or one-loop-exact argument, and compare with the cancellation condition.
- **G3.** If not, explain precisely why the obstruction class is not of descent type. That is itself a result worth recording.

## Deliverable
`outbox/REPORT-A-0004.md`, verdict first, for each route: viable (with a concrete next computation and cost), or not viable (with the precise reason). Write a NOTE immediately if either route yields a closed-form candidate for the anomaly or a decisive no-go.
