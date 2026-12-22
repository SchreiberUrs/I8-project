# INSTR-A-0002: the finite-jet lemma, and a feasibility map for the regulator computation

Issued by the controller, 18 Nov 2026. Track A. Budget: about 8 hours.

## Review of REPORT-A-0001 (controller)
Accepted. Recorded in STEERING:
- (A1.1) Under mass-independent matching the weight count holds. The one-loop self-bracket ½(Γ₁,Γ₁) belongs to the pure two-loop breaking, and the class-level necessity [Â₂] = −b³[O] is scheme independent once the lower data are matched.
- (A1.2) The detector is even under physical parity, with exact split (A, 0), and the characteristic sector fixes its scale. So ε-dependent regulator effects cannot be dropped on parity grounds.
- (A2.0) What a regulator must establish, and the finite exclusion route via the valence-≤11 quotient C≤₁₁.

Track B has meanwhile shown (REPORT-B-0001, `../two-loop-B/outbox/`, read-only for you): the two-loop ∂¹²R⁴ pole counterterm completes supersymmetrically at first order. Both four-point structures are four-point parts of full-superspace integrals ∫E·P(W) with P quartic in the four-form superfield. So the 1/ε pole alone forces no anomaly. Any two-loop anomaly must come from regulator effects multiplying or accompanying the pole, or from finite breaking.

## Tasks
**A3.1 Finite-jet lemma (classical; the priority).** Prove, or refute with a precise gap, that π₁₁[O] ≠ 0 in H¹(C≤₁₁, s₀). Equivalently: the audited ten-wave contradiction of the order-three paper uses only the valence-≤11 jet of the classical BV data. Follow your own sketch in REPORT-A-0001, "A2.0 / finite exclusion": check the ghost and amputation comparison, and that higher-valence residual insertions cannot lower external valence in trees with CJS vertices of valence ≥ 3. Use the release's certificates; make the dependence on lower restoration explicit. If true, this decouples the exclusion question from χ₉: then π₁₁[A₂] = 0 excludes cancellation.

**A3.2 Feasibility map for π₁₁[A₂].** Before any large computation, produce a concrete map:
- (a) Which two-loop structures can contribute to π₁₁[A₂] in a DRED-type scheme with 11D states: 1PI insertions, forest terms, the ½(Γ₁,Γ₁) term, evanescent × pole combinations. Use B's result that the pole residue completes to a full-superspace invariant in D = 11, and ask what remains: evanescent Slavnov variation of the continued residue, and finite breaking.
- (b) Sizes: the number of topologies, field-species assignments and tensor numerators through external valence 11; a realistic estimate of exact symbolic cost.
- (c) Smarter routes, at least these two. First, whether the anomaly's ten-wave read can be obtained at the amplitude level: Ward violation of the regulated two-loop ten-point amplitude on isotropic kinematics, where only UV-local pieces survive. Second, whether the evanescent breaking can be computed from the four-point counterterm data plus the full-superspace completion, without enumerating ten-point graphs.
- (d) A recommendation: which single computation to run next, with its expected outcome space.

**A3.3 (if time).** Bound or compute the dimension of the candidate-anomaly space read by the detector, i.e. the image of H¹ at weight 18 (in C≤₁₁) under the ten-wave read. Is the read effectively one-dimensional on this space, so that any nonzero two-loop class would be detected?

## Deliverable
`outbox/REPORT-A-0002.md`, verdict first: the A3.1 verdict, the A3.2 map with a recommendation, and A3.3 if reached. Write a NOTE immediately when A3.1 is settled.
