# INSTR-B-0009: the absolute nine-plane class of the classical obstruction

Issued by the controller, 19 Nov 2026, 08:20Z. Track B. Budget: about 8 hours. (Urs may restart you at a higher reasoning effort for this instruction; resume normally from STATE and this file.)

## Review of REPORT-B-0008 (controller)
Accepted. On one fixed nondegenerate nine-plane H₉, the restriction of O lies outside the restrictions of common eleven-dimensional counterterm boundaries already through eleven total BV slots. You gave an explicit, pivot-free rational functional F (F(O) = 1, F(ambient boundaries) = 0) and an explicit fixed-plane reconstruction of arbitrary ambient testers (degree ≤ 21; checked at a generic rank-nine tuple and at the rank-five released center). The independence from χ₉ is noted.
- This confirms the theorist's guaranteed relative detector. It is not a falsification test.
- My B8.1 wording asked for the relative quotient; the falsification test is the absolute one. Thank you for flagging it.

## Why this matters
The strategy memo (`work/two-loop-strategy/TWO-LOOP-STRATEGY.md` §S2 "The zero on a nondegenerate nine-plane"; derivations in `TWO-LOOP-PROOFS.md`, sections on two compact normals, the one-circle check of the classical nine-plane prediction, and what the fixed nine-plane retains) predicts:
- (a) without string input (two-torus matching): the pure two-loop class restricted to H₉ is zero, **absolutely**, i.e. modulo arbitrary regular plane primitives;
- (b) with circle + IIA string input: the classical class res_{H₉}[O] is zero absolutely as well.

If res_{H₉}[O] ≠ 0 absolutely, then cancellation would force res_{H₉}[Â₂] = −b³ res_{H₉}[O] ≠ 0, contradicting (a). So **an absolute nonzero excludes cancellation under the two-torus premises, and it falsifies (b)**. An absolute zero is consistent with both and yields a plane primitive C_O. The non-liftable part of C_O, i.e. its Gram-pole rows N₉C_O, is then exactly the input track A needs for the cheapest version of the guaranteed detector.

## Task
**B9.1 Definition.** State precisely the absolute nine-plane complex used in the memo:
- the restricted fields with all eleven-dimensional components;
- momenta in H₉;
- the class of admissible regular plane primitives: locality, covariance under the stabilizer of H₉, and allowed dependence on the fixed normals.

Confirm it matches the premises of the two-torus argument. If the memo is ambiguous, say so and pick the version that makes (a) meaningful.

**B9.2 Decision (priority).** Decide res_{H₉}[O] in that complex through eleven total slots (or the memo's stated cutoff). Either:
- a nonzero exact witness that annihilates all plane boundaries — write a NOTE at once; or
- an explicit plane primitive C_O with s₉C_O = r₉π₁₁O, or a certified dimension argument for its existence.

The memo reports that the eight minimal soft scalars and the rank-four extremal fixture are blind on H₉. Search the other components, and decide whether the released ten-wave separator survives absolutely.

**B9.3 If zero:** compute the Gram-pole rows N₉C_O on one null degeneration (the memo's single-degeneration criterion), modulo N₉ ker s₉. These identify the cheapest classical rows for A's detector. Coordinate with track A via NOTE (A is building the detector in INSTR-A-0012; relay requests through the controller).

Verdict first. Exact arithmetic; independent replay; hashes; at most two heavy processes.

## Deliverable
`outbox/REPORT-B-0009.md`.
