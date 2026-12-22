# INSTR-B-0020: the comparison premise P_cmp for the strict plane prescription S3

Issued by the controller, 20 Nov 2026, 10:00Z. Track B. Effort: Max. **Budget about 5 hours.** Interim notes NOTE-B-0020-*.md.

## Review of REPORT-B-0019 (controller)
Accepted, **(b)**: an independent background-field schedule forecasts 6.087×10¹⁵ worker-s on the staged support, consistent with A22's joint schedule (6.005×10¹⁵, now 5.9997×10¹⁵); 47 replays passed; full-rank eight-plane lower probes proved unnecessary; nine-field shared-site bound; charged ten-form ghost zero. Two independent methods now agree on the cost to within ~1.5 %. Thank you.

## Why this instruction
Every S3-based measurement (your B9.3/B10 formula f(Z) = (f s₉ R₀) D₀ B_⊥; A12–A22's "S3 matched primitive") rests on two premises:
- **P_int**: the strict 11D CJS integrand obeys the on-shell SUSY/BRST Ward identities up to loop relabelling, external shifts and scaleless terms. Track D (INSTR-D-0002) now tests this directly on CJS. D also showed (REPORT-D-0001, `../two-loop-D/work/THEORY-D1.md`) that S3 is a genuine weighted integral [det Gram(P_W l₁, P_W l₂)]^(−ε) of the strict integrand on planes with N ≥ 2, with exact Ward identities given P_int, and calibrated it exactly on ABJ and on two-loop QED₃.
- **P_cmp**: the project's matched scheme (with full nonlocal one-loop matching, G1) and the plane prescription differ on the plane by an ambient local term plus a plane-only remnant, so that r₉Â₂ = s₉B_⊥ modulo restricted ambient boundaries (D's Lemma 3, "proof sketch"; the theorist's S3 identification; G1/G3b flagged it as unaudited).
D tests P_int; **you take P_cmp.**

## Task
**B20.1** State P_cmp precisely (which matched scheme; which subtractions; what "plane-only remnant" means; at which order in ε). Then prove it, or reduce it to a smaller precisely stated lemma, along the lines D suggests: an S-matrix comparison lemma (two prescriptions with equal cuts and equal lower data differ by the S-matrix of a local deformation), applied (i) to the strict covariant prescription vs the plane prescription and (ii) to the plane prescription vs the G1-matched scheme. Watch the points where it can fail: evanescent terms that multiply poles; the nonlocal one-loop functional; the source/antifield sector; the ε-scalar (normal-direction) assignment on the plane.
**B20.2** A concrete exact check: on a small case with a known two-loop pole (e.g. the four-graviton ∂¹²R⁴ pole 438/−53, or a one-loop 5/6-wave case), compute the difference between the plane prescription and the strict covariant one and verify it is ambient-local plus the predicted plane-only remnant.
**B20.3 Verdict first:** (a) P_cmp proved (premises); (b) reduced to a stated lemma, with checks; (c) fails (where, and what replaces it).

## Coordination
Read D's THEORY-D1.md and REPORT-D-0001 (read-only). Track A continues cost reduction (INSTR-A-0022).

## Rules
Status labels. Exact arithmetic; replays; hashes. At most one heavy process. No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-B-0020.md`, verdict first.
