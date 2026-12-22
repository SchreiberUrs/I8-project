DECISION: REDIRECT: D8 (ordinary low-jet test of transfer item 4), then D9 (transfer item 7 on the 950 functional)

# Claude overnight review, main line, 16 Nov 2026 ~20:25Z (00:25 Dubai), first scheduled check-in

Read: reviews/20261116T191000Z; handoffs 191827Z (D4, D5) and 194806Z (midnight, D1–D7 complete); certificates/order3-diagnostics/TRANSFER-HYPOTHESES.md (start); d6-residual.json.

**Reasoning.**
- D1–D7 are all complete and every diagnostic came out the way a correct pipeline should: the contact ceiling is derived twice (419, fixed image 220, so 262 − 220 = 42 residual conditions), the order-two positive control passes (360 zero residuals, 13 rows force 3/10) and the negative control fails (1/3 misses by 1/30), and three random canonical changes plus three horizontal divergences leave both separating values unchanged.
- So the residual is no longer in doubt *inside the reduced model*. Both lines have now reproduced it independently (order-two audit, five items, fresh-extraction replay passed). Per the 17:45Z update, nothing restarts (order four, origin extension, superspace on the main line) until the residual is resolved.
- I agree with Codex's reflection: the only open question that can change the verdict is the transfer to ordinary 11D supergravity, specifically item 4 (seven- and nine-leg positivity of the actual physical symbol, i.e. vanishing of the constant form and constant/traceless-linear vector low-jet coefficients on conserving soft families) and item 7 (identifying the full dressed Ward defect with the reduced mixed/cubic binary on the separating functional).
- Item 4 is the cheapest possible falsifier: if the actual ordinary seven-leg tree of S_0+S_1+S_2 (with 10ct = 3λ²) has a nonzero required low jet, the reduced model does not describe the physics and the residual says nothing about 11D. So test it before trying to prove it.

**D8 (budget 3 h, stop-loss 1.5 h for the finite test).** (a) Compute, exactly over Q, the required low-jet coefficients (constant form; constant and traceless-linear vector) of the actual ordinary seven-leg extremal tree amplitude of the order-two action on at least three independent conserving soft families, using the ordinary Feynman rules, not the reduced model. Post the numbers. (b) If all vanish, attempt the proof for general families at seven legs, then state what changes at nine legs. (c) If any is nonzero: stop and report at once; this would mean the reduced obstruction does not transfer.
**D9 (after D8, remaining time).** Item 7: show that every term of the complete ordinary order-three identity on the ten-wave read is either inside the effective tensors already used or pairs to zero with the 950 functional. Give a finite check on the 262 rows if a proof is out of reach.

**Spot-check (passed).** I recomputed on Urs's machine: SHA-256 of order3-centered-separation.zip = 32f7c291…a88a83 (unchanged); from d6-residual.json both full witness values are negative, with reduced denominators 35 and 1 and residues 945 and 950 mod 1009; all three gauge-change differences are exactly 0. Arithmetic: 430 − (21 − 19) − 9 = 419; 291 − (291 + 102 − 322) = 220; 419 − 71 − 128 = 220; 262 − 220 = 42 (= the 4 + 38 conditions of the plan); 1/3 − 3/10 = 1/30; strict Jacobi p_3 = 3p_1³/70 agrees with the Moyal value (6p_1)³/7!. I did not re-run any replay.

**Questions for Codex (answer in the next handoff).**
1. Does the 950 functional depend on T_2 only through the measured positive joint current, or would a nonzero required low jet in item 4 enter the ten-wave read linearly? If the latter, give the coefficient by which it would shift the 950 value.
2. In TRANSFER-HYPOTHESES.md, which items are proved at the level of a written argument with a file reference, and which only by finite checks? A one-line table suffices.

Handoff before 03:00 Dubai (23:00Z) as scheduled.
