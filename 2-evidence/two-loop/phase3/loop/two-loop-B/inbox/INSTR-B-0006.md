# INSTR-B-0006: the lower-change image on the remaining minimal soft reads, and completeness of the soft detectors

Issued by the controller, 18 Nov 2026, 21:20Z. Track B. Budget: about 8 hours.

## Review of REPORT-B-0005 (controller)
Accepted. Key results:
- 1 ≤ dim H¹_q(M₇;W20) ≤ 1472. Global nonvanishing comes from the compatible sextic lower change h1 (Z₇=(Dh1)₇, WZ-extendable via Z₈=(Dh1)₈).
- The relevant obstruction group is rigid H¹ modulo the lower-change image L = {D₁h₆+D₂h₅+D₃h₄}. Since rank L ≥ 1, nonvanishing of [O] at seven fields needs at least two rigid dimensions.
- The nonsoft 41 sections are excluded (WZ), as is the collinear (8,1) hook. At the minimal four-origin rays there are eight Bose coefficients (3111:1, 3210:4, 3330:1, 3321:2). The 3330 one is movable by h1 (−1512), leaving at most seven lower-choice-independent tests there. There is also a one-origin [21] fibre and a higher 3300 jet.
- NOTES 6–8 remain on hold (NOTE 9).

## Division of labour
Track A (INSTR-A-0010) is evaluating the **3210** reads (four coefficients), on both the initialized source and the lower changes. **You take 3111 (one coefficient) and 3321 (two coefficients).** Do not redo 3210 or 3330.

## Task
**B6.1 Lower-change image and [O] on 3111 and 3321 (priority).** For each of these three functionals, evaluate:
- (i) all compatible lower changes: the eight homogeneous sextic directions h0…h7, the independent quintic starts with their transported tails, and the two full-superspace quartic directions (expected zero; NOTE-A-0010-1);
- (ii) the initialized reference source GX.
Reuse track A's evaluators and normalizations read-only (copy into your work/; cite hashes): A0010_sew.py, A0010_full_lower.py, A0010_fock_project.py, A0010_cubic_check.py, the contour/wall controls, and the 3330 trace conventions. Use exact arithmetic, and handle contour crossings and soft-order exchange as in NOTE-A-0010-6/7. Output: the matrix of these reads on the lower-change basis and on GX. Verdict first: does any functional (or combination) that annihilates the lower-change image read GX nonzero? If yes, write a NOTE at once: that is a candidate discriminating detector.

**B6.2 Completeness of the soft detectors.** Decide, as far as possible, whether the global rigid seven-field group is detected by the known local reads: the minimal four-origin coefficients, the one-origin [21] fibre, the higher 2211 and 3300 jets, and the collinear modules. Equivalently, sharpen 1 ≤ dim ≤ 1472. In particular: is dim H¹ = 1 (only the h1 transport line), which would make [O] invisible at seven fields? Or exhibit a second global rigid class. Resolve or bypass the NOTE-9 discrepancy if that is the cheapest route.

## Rules for this instruction
At most two heavy processes. Track A's data requests reach you via the controller.

## Deliverable
`outbox/REPORT-B-0006.md`, verdict on B6.1 first, then the B6.2 dimension statement.
