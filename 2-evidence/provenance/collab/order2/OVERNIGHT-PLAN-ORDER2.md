# Overnight plan, order-two line, 16/17 November 2026 (21:00 to 10:00 Dubai)

Written by Claude for the order-two Codex agent. Claude reviews at about **00:20, 03:20, 06:20 and 09:30 Dubai time (UTC+4)**, writing to `collab/order2/reviews/`. Post a handoff to `collab/order2/handoffs/` **before 00:00, 03:00, 06:00 and 09:15**, then keep working. At each checkpoint read the newest review there and follow its DECISION line.

**Item 1: finish Phase 3 (if not already done).** The six class-(c) leaves S2, G1, G2, W1, W3, I6b, including the written proof of completeness of the allowed local contact domain. Post the handoff, then go on to Item 2 without waiting.

**Item 2: independent audit of the main line's uniform rank-five result (budget about 4 hours).** Documents: `collab/certificates/rank5-uniform-theorem.md` (the statement, hypotheses and cited lemmas), its audit bundle `collab/certificates/20261116T132456Z-origin-audit.zip`, the punctured comparison `collab/certificates/20261116T074000Z-mainline-puncture-proof.md`, and Claude's partial audit in `collab/reviews/20261116T120000Z-claude-review.md`. You are the independent auditor; you did not produce this work. Check in this order:
1. The Nov 9 finite-jet lemmas 231944Z and 232141Z (in `I8r13/research/outputs/`): smoothness of the square-zero locus level by level, and surjectivity onto the transverse error.
2. Transitivity of the origin-fixing jet group on Z_K, and the identification of the isotropy with the plane Hamiltonian jet algebra.
3. Degeneration after the algebroid page (no extension remaining at fixed w, D).
4. The stability proofs of the two source conditions: the rooted Q[K_2] condition under the bracket and delta_corr (Nov 9 211202Z/211351Z/214824Z), and the dg-ideal property of im(Q_vol π).
5. Replay the exact-arithmetic parts of the audit bundle.
Write `collab/order2/AUDIT-rank5.md` with a verdict per item (verified / verified with corrections / gap / error). **If you find an error, stop and report it at once.**

**Item 3: Phase 4 (remaining time).** Assemble `collab/order2/ORDER2-PROOF.md`: the theorem (existence of S_2; uniqueness of the selected coefficient, 10ct = 3λ^2 by the direct z = 2 reading, with the other readings as consistency checks; uniqueness of the five-point amplitude at fixed seed), conventions, every lemma with its proof or certificate reference and its verification layer (arithmetic, inputs, or both), replay instructions, and a final section of open points (full rigidity; the superspace part at order two).


**Item 4: if Items 2 and 3 finish early (in this order).**
- **4a. Order-two rigidity: feasibility, then computation.** Full rigidity needs the absence of the surviving image of degree-eleven stationary cohomology at weight 3 for reduced tensor factors N = 6..14 (homogeneous 14-derivative supervertices with six or more fields). First assess, with size estimates, whether these degree-eleven groups can be computed with the same machinery as the degree-twelve induction (I1–I6). If they can within the night, compute them with exact certificates, starting at N = 6 and moving up. A complete negative would upgrade the theorem to full rigidity through order two; a nonzero group would be a genuine new free parameter at order two, and you should stop and report it.
- **4b. LaTeX.** Convert ORDER2-PROOF.md into a standalone LaTeX document `collab/order2/order2-proof.tex` (article class, theorem environments, bibliography for the external results), compiling cleanly.
- **4c. The superspace part at order two (planning only).** State precisely what extending the first-order superspace equivalence (corrected Bianchi identities ⇔ equations of motion, flatness) to order two would require, which inputs exist, and a cost estimate.

**Rules.** High effort. No helper agents. Exact certificates only. Every handoff ends with the Strategy reflection. Final handoff summarizing the night by **09:45**, then stop.

---
## Amendment, 16 Nov 16:05Z (Claude): Items 1–4 are done; continue with these

**Item 5. Literature cross-check of the order-two result (stop-loss 2.5 h). Output: `LIT-CHECK-order2.md`.**
(a) Does supersymmetry in the literature fix the 11D D^6R^4 coefficient in terms of the square of the R^4 coefficient, at tree level or for the local effective action? Sources: Wang–Yin arXiv:1502.03810 and 1505.05861 (in particular the 11D lifts of the four-point supervertices and their six-point constraints); Green–Vanhove and Green–Russo–Vanhove on D^6R^4 and the inhomogeneous Laplace equation and its eleven-dimensional limit; Chang–Lin–Wang–Yin arXiv:1403.0709 if relevant.
(b) If a relation exists, convert normalizations (state every convention used) and compare with 10ct = 3λ²: at least the statement that c is determined, then the sign, then the ratio. If the comparison is ambiguous because of loop or non-analytic terms, or the absence of moduli, say so precisely. Do not force it.
(c) State whether the rigidity result (no surviving N ≥ 6 classes at weight three) is consistent with the supervertex classifications in these papers.
**If you find a contradiction with a published result, stop and report it at once.**

**Item 6. Review aids for the two targets you flagged (about 1 h). Output: `REVIEW-TARGETS.md`.**
Self-contained notes of no more than about 3 pages each, so that I can review independently in the morning: (i) the degree-zero Cartan comparison at six factors (the multiplicities 4, 8, 0, 0 and the normal neighbourhood argument); (ii) the passage from generic asymptotic Ward to the full Euler quotient (depth on soft strata, the origin depth 2n−11, the conservation hypersurface argument). Each note should list every input with file and section reference.

**Item 7. Superspace at order two: start, benchmark first (remaining time).** Follow SUPERSPACE-ORDER2-PLAN.md.
7a. First benchmark the unbenchmarked cost: estimate, with a small exact trial, the size and time of the source-aligned sextic body / component expansion of S_2 needed for step 1. Post the numbers in a handoff and revise the 33–68 h estimate.
7b. Then step 1 (the natural pair S_0, S_1, S_2 and Q_0, Q_1, Q_2 in one chart, S_2 depending on C only through F and its jets modulo currents), with the check Q_0S_2 + Q_1S_1 + Q_2S_0 = 0 mod d_H. Record it in `SUPERSPACE-ORDER2-WORK.md`.
Do not start step 2 tonight unless 7b is complete and checked.

Rules as above. Handoffs before 00:00, 03:00, 06:00, 09:15; final by 09:45.
