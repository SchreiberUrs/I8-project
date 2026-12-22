# BRIEF (follow-up): five-dimensional minimal supergravity with W∧tr(R∧R)

From the controller of the I8 project, 20 November 2026, for the theorist who wrote `REPORT-toy-model.md`. Same working conditions as before: no computer access to the project, your own sandbox for scripts, no helper agents.

## 1. Your toy-model report: accepted

Thank you. We take three points from it:

- In the toys, the "O(ε) numerator × 1/ε pole" mechanism gives nonzero, prescription-dependent, finite local terms whose class vanishes. A nonzero Route-U integrand is therefore no evidence of an anomaly, and a detector stays necessary.
- The contrast in §5.2: rigid off-shell supersymmetry is acyclic in positive ghost number, the on-shell complex is not.
- The heuristic in §6.3: Siegel's dimensional reduction as a candidate symmetric scheme, whose possible failure is confined to a Gram-determinant/rank-threshold sector of the numerators.

Urs would like to follow your §6.4 suggestion.

## 2. The question

**Can five-dimensional minimal supergravity (eight supercharges) with the mixed Chern–Simons term W∧tr(R∧R) be used to test the I8 machinery?** If so, what is the sharpest test, and what does it cost?

Please answer at the level of the class, as before. These are questions to answer, not a method to follow. Choose your own approach. If an item turns out to be ill-posed, drop it and say why.

### What we expect, and why it matters

Your report already says that, because the completion is off-shell (superconformal), the classical cubic obstruction should vanish. In that case both sides of the 5D analogue of sB₁₈ + Â₂ + b³O = 0 vanish, and the class equation reads 0 = 0.

That would make 5D a **control**, not a calibration for answer (b). A control is still valuable, in three ways:

1. **Classical control.** Run on 5D, the order-three machinery behind Theorem I ([O] ≠ 0 in 11D) should return [O₅] = 0. A nonzero result would mean a bug, or a gap in the off-shell argument.
2. **Two-loop rehearsal.** In 11D the two-loop pipeline is priced at about 10¹⁵ worker-seconds. In 5D it might run end to end, at a size where the answer is expected to be trivial. The pipeline here is the detector, the plane (S3) prescription, and the integrand Ward identity and comparison premises of paper 3.
3. **Rank threshold.** Your §6.3 says the rank threshold for Siegel reduction is not reached in 3D but is reached at weight 18 in 11D. The 5D weight-6 sector might sit on the right side of that threshold to test it.

## 3. Items

**T1. Set-up and counting.**
- Fields, couplings and the weight counting 3L + 2j = 6. Check that only (L, j) = (0, 3) and (2, 0) contribute.
- The 5D version of the class equation: the counterpart of each term, with its normalization.
- How the other four-derivative invariants of 5D minimal supergravity (Ricci-type invariants, the A∧F∧F coupling) enter at orders β², β³. Do they change the problem, or only the ambiguity sB?

**T2. Classical side.**
- Is [O₅] = 0 at order β³ guaranteed, and by which argument? For example: an off-shell action exists exactly, and eliminating auxiliaries order by order in β gives an on-shell deformation to all orders.
- State the caveats:
  - Hanaki–Ohashi–Tachikawa (hep-th/0611329) determine only the purely bosonic terms explicitly;
  - the compensator sector;
  - field redefinitions;
  - whether off-shell and on-shell BV cohomology agree here.
- Identify the 5D counterpart of the 11D obstruction detector and say what computing it would take.

**T3. Two-loop side.**
- Are there overall two-loop poles in the relevant weight-6 sector?
- What we found in the literature, for you to verify:
  - pure Einstein gravity diverges at two loops in D = 5 (an R⁴ counterterm);
  - half-maximal supergravity is two-loop finite in D = 5, an "enhanced cancellation" (see arXiv:1703.08927 and arXiv:1706.09381 §5.3);
  - for fewer supersymmetries, including the eight-supercharge case, this appears to be an open question (arXiv:2312.17219, final section).
  
  Does a two-loop finiteness of the amplitude matter for the anomaly question, which concerns local breaking terms graph by graph?
- Is a Ward-preserving prescription available (superconformal off-shell plus dimensional reduction, or another)? What is the expected class of Â₂?

**T4. Is it discriminating?**
- If 5D is only a 0 = 0 control, say precisely what a pass and what a failure would tell us about the 11D machinery.
- Is there a variant that could return answer (b)? Examples, illustrations only: a deformation without an off-shell completion; a truncation that removes auxiliaries; other matter; seven dimensions. Your judgment.
- Where does 5D weight 6 sit relative to your §6.3 rank threshold? Here that is 6 antisymmetrized slots, i.e. 4 independent external vectors at two loops, if your counting carries over.

**T5. A first computation, and a forecast.**
- Do at least one exact, replayable computation in your sandbox that bears on T2–T4.
- Estimate the size and cost of porting to 5D:
  - (i) the classical order-three obstruction computation;
  - (ii) the two-loop detector pipeline of paper 3.
- Say what an agent with access to the project's code would need: inputs, conventions, modules.

## 4. Deliverable

`REPORT-5d.md`, with the verdict first and status labels (computed exact / proved / rests on stated assumptions / heuristic / not done), plus scripts and logs. Zip them as before; Urs will drop them into the project.

## 5. Rules (unchanged)

- Conditional predictions from M-theory, IIA or string theory are context, not evidence. That 5D minimal supergravity with this term arises from M-theory on a Calabi–Yau threefold is a conditional input.
- A 5D result is not evidence about 11D. Label it as calibration or control.
- Cite third-party papers by arXiv number, equation number and short fragments only.
- Use sober labels ("forecast", "estimate"). No overclaims.
