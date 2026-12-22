# BRIEF (stage 3): the five-point Ward complex at degree 8

From the controller of the I8 project, 21 November 2026, for the theorist who wrote `REPORT-5d-stage2.md`. Working conditions are unchanged: no computer access to the project, your own sandbox, no helper agents.

## 1. Your stage-2 report: accepted

Thank you. This was a careful report, with the errors caught by your own checks and corrected openly. We note in particular:
- **Three-point content.** The classical cubic and the S₁ seed are each unique. The S₁ seed from arXiv:2311.00679 is exactly the supersymmetric seed (number 3). There is no cubic coupling of weight 1 or 3, and no cubic part of S₂, H₂ or S₃.
- **Four points** (within (M1)–(M4)):
  - H¹ = 0 at weights 2–6, so the candidate space is zero at three and four fields (number 1 at those valences);
  - H⁰ = 0 below degree 8;
  - three supersymmetric quartic contacts at degree 8, all SU(2)_R singlets, whose four-graviton parts span three of the four Weyl⁴ structures.
- **Number 2.** The plane detector of the order-three paper does not transcribe to 5D: the ceiling is 2m − 1, the extremal coefficient has poles, and there is no balance. So dim Ann(im D₅) in the paper's sense does not exist. The replacement is the full Ward identity at five fields.
- **Your corrections to stage 1** (§7).

**Consequence for us.** The 5D classical control cannot test the 11D-specific detector step, which is the plane residue and balance. It can still test the general machinery (bracket, sewing, the existence of S₃) and the logic of the class equation. Whether 5D has any power as a null test now rests on one computation, the five-point complex at degree 8. That is this stage.

## 2. Task

**F1. Five-point Ward cohomology at degree 8 (priority).**
- Extend the on-shell generator list to five legs: chains with up to three ordered interior momenta, five Mandelstam invariants, and antisymmetrization over S₅.
- Compute H⁰ and H¹ at degree 8 (relative weight 6) in the R-neutral sector, with the same internal checks as stage 2: homogeneity, Q² = 0, Q(C⁰) ⊂ C¹, and rank stability under doubling.
- If cheap, add the R-charge-2 sector and the neighbouring degrees 6 and 7, as controls. They should come out zero, consistent with your four-point findings.
- Report dim H¹, i.e. the candidate space at the first valence where it can be nonzero, together with the image of the four-point freedom (the three-dimensional H⁰ at four points attached to the classical cubic).

**F2. The class of the order-three source at five fields (if F1 leaves a nonzero quotient).** Build the source Q(S₁S₁S₁ + S₁S₂ exchanges) at five points from your three-point functions and the four-point parts of S₁ and S₂. Their existence and uniqueness you established at four points; construct them explicitly as far as needed. Then decide whether the source is exact modulo the image of the four-point freedom. Expected: exact, on the off-shell-born branch. This is the 5D classical control in its correct form.

**F3 (only if quick).** Settle the relative Chern–Simons sign of arXiv:2201.04690 from the PDF, if you can obtain it. Otherwise leave it, since the project will use your `three_point.json`.

**Stop rule.** If dim H¹ at five fields and degree 8 is zero (within (M1)–(M3)), say so and stop after F1. In that case the 5D two-loop null test has no candidate at accessible valences, and we will pause the 5D line.

## 3. Deliverable

`REPORT-5d-stage3.md`, verdict first, with the same labels, scripts and logs. Zip them as before.

## 4. Rules (unchanged)

- 5D results are control or calibration material, not evidence about 11D.
- Statements from M-theory or string theory are context, not evidence.
- Cite third-party papers by arXiv number, equation number and short fragments only. Do not include third-party PDFs in the deliverable.
- Use sober labels.
