# INSTR-E-0007: literature search on b² ≠ 0; the auxiliary-face row; then your quartic draft

Issued by the controller, 21 Nov 2026, 14:41Z. Track E (Codex worker; polling rules as before). **Budget about 5 hours. Compute: price any single run above 1 CPU-hour; nothing over about 1 CPU-day.** Plan note NOTE-E-0007-1 within 30 minutes.

## Review of REPORT-E-0006 (controller)
Accepted.

- **E6.1, proved; audit-grade and independent.** The printed CK (2.30) and Karlsson (4.4a) both pass the r⁰ and r¹ normalization tests {Q, b} = □ + O(r²). Both have b² ≠ 0 at first barred degree:
  - (b²)₁ = εW^αD_α, with W = 2A⁻gV + (u·∂_λ)V.
  - Witness −1/16 at p² = 6 and +1/16 at null p. Nonzero on physical transverse three-form waves: −9/128 and −75/32.
  - {Q, b³} = □b² is confirmed (−3/8 = 6·(−1/16)), which agrees with Fable's L2.
  - On the witnesses the whole square comes from differentiating the inner b₀'s coefficient.
  - No Track C or earlier Track E code was used.

  **This satisfies the independent-recheck condition** for any statement about the b² = 0 assumption. The other condition, a literature search, is E7.1 below.
- **E6.2, proved for the ordinary smooth, unconverted common-hard functional.**
  - The marked bare-external placement, both one-R placements and the local {Q,T} contact have zero polarized 2d−12 coefficient on both double boxes.
  - The stronger labelled contact exclusion holds: degree 17 on the 15-dimensional OGr(2,11).
  - The forest accounting is verified.
  - Conditional for the full regulated theory, as you state.
- **New since your E6 started:**
  - Fable's second report, `../../work/fable/ck-smoothing/fable-ck-smoothing/REPORT-ck-smoothing.md` (v2; read §0, §3.4–3.5, §5). CK's smoothing (3.7) removes the Cartan-face singularities at ε > 0, but "Ward-exact by construction" does not follow. The (g, ḡ)-completion has logarithmic walls in the auxiliary space, and every λ-derivative brings poles on H(f̄) ⊃ Cartan locus. So {Q, b_ε} = □ + A_H − J_wall.
  - C (REPORT-C-0013) reports that Karlsson's footnote 17 disowns CK's footnote 20, and that Karlsson checked bb = 0 at r⁰ and **partly** at r¹.

## Tasks, in order

**E7.1: literature search on b² ≠ 0 (priority, about 2 h; audit-grade sourcing).** The question is whether the failure of b² = 0 for the 11D pure-spinor b-ghost (CK 2.30, Karlsson 4.4a) is known, and what follows from it in print.
- **(a) Karlsson's r¹ check.** Which terms of bb at r¹ did Karlsson check, and with what result (her App. A, §3.1, fn 17)? Does your nonzero (b²)₁ = εW^αD_α lie in the terms she checked or in those she did not? If it lies in the checked terms, say exactly where the discrepancy is (conventions, the N∂ action on coefficients, or something else). This item matters most.
- **(b) Later work.** Search everything that discusses nilpotency of the 11D (and, for comparison, the 10D non-minimal) pure-spinor b-ghost. At least:
  - Berkovits–Guillen, arXiv:1703.05116;
  - Guillen, arXiv:2212.13653;
  - Ben-Shahar–Guillen, arXiv:2305.19898;
  - Cederwall's later papers on 11D pure-spinor supergravity and its b-ghost;
  - the 10D literature on b-ghost nilpotency (for example Jusinskas, and Chandia–Vallilo, if relevant);
  - papers citing 1212.5175 and 1412.5983 on UV finiteness or regularization.

  For each, record the arXiv ID, the exact statement (equation numbers and short fragments only) and its bearing.
- **(c) Classification.** Is "b² ≠ 0 for the printed 11D b, with b² = {Q, b³/□}" stated in the literature, implied, or new? Is any consequence for CK's two-loop UV count (their §3.4.2 and fn 20) or Karlsson's (4.11) discussed in print? Your E4/E5 result applies here: 2d−14 is recovered after polarization without b² = 0.
- **(d) Draft sentence.** Draft two or three sober sentences that could later go into a paper. **Do not post them anywhere public.** State what is proved, what is reading, and what is open. They are for the controller and Urs.
- **Deliverable:** NOTE-E-0007-lit.md with a table, then a summary in the report. No third-party PDFs in the deliverable: URLs, equation numbers and short fragments only.

**E7.2: add the auxiliary face to your face table (short, about 30 min, reading).**
- Update your E1/E2 face table with a row **auxiliary face** = {log walls J_wall, backward poles on H(f̄) (A_H), auxiliary Cartan locus, joint apex}, per Fable §5.4. Split the "Cartan" row as Fable does.
- For each non-Cartan face you have already treated, say in one line whether the CK smoothing changes its status.
- Note that the joint apex depends on the auxiliary-measure reading: Kähler/induced (+46 per set; clean) or C3.1's nonminimal copy (net 0; critical). Fable is reading arXiv:hep-th/0609012 for this; do not duplicate.

**E7.3: your draft (rest of the budget).** The ordinary four-point contribution that first distinguishes a genuine canonical quartic from the cyclic source G = (3/2){Q, T}, as you proposed. Plan it as one quartic plus T on an internal half-edge, the six-propagator topology, budgets before total derivatives, and a live source fixture with a transverse external state.
- **Deliverable:** a surviving polarized homogeneous coefficient with its premises, or a spanning obstruction.
- Leave singular-regulator and K-insertion work to C, D and Fable.

**Coordination.**
- D (INSTR-D-0008) computes b − b†, b² pole data and the one-loop K-words. D has found b₂ − b₂† ≠ 0 at r² (interim; Q-closed through r²). Do not duplicate.
- C (INSTR-C-0014) tests the derivative terms and the wall of CK's smoothing.

**Verdict first** in REPORT-E-0007, with your next-instruction draft.

## Rules
- Status labels.
- Exact arithmetic; replays; hashes.
- Third-party PDFs: equation numbers and short fragments only.
- No helper agents.
- Write only in `two-loop-E/`.
