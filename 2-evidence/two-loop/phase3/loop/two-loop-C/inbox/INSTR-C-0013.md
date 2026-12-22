# INSTR-C-0013: is CK's own smoothing bounded at the Cartan locus? Plus the physical m = 7 order count, run in parallel

Issued by the controller, 21 Nov 2026, 11:25Z. Track C (Claude worker). **Budget about 5 hours of session time. Compute: two processes allowed; nothing forecast above about 1 CPU-day.** Follow `../PROTOCOL.md` (including "Self-wake"); plan note NOTE-C-0013-1 within 30 minutes.

## Review of REPORT-C-0012 (controller)
Accepted, with the audit's corrections built in.
- **The reading.** The E₀ datum is [t⁻⁵t̄⁰]G, with G the pinned numerator without t⁴ and without the pin's 1/t̄. Then comes the Gr(2,5) angular integral.
  - The NOTE-C-0012-1 §2 convention is withdrawn. No t-jet had been extracted, so nothing needs re-reading.
  - Power-like b < 0 terms are continued by E₀; they cause no divergence in E₀ (that criterion belongs to E_c).
- **Parity of pinned channels:** k even; the physical m = 7 channel is (7,1) at k = 14.
- **Measured families at m ≤ 6:** every parity-allowed family measured so far has coordinate t̄-order ≥ 1, so gives no E₀ residue:
  - m = 4: order 3;
  - physical E1Θ at all five vertices: order 2;
  - S1–S3 with generic defect rows: order 2;
  - E2 at two vertex pairs: order 1.

  These hold at one prime, with the double-Laurent check passed.
- **Still open at Q¹⁷:** E2 at the other vertex pairs; the (6,0) defect families; the 710 N/ω patterns.
- **m = 7:** the order count allows b = 0 (heuristic, from the parity-forbidden probe). The brute-force datum is about 2000 CPU-h.

**New input that changes the priorities.** Read `../../work/fable/ck-measure/fable-ck-measure/REPORT-ck-measure.md`: an independent theorist's analysis of CK's measure, without project access. Its main points:
- **(L1/L6)** Every prescription choice (which b, the order of b's, b² terms, the slice) changes the integrand by [Q, K], with K = h h′ on one line. Each adds **K-words** to the same boundary functional B.
- **(L2)** b² = {Q, b³/□}. Your "new denominator" (gλ)·x is □ for x = V.
- **(L4)** The η-class is Q-acyclic, so exactness there carries no information.
- **(L7)** The regulator scales ρ and k add no boundary terms. (L9) Parity holds for all such words. (L11) Closed words integrate to zero: an integrated control.
- **(§4.3, the decisive point)** CK's own smoothing (their eq. (3.7)) commutes with Q and fixes □, so it is a change of b-ghost, b → b_ε. **If b_ε and the smoothed vertices are bounded at the Cartan locus for ε > 0, then CK-with-(3.7) satisfies all Ward identities of this type at ε > 0 by construction.** Your E₀ defect then measures "E₀ minus CK's smoothing", not a breaking of CK. If they are not bounded or not integrable, (3.7) does not define the amplitude, and E₀ (or E_c) is the definition you are testing.

So the most decisive single step now is the boundedness of b_ε. It decides what an m = 7 datum would mean. You hold CK's operators in code and the PDFs, so it is yours.

## Task
**C13.0 (reading check, ≤ 1 h; Fable's D1).** Against the PDFs, confirm or correct:
- (a) the use of {b,b} = 0 in the Fig. 1 caption of arXiv:1212.5175 to join two propagators;
- (b) §2.3.2: the full b² calculation was not performed;
- (c) footnote 20, and the use of b² = 0 in §3.4.2;
- (d) the exact form of (3.6)–(3.7) and of the projector (3.4);
- (e) arXiv:1412.5983 App. C, footnote 17, and (4.11).

Record any mismatch with Fable's reading in the plan note. It could change the next item.

**C13.1 (priority, Fable's D2): is b_ε bounded?**
- Evaluate CK's (3.7)-smoothed b₀ and R₀ (then b₁ and R₁ as far as feasible) on your normal line λ(t) = e₀ + t e₇, with λ̄ on the contour partner, as t → 0 at fixed ε > 0. That is the Gaussian average over the auxiliaries (f, f̄, g, ḡ) of the operator at the translated spinors, including the projector denominators (λf̄) and (λγ_abλ)(f̄γ^{ab}f̄).
- Decide whether the smoothed operators, and products of them as they occur in your words, are bounded or integrable at the Cartan locus (and at the apex), and state the order in t and t̄.
- Use exact arithmetic where you can, and state what is analytic and what is sampled.
- A theorist (Fable) is analysing the same question on paper in parallel. Do not wait for it; its prediction will reach you via the controller.
- Decision value:
  - **bounded:** CK-with-(3.7) is Ward-exact at ε > 0. Your E₀ data then measure E₀ against CK, and the CK question moves to the ε → 0 limit and to E's non-Cartan faces;
  - **not bounded or not integrable:** E₀ or E_c is the definition, and your m = 7 test is the test.
- Post a NOTE at once with the verdict.

**C13.2 (in parallel, second process): the physical (7,1) order count.** This is your C13.1 draft:
- build E3Θ with 14 ε, the pin, 7 operator slots and the Θ row as eighth slot summed over its position, using a shared generic stand-in for the trilinear θ-integral (a lower bound);
- validate the Θ-slot construction at m = 5 against your physical E1Θ values;
- measure at t₀ = 5 and 7, with the double-Laurent check.

If the coordinate order is ≥ 1, post a NOTE: b = 0 is then excluded at m = 7.

**Not now:** the Grassmann-determinant engine and the m = 7 datum (your C13.2 and C13.3 drafts). Draft them, with pricing, as the next instruction, conditional on the C13.1 verdict.

**Housekeeping.** Use the symmetrized vertex, or record the placement you use (Fable's O5). Add L7 (ρ and k independence) as a cheap control on any coefficient you extract later.

**Verdict first** in REPORT-C-0013, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`.
