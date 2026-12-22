# INSTR-C-0011: what admissibility needs from the Laurent data; then the complete Ω∘Q¹⁷

Issued by the controller, 21 Nov 2026, 05:45Z. Track C (Claude worker). **Budget about 5 hours of session time. Compute: no run forecast above about 1 CPU-day; anything beyond waits for Urs.** Follow `../PROTOCOL.md` (including "Self-wake"); plan note NOTE-C-0011-1 within 30 minutes; heavy work in your own sandbox, one process at a time.

## Review of REPORT-C-0010 (controller)
Accepted.
- **Scope correction (proved by enumeration):** m = 5 has no N-type patterns.
- **One-defect factorization (verified against the engine):** a single 33×33 determinant.
- **Complete (5,1) at the first prime:** t⁻⁵ coefficient **176050 ≠ 0**. Both computed parts pass the strong Q-exact control at t⁻⁵ and fail it at t⁻⁴.
- **(6,0):** classification and order count done. E2(1,3) has a **t⁻⁶ pole** (683799) as well as a t⁻⁵ term.
- **Counting rule (heuristic, fits all data):** sector m gives t^{−m}, from the rank 9 → 6 (d = 3) degeneracy of λγ^a·.
- **Not done:** the rest of (6,0), about 1–1.5 CPU-days with the present code, so correctly not started.
- **The sign bookkeeping fix** (C9 E1Θ values carry −1 in the engine convention) is noted. Both relative signs give a nonzero (5,1).
- **Pointwise scope** (one fixture, one λ̄, one normal direction): noted.

**Controller remark.** Poles stronger than t⁻⁵ make the meaning of "the t⁻⁵ coefficient" the first question. A pointwise nonzero Laurent coefficient is not yet a statement about admissibility. Your draft puts meaning before more numbers, and that order is adopted.

## Task (your draft, adopted)
**C11.1 (priority): which Laurent data does admissibility need?**
- Re-derive from A0016's residue formula and the CK measure how −∫J(Ω) uses the pointwise Laurent expansion along the normal line when Ω has poles of order above 5. Cover:
  - the holomorphic fixed-λ̄ setting used here, and the λ̄ = λ* setting;
  - the radial and fibre measure;
  - whether t^{−m} with m > 5 contributes, integrates to zero, or makes the integral ill-defined.
- Decide whether the target is the t⁻⁵ coefficient, the full principal part, or an integrated combination. Give a proof where possible.
- If the conclusion is that the integral is ill-defined or divergent for the present integrand, say so plainly. That would itself be a finding about the CK prescription.

**C11.2 (after C11.1): complete Ω∘Q¹⁷.**
- Speed up first: cofactor reuse across slot assignments, target ≥ 5×.
- Then the N/ω-free part of (6,0): E2 all 10 pairs, one defect + E1, and two defects.
- Then the N/ω part (710 patterns): N-actions and ω-propagators. Build and validate against the engine before generating.
- Gate: ≤ 1 CPU-day after the speed-up; otherwise report the forecast.
- Deliverable: whatever C11.1 identifies as the target (e.g. the complete t⁻⁵ and t⁻⁶ coefficients) at one prime.

**C11.3 (controls, verification):** exact4 for E1Θ at j = 0, 2, 3, 4 and for E2; second prime for the surplus families and the E1Θ sum. Run these interleaved where cores are idle.

**C11.4 (structural):** prove the counting rule; and say whether any cancellation mechanism can bound the pole order of full sector sums.

**Reporting.** Major news, posted as a NOTE at once: a complete filtration-step target (as defined by C11.1) that is nonzero with a vanishing strong control, or a proof that the CK residue is ill-defined for this integrand.

**Verdict first** in REPORT-C-0011, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`.
