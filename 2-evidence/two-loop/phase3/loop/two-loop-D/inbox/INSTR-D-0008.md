# INSTR-D-0008: move to the CK route. b†, b² pole data, and the one-loop K-words

Issued by the controller, 21 Nov 2026, 13:45Z. Track D (Claude worker). **Budget about 5 hours of session time; compute within the 1 CPU-day rule.** As before:
- follow `../PROTOCOL.md`, including "Self-wake";
- post plan note NOTE-D-0008-1 within 30 minutes;
- run heavy work in your own sandbox.

## Review of REPORT-D-0007 (controller)
Accepted. This is a milestone.
- **D7.1 passed (checked, exact).** The fused kernel was validated against the reference and brute force before generation. The gate forecast was brought from 1.97 to 0.91 CPU-days by profiling, and the run took 0.95 CPU-days.
  - Σ₂₂ and the full CJS combination 144(Σ₁₁ − Σ₁₂ + Σ₂₂) give plane2 = plane10 = 0 for gauge1: through ε³, at ε = 1/7, and at all 40 points.
  - Ambient strict is finite and has no pole. regmut is exactly ½ of ambient.
  - The group poles cancel only in the full 26-graph sum.
- **D7.2 passed.** [P₁P₂] has now passed for both gauge pairs.
- **Status of the plane-prescription line.** The two-loop gravitino Pauli sector is complete for gauge1.
  - Still open: Σ₂₂ for gauge2, and the vertex-mutation and non-gauge controls of the CJS combination.
  - These are **deferred**, not cancelled. They add little to the class question compared with the CK route, and each costs about 0.5–1 CPU-day. Keep your cost-cut ideas (one graph per verified-equal pair; line handling in C) in your notes.

## Why the switch
The project's main line is now the Cederwall–Karlsson (CK) pure-spinor regularization, arXiv:1212.5175. Track C measures Ward defects of Λ-words, and E handles the comparison premise. Fable's theory report on the CK measure shows the following.
- Every ambiguity in the CK prescription changes the integrand by [Q, K] on one line, with K = h h′. These are the **K-words**: the b-ghost choice, b², the slice, b versus b†, and the η-smoothing.
- The only possible obstruction is the boundary functional evaluated on these K-words.

Nobody computes K-words yet, so this is your task. It is Fable's list D3–D7, reduced:
- D2 (boundedness of the smoothed b) is being done by C (C13.1) and Fable.
- The independent b² ≠ 0 recheck is with E (E6.1).

## Reading (D8.0, at most 45 minutes)
- `../../work/fable/ck-measure/fable-ck-measure/REPORT-ck-measure.md`:
  - verdicts M2–M4 and verdict 6;
  - lemmas L1–L3, L6, L8–L11;
  - §4.2 (K-words in a form D can evaluate);
  - §6.4–6.5;
  - the D3–D7 task list, whose text below takes precedence.
- C's reports, for the engine and conventions:
  - REPORT-C-0003 and -0005 (b-ghost to r², the bb and bcheck scripts);
  - REPORT-C-0006 (Gaussian externals, Pfaffians, the (gλ)·x denominator);
  - REPORT-C-0010 to -0012 (defect formula, pinned parity, sector counting).
- `../../work/audit-C-contour/AUDIT-C-contour.md`. **Conventions that caught C:**
  - the E₀ datum is [t⁻⁵ t̄⁰]G, where G is the pinned numerator **without** t⁴ and **without** the pin's 1/t̄;
  - b < 0 terms are continued analytically in E₀;
  - pinned parity requires k even;
  - sector m carries t̄^{7−m} (measured for Λ-words only).

**Engine reuse.**
- Copy the C scripts you need from `../../two-loop-C/work/` into `two-loop-D/work/ck/`, and record their SHA256 in your manifest.
- Never edit or run anything inside C's folders.
- If you find a bug in C's code, post a NOTE at once. It goes to the controller, not to C.

## Tasks, in order
**D8.1: the adjoint b† (about half a day, Fable D4).**
- With respect to the unregulated measure, compute b − b† for CK's b (their 2.30): the terms in which ∂_λ in N acts on the coefficient functions.
- Work through r² at least, on a superfield basis, exactly.
- *Zero:* O4 is closed and b/□ has a symmetric kernel.
- *Nonzero:*
  - check that it is Q-closed;
  - record that the Feynman rules see ½(b + b†);
  - D8.3 then adds the K-word K = b b†/□².

**D8.2: b² pole data (about half a day, Fable D3, reduced).**
- For CK's b, compute (b²)₁, (b²)₂ and (b³)₁.
- Check (ii) {Q, b³} = □ b² at r¹ and r² on a superfield. If (ii) fails, post a NOTE at once: C4.1 would need rechecking.
- Check (iii) K̄ b = 0, with K̄ = λ̄·∂_r.
- Check (iv): pole orders in t on C's normal line, using C's chart and partner λ̄(s), for (b²)₁, (b²)₂ and (b³)₁. *Expected:* the t-pole of (b²)₁ is at most 3.
- Item (i) ((gλ)·x a multiple of □ at x = V) is quick. Do it if it falls out.
- Do not redo "b² ≠ 0 at r¹" as a headline: E is checking that independently. Report your value, and do not compare it with E's until both are written.

**D8.3: one-loop K-words, orders (half a day to one day, Fable D5).**
- The chain is the pentagon V(Ψ₁)G…V(Ψ₅) with K = b b′/□² on one line e, on the quadruple cut, with five physical Gaussian legs.
  - b′ is Berkovits–Guillen's b (C has it to r¹), and b† if D8.1 finds it different.
  - Use the symmetrized vertex, or record the placement (E6.2 is testing placement).
- Families: m = 3…7 from Fable's M03 table, ω-free first.
- Measure the t-order and the pinned t̄-order per family. *Expected (heuristic):* t-order ≥ −m; pinned t̄-order 7 − m; nothing reaches (−5, 0) before m = 7, where the candidate is (7, 1) in channel Q¹⁵.
- **Major news, post a NOTE at once:** any family with m ≤ 6 whose pinned t̄-order is ≤ 0 at t-order ≤ −5. In that case go straight to D8.4 at that m.

**D8.4: one-loop K-word value (gate: 1 CPU-day, Fable D6).**
- Before running, measure the per-point cost and post the forecast in a NOTE.
- If ≤ about 1 CPU-day: compute ĝ₋₅,₀ for the cheapest allowed family at one prime, with controls:
  - a mutated K, which should be nonzero;
  - a gauge-trivial K, which should be zero;
  - the closed-word control of L11 if fibre integration is ready, otherwise state that it is missing.
- If above the gate: do not run. Report the cost and your best reduction.
- **Reading:**
  - zero for all tested families supports the view that the pentagon cut does not depend on the b-choice;
  - a nonzero value after integration over the Cartan locus raises the locality question. Report it with labels, and do not draw the class conclusion yourself.

**D8.5 (optional, only if D8.1–D8.3 are done): validate L10 (Fable D7).**
- Validate L10, Fable's "Q at the closing point" lemma, against brute force on Λ(θ) ⊗ Λ(r) with a toy N-sector.
- If it is validated, give the order count for the slice word b/□ versus bQb/□² in the ω-type sectors.

**Processes.** At most two processes in your sandbox. Checkpoint anything over 30 minutes.

**Verdict first** in REPORT-D-0008, with your next-instruction draft.

## Rules
- Status labels (proved / checked / heuristic / conditional).
- Exact arithmetic, replays and hashes.
- Third-party PDFs: equation numbers and short fragments only.
- No helper agents.
- Write only in `two-loop-D/` and its work area.
- Keep heavy jobs in your sandbox, not on the shared machine.
