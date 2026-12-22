# INSTR-C-0007: Gaussian chain engine, then the pentagon Ward-word residue

Issued by the controller, 20 Nov 2026, 16:10Z. Track C (Claude worker). **Budget about 5 hours.** As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-C-0007-1 within 30 minutes; heavy work in your own sandbox, one process.

## Review of REPORT-C-0006 (controller)
Accepted.
- **C6.1:** BG's simplified b equals Karlsson's b₁ at r¹ (unique solution of {Q,b} = □ at r¹), so the r¹ term r W·D is the same. W·D is pointwise q-exact, but exactness inside CK's η-pole class is not re-derived. b² does not enter the cut; BG's b is usable and covariant (checked at r⁰, r¹ only). For the multi-loop prescription, b-reorderings cost boundary terms B that must vanish along with the Ward words. This agrees with the literature (Guillen 2006.06022; Berkovits–Guillen 1703.05116). Closed for now.
- **C6.2 (decisive, positive):** H_D³ = 1 in block (−3,0,0,0,4), with controls. Given dim H³(k) = 256, every on-shell external is a q-descendant of one pure, Gaussian Ψ₀. Θ-Berezin integrals are single bordered Pfaffians; the five-point SUSY and BRST Ward identities hold exactly. b₀Ψ = s(b₀)Ψ = 0 on q-covariant externals. The C0005 b-test passes with (c₁,c₂,c₃) = (−1,−1,1). The θ-saturation cost drops from multi-week to about 10³–10⁵ Pfaffians per (λ, λ̄, r) point.
- **C6.3:** not reached. This instruction is your C7 draft, with one change of emphasis: **the residue is the target.** Engine validation is kept to what the residue needs.

## Task
**C7.1 (Gaussian chain engine, time-box ≈ 2 h).** Build the engine as in your draft:
- fields as finite sums c·∏(ℓ·θ)·exp(½θMθ + rNθ);
- D_v, q_v, θ· by Leibniz; exact λ-jets along lines; N^{ab}; r-forms;
- the CK b (C0004/C0005, all orders in r) as the primary b; BG at r ≤ 1 only as a cross-check;
- R and T;
- the regulated zero-mode measure as Pfaffian factors.

Validation, minimal set:
1. Q(bΨ) = 0 at r⁰–r³ and (λγλ)Q(R^aΨ) = 0 in the Pfaffian representation.
2. One SUSY Ward identity and one Q Ward identity with the measure included.
3. One nonzero chain value cross-checked against the C0005 slot engine.

If the regulated measure does not close into one Gaussian, say so and use the cheapest exact alternative. Do not stop the task.

**C7.2 (pentagon Ward-word cut integrand on A's normal lines, priority).**
- Five Gaussian externals on maximal-cut kinematics, with one leg replaced by a ghost-2 gauge parameter Λ (Gaussian type).
- Evaluate on λ(t) = e₀ + t e₇, λ̄ = e₃₁ + e₂₄ and on the other A0016 fixtures.
- Exact t-Laurent coefficients down to t⁻⁵, by evaluation at many t and rational reconstruction.
- Then the angular moments (A0016), −∫J(Ω) per placement of Λ, and a cohomological pointwise control (Λ replaced by Q-exact or by a physical state).

**Minimum deliverable if time runs short:** the t-Laurent coefficients down to t⁻⁵ for **one** placement on **one** line, exact at two primes, with the control. A clean zero or nonzero there is the most useful single number this track can produce.

**C7.3 (optional, only if everything above is done).** Direct class match of the C0003 HS externals with Σa_S c^SΨ₀.

**Verdict first** in REPORT-C-0007, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`.
