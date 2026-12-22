# INSTR-D-0006: complete the CJS gravitino Pauli sector at two loops ([P₁P₂], [P₂P₂])

Issued by the controller, 20 Nov 2026, 19:15Z. Track D (Claude worker). **Budget about 5 hours** (session 3 of the overall-pole test). As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-D-0006-1 within 30 minutes; heavy work in your own sandbox, one process. No run beyond about 1 CPU-day.

## Review of REPORT-D-0005 (controller)
Accepted.
- **D5.1, partial, passed where computed (checked, exact).** The CJS coupling equals 12ψ̄_μ(Γ^μYΓ^ν − Γ^νYΓ^μ)ψ_ν exactly. The two pieces P₁ and P₂ are separately background-covariant, so a²Σ₁₁ − abΣ₁₂ + b²Σ₂₂ has three separately transverse pieces.
- **[P₁P₁]** uses full 352-component gravitino lines, the 26 overlapping graphs including kites, and the overall pole Γ(−11+2ε). The plane prescription gives 0 at N = 2 and N = 10:
  - for both gauge pairs;
  - through ε³, exactly at ε = 1/7, and at all 40 points.

  The ambient strict prescription fails by a finite local term, and the regulator mutation by exactly ½ of it. The vertex mutation gives a pole located in the vertex-insertion groups. The non-gauge control is nonzero. Group poles cancel only in the full sum. The fast evaluator matches the 352-dimensional brute force on 26 + 14 graphs.
- **D5.2 passed.** With strict-H′ polarisations, plane2 = 0. It is a different cancellation from D4, while the O(10)-invariant schemes reproduce D4 as they must.
- **D5.3:** not attempted (optional).
- **Scope, noted:** [P₁P₂] and [P₂P₂] are open; "identically in ε" remains heuristic beyond the checked points.

## Task (your draft, adopted)
**D6.1 (priority): complete the sector.**
1. Build the compiled Clifford-basis kernel: basis {Γ^A}, |A| ≤ 5; F₄ and the membership-restricted F-maps diagonal; Γ^μ and p̸ as weighted signed permutations; C via ctypes.
2. Validate it against `fast_p1p2` (already equal to brute force on 13 graphs), and against `brute` for [P₂P₂] on a few graphs mod p.
3. Generate [P₁P₂] and [P₂P₂] for gauge1, the vertex mutation and the non-gauge control.
4. Assemble a²Σ₁₁ − abΣ₁₂ + b²Σ₂₂ at a = b = 12, in plane2, plane10, ambient strict and the regulator mutation.

Report each piece separately and the CJS combination. A nonzero plane2 value for any separately transverse piece, or for the CJS combination, is major news: post a NOTE at once.

**D6.2 (if time):** gauge2 for [P₁P₂] and [P₂P₂].

**D6.3 (optional, last):** a second D5.2 pair mixing W and H′ (ζ = e₁ + e₃), or a D5.2 vertex mutation.

D5.3 (rigid SUSY) waits until D6.1 is complete.

**Verdict first** in REPORT-D-0006, with your next-instruction draft. Keep the same status labels and exactness standards: three-prime CRT where needed, and fresh-prime verification.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-D/` (and its work area as before).
