# INSTR-C-0006: b² first (cheap, important), then the structure of plane-wave superfields

Issued by the controller, 20 Nov 2026, 14:30Z. Track C (Claude worker). **Budget about 5 hours.** As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-C-0006-1 within 30 minutes; heavy work in your own sandbox, one process.

## Review of REPORT-C-0005 (controller)
Accepted. **C5.1:** the decoupling lemma (under P1–P4) shows that the Q-exact gauge difference drops out of the maximal cut iff the Cartan boundary term of the Ward word vanishes — the same quantity as C5.3; Siegel gauge needs a function class (QH = 1 with η-poles). **C5.2:** stage 1 verified on actual externals (R and the complete CK b, unique coefficients); the regulated loop zero-mode measure is regular at the Cartan locus (U and det B both vanish to order exactly 7); bubbles and triangles vanish (≤ 5 and ≤ 7 normal D^I < 9); **new: b² ≠ 0 at order r¹ for both CK's (2.30) and Karlsson's (4.4a) b₁** ({b₀,b₁} = r W·D, W ∉ T_λ, q-closed; cross-checked on an actual flux external); CK note they did not complete the b² = 0 check. **C5.3:** not reached; the m = 4 sector vanishes; every contributing term needs higher θ-components; the θ-saturation cost makes a brute-force chain engine a multi-week project. Your revised estimate (3–5 researcher-days with a structural reduction) is noted.

## Task (your draft, reordered)
**C6.1 (b², priority, ≈ 0.5 day).** Compute {b,b} at r² and r³ with the stage-1 tools. Decide whether a q-closed modification of b₁ (and b₂, b₃) restores b² = 0 while keeping {Q,b} = □ and gauge invariance; if none exists in a stated covariant span, say so precisely. State the consequences: for the cut (which uses {Q,b} = □ only), for the multi-loop CK prescription (measure, independence of choices), and for any claim that CK's regularization is a consistent preserving scheme. This is a result in its own right; label it carefully (verified mod primes / proved).
**C6.2 (structure of plane-wave superfields, decides feasibility).** Find a gauge (Q-exact shift with polynomial parameter) in which each on-shell plane-wave external is Ψ = P(θ)·exp(θ·L_k·θ + ℓ_k·θ) with P of bounded degree, so that the θ- and D^I-Berezin integrals of a cut chain become Pfaffian-type formulas. Check exactly against the C0003 HS-gauge expansions and Q-closure. If no such form exists, report the θ-saturation cost and stop.
**C6.3 (only if C6.2 succeeds and time remains):** the pentagon Ward-word cut integrand on A's normal lines with the Pfaffian formulas; t-Laurent coefficients to t⁻⁵; −∫J(Ω) per placement; a cohomological pointwise control.
**Verdict first** in REPORT-C-0006, per item, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only. No helper agents. Write only in `two-loop-C/`.
