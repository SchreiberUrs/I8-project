# FINDING-008 — Prop. 3.9: the consistency identities are implied by the rescue itself; "What 'formal' leaves out" can be sharper

**Severity:** minor (exposition; the proposition is correct).

**Claim / location:** T2-higher-order-witness (CLAIMS line 679); Proposition 3.9 and the paragraph "What 'formal' leaves out", sec-equation.tex lines 75-79.

**What is wrong / could be sharper.**
1. On the ray, ½(P,P) + qM₂ = 0 already implies (P,M₂) = 0, since (P,(P,P)) = 0 by Jacobi. So for *any* rescue the Wess–Zumino identities of the loop breaking are automatic and can never exclude it; the content of Prop. 3.9 beyond this is that the gradings and the counting admit M₂ = −q⁻¹·½(P,P), i.e. that −b³O and −b³C have admissible ghost numbers, weights and insertion orders. Saying this makes the strength of the result clear.
2. The limits paragraph says "genuine loop coefficients obey relations as functionals of the full action that it does not impose". The most concrete such relations deserve naming: the genuine pure two-loop breaking Â₂ is a functional of pure CJS and does not depend on S₁, S₂ or b, whereas M₂,₀ = −b³(S₁,S₂); the genuine one-insertion breaking is linear in S₁. (The "fixed ray" remark covers b only.)
3. Grammar: "…and it is stated on one fixed ray β³=b³q, genuine loop coefficients obey…" is a comma splice.

**Evidence.** D2 in NOTES.md; own/bv_witness_check.py and own/order4_model_check.py (order-by-order checks of both identities in concrete BV models).

**Proposed fix.** Add after Prop. 3.9: "On the ray the identity (P,M₂) = 0 follows from ½(P,P) + qM₂ = 0 by Jacobi; the content of the proposition is that the counting and the gradings admit this M₂." In the limits paragraph: "… on one fixed ray β³ = b³q. The genuine Â₂ is a pure-CJS functional, independent of S₁, S₂ and b, while M₂,₀ = −b³(S₁,S₂); the genuine one-insertion breaking is linear in S₁; these and other relations …".
