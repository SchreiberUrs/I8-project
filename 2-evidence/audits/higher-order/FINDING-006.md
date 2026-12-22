# FINDING-006 — "H⁰₁₈,adm" is not defined

**Severity:** minor.

**Claim / location:** T2-order-four-condition, CLAIMS.yaml line 689 ("[R₂₄] = 0 in H¹₂₄/(S₁,H⁰₁₈,adm)"); Proposition 3.10, sec-equation.tex line 81.

**What is wrong.** "Admissible" closed changes H₁₈ of the order-three fill are not defined. RESPONSE-007 says "with the actual matching freedom understood". The size of the quotient, hence the content of the condition, depends on this: if every closed weight-18 local functional were allowed, more classes [R₂₄] would be acceptable than if the matched physical weight-18 couplings are held fixed.

**Evidence.** Own derivation D3 (NOTES.md): B₁₈ is fixed by sB₁₈ = −Â₂ − b³O up to closed H₁₈; R₂₄ shifts by (S₁,H₁₈), and (S₁,·) maps closed to closed and exact to exact (checked in own/order4_model_check.py), so the quotient is well defined for any subspace H⁰₁₈,adm ⊂ H⁰₁₈ — but which subspace is meant is not said.

**Proposed fix.** Add: "H⁰₁₈,adm is the space of classes of closed local ghost-number-zero weight-18 functionals by which the order-three fill may be changed without changing the matched lower data of §2.2 (in particular the matched physical couplings at weight 18)", or whatever the intended definition is.
