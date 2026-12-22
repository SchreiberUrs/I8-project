# FINDING-002 — "Not implied by the order-three equation" is proved only formally (by consistency); in CJS it is open

**Severity:** should fix (scope of a statement; no change of the derived condition itself).

**Claim / location:**
- T2-order-four-condition, CLAIMS.yaml line 689: "It is not implied by the order-three equation: adjoining a closed central ghost-one line Z ... violates order four."
- Two-loop paper §3.4, sec-equation.tex line 83: "The condition does not follow from order three: a closed central ghost-one line Z ... (proved; no such line in CJS is asserted)."
- Status row 47 (sec-intro.tex line 98): "order four adds [R₂₄]=0, not implied by order three".

**What is wrong.** The central-line example (which I verified, see below) shows that the order-four condition is not a consequence of the order-three equation *together with the formal BV consistency identities* in an abstract graded Lie algebra extended by a central element Z. It does not show that, in the actual local BV complex of CJS with its actual H¹₂₄ and lower images, order three fails to imply order four. The evidence says so itself: RESPONSE-007, "This proves nonimplication by consistency; it gives no such line in physical CJS", and "A zero relative target would make the condition automatic." The CLAIMS note and the paper's parenthesis carry the caveat, but the headline sentences ("It is not implied by the order-three equation", "does not follow from order three", row 47 "not implied by order three") state an unqualified non-implication.

**Evidence.**
- Own derivation (NOTES.md D3, written before reading §3.4): with M₂′ = M₂ + βZ, Z central of ghost number one and weight 24, the order-three value is unchanged, (P, M₂′) = 0, and R₂₄′ = R₂₄ + Z; [Z] ∉ im s + (S₁, H⁰₁₈) because s and (S₁,·) map the original algebra into itself. Only sZ = (S₁,Z) = (S₂,Z) = 0 is needed, not full centrality.
- RESPONSE-007, paragraph after "Order four (derived)": the two sentences quoted above.

**Proposed fix.**
- CLAIMS statement: "It is not implied by the order-three equation through the BV consistency identities alone (formal non-implication): adjoining … violates order four. Whether it is implied in CJS is open; it would be automatic if the relevant quotient of H¹₂₄ vanished."
- §3.4: "The condition does not follow from order three by consistency alone: …".
- Row 47: "order four adds [R₂₄]=0, not implied by order three through consistency alone".
Labels unchanged (derived; the example: proved, formal).
