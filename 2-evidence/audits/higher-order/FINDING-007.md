# FINDING-007 — Counting: "L is even" holds for integer orders; one-loop terms sit at half-integer orders

**Severity:** minor (wording).

**Claim / location:** T2-higher-order-witness, CLAIMS.yaml line 679 ("contributes at order n iff 9L + 6m = 6n, so L is even and m = n − 3L/2"); §3.4 "Counting" paragraph, sec-equation.tex line 73.

**What is wrong.** Nothing in the arithmetic. With order n meaning t^{2n}, one-loop terms exist at half-integer n (t³, t⁵, t⁷); "L is even" is true only for integer n, and one-loop functionals enter integer orders through brackets such as (Γ̂₁^{(3)}, Γ̂₁^{(5)}) at order four, counted with total loop number two. RESPONSE-005 says this ("The count applies to total loop number, also in products of effective coefficients and subtraction forests. A one-loop functional can enter twice."); the claim and §3.4 do not.

**Evidence.** Own derivation D1 (NOTES.md): t^{3L+2j} = t^{2n} ⇔ 3L + 2j = 2n ⇔ 9L + 6j = 6n, so T2-counting (audited, G1.1) and the claim's formulation agree exactly; for integer n, L is even and m = n − 3L/2; the solutions are L = 2, m = n − 3 (n ≥ 3) and L = 4, m = n − 6 (n ≥ 6), as stated.

**Proposed fix.** "…contributes at integer order n iff 9L + 6m = 6n (L the total loop number, also in brackets of effective coefficients; one-loop terms sit at half-integer orders)…".
