# FINDING-001 — The flux-model order-four Jacobi screen cannot fail (it holds at every order by construction)

**Severity:** should fix (wording of the evidence; no change of status or of the mathematical statement).

**Claim / location:**
- T2-order-four-screens, CLAIMS.yaml line 699 (statement: "Cheap order-four screens that passed: in the released exploratory strict Hamiltonian (flux) model with plane-bracket coefficients 1, 1, 3/10, 3/70, 1/280 (those of sinh(tz)/t at t² = 6) ... the order-four Jacobi polynomial vanishes identically").
- Two-loop paper §3.4, sec-equation.tex line 85 ("\emph{Cheap screens that passed} ... the order-four Jacobi polynomial vanishes identically").
- Evidence: RESPONSE-007 "Cheapest checks (performed)"; falsify/order_four_controls.py.

**What is wrong.** The statement is true, but it is presented as a screen that *passed*. It could not have failed. The bracket with coefficients p_n = t^{2n}/(2n+1)! is B(u) = sinh(tu)/t, i.e. the normalized commutator of the exponential plane-mode product with multiplier exp(t·det(k,l)); MOYAL.md M1 itself notes "The exponential is associative because the determinant is bilinear". An associative product's commutator satisfies Jacobi at every order, so once p₀…p₃ are the sinh values, the order-four Jacobi equation is solved by the sinh value of p₄ automatically (and, as the 18 monomial equations show, by that value only). The same screen also passes at order three (J₃ = 0 at the sinh values), where the classical theory is obstructed (MOYAL.md: "On the strict plane sector this structure is consistent at order three ... The obstruction comes from the off-plane extremal sector"). So the screen has no power to discriminate an order-four failure.

**Evidence (own code, independent of the agent's script):** `own/flux_jacobi_check.py` (17/17 PASS, 8 s CPU, cloud workspace). It builds the Jacobiator from plane vectors k, l, m ∈ Q² with symbolic p_n, and shows:
- J₂|_{p₀=1} = −Δ(10p₂ − 3p₁²), J₃|_{p₀=1} = −ΔQ(7p₃ − p₁p₂) (MOYAL.md's J2, J3 up to orientation), so the agent's polynomial is the model's;
- J₄ = 0 identically at p = (1, 1, 3/10, 3/70, 1/280), and J₄ = 0 forces p₄ = 1/280 uniquely;
- fixture (det(l,m), det(m,k), det(k,l)) = (1,2,3): groups p₂² : 351/5, p₁p₃ : −36/5, p₀p₄ : −63 in the agent's orientation (opposite overall sign in the orientation [e_k,[e_l,e_m]]); sum 0 — reproduced;
- Σ_cyc sinh(tx) sinh(t(z−y)) = 0 identically in t (all orders); J₃ = 0 at the sinh values.

**Proposed fix.** In CLAIMS.yaml (statement or note) and in §3.4, replace "screens that passed" for this item by, e.g.: "In the exploratory flux model the plane bracket with coefficients 1, 1, 3/10, 3/70, 1/280 is sinh(tz)/t, the commutator of an associative exponential product; its Jacobi identity therefore holds at every order, and in particular the order-four polynomial vanishes (fixture (1,2,3): p₂² term 351/5, p₁p₃ term −36/5, p₀p₄ term −63; the nonzero square of the 3/10 term is cancelled). This check is automatic and also passes at order three, where the theory is obstructed; it cannot detect an order-four failure." Label: checked (exact); "automatic".
