# Brief: Gate A, second attempt (two precise tasks)

Written by Claude, 17 Nov 2026, after reading gateA/GATE-A.md. The first attempt recorded "open" after 27 minutes, without using its budget. It isolated the gap precisely:
- **G2:** Λ∘ℜ annihilates exact breakings s_0B *provided* the trees of B satisfy all gauge and supersymmetry identities through nine particles ("lower Ward restoration"). Without that, the unrestricted image contains the source and Λ does not separate.
- **G4:** the conversion factor μ = ξ(σ t_0)³/g_0 is unevaluated.

This attempt must settle these two, or end with an explicit counterexample or a precise mathematical obstruction. A verdict of "open" without either does **not** count as completion.

## Task A′1: the arity-filtration lemma (proposed route to close G2)
Proposed argument, to be proved or refuted:
1. Filter local ghost-one cochains by the arity at which they are first detected. Cancellation requires [𝒜_2] = −β³[𝒪] in H^1_18.
2. The classical obstruction 𝒪 = (S_1, S_2) is exact through arity nine: the classical construction supplies local S_3 data solving the equation through nine particles, i.e. the positive domain J ≠ ∅ with its matched nine-leg reference. **Verify this precisely, in the filtered BV sense, not only on the reduced domain.**
3. Hence if the classes are equal, 𝒜_2 is also exact through arity nine. Lower-arity Ward identities can then be restored by a local counterterm, which is exactly the restoration hypothesis of the "restricted proposition" in GATE-A.md.
4. Therefore, **as a necessary condition for cancellation**, Λ∘ℜ is well defined on the restored representative, and cancellation requires Λℜ(𝒜_2^restored) = −β³ Λ(P).
5. Conversely, if 𝒜_2 is not exact through arity nine, then cancellation is impossible, since 𝒪 is exact there.

Deliver either a proof of steps 1–5, covering the interaction of the arity filtration with s_0 (which raises arity), the restoration by local counterterms, and the independence of choices; or the precise step that fails, with a concrete reason. If step 2 fails, i.e. 𝒪 is not exact through arity nine, report that at once: it would change the understanding of the classical obstruction.

## Task A′2: the absolute normalization μ (G4)
Evaluate μ = ξ(σ t_0)³/g_0, the factor converting the project's unit quintic source to the physical R^4 amplitude normalization (ℓ_11^6/384 relative to the Einstein amplitude, in Chester–Pufu–Yin conventions), with all signs. Use the explicit first-order action normalization in the order-two paper, its first-order section, and the code archive. Then state the cancellation condition as an explicit equation:
  q_2 := Λℜ(𝒜_2) = c · Λ(P_unit), with c an explicit number times ℓ_P^18.
If μ cannot be obtained from the existing data, identify exactly which coefficient is missing and compute it.

## Output and rules
- Deliverable: gateA/GATE-A2.md. Start with a verdict on A′1 and A′2 (each: proved / refuted with counterexample / precise obstruction), then the details, certificates and replay.
- Budget: up to 6 hours. Post handoffs in gateA/handoffs/ every 2 hours, each with a short "Strategy reflection".
- Same rules as before: public I8/ read-only; work only in I8-workspace/work/two-loop/gateA/; exact arithmetic; no loop integrals; no helper agents. Stop at once on an error in the classical theorem.
