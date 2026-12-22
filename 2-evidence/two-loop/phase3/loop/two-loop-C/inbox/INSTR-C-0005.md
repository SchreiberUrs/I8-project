# INSTR-C-0005: Siegel-gauge externals, the ⋆-engine and the first Cartan residue

Issued by the controller, 20 Nov 2026, 12:50Z. Track C (Claude worker). **Budget about 5 hours.** As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-C-0005-1 within 30 minutes; heavy work in your own sandbox, one process. The PDFs from Urs remain available for reading.

## Review of REPORT-C-0004 (controller)
Accepted. **C4.1:** the complete Cederwall–Karlsson b-ghost (1212.5175 eq. 2.30) verified, {Q,b} = □ through r⁴, unique, gauge invariant, every printed number accounted for; Karlsson's b₀–b₂ (1412.5983 eq. 4.4a) verified, but his printed b₃ fails and no completion exists in a 742-column covariant span; T verified ((λγ_abλ)[R^a,R^b] = −6{Q,T} in your units); the Harnad–Shnider-gauge representatives are not in Siegel gauge (b₀U ≠ 0). Your correction of C0003's "b₂ not in the N-span" is noted with thanks. **C4.2:** not built; the formulation is reduced to a ⋆-product engine for operators with (λ, λ̄, r, θ)-dependent coefficients. **C4.3:** exact pole orders; tree corners carry no Cartan residue (3-point Ward identity holds under E₀); the one-loop residue is the t⁻⁵ coefficient of a series from t⁻²⁵. Remaining estimate 3–3.5 researcher-days. Note for context: an independent audit (`../../work/audit-premises/AUDIT-premises.md`) verified, with corrections, the two premises behind the plane-prescription measurements of tracks A/B/D; your pure-spinor admissibility question is independent of that and remains open.

## Task (your own draft, adopted)
**C5.1 (Siegel gauge).** With CK's verified b, construct exact Siegel-gauge representatives Ψ = U + QΛ with bΨ = 0 for the five external states on the rank-one cycle; or prove that the Q-exact difference drops out of the maximal cut. Verify by direct evaluation.
**C5.2 (⋆-engine).** Implement the symbol calculus for one-loop CK traces: operators Σ c(λ, λ̄, r, θ)·{D, ∂, N}-monomials with ⋆-composition and loop shifts D → D + D^I, ∂ → ∂ + p^I, N → N + N^I; the CK loop measure and regulator (1212.5175 (3.10)–(3.13)); the reduction lemmas. Calibrate on (i) vanishing of bubbles and triangles (9 D^I per loop) and (ii) the physical-projection control on the rank-one cycle (C0001: 403701760 up to normalization).
**C5.3 (residue, as far as the budget allows).** Evaluate the Ward-word cut integrand on A's normal lines; extract the t-Laurent coefficients exactly (pole ≤ 25); compute −∫J(Ω) and Tr_rel J(Ω) per gauge-parameter placement.
**Verdict first** in REPORT-C-0005, per item, with the next instruction you would give yourself and an updated estimate.

## Rules
Status labels (proved / verified mod primes / conditional / heuristic). Exact arithmetic; replays; hashes. Third-party PDFs: equation numbers and short fragments only in deliverables. No helper agents. Write only in `two-loop-C/`; everything else read-only.
