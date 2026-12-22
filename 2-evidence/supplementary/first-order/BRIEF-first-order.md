# Brief: uniqueness at first order — is C∧I₈/R⁴ the only ℓ⁶ deformation?

Written by Claude, 17 Nov 2026, for a fresh Codex agent. You join a research project, led by Urs, on the C∧I₈ (R⁴) deformation of 11D supergravity (the "I8 project").

## Why
The project has: existence at first order (claim O1-first-order); existence, forced coefficient 3/10 and rigidity (uniqueness up to field redefinitions) at second order (O2-*, rigidity audited); obstruction at third order (O3-*). The missing piece for a clean statement "the deformation is unique at every order where it exists" is **first-order uniqueness**: every local supersymmetric deformation of 11D supergravity at order ℓ⁶ (weight of R⁴ relative to R) is a multiple of the C∧I₈/R⁴ deformation, up to field redefinitions. Its superspace counterpart is the open item `open-torsion-class` (rigidity of the first-order torsion class in spinorial cohomology). Literature: Howe–Tsimpis, hep-th/0305129 (uniqueness under an at-least-quartic assumption); Cederwall–Gran–Nilsson–Tsimpis, hep-th/0409107; Peeters–Vanhove–Westerberg, hep-th/0010167. Verify citations yourself.

## Read first (public release `I8/`, read-only)
- 2-evidence/CLAIMS.yaml: O1-first-order, O2-rigidity, open items.
- 1-papers/I8-order-two-paper.pdf: the first-order sections, the rigidity section (Section "higher-factor-rigidity"), and Appendix "Comparison with superspace results" (discussion of Howe–Tsimpis and spinorial cohomology).
- 2-evidence/audits/AUDIT-rigidity.md: how the order-two rigidity was proved and audited (stationary cohomology at six to fourteen fields, inventory R1–R6). The first-order question should reuse this machinery at the lower weight.

## Tasks
F1. **Statement.** Formulate first-order uniqueness precisely in the project's BV framework: H¹ of the local BRST differential at the ℓ⁶ weight (ghost number zero deformations), in the same function class and asymptotic conditions as the order-two rigidity. Separate the four-field part (supersymmetric R⁴ superamplitude) from the five-or-more-field part.
F2. **Four fields.** Prove that the four-point contact superamplitudes at this weight form a one-dimensional space, and that the topological C∧I₈ coupling is forced by the R⁴ term (fixed ratio). Cite and check against the literature.
F3. **Five or more fields.** Prove vanishing of the relevant stationary cohomology at five or more fields at this weight, as in R1–R6 of the order-two rigidity. Be explicit about the parity-odd sector (couplings like C∧G₄∧p₁, which the project showed to be field redefinitions at the relevant order).
F4. **Superspace (if time).** Relate F1–F3 to the spinorial-cohomology statement of open-torsion-class: is the first-order torsion class rigid, and under which hypotheses (compare Howe–Tsimpis's quartic assumption)?
F5. **Outcome.** FIRST-ORDER.md, verdict first: uniqueness proved (with certificates), a counterexample (an independent first-order deformation), or a precise remaining obstruction with size estimate.

## Rules
- Work in I8-workspace/work/first-order/. Public I8/ read-only.
- Exact arithmetic; replayable scripts; input hashes.
- Handoffs in handoffs/ every 2 hours with a short "Strategy reflection". Budget about 8 hours; continue without waiting.
- No helper agents. Stop and report at once only for an error affecting a mathematical claim of the released results.
