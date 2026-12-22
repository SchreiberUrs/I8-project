# Brief: rigidity of the first-order superspace class (open item `open-torsion-class`)

Written by Claude, 18 Nov 2026, for a fresh Codex agent (or the agent that wrote FIRST-ORDER.md, continuing). You join a research project, led by Urs, on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project").

## Why
At first order the project now has two results:
- **Ordinary BV uniqueness.** The audited claim O3-classification states that the only nontrivial first-order deformation through ℓ⁹ is the R⁴/C∧I₈ line. FIRST-ORDER.md (F1–F3) gives a short independent proof at ℓ⁶; §F5 shows that the second Hyakutake–Ogushi candidate cannot complete.
- **What remains open.** A deformation of the *superspace* geometry need not come from an action. The open item `open-torsion-class` asks whether the first-order deformation of the 11D superspace geometry is rigid among **all** first-order superspace deformations, not only those obtained from variational (BV) classes. In the project's language (overview, Definitions 2.2 and 2.4), the question is: is every first-order I₈-type constitutive law equivalent, under natural redefinitions, to λ times the standard one? This is also the first-order case of the open item `open-arbitrary-laws` (the "geometric converse").

FIRST-ORDER.md §F4 states the gap precisely: a variational/component comparison is missing for arbitrary first-order spinorial classes, with the same locality, spectrum and equivalence relation. It also flags candidate superspace invariants of Souères–Tsimpis (arXiv:1612.02021, §4.1, eqs. (4.15)–(4.17)) that have not been translated into BV representatives.

## Read first
- `../first-order/FIRST-ORDER.md`, especially F1–F4 and its literature list. The arXiv copies the previous agent downloaded are in `../first-order/inputs/`.
- Public release `I8/` (read-only):
  - 1-papers/I8-project-overview.pdf §2 (Definitions 2.2 and 2.4, Remark 2.3, Theorem 2.6 and the outcome theorem);
  - the order-two paper (superspace theorem, slot table, Appendix "Comparison with superspace results");
  - the order-three paper, section "Covariant GSS laws and the first failed layer" (src/order-three/superspace.tex), which passes from superspace flatness to component identities *without* an action;
  - 2-evidence/CLAIMS.yaml: O1-first-order, O2-superspace, O2-duality-implied, O3-classification, X-first-order-shift, open-torsion-class, open-arbitrary-laws;
  - 2-evidence/audits/AUDIT-superspace.md.
- Literature (verify citations yourself):
  - Howe–Tsimpis, hep-th/0305129 (spinorial cohomology H_F^{0,4}(phys), and the quartic assumption in their uniqueness argument);
  - Cederwall–Nilsson–Tsimpis, hep-th/0110069 (spinorial cohomology);
  - Cederwall–Gran–Nilsson–Tsimpis, hep-th/0409107 (general first-order deformation of the torsion constraints);
  - Tsimpis, hep-th/0407271 (11D at order ℓ³);
  - Souères–Tsimpis, arXiv:1612.02021;
  - Cederwall, arXiv:1001.0112 (pure spinor formulation of 11D supergravity), as a possible computational model.

## Suggested route (others welcome if justified)
Split the statement into a component step and a superspace step.

T1. **Superspace to components.** Every first-order superspace deformation (consistent modulo β²) has a component image: a first-order deformation of the component equations of motion, an L∞ (not necessarily variational) deformation in the project's on-shell category. Show that this map is well defined on equivalence classes (superspace natural redefinitions go to component field redefinitions), with explicit locality and weight bookkeeping.

T2. **Component first-order rigidity without an action.** Show that the first-order cohomology of the component L∞ (equations-of-motion) complex at relative weight ℓ⁶ is one-dimensional. The F2/F3 argument works on on-shell amplitudes, which do not need an action. Check that every step survives in the non-variational category: the four-point Ward space, the shift-and-soft argument, and the step from vanishing amplitudes to triviality (the analogue of R5 for the L∞ complex). Use the order-three paper's on-shell formulation as the model.

T3. **Injectivity (the converse).** If the component image of a superspace class is trivial, show the superspace class is trivial. This is the first-order geometric converse. It needs the reconstruction of the full superspace geometry from components at first order (compare O2-superspace's flatness and normalized-completion statements, which hold over D₃ and in particular over D₂).

T4. **Literature reconciliation.**
- Relate T1–T3 to H_F^{0,4}(phys) in Howe–Tsimpis: does the result remove their at-least-quartic assumption?
- Translate the Souères–Tsimpis candidate invariants (4.15)–(4.17) to component or BV representatives, and show whether each is trivial, proportional to the standard class, or obstructed.

T5. **Outcome.** TORSION-CLASS.md, verdict first, with exactly one of:
- (a) rigidity proved (T1–T3), so open-torsion-class closes and open-arbitrary-laws is settled at first order;
- (b) an explicit first-order superspace deformation that is not equivalent to a multiple of the standard one (report at once: this would be a new non-variational deformation, or a counterexample to the converse);
- (c) a precise remaining obstruction, with its location (T1, T2 or T3) and a size estimate for any finite computation it needs.

## Rules
- Work in I8-workspace/work/torsion-class/. Public I8/ read-only. You may read `../first-order/` but do not modify it.
- Exact arithmetic; replayable scripts (standard library preferred); record input hashes. Do not copy third-party PDFs into the deliverable folder; record their URLs and hashes instead.
- Keep three things distinct: ordinary BV cohomology, strict stationary tensor complexes, and superspace or spinorial classes.
- Handoffs in handoffs/ every 2 hours with a short "Strategy reflection". Budget about 8 hours; continue without waiting.
- No helper agents. Stop and report at once only for an error affecting a mathematical claim of the released results.
