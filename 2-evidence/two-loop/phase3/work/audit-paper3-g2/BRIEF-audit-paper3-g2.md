# Brief: audit group 2 for paper 3 (lowest valence and the seven-field results)

Written by Claude, 19 Nov 2026, for a fresh agent at high reasoning effort. You join a research project led by Urs Schreiber on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). You are an **independent auditor**: you did not produce the work under review. Be critical; separate what is proved, what rests on stated hypotheses, and what is wrong.

## Context
Classically the deformation exists through order β² and is obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BV class [O] (released order-three paper, audited). Paper 3 (draft: `I8-workspace/work/paper3/src/main.pdf`, §6 "Lowest valence" and §4.2; status table §1.3) studies whether a two-loop supersymmetry anomaly can cancel it, [Â₂] = −b³[O]. A first step is to find the lowest number of fields at which a candidate anomaly class (invariant ghost-one Ward cohomology at weight 18) can be nonzero. The second step is whether [O] is visible there modulo changes of the lower-order (lower restoration) data. These results come from two Codex agents (tracks A and B; reports and notes in `I8-workspace/loop/two-loop-{A,B}/outbox/`) and are mostly unaudited. A worker-to-worker audit exists only for NOTE-B-0005-13 (REPORT-A-0008). The strategy audit (`work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md`, item P7) re-checked the seven-field ranks and fills.

## Items (verdict per item: (a) verified, (b) verified with corrections, (c) gap, (d) false)
G2.1 **Finite-jet lemma** π₁₁[O] ≠ 0 (REPORT-A-0002; paper 3 §4.2): exclusion of cancellation needs only π₁₁[Â₂] = 0, independently of χ₉.
G2.2 **No candidate anomaly at 4, 5 and 6 fields** (REPORT-B-0004; paper 3 §6.1): the invariant ghost-one Ward cohomology at weight 18 vanishes. Check the method (Spin(7)/Spin(8) reductions, the Gram divisor step at five fields) and its premises: the classical relative-BV, physical-tree and free one-particle comparisons.
G2.3 **Seven-field rigid group** (REPORT-B-0005, -0006; NOTES B-0005-1…16; paper 3 §6.2), and whether its premises are adequate:
- the bounds 5 ≤ dim H¹_rigid(7) ≤ 1472;
- the single-Gram reduction for the upper bound;
- the held NOTE-9 inconsistency (rank count 2234 > 2231) and its resolution.
G2.4 **Blind charts** (NOTE-B-0005-13 with NOTES 10–12, audited worker-to-worker in REPORT-A-0008; B17; A9; paper 3 §6.3). Check that a Wess–Zumino-consistent seven-field class reads zero on all 41 nonsoft rank-two sections, including:
- the full-BV to one-pole reduction;
- the fixed Cartan-pure slice;
- the cut-symbol identification and the 41-dimensional injectivity.

Also check the localization-injective soft line and the collinear (8,1) hook.
G2.5 **The common lower fill** (REPORT-A-0010, -0011; REPORT-B-0006; NOTE-A-0011-12/17; strategy audit P7; paper 3 §6.4). Verify that the initialized source GX lies in the image of the transported homogeneous sextics on all nine minimal reads and on the first higher read: exact ranks 4/4 and 5/5, fills v* = (12h₁+2h₂+8h₃−5h₅−8h₇)/504 and v** = v* + h₀/189. Independently replay at least one complete rational read. Check the claim that completeness of the seven-field tests is **open** (B7 report; paper 3 §6.5), and that paper 3 does not overstate what ten reads establish.

For each item also check that paper 3's wording matches what you verified (status labels, hypotheses, no overclaim), and propose exact text corrections where needed.

## Rules
- Write only inside `I8-workspace/work/audit-paper3-g2/`. Everything else is read-only: `loop/` (running agents), `work/paper3/` (a writer is active), other audit folders, and the public `I8/`.
- The work under review was produced by other AI agents (Codex); check it independently.
- Exact arithmetic; replayable scripts; input hashes. To rerun existing replay scripts you may need to install packages (e.g. python-flint, numpy) or copy inputs into your own workspace; never modify originals.
- Keep heavy computation modest (other agents share this computer). No helper agents.
- Short handoff notes in `handoffs/` every two hours. Budget about 8 hours; continue without waiting.
- If you find an error affecting a released claim, put it at the top of your report.

## Deliverable
`AUDIT-paper3-g2.md`: a verdict table for G2.1–G2.5 first, then findings, proposed text corrections for paper 3, and replay instructions.
