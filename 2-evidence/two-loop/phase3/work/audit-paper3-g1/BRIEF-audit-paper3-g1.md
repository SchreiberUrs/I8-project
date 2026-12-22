# Brief: audit group 1 for paper 3 (foundations and anomaly-side structure)

Written by Claude, 19 Nov 2026, for a fresh agent at maximal reasoning effort. You join a research project led by Urs Schreiber on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). You are an **independent auditor**: you did not produce the work under review. Be critical; separate what is proved, what rests on stated hypotheses, and what is wrong.

## Context
Classically the deformation exists through order β² and is obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BV class [O] (released order-three paper, audited). Paper 3 (draft: `I8-workspace/work/paper3/src/main.pdf`, sources in `src/`, notes in `NOTES-for-Urs.md`) studies whether a two-loop supersymmetry anomaly of pure 11D supergravity can cancel it, [Â₂] = −b³[O]. Most of its inputs come from two Codex agents (tracks A and B; reports in `I8-workspace/loop/two-loop-{A,B}/outbox/`). Most of these are not yet independently audited. You audit the **first group**: the foundations of the cancellation equation and the structural results on the anomaly side.

## Items (verdict per item: (a) verified, (b) verified with corrections, (c) gap, (d) false)
G1.1 **The cancellation equation** (paper 3 §3; REPORT-A-0001, REPORT-A-0003; STAGE 1 in public `I8/2-evidence/two-loop/TWO-LOOP-STAGE1.md`):
- the ħ-counting with β = b(ħκ²)^{2/3} (exponent 3L+2j; at degree six only (L,j) = (2,0),(0,3));
- the class equation sB₁₈ + Â₂ + b³O = 0 with Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁), including the one-loop bracket;
- scheme independence after matched lower data (two admissible matched prescriptions differ by sB);
- the valence-descent exact sequence and the "lifting-step quotient".

G1.2 **The two-loop ∂¹²R⁴ pole completes supersymmetrically** (REPORT-B-0001; paper 3 §5.1). Check:
- the conversion of 438(s⁶+t⁶+u⁶) − 53s²t²u² into (219/2)K₄σ₂³ + 1261K₄σ₃²;
- the full-superspace quartic-in-W completion;
- **especially the on-shell full-superspace action principle** used to obtain a BV cocycle (flagged for audit on 18 Nov).

Is "the pole alone forces no anomaly" correctly stated, given that the finite ghost-one breaking is separate?

G1.3 **Odd-dimensional trace obstruction and the prescriptions** (REPORT-B-0003, REPORT-A-0003, A NOTE-0003-2; paper 3 §5.2):
- tr V = 0 vs ±32;
- the projected prescription P = (1+σV)/2 with Δ_ε ≠ 0 (valence-3 kinetic commutator +i/6; constant-ghost witness −ε/4 + ε²/2);
- inadmissibility of the literal prescription (one-loop pentagon cut 16,307,453,952).

Is the claim that this does not by itself make the anomaly cohomologically nonzero correctly stated?

G1.4 **Route G no-go** (REPORT-A-0004; paper 3 §5.4): no degree-13 invariant parent for a characteristic-class descent formula. Check the degree argument and its scope (which cocycles remain possible).

G1.5 **Route U** (REPORT-A-0004, A-0005; paper 3 §5.3): A₂ = FP Π{V₂[Δ_D;S_D] − s_D C_D/ε} + s₀F₂ under QAP and matching.
- In odd D only overall two-loop poles contribute.
- The closed-form vacuum residue R_D(a,b,c) = ∏Γ(D/2−x) / (2Γ(D/2)∏Γ(x)).
- The calibration reproducing 438, −53, 1/(48·5791500) from CJS tree sewing.

State precisely which hypotheses (QAP for the projected scheme, matching) the result needs.

For each item, also check that paper 3's wording matches what you verified (status labels, hypotheses, no overclaim), and propose exact corrections to the text where needed.

## Rules
- Work in `I8-workspace/work/audit-paper3-g1/`. Everything else read-only: `loop/` (running agents), `work/paper3/` (a writer is active there), the public `I8/`.
- Exact arithmetic for checks; replayable scripts; input hashes. Literature: cite by arXiv number; store downloaded PDFs only in your folder with hashes.
- At most one heavy process (other agents share this computer). No helper agents.
- Handoffs with a short "Strategy reflection" every 2 hours. Budget about 8 hours; continue without waiting.
- If you find an error affecting a released claim, put it at the top of your report.

## Deliverable
`AUDIT-paper3-g1.md`: a verdict table for G1.1–G1.5 first, then findings, corrections (including proposed text changes for paper 3), and replay instructions.
