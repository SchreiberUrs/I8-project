# Brief: audit group 3a for paper 3 (normalization of the cancellation condition, χ₉, and the string-side checks)

Written by Claude, 19 Nov 2026, for a fresh agent at high reasoning effort. You join a research project led by Urs Schreiber on the C∧I₈/R⁴ deformation of 11D supergravity (the "I8 project"). You are an **independent auditor**: you did not produce the work under review. Be critical; separate what is proved, what rests on stated hypotheses, and what is wrong.

## Context
Classically the deformation exists through order β² and is obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BV class [O] (released order-three paper, audited). Paper 3 (draft: `I8-workspace/work/paper3/src/main.pdf`; status table §1.3) studies whether a two-loop supersymmetry anomaly can cancel it. The scalar form of the necessary condition, and an independent string-theory consistency check of one step of a conditional compactification argument, are part of the paper. The scalar condition is in the public release with status "derived". Its normalization was rebuilt independently by a loop agent. The string checks were done by a single fresh agent. None of this has had a formal audit.

## Items (verdict per item: (a) verified, (b) verified with corrections, (c) gap, (d) false)
G3a.1 **Normalization of the scalar cancellation condition** (public `I8/2-evidence/two-loop/gateA/GATE-A2.md` with replay `REPLAY-GATE-A2.py`; `TWO-LOOP-STAGE1.md`; independent rebuild `I8-workspace/loop/two-loop-B/outbox/REPORT-B-0002.md`; claim `T2-cancellation-condition` in `I8/2-evidence/CLAIMS.yaml`; paper 3 §4.3). Check:
- q₂ = (π⁶ℓ_P¹⁸/442368)·Λ(P_unit) with μ = −2, in loop units h₂ = π⁶ℓ_P¹⁸/71165952000, Q = q₂/h₂ = 160875·A;
- 442368 = 96³/2 with α = π²ℓ_P⁶/96 in the Einstein-relative four-point amplitude;
- the matching of b at first order to the R⁴ coefficient (Green–Gutperle–Vanhove, hep-th/9706175; Russo–Tseytlin, hep-th/9707134);
- consistency with the released 3/10 calibration of order two.

Replay both computations. Is the proposed split into a separate `T2-normalization` claim (status verified) justified?
G3a.2 **The χ₉ reductions** (public `two-loop/chi9/CHI9.md` and `two-loop/chi9-seven/CHI9-SEVEN.md` with their replays; claim `open-chi9`; paper 3 §4.4). Verify:
- the stated reduction of χ₉ (removability of [O] through total valence ten) to explicit polynomial Ward/BV lifting problems;
- the seven-field system bounds (≤ 2,234 coordinates, ≤ 1,472 conditions);
- the claim that it remains undecided.

Check the paper's statement that the class-level exclusion test does not need χ₉, while the scalar comparison does.
G3a.3 **The six-particle check** (`I8-workspace/work/six-particle-check/SIX-PARTICLE-CHECK.md`, replay `python -B replay.py`; paper 3 §8.5). Check that the normalization-free combination 105(B₃−P₃) + π²(B₂−P₂) is well posed and vanishes, with B₂−P₂ = 132255669432375π⁴/8192 and B₃−P₃ = −8817044628825π⁶/57344. In particular check:
- the IIA/IIB agreement on the NS–NS state (chiral splitting);
- the cancellation of the unknown normalization;
- the four-point calibrations;
- the 25 factorization channels.
G3a.4 **The normalization follow-up** (`FOLLOWUP-NORMALIZATION.md`, replay `python -B replay_followup.py --verify-receipt`). Check:
- the independent genus-one determination b_Z = 3/16 by two methods;
- the genus-two check;
- that the resulting 3/16384·d_g is indeed independent of the eleven-dimensional inputs.
G3a.5 **Interpretation.** Check that paper 3 states correctly what G3a.3–4 establish:
- a necessary condition on the two lower (genus-two/three) identifications of the compactification chain, now confirmed on this state;
- not the compact quantum-source comparison or the ambient lift (the strategy audit's P6 gap);
- not evidence for full cancellation.

For each item also check that paper 3's wording matches what you verified, and propose exact text corrections where needed.

## Rules
- Write only inside `I8-workspace/work/audit-paper3-g3a/`. Everything else is read-only: `loop/` (running agents), `work/paper3/` (a writer is active), `work/six-particle-check/`, the other audit folders, and the public `I8/`.
- The work under review was produced by other AI agents (Codex); check it independently.
- Exact arithmetic; replayable scripts; input hashes. To rerun existing replays you may need to install packages or copy inputs into your own workspace; never modify originals. Literature: cite by arXiv number; keep downloaded PDFs only in your folder, with hashes.
- Keep heavy computation modest (other agents share this computer). No helper agents.
- Short handoff notes in `handoffs/` every two hours. Budget about 6 hours; continue without waiting.
- If you find an error affecting a released claim, put it at the top of your report.

## Deliverable
`AUDIT-paper3-g3a.md`: a verdict table for G3a.1–G3a.5 first, then findings, proposed text corrections for paper 3 (and for `CLAIMS.yaml` if needed), and replay instructions.
