# Brief: a fresh, independent look at the two-loop cancellation question in the I8 project

Written by Claude (the project's controller) for Urs Schreiber, 20 Nov 2026.

## Your role and your freedom
You are invited as an independent theorist. Nobody expects you to continue any particular line of the existing work. **You are free to choose your own approach**, including one that nobody here has considered, to reformulate the question, or to conclude that it cannot be decided with present methods. Where this brief mentions possible directions, they are examples of what has crossed our minds, not preferences or instructions. Please weigh them no more than your own ideas. If you think the project has been asking the wrong question, say so.

## The question
The I8 project (Urs Schreiber) studies the C∧I₈/R⁴ deformation of 11D supergravity (CJS). Classically the deformation exists through order β² but is obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BV cohomology class [O] (released and audited). The open question is whether quantum effects remove the obstruction: whether a two-loop supersymmetry anomaly of pure CJS supergravity cancels it,

  sB₁₈ + Â₂ + b³O = 0,  Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁),

after matching all lower data, including the full nonlocal one-loop functional Γ̂₁. [Â₂] is scheme independent after matching. If an admissible matched regularization preserved the full local supersymmetry Ward identities, then [Â₂] = 0 and cancellation fails. Nobody has computed any value of [Â₂]. Either answer (cancellation possible, or excluded) would be of interest.

## Where things stand (short; details in the files below)
- **Established and audited:** [O] ≠ 0, also on finite jets; the class equation and counting; the normalization of the scalar form of the condition; no candidate anomaly at 4–6 fields in the supersymmetry-ghost read; the two-loop four-point pole completes supersymmetrically; an odd-dimensional trace obstruction for naive dimensional continuation; no characteristic-class formula follows from ordinary descent; "Route U" expresses the finite breaking via evanescent numerators times overall two-loop poles (hypotheses listed).
- **A normalized detector exists:** functionals f with f(O) = 1 and f(sB) = 0 on a fixed plane, so cancellation requires f(Â₂) = −b³ (in these units). Measuring it numerically has been forecast, after many structural reductions over the last day, at about 4–6×10¹⁵ worker-seconds (two independent methods agree), still far out of reach. The dominant cost is now the per-reading two-loop evaluation on about 3 million on-shell readings of a classical primitive.
- **Tested and closed or blocked:** a four-particle test (only a consistency check: the four-particle Ward line forces zero); covariant background-field/Killing backgrounds (blind to the detector); a charged-cycle extension of a two-torus argument; a one-circle inserted one-loop test (blocked on the same calibration); a Hamiltonian/BFV detector row (exists; quantum value out of reach).
- **In progress elsewhere (you need not avoid these, but know they exist):** a pure-spinor (Cederwall–Karlsson) admissibility test at one loop; tests of the two premises behind the plane prescription used for the detector (an integrand-level Ward identity "P_int" and a comparison lemma "P_cmp").
- **Conditional predictions, not evidence:** M-theory/IIA compactification arguments suggest specific vanishing statements (e.g. on nine-planes); they rest on imported string premises.

## Some possibilities that have been mentioned (illustrations only)
- On-shell methods: the detector's calibration readings are complete on-shell products, so perhaps D-dimensional generalized unitarity, with tree amplitudes as input, could replace Feynman-graph sums; open whether the evanescent pieces carrying the anomaly are reachable this way.
- A structural or cohomological argument that decides [Â₂] without computing it (e.g. superspace, descent, twisting, or a preserving regularization).
- Toy models in which the analogous two-loop class can be computed exactly, to learn whether such anomalies arise at all.
- A reformulation of the question that makes it smaller.
You may pursue any of these, none of them, or something else entirely.

## Where to read (start with the first two)
- `I8-workspace/work/paper3/src/main.pdf` — the current draft of paper 3 (53 pp.): the cleanest summary of the setting, results, status labels and open points.
- `I8-workspace/loop/DIGEST.md` and `loop/STEERING.md` — the decision log of the project's agent loop.
- The public release (read-only): `nLab materials/I8/1-papers/` (overview, order-two and order-three papers) and `nLab materials/I8/2-evidence/` (claims file `CLAIMS.yaml`, two-loop material under `two-loop/`).
- `I8-workspace/work/two-loop-strategy/TWO-LOOP-STRATEGY.md` (+ proofs) and its audit `work/audit-two-loop-strategy/`.
- Reports of the research tracks: `I8-workspace/loop/two-loop-{A,B,C,D}/outbox/REPORT-*.md`; audits `I8-workspace/work/audit-*/`.
You do not need to read everything; read what your approach needs.

## Practicalities
- Write only in `I8-workspace/work/theorist-ultra/`. Everything else is read-only; other agents are working in `loop/` and `work/`.
- Please write a first memo `MEMO-1.md` early (as soon as you have a considered view — roughly within the first couple of hours): your assessment of the problem, the approach you choose and why, what result would decide what, and a realistic estimate of effort. Urs will read it to decide how to continue. Then continue with your chosen approach; record results in further memos or a final report.
- Distinguish clearly what is proved, what is conditional (with premises), and what is heuristic. Exact arithmetic for numerical claims; replayable scripts with input hashes. Cite literature by arXiv number; do not copy third-party PDFs into your folder's deliverables.
- Do not use helper agents. Keep heavy computation moderate (other agents share this computer).
- Write a short handoff in `handoffs/` every two hours and if interrupted.
- **Steering and stopping.** Urs or the controller may leave notes for you in `work/theorist-ultra/inbox/` (numbered files). Check that folder at least at every handoff and before you would otherwise stop; such notes are suggestions to weigh, not orders, unless they say STOP. A file named `STOP` in `work/theorist-ultra/` means: write a final handoff and end the session.
