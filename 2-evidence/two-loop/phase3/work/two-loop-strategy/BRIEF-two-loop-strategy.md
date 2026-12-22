# Brief: step back on the two-loop question (strategy and structure)

Written by Claude, 18 Nov 2026, for a fresh agent working at maximal reasoning effort. You join a research project led by Urs on the C∧I₈ (R⁴) deformation of 11D supergravity (the "I8 project"). Your role is **theorist and strategist**. You do not compute for the running loop. You think about the problem as a whole, and propose or prove what would decide it.

## The question
Classically, the deformation S₀ + βS₁ + β²S₂ (β ∝ ℓ_P⁶) exists through second order but is **obstructed at third order**. The obstruction class [O] = [(S₁,S₂)] is a nonzero element of local BRST cohomology H¹ at weight 18 (order three paper; claims O3-theorem-I…IV). At order ℓ_P¹⁸ = β³ pure 11D supergravity has two-loop effects. The question: **does a two-loop supersymmetry anomaly A₂ of pure 11D supergravity cancel the obstruction**, i.e. [Â₂] = −b³[O] (class-level necessity, scheme independent after matching)? If yes, the corrected theory can exist at the quantum level at this order. If no, then flat-space M-theory at this order must contain more than supergravity + the local R⁴/C∧I₈ tower + supergravity loops. Treat the M-theory argument only as a conditional, falsifiable prediction ("under the listed assumptions M-theory consistency implies cancellation"), never as evidence.

## What is established (read the sources; most of it is not yet independently audited)
- Public release `I8/` (read-only): the overview `1-papers/I8-project-overview.pdf` (§3.6 Outlook) and the order-three paper; `2-evidence/CLAIMS.yaml` (claims T2-cancellation-condition, open-two-loop, open-chi9, X-moyal-detection); `2-evidence/two-loop/` (README, TWO-LOOP-STAGE1, gateA/GATE-A2, chi9/CHI9, chi9-seven/CHI9-SEVEN, LIT-PHASE2); `2-evidence/exploratory/moyal/MOYAL.md`.
- Supervised loop, private, read-only for you: `I8-workspace/loop/STEERING.md` (the controller's log; read §6 in full) and `DIGEST.md`; the reports `two-loop-A/outbox/REPORT-A-0001…0009` and notes `NOTE-A-0010-*`; the reports `two-loop-B/outbox/REPORT-B-0001…0005` and notes `NOTE-B-0005-*`.
- Key results so far:
  - The two-loop ∂¹²R⁴ divergence completes supersymmetrically (full superspace, quartic in W), so the pole alone forces no anomaly (B1).
  - A DRED-type regulator in odd D has a trace obstruction (tr V = 0 vs ±32, a γ₅ analogue), and the literal prescription is inadmissible (B3, A3).
  - **Route U** (A4–A5): A₂ = FP Π{V₂[Δ_D;S_D] − s_D C_D/ε} + s₀F₂. Only overall two-loop poles contribute, with closed-form vacuum residues R_D. Calibrated on the 438/−53 two-loop four-graviton pole.
  - **No characteristic-class (Green–Schwarz/descent) formula** exists: there is no degree-13 invariant parent (A4).
  - π₁₁[O] ≠ 0 (finite-jet lemma). Invariant ghost-one Ward cohomology vanishes at 4, 5 and 6 fields (B4).
  - At 7 fields: 1 ≤ dim H¹_rigid ≤ 1472. The only known class is a **lower-restoration change** (sextic h1). The relevant group is rigid H¹ modulo the lower-change image L, so [O] can be visible at 7 only if the rigid dimension is ≥ 2 (REPORT-B-0005).
  - The all-hard nonsoft rank-two pilot is **blind**: WZ consistency forces any consistent class to read zero there (NOTE-B-0005-13, audited by A in REPORT-A-0008). Consistent classes live on soft/collinear loci. One soft line is blind under localization (A9). The 3330 line is shiftable by h1 (−1512), so not a detector (NOTE-A-0010-6).
  - Remaining candidate soft reads at the minimal jet: 3111 (1), 3210 (4), 3321 (2), a one-origin [21] fibre, and higher jets. These are now being evaluated against L and [O] (A on 3210, B on 3111/3321).
  - Speedup: route-U kernels are about 100× faster at polynomial level, and about 7× cheaper still at soft insertions. The real cost driver is the number of coordinates per detector.
  - χ₉ (removability of [O] through valence ten) is undecided (open-chi9); it is needed only for the scalar cancellation number q₂ = (π⁶ℓ_P¹⁸/442368)·Λ(P_unit), μ = −2.

## Your task
Think hard and from first principles. Verdict first, then argument. Proofs where you can; clearly marked heuristics otherwise.

S1. **Is the frame right?** Check the logical chain from "quantum master equation at ℓ_P¹⁸" to "[Â₂] = −b³[O] in rigid H¹ / L, read valence by valence". Is anything missing (matching, scheme dependence, one-loop bracket terms, the role of b, nonlocal terms, evanescent operators)? Is there a cleaner formulation, e.g. working with [O] modulo lower changes from the start, or with the full-superspace / pure-spinor form of the theory?

S2. **A structural decision?** Look for an argument that decides cancellation without a full two-loop computation. For example:
- the odd-dimensional regulator: only overall two-loop poles, and the trace obstruction;
- physical parity (reflection combined with C → −C) or ε₁₁-counting of Â₂ versus [O];
- the full-superspace form of the two-loop counterterm and of [O];
- the Moyal-type structure of [O] (MOYAL.md);
- representation theory of the weight-18 cohomology;
- a comparison with known anomaly-free theories, such as type II or heterotic strings in 10D, or 11D on a circle.

Any argument that **[A₂] lies in a subspace that [O] does not meet**, or that [O] is cohomologous to something an anomaly can produce, would be decisive.

S3. **A principled detector.** If no structural decision is available: characterize the lowest valence and kinematic stratum at which a functional that annihilates L can read [O] nonzero, and why. Can [O] be shown to lie in L at seven fields (making seven fields useless), or shown to be outside it? Give the cheapest such detector and a cost estimate in terms of route-U kernels.

S4. **Recommendation.** Rank the options for Urs: what to compute next (and with what resources), whether to redirect A and B, or whether to stop and write paper 3 (outline in STEERING §7). Include what would be a noteworthy, honest result in each case.

## Rules
- Work in `I8-workspace/work/two-loop-strategy/`. Everything else is read-only, including `loop/` (never write there; the running agents A and B and their controller use it) and the public `I8/`.
- You may write small exact scripts to test ideas. Keep heavy computation minimal (at most one heavy process): three other agents share this computer.
- No helper agents. Handoffs in `handoffs/` every 2 hours with a short "Strategy reflection". Budget about 8 hours; continue without waiting.
- Be skeptical of all prior claims, including the controller's framing in this brief. If you find an error in a loop result or in a released claim, write it at the top of your memo.

## Deliverable
`TWO-LOOP-STRATEGY.md`: verdict first (a one-paragraph answer to "what decides the two-loop question, and what should we do next"), then S1–S4, then a list of precise mathematical statements you proved, conjectured, or refuted.
