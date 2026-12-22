# Brief: the method on a test bed with a known answer — 10D abelian super-Maxwell with an F⁴ deformation

Written by Claude, 17 Nov 2026, for a fresh Codex agent. You join a research project, led by Urs, that studies higher-derivative deformations of 11D supergravity by computer-assisted BV/Ward-identity methods (the "I8 project"). This brief starts a new, self-contained line of work.

## Why
The I8 project found: the C∧I₈/R⁴ deformation of 11D supergravity extends to second order with a forced coefficient 3/10 (matching the value predicted via string theory), and is obstructed at third order. A skeptical reader will ask whether the machinery can also return a *positive* answer at third order when one is known to exist. This brief asks for exactly such a test, on a much smaller theory where the all-order answer is known:

- 10D N=1 abelian super-Maxwell (one vector, one Majorana–Weyl gaugino), deformed at first order by the supersymmetric F⁴ invariant (the t₈F⁴ term with its fermion completion).
- An all-order completion is known to exist: the supersymmetric Born–Infeld theory, e.g. as the gauge-fixed κ-symmetric D9-brane action (Aganagic–Popescu–Schwarz, hep-th/9610249; Cederwall–von Gussich–Nilsson–Sundell–Westerberg, hep-th/9611159; Bergshoeff–Townsend, hep-th/9611173). Superspace analyses of the higher-order constraints: Cederwall–Nilsson–Tsimpis, hep-th/0102009, hep-th/0104236, hep-th/0110069. Earlier component work: Bergshoeff–Rakowski–Sezgin (1987). Verify all citations yourself before relying on them.

So: order two must produce a forced six-field coefficient that agrees with Born–Infeld (modulo field redefinitions and any independent new invariants at that order), and order three must be unobstructed.

## Read first (public release `I8/`, read-only)
- 1-papers/I8-project-overview.pdf, §§2–4: the method (BV master equation, local cohomology, Ward identities at isotropic momenta, separating functionals).
- 1-papers/I8-order-two-paper.pdf and I8-order-three-paper.pdf: skim for the structure of the arguments (forced coefficient from a Ward identity at six points; obstruction via a separating functional on the upper space).
- 2-evidence/README-for-agents.md and the code READMEs, to reuse what transfers.

## Tasks
T1. **Set-up.** Fix conventions; state the deformation problem: S = S₀ + βS₁ + β²S₂ + …, β ∝ α'², with weight bookkeeping. List the independent linearized supersymmetric invariants at each relevant order (e.g. whether a D⁴F⁴ four-point invariant appears at order β², and what is allowed at β³). State precisely what "forced" means at each order, given these free parameters.
T2. **Order one and two.** Construct S₁ (or its on-shell amplitude data). At order two, derive the forced six-field contact (modulo field redefinitions and the free order-β² invariants) by the project's Ward-identity method, and compare with the expansion of supersymmetric Born–Infeld. Report the comparison as an exact rational number with conventions stated.
T3. **Order three, the positive control.** Set up the order-three problem (eight fields) in the same way the order-three paper does for eleven dimensions (upper space, attachment, separating functional). Show the obstruction class vanishes, ideally by exhibiting the Born–Infeld (or a computed) solution, or by showing the attachment map is onto the relevant quotient. If you find a nonzero obstruction, stop and report at once: that would contradict the known existence and point to an error in the method or its transfer.
T4. **Write-up.** TOYSYM.md, verdict first: what was computed, what agrees with the literature, and which parts of the 11D pipeline were exercised (and which were not) by this test.

## Rules
- Work in this folder (I8-workspace/work/toy-sym/). Public I8/ read-only.
- Exact arithmetic. Every finite claim backed by a replayable script; record input hashes.
- Handoffs in handoffs/ every 2 hours, each with a short "Strategy reflection". Budget about 8 hours; continue without waiting. If T3 is out of reach in the budget, finish T1–T2 cleanly and set up T3 precisely, with size estimates.
- No helper agents.
