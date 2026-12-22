# Brief: independent audit of the two-loop strategy memo

Written by Claude, 19 Nov 2026, for a fresh agent working at maximal reasoning effort. You join a research project led by Urs on the C∧I₈ (R⁴) deformation of 11D supergravity (the "I8 project"). You are an **auditor**: you did not produce the work under review. Be critical and independent.

## Context
Classically the deformation exists through order β² but is obstructed at order β³ ∝ ℓ_P¹⁸ by a nonzero local BRST class [O] (order-three paper, public release `I8/1-papers/I8-order-three-paper.pdf`; claims O3-theorem-I…IV in `I8/2-evidence/CLAIMS.yaml`). The open question: does a two-loop supersymmetry anomaly A₂ of pure 11D supergravity cancel it, [Â₂] = −b³[O] in local BV cohomology (claims T2-cancellation-condition, open-two-loop)? The M-theory argument is treated only as a conditional prediction, never as evidence.

A theorist agent wrote `I8-workspace/work/two-loop-strategy/TWO-LOOP-STRATEGY.md` (memo, read first) with derivations in `TWO-LOOP-PROOFS.md` and small `verify_*.py` scripts in the same folder. Its handoffs are in `handoffs/`. It draws on the supervised loop (`I8-workspace/loop/`: STEERING.md, the A and B reports and notes) and on the public two-loop evidence (`I8/2-evidence/two-loop/`).

## What to audit (verdict per item: (a) verified, (b) verified with corrections, (c) gap that leaves the claim open, (d) false)
P1. **Finite complete criterion.** The class test X = Â₂ + b³O ∈ im s can be decided from values on a fixed nondegenerate ten-plane with ambient (eleven-dimensional) counterterms. The covariant relative equations stop at **16 total BV slots** (17 without the extreme-row argument, 22 by weight alone). Check the ideal-valued acyclicity lemma (plane-invisible coefficients have zero free ghost-one cohomology at weight 20), the extreme sixteen-wave row argument, and the free BV return.
P2. **Guaranteed detector.** On a fixed nondegenerate nine-plane, at most eleven slots, there is a functional f with f∘s = 0 and f(O) = 1, built from the released tree theorem. Also check the single-null-degeneration (Gram-pole) lift test, the transposed calibration zN₉ = a_R E₀ s₉ and its consistency, and the CHI9 adjoint y[Eπ₁₀s | Eπ₁₀O] = [Rs | RO − c].
P3. **Ten-plane separation.** π₁₁res_H[O] ∉ im(π₁₁s_H) + π₁₁𝒟, where 𝒟 is spanned by brackets of separately closed homogeneous lower interactions of positive even weights. Check the formal-coefficient-algebra argument and the (6,5)/(12,7) balanced-cut exclusion.
P4. **Strict Schwinger Ward identity.** With the measure U^ε, the full breaking reduces to two ordinary theta source-tensor families and existing scalar residues R_D (marked scalar = 2R_D(a−1,b,c)/D). Check it independently, ideally against the known two-loop four-graviton pole normalization (438, −53; route-U calibration in REPORT-A-0004/0005).
P5. **Two-torus nine-plane zero (no string input).** Under common local torus subtraction and mass-independent Wilson matching, res_{H₉}[Â₂] = 0. Check the weight counting, the regularized modular orthogonality (Rankin–Selberg/Zagier means), the cusp exponents, and the "mean of the shape-independent class is π/3 times itself" step.
P6. **Circle/IIA chain (the crux).** The ten-plane prediction [Â₂,H] = −b³[O_H] ≠ 0 rests on:
- circle compactification with all KK modes and common local subtraction;
- the identification of the hard KK Wilson coefficients U_w with perturbative IIA genus-g coefficients V_{w,g} (the calibration α′ = ℓ_P³/R, g_s² = (R/ℓ_P)³, and the coefficient table);
- the transfer of the string master identity to ordinary component sources (RR contact, Ramond reduction, common regulator);
- the Apéry separation;
- "geometric scalar transport" killing the two sextic differences H⁽²⁾, H⁽³⁾;
- the marked-leg/higher-arity determination.

For each premise state whether it is a theorem, a standard physical input, or a new assumption, and whether the chain covertly uses M-theory/IIA duality. Check the claim that "no M-theory consistency assumption enters". Recompute the coefficient table entries you can from the cited literature (Green–Gutperle–Vanhove hep-th/9706175, Green–Kwon–Vanhove hep-th/9910055, the genus-two/three normalizations cited) and check consistency with the released 3/10 and 442368 normalizations.
P7. **Corrections claimed by the memo.**
- The overview §3.6 qualifier "supersymmetry-preserving regularization" would force [Â₂] = 0 if read literally.
- The seven-field numerical statements, i.e. the rational fills v_*, v_** and lower rank ≥ 5: replay `verify_strategy.py` and `verify_higher_row.py` against the loop receipts.

## Also deliver
- A short list of the **cheapest independent falsification tests** of P5–P6 and their likely cost:
  - the one-loop IIA insertion with one radial master;
  - the normalization-free six-particle IIB combination 105(B₃−P₃) + π²(B₂−P₂) = 0;
  - the classical nine-plane prediction res_{H₉}[O] = 0.
- A judgment: which of the memo's statements could go into a paper as proved, which only as conditional predictions (with the exact premise list), and which not at all.

## Rules
- Work in `I8-workspace/work/audit-two-loop-strategy/`. Everything else read-only (copy what you need), including `loop/` (running agents use it), the theorist's folder, and the public `I8/`.
- Exact arithmetic for checks; replayable scripts; input hashes. At most one heavy process (other agents share this computer).
- No helper agents. Handoffs with a short "Strategy reflection" every 2 hours. Budget about 8 hours; continue without waiting.
- If you find an error affecting a released claim, put it at the top of your report.

## Deliverable
`AUDIT-two-loop-strategy.md`: verdicts P1–P7 first (table), then findings, corrections, falsification tests, and the paper-status judgment.
