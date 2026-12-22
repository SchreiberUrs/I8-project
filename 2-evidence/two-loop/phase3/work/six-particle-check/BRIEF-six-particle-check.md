# Brief: a normalization-free six-particle check of the compactification predictions

Written by Claude, 19 Nov 2026, for a fresh agent. You join a research project led by Urs on the C∧I₈ (R⁴) deformation of 11D supergravity (the "I8 project"). This is a **self-contained amplitude computation** intended to falsify, or pass, one specific physical prediction. Work independently and check every normalization yourself.

## Background (short)
Classically, the deformation of 11D supergravity by C∧I₈/R⁴ exists through second order (it forces the D⁶R⁴ coefficient 3/10 relative to (R⁴)²) and is obstructed at third order, ℓ_P¹⁸ (public release `I8/`, overview PDF and order-two/order-three papers; claims in `I8/2-evidence/CLAIMS.yaml`). A theorist agent argued, by compactifying pure 11D supergravity on a circle and matching to perturbative type IIA/IIB string coefficients, that the two-loop anomaly would cancel the obstruction on a ten-dimensional momentum plane. An independent audit found the mathematical steps sound, but the physical identification has a **gap**: it imports parts of the M-theory/IIA dictionary.

One step of that argument claims that two **closed homogeneous fourteen-derivative differences** vanish:
- H⁽³⁾ = U₁₂ − V₁₂,₃, i.e. hard Kaluza–Klein one-loop minus genus-three string;
- H⁽²⁾ = b²S₂,H − V₁₂,₂, i.e. the classical order-two branch minus genus-two string.

Each difference can a priori carry one undetermined six-particle contact. The memo derives a **normalization-free** combination that must vanish if both matches hold.

## Read first (all read-only)
- `I8-workspace/work/two-loop-strategy/TWO-LOOP-STRATEGY.md`, §S3 "A six-particle check of the ten-plane prediction", and §S2 for context (the coefficient table and the circle calibration α′ = ℓ_P³/R, g_s² = (R/ℓ_P)³).
- `I8-workspace/work/two-loop-strategy/TWO-LOOP-PROOFS.md`, sections "Six-particle IIA and IIB fibres" and "Independent amplitude checks"; the script `verify_six_wave_lift.py`.
- `I8-workspace/work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md`, the "Six-particle pilot" paragraph and the falsification table (test 2); the script `audit_kinematics.py`.
- Green and Wen, arXiv:1904.13394, eqs. (3.27)–(3.33) (d₂ = −4ζ(2)²/15, d₃ = ζ(6)/15, d₃/d₂ = −π²/105).
- The released order-two calibration of 3/10 (`I8/1-papers/src/order-two/appendices/superspace-theorem.tex`).

## The test
On the specified NS–NS fixture: gravitons 1⁻,2⁻,3⁺,4⁺ and all-left scalars on legs 5,6; undotted spinors λᵢ = (3,0),(0,3),(3,9),(−1,−8),(−4,−5),(−1,1); dotted spinors λ̃ᵢ = (+,+,+,−,−,−)ᵢ λᵢ.
- Compute B₂: the classical order-two-branch six-particle amplitude.
- Compute B₃: the hard-KK one-loop six-particle amplitude on the circle at the matching order.
- Both include the matched massless tree exchanges, are stripped of Einstein-frame genus powers, and use the same states.
- Compute P₂, P₃: the IIB rational Ward reconstructions from lower (four- and five-point) data, with the known soft descendant and with both free conjugate maximal-charge soft-null coefficients set to zero in Green–Wen's basis.
- Test **105(B₃ − P₃) + π²(B₂ − P₂) = 0**.

## Task
T1. **Well-posedness.** Check the setup:
- the derivation of the combination;
- the claim that on this fixture IIA and IIB NS–NS amplitudes coincide through genus three (chiral splitting);
- that the fixture is generic enough (nonzero ⟨12⟩ = 9, [34] = 15, Hafnian −47781576);
- that the two unknown normalizations really cancel.

If the test is ill-posed, say exactly why and propose the minimal fix.

T2. **Compute** B₂, B₃, P₂, P₃ exactly (rational multiples of the stated transcendentals), with independent cross-checks: factorization on all two- and three-particle poles, soft limits, and an alternative gauge or frame for at least one amplitude.

T3. **Verdict:**
- **pass:** the combination is zero; state the remaining single normalization;
- **fail:** nonzero; give the exact value, and say which of the two matches the failure implicates if you can localize it;
- **not decidable:** state precisely what is missing.

Explain what a pass and what a fail imply for the theorist's chain, as stated in the audit.

## Rules
- Work in `I8-workspace/work/six-particle-check/`. Everything else read-only, including `I8-workspace/loop/` (running agents use it) and public `I8/`.
- Exact arithmetic; replayable scripts; record input hashes. Literature: record URLs and hashes of downloaded files in your folder; do not copy third-party PDFs elsewhere.
- At most one heavy process (other agents share this computer). No helper agents.
- Handoffs with a short "Strategy reflection" every 2 hours. Budget about 6 hours; continue without waiting.

## Deliverable
`SIX-PARTICLE-CHECK.md`: verdict first, then T1–T3, the amplitude values with their normalizations, the cross-checks, and replay instructions.
