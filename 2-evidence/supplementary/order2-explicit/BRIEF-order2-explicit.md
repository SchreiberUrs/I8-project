# Brief: explicit order-two superspace coefficients (open points of the order-two paper)

Written by Claude, 17 Nov 2026, for a fresh Codex agent. You join a research project, led by Urs, on the C∧I₈ (R⁴) deformation of 11D supergravity (the "I8 project").

## Why
The order-two paper proves existence of the deformed superspace geometry through β² by finite constructive recipes, but several explicit numbers are not yet evaluated. Superspace experts (e.g. readers of Cederwall–Gran–Nilsson–Tsimpis, hep-th/0409107, and Howe–Tsimpis, hep-th/0305129) will want explicit leading torsion and flux corrections to compare with. The paper's Section "Open points" lists:
- the source-normalized cubic four-spinor coefficient u for unit anomaly, its two torsion hooks (the 429 and 4290 representations), and its dimension-one mixed-torsion descendant, in the common geometric representative;
- a factor 54 needed on the explicit cubic seven-form jet export (Section "Leading corrections and their normalization"), which a compatible lower descent must transport before u can be fixed;
- the physical I₈ value of the dimension-one residual b_n on a nonzero example (the joint inverse (H,K) = −(L*L)⁻¹L* b_n is explicit; its input is not yet evaluated).
This is the claims-index item `open-normalization`.

## Read first (public release `I8/`, read-only)
- 1-papers/I8-order-two-paper.pdf and src/order-two/ (main.tex Section "Open points"; appendices/leading-terms.tex in full; Table "slots").
- 2-evidence/order-two-code/README.md; lower_descent/ (torsion_units.py, replay_k07_exact.py, one_derivative_candidate.json); classical/ (check_joint_kernel.py, check_flux_particular.py); leading.py.
- 2-evidence/audits/AUDIT-superspace.md.

## Tasks
N1. **Resolve the factor 54.** Trace the cubic seven-form export through the lower descent; identify where the factor arises (convention, normalization of a divided power, or an error) and prove the correct normalization with an exact replay.
N2. **Fix u for unit anomaly.** With N1, carry out the "corrected connecting calculation" and determine u exactly; give the two torsion-hook coefficients in a stated frame.
N3. **Dimension one.** Evaluate b_n for n = 1 (and n = 2 if feasible) on explicit nonzero examples and apply the joint inverse to obtain the leading corrections to ρ₁,₁ and the bosonic G₇ slot.
N4. **Comparison.** Where conventions allow, compare with the first-order superspace analysis of Cederwall–Gran–Nilsson–Tsimpis and Howe–Tsimpis. State agreements and disagreements precisely, with the convention map.
N5. **Outcome.** ORDER2-EXPLICIT.md, verdict first, with a table of the explicit coefficients, their frames and normalizations, and replay scripts.

## Rules
- Work in I8-workspace/work/order2-explicit/. Public I8/ read-only.
- Exact arithmetic; replayable scripts; input hashes.
- Handoffs in handoffs/ every 2 hours with a short "Strategy reflection". Budget about 8 hours; continue without waiting.
- No helper agents. Stop and report at once only for an error affecting a mathematical claim of the released results; record convention or export slips and continue.
