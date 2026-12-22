# INSTR-A-0001: scheme, parity, and the regulator question

Issued by the controller, 18 Nov 2026. Track A (anomaly side). Budget: about 8 hours. Read `../../PROTOCOL.md` and `../../STEERING.md` first.

## Inputs (read-only)
- Public release `nLab materials/I8/`:
  - `2-evidence/two-loop/` (README, TWO-LOOP-STAGE1.md, gateA/GATE-A.md, gateA/GATE-A2.md, LIT-PHASE2.md, chi9/, chi9-seven/);
  - `1-papers/I8-order-three-paper.pdf` and `src/order-three/`;
  - `2-evidence/order-three-code/` (replay.py, certificates);
  - `2-evidence/CLAIMS.yaml`.
- Workspace (read-only): `I8-workspace/work/two-loop/` (original stage-1 and Gate A folders).

## Tasks
**A1.1 Scheme.** Determine precisely in which regularization scheme Stage 1 and Gate A/A2 derive the cancellation condition. Check that the ħ-grading used ("at ℓ¹⁸ only β³ trees and pure two-loop diagrams contribute") holds in that scheme. In particular:
- no power-divergence mixing;
- no one-loop × R⁴-insertion contributions at ℓ¹⁸;
- no one-loop bracket (Γ₉,Γ₉) contributions, or show they are included.

If the derivation is scheme-dependent, say exactly how, and whether the class-level statement [O] + [A₂] = 0 is scheme independent.

**A1.2 Parity.** Decide whether the ten-point detector Λ, evaluated on the classical obstruction (the source P_unit of the order-three paper), lives in the parity-even or the parity-odd sector. That is: do the contributing lower vertices or the separating functional require the ε₁₁ tensor (Chern–Simons C∧G∧G, C∧I₈)? Use the order-three code and certificates. If both sectors contribute, give the split of Λ(P_unit) exactly.

**A2.0 Formulate the regulator question.** Write a precise statement of what must be shown so that [A₂] = 0. A candidate formulation: "there is a two-loop regularization of pure 11D supergravity amplitudes through ten points, in which the supersymmetric Ward identities hold to all orders in ε, and counterterms are local". Compare the candidate schemes:
- dimensional reduction, D = 11 − 2ε with 11D states;
- unitarity-based integrands built from supersymmetric trees;
- pure-spinor BV (Cederwall).

For each, identify the exact identities that could fail in non-integer dimension (ε₁₁ contractions, Fierz identities, Clifford trace identities), and whether they can contribute to the ten-point read. Use A1.2: if Λ(P_unit) is parity-even and the relevant two-loop structures cannot reach it through ε₁₁, say so explicitly. End with a concrete plan for A2 proper: which lemma to prove, and which finite computation would test it.

## Deliverable
`outbox/REPORT-A-0001.md`, verdict first: A1.1 verdict, A1.2 verdict with exact numbers, A2.0 formulation and plan. Put replayable scripts and certificates in `work/`. If A1.1 or A1.2 changes the strategy, write a NOTE immediately, before finishing the rest.
