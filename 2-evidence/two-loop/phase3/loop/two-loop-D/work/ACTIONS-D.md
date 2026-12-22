# ACTIONS-D: which action each track-D statement uses (20 Nov 2026, INSTR-D-0004 D4.2)

Two actions occur in the project.

- **S (strict).** The strict eleven-dimensional gauge-fixed CJS BV action (Michishita; A5's frame and gauge fermion), with all tensor and spinor algebra in exactly 11 dimensions. Its classical master equation (S,S) = 0 is input (i) of Lemma P, which the audit calls O1.
- **S_D (A5 matched).** S_D = S₂ + ΠU in the B-0003 continuation: field indices live in an 11-dimensional formal Q, derivatives in a d-dimensional H, and interacting spinor legs are projected. REPORT-B-0003 found ½(S_D,S_D) ≠ 0 from valence 3.

| Statement | Action | Regulator |
|---|---|---|
| THEORY-D1 Theorem A, Lemmas 1–2; REPORT-D-0001 | S (vertices); toy models in §6 | plane GR_H (Schwinger–Wishart definition, see erratum) |
| THEORY-D1 Lemma 3 (superseded) | S in P; S_D-type "matched BV scheme" on the comparison side | plane vs matched |
| THEORY-D2 Lemma P (P_int reduction) | **S only** | plane |
| D2 checks (gravitino-loop transversality) | S (RS + vielbein + Γ·ψ gauge fixing) | plane, ambient strict (strict Wick, D-dim scalar) |
| D3.1 glasses | S (CJS torsion-squared contact) | plane coupled / factorized / ambient / plane-B0 |
| D3.2 cubic vertex identity | S (cubic RS–graviton–ghost sector) | none (pointwise algebra) |
| D3.2 flag, B-0003 | **S_D** | matched projected scheme |
| D4.1 (ghost Pauli sector) | S (FP-ghost Pauli term of the Γ·ψ-gauge CJS action; three-form with background-covariant gauge fixing) | plane N = 2 and N = 10, ambient strict, regulator mutation |

**Rule.** "P_int" in track D always means the plane prescription applied to the strict action S. No track-D result says anything about computations done with S_D. B20/S3 measurements that use S_D need B20's source-ward and comparison statements, not Lemma P.

## Addition (20 Nov 2026, INSTR-D-0005)

| Statement | Action | Regulator |
|---|---|---|
| D5.1 [P1P1] (gravitino-Pauli sector, P1 = (Gamma.psi)bar Y (Gamma.psi) piece of the CJS coupling) | S (Gamma.psi-gauge CJS: RS + gauge fixing xi = -9/4 from D2, three-form with background-covariant gauge fixing, CJS Pauli coupling) | plane N = 2 and N = 10, ambient strict, regulator mutation |
| D5.2 (strict spectator polarisation e3 in H') | S (FP-ghost Pauli sector, as D4.1) | plane N = 2 (W Wishart, H' strict incl. explicit e3), plane N = 10, ambient strict, regulator mutation |

## Addition (20 Nov 2026, INSTR-D-0006)

| Statement | Action | Regulator |
|---|---|---|
| D6.1 [P1P2] (gravitino-Pauli sector, cross piece of P1 = Gamma^mu Y Gamma^nu and P2 = Gamma^nu Y Gamma^mu; gauge1, vertex mutation, control) | S (as D5.1: Gamma.psi-gauge CJS, RS + gauge fixing xi = -9/4, three-form with background-covariant gauge fixing, CJS Pauli coupling) | plane N = 2 and N = 10, ambient strict, regulator mutation |
| D6.1 [P2P2] reference evaluator, cost model, P2 normal-ordering identity | S (same sector) | none (evaluator checks mod p; identity is pointwise Clifford algebra) |

## Addition (21 Nov 2026, INSTR-D-0007)

| Statement | Action | Regulator |
|---|---|---|
| D7.1 [P2P2] gauge1 (fused kernel) and the CJS combination 144(S11 - S12 + S22), gauge1 | S (as D5.1/D6.1: Gamma.psi-gauge CJS, RS + gauge fixing xi = -9/4, three-form with background-covariant gauge fixing, CJS Pauli coupling) | plane N = 2 and N = 10, ambient strict, regulator mutation |
| D7.2 [P1P2] gauge2 | S (same sector) | plane N = 2 and N = 10, ambient strict, regulator mutation |

## Addition (21 Nov 2026, INSTR-D-0008)

| Statement | Action / formulation | Regulator / measure |
|---|---|---|
| D8.1 b − b† (δ₁ = 0, δ₂ ≠ 0, λγᵃδ₂ = 0) | Cederwall–Karlsson non-minimal pure-spinor b (1212.5175 (2.30)), as verified by C (C0004_ckb, solved r² weights) | unregulated measure, Spin-invariant [dλ] on the cone (divergence via the Lorentz lift) |
| D8.2 (b²)₁, (b³)₁ pole data, K̄b, (i), (ii) at r¹ | same b (C's operator calculus, C0004/C0005) | none (operator identities; C's normal line λ(t) = e₀ + t e₇, λ̄(s) = e₃₁ + s e₂₄) |
| D8.3 one-loop K-word S-side orders (m = 3–7, ω-free) | C's localized pentagon engine (C0008/C0011/C0012), K = b b′/□², b′ = Berkovits–Guillen = Karlsson at r ≤ 1, line e shifted off shell | C's Q^{23−m} SUSY-localized channel, zero-mode model U/det B, flat F(s), C0012 pin |
