# Explicit leading order-two coefficients for unit anomaly

Supplementary evidence for claim `O2-explicit-leading` (status: audited) in `../../CLAIMS.yaml`. It resolves the leading part of the former open item `open-normalization` of the order-two paper (section "Leading corrections and their normalization", paragraph "Certified values for unit anomaly").

## Result
Unit anomaly means I₈ = tr_V R⁴ − ¼(tr_V R²)² with coefficient one; t₀ = −i/8, c₀ = i/8. At leading cubic field degree:

| Quantity | Value | Remark |
|---|---|---|
| Coefficient of the literal 19-term tensor Z in h₁,₆ | −c₀⁴/24 = −1/98304 | The historical standalone export, −c₀⁴/1296, is too small by exactly **54** |
| Connecting coefficient r, [c] = r[c★] mod the 223-dim gauge image | 1/108 | All six source sectors certified (dimensions 14, 54, 88, 70, 170, 218) |
| Four-spinor coefficient u of the 97-term cochain c★ | i/1327104 | u = (a/c₀) r |
| 429 hook read [s₂s₂₇](Π₄₂₉t)¹, seed 83001, null frame θ = PηE | 9736i/8019 | Read of a hook-valued polynomial, not a basis coefficient |
| 4290 hook read [s₇s₂₃](Π₄₂₉₀t)⁰ | −53392i/891 | Same |
| Dimension one, deformation order n = 1, polarization W_A W_B ∇W_C (seed 100084): identity-Clifford coefficient of H on E₂ | 477992125567/73635960006 | K = (G₇)₇,₀ = 0 in this sector |
| Four-form residual read [E⁰E²E⁶ s₉s₃₁] b₁,₄ | 4180172i/4403889 | Direct differentiation |
| Seven-form residual read [E⁰E²E³E⁴E⁵E⁶ s₉s₂₉] b₁,₇ | 64i | Inferred from Bianchi compatibility, not differentiated directly |

Method: every universal identity is certified by an evaluation map on a finite-dimensional equivariant space whose rank, on a nonsingular minor, equals the independently computed character dimension; exact rational zeros on those rows then prove the identity. Modular determinants are used only to show that a rational minor is nonzero.

Still open: direct differentiation of the dimension-one seven-form residual (h₆,₁/h₅,₂), a mixed-torsion example at deformation order two, and the full positive-order coefficient arrays.

## Files
- `ORDER2-EXPLICIT.md`: the producing agent's final report (verdict first; coefficients, conventions, the 26 quartic primitive coefficients, proof scope). Supporting notes: `universal-proof-obligations.md`, `normalization-map.md`, `normalization-audit.md`, `comparison-notes.md` (convention map to Cederwall–Gran–Nilsson–Tsimpis and Howe–Tsimpis; structural agreement, no numerical comparison available). Final handoff in `handoffs/`. Brief: `BRIEF-order2-explicit.md`.
- Independent audit: `../../audits/AUDIT-order2-explicit.md` (C1, C3, C4 verified; C2 verified with provenance corrections only). Brief: `BRIEF-audit-order2-explicit.md`; handoff in `audit-handoffs/`.
- `public-core.zip` (69 MB): independent audit scripts, field specifications, selected matrices, exact source and gauge data, inverse-polynomial inputs, the reviewed lower-descent algorithms, dimension-one tensors and reports. Its internal `contents-sha256.json` lists all 1,253 other members.
- `fww-polynomials.zip` (100 MB): the 16 FWW source, lift, cycle and boundary polynomials (1.6 GB unpacked) for the complete four-field FWW lift check.
- `READER.md`: environment and replay commands. `release-sha256.txt`: hashes of the two archives and the audit report.
- `reviewed-sha256.json`: SHA-256 and byte length of all 15,983 files (42 GB) of the private working tree, including the expanded polynomials not distributed here. `public-input-sha256.json`: the released lower-descent inputs and appendix that the work started from. `private-audit-sha256.json`: the auditor's retained support files.

## Replay (summary; see READER.md)
Extract `public-core.zip` into an empty directory; Python 3.12 with numpy 2.3.5, python-flint 0.9.0, sympy 1.14.0, mpmath 1.3.0:

    python -B audit-tools/replay_bundle.py manifest
    python -B audit-tools/replay_bundle.py core
    python -B audit-tools/replay_bundle.py unpack-fww ../fww-polynomials.zip
    python -B audit-tools/replay_bundle.py fww-lifts

The auditor tested these in a clean extraction with the rest of the project blocked. Windows is the reference platform.

Produced by AI agents (OpenAI Codex) under the direction of Urs Schreiber, Nov 2026; brief and editorial summary by Claude (Anthropic). Not yet reviewed by human experts.
