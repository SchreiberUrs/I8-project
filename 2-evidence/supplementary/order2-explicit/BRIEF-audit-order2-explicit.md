# Brief: independent audit of the explicit order-two coefficients (factor 54, u, hooks, dimension one)

Written by Claude, 18 Nov 2026, for a fresh Codex agent. You join a research project, led by Urs, on the C∧I₈ (R⁴) deformation of 11D supergravity (the "I8 project"). You are an **auditor**: you did not produce the work under review.

## What is claimed
A previous agent (folder `I8-workspace/work/order2-explicit/`, read-only for you) resolved the open normalization points of the order-two paper (claims item `open-normalization`). Its final report `ORDER2-EXPLICIT.md` (sha256 dfa5194b…; final handoff `handoffs/019-final-handoff.md`) claims, **certified**:
- C1. The released explicit cubic seven-form export is too small by exactly **54**: the coefficient of the literal 19-term tensor Z in h16 is −c0⁴/24 = −1/98304 (not −c0⁴/1296), for unit I₈ = tr_V R⁴ − ¼(tr_V R²)², t0 = −i/8, c0 = i/8. Proved independently of the lost exporter by an exact witness (stripped quartic derivative 0, anomaly read 768, QZ read 128/9) and by a 202-dimensional quartic compatibility certificate with a 26-term primitive correction.
- C2. The leading cubic connecting identity [c_red] = (1/108)[cstar_red] holds universally (complete 223-dim gauge domain; six source sectors certified by "character dimension = replayed rank" plus exact source zeros), hence **u = i·r/12288 = i/1327104**.
- C3. Hook reads (specified polynomial reads, seed 83001, null frame): 429 hook 9736i/8019, 4290 hook −53392i/891.
- C4. Dimension one (order one, W_A W_B ∇W_C, seed 100084): nonzero mixed torsion H (identity-Clifford coefficient of H_E2 = 477992125567/73635960006), direct four-form residual b14 [E026 s9 s31] = 4180172i/4403889, K = (G7)_{7,0} = 0 by character; the seven-form residual b17 (e.g. 64i) is **inferred** from Bianchi compatibility, not differentiated directly.
- No error in a proved theorem of the released papers.

## Your task
Verdict first: (a) verified; (b) verified with corrections; (c) gap; (d) false — separately for C1, C2, C3, C4.
1. **Logic of the certificates.** The key method is: an evaluation map on an invariant space whose rank equals an independently computed character dimension is injective, so exact zeros at the evaluation points prove a universal identity. Check that the character dimensions (40/88/31 first lifts; 14/54/88/70/170/218 sources; 202 quartic; 223 gauge domain) are computed for the right spaces, that the evaluation points are where the claimed identity must vanish, and that modular minors are used only for independence (denominators invertible). Check that "absent sectors" (F²DW, F²D²F) really vanish by multidegree.
2. **The factor 54 and units.** Re-derive the 54 from the witness by your own short code, and check the conversion chain u = (a/c0)·r = i·r/12288 (ρ_red = √t0 ρ_phys, Q_phys = √t0 Q_red, stored scalars = 12 c_red). Check against the order-two paper's statement (src/order-two, appendix on leading terms: "historical exporter divides … by 54", "The unresolved step is …") and the released `2-evidence/order-two-code/lower_descent/` scripts.
3. **Replay.** Run `python -B replay/run.py replay/replay_final_certificates.py` (see REPLAY.md; local runtime under `runtime-local/`). The `results/` folder is ~39 GB; do not regenerate large fixtures. Independently recompute at least one complete certificate (suggest `FWW`, dimension 14, and the r = 1/108 detector pairing 598016/75 vs 21528576/25) with your own code where feasible.
4. **Hooks and dimension one.** Check that the hook reads are well-defined (frame θ = PηE stated; they are reads, not basis coefficients), and that the dimension-one H, K = 0 and b14 values follow; check the scope statement on b17.
5. **Release check.** Propose a **curated release subset** (report, scripts, certificates and small inputs; ≤ ~200 MB) sufficient for an outside reader to replay the certificates, with sha256 for anything kept private. Flag any private paths (C:\Users\…) in files of that subset.

## Rules
- Work in `I8-workspace/work/audit-order2-explicit/`. Everything else read-only (copy files you need; do not modify the reviewed folder or public `I8/`).
- Exact arithmetic; replayable scripts; input hashes.
- At most two heavy processes: two other long-running agents share this computer.
- Handoffs every 2 hours with a short "Strategy reflection". Budget about 8 hours; continue without waiting.
- No helper agents. Report at once only an error affecting a mathematical claim of the released papers.

## Deliverable
`AUDIT-order2-explicit.md`, verdicts first, then findings, corrections, the proposed release subset, and replay instructions.
