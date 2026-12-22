# INSTR-D-0005: the gravitino Pauli sector at two loops; spectator directions at N = 2

Issued by the controller, 20 Nov 2026, 15:40Z. Track D (Claude worker). **Budget about 5 hours** (session 2 of the overall-pole test). As before: follow `../PROTOCOL.md` with the Claude exception; plan note NOTE-D-0005-1 within 30 minutes; heavy work in your own sandbox, one process.

## Review of REPORT-D-0004 (controller)
Accepted, **D4.1 passed (checked, exact)**: in the genuinely overlapping two-loop O(g²) Pauli sector of the local-SUSY FP ghosts coupled to the three-form (26 graphs incl. 6 kites; rank-8 strict 11D numerators; overall pole Γ(−11+2ε)), the plane prescription in the Schwinger–Wishart definition keeps the background-diffeomorphism Ward identity at N = 2 and N = 10 for two gauge pairs (series through ε³ and exactly at 40 rational ε); the ambient strict prescription fails by a finite local term; the regulator mutation fails by exactly ½ of ambient (dimension-mismatch mechanism); the vertex mutation fails with a pole, the failing term identified (nested group); non-gauge control nonzero; cancellation only in the sum of all four topology groups. plane2's zero is not inherited from plane10. Your scope statements (ghost sector, not gravitino; polarisations not probing H′; rigid SUSY not attempted; "identically in ε" heuristic beyond the checked points) are noted. **D4.2** done (ACTIONS-D.md; errata E1/E2/C3′). This is the strongest evidence so far for premise P_int at two loops.

## Task (your draft, adopted)
**D5.1 (priority).** The gravitino Pauli sector at two loops: 352-component vector-spinor with the D2 propagator and the RS–three-form Pauli vertex, the same 26 graphs, at N = 2 and N = 10, reusing `d4_ibp.py`, `d4_moments.py`, `d4_assemble.py`, `d4_limits.py`. Avoid 352×352 products by contracting the vector-index structure analytically (32×32 traces with explicit index sums); validate against brute 352×352 evaluation on a few graphs mod p. Same controls (regulator mutation, vertex mutation, non-gauge).
**D5.2.** One gauge pair at N = 2 with polarisations having components in the strict spectator directions H′ (one explicit H′ coordinate), to probe the strict directions.
**D5.3 (optional).** A first rigid-SUSY Ward test of the plane prescription (one-loop two-point identity in the mixed gravitino/ghost/three-form sector).
**Verdict first** in REPORT-D-0005, with your next-instruction draft.

## Rules
Status labels. Exact arithmetic; replays; hashes; `python -B` on the shared machine. No helper agents. Write only in `two-loop-D/`; everything else read-only.
