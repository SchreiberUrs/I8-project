# Handoff 1 — audit of P_int and P_cmp (work/audit-premises/)

Auditor: Claude (fresh, independent; Cowork session, Opus 5.5). Written 20 Nov 2026, about 11:40Z; start 11:04Z.

## Done
- Read the brief, REPORT-D-0001/-0002, THEORY-D1, THEORY-D2, NOTE-D-0003-1 (D-0003 in progress, no report), REPORT-B-0020 with B20-comparison, -source-ward, -amplitude-lemma and NOTES B-0020-1..7, TWO-LOOP-PROOFS S3 sections, paper-3 §§2, 3, 7, audits G1 and G3b (relevant parts), REPORT-B-0009 §B9.3, A0005-rules.
- Input snapshot: `INPUTS-sha256.txt` (183 files, hashed on the device; the cloud copies used for all runs match).
- Replays (cloud sandbox, copies only): all D-0001 scripts (7, printed hashes identical), D-0002 post-processing and **both heavy CJS runs** (grav_rs_loop 4 and grav_rs_plane2: .out byte-identical), all 14 B20 `--verify` recomputations PASS, B20 manifest 114/114, `consistency()` PASS, theorist `verify_normal_wick.py` PASS.
- Independent scripts `scripts/ip1..ip5` (outputs in `out/`): IP1 projector coefficients (D1 §4 two-pair coefficients wrong, B's correction right; degree-4 open-index projector model = average-then-Wishart for N=2,3,4); IP2 Wishart multiplier through h=6; IP3 exact edge collapse on a two-loop theta with open normal indices (plane exact in nu; ambient defect exactly +eps*Omega_e); IP4 no convergence window for the "genuine weighted integral" at N=2; Bartlett/Gram factorisation; IP5 arithmetic.

## Provisional verdicts
1 (b): Lemma P reduction correct in the Schwinger–Wishart definition; corrections: (i) the plane prescription is not a convergent weighted integral for N=2 (IP4) — define it by Schwinger/Wishart continuation; (ii) P_int at K=0 is on-shell only; the S3 identity needs the source version (B20-source-ward); (iii) D1 §4 coefficients; controls test the regulator, not the CME or step 4 at two loops.
2 (b): B20 sound under premises (strict CME; A5 regularity of M at eps=0; IR separation; common strict subtraction; common one-loop counterterm s-closed; continuation in the plane).
3 (b): f(r9 Â) = (f s9)(B⊥) for any row killing restricted ambient boundaries; B9.3 form holds since B⊥ is S(O(9)xO(2))-invariant incl. the reflection g; R must be g-equivariant.
4: open-premise list (CME of A5 action; two-loop CJS test; M regularity; X–A locality; IR; lifts; measure convention).

## Next
Write AUDIT-premises.md (verdict table first), replay_all.sh (written, being tested), OUTPUTS hashes, final handoff.
