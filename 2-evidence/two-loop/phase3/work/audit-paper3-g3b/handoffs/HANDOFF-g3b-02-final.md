# Handoff 2 (final) — audit G3b

Written by the G3b auditor (Claude), 20 Nov 2026 07:25Z. Supersedes handoff 1.

## State: COMPLETE
- Deliverable: `AUDIT-paper3-g3b.md`. It contains the verdict table, findings, price classification, 18 Old/New corrections
  plus 2 insertions (all Old strings checked verbatim, exactly once, in the snapshot and the live sources), the proposed
  §sec:shortcut text (C13a/C13b), replay instructions and hashes.
- Verdicts: G3b.1 (b), G3b.2 (b), G3b.3 (b), G3b.4 (a), G3b.5 (b, corrections needed). No error affects a released claim.
- Main points for the controller:
  1. Paper: only the UPPER of the A12 row is at one rank-five point; "constructed exactly" -> "specified exactly".
  2. B9.3: (f s9 R) D0 = f s9 only on reflection-invariant cochains (D0 is blind to odd transverse spins).
     A13 §A13.3 ("unconditional factorization") and B10.0 should state this scope. The quantum read is still correct
     (D0 is reflection-invariant; the reflection is in SO(11); S3 holds modulo restricted ambient boundaries).
     A13's per-histogram mix needs B_perp itself reflection-invariant, which holds in the S3 two-normal prescription.
  3. Price: every worker-second figure is an estimate under a stated algorithm; the 7.7e29 forecast assumes supplied
     classical duals. The verdict "infeasible with the priced methods" is robust and correctly worded.
  4. Four-particle test: a consistency check only (verified independently in full 11D Clifford algebra).
- Replay: `sh replay_all.sh` (each step < 45 s; writes only out/ and the two hash lists).
- Integrity notes: `A0013_verify.py check` aborts on the changed `loop/PROTOCOL.md` (controller drift); the other
  186 pins match. The python-flint replays of track A were not run (Windows runtime; pip timed out on the VM).
- No background processes were left running (the VM kills them at call end anyway).
