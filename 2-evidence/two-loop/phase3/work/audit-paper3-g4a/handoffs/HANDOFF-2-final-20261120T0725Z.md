# G4a audit handoff 2 (final), 20 Nov 2026, 07:25Z device clock

Correction to handoff 1: its file name says 0712Z, but it was written at about 07:00Z (device clock).

## Status: deliverable complete
`AUDIT-paper3-g4a.md` is in this folder: verdict table, released-claim finding at the top, findings, Old/New W1–W18 (W17 unused), the sec:absolute text (W11), open-chi9 wording options A/B with errata texts, replay instructions, hashes.

## Verdicts
- G4a.2 (released claim open-chi9): (c) gap. The 1472 proof is broken at two independent places (258 block has weight 22, confirmed by my own dilation test; lower-label restoration fails, exact certificate rechecked). Replacement 542: all finite certificates replay (653 at two primes; 1446 = 38+736+672 replayed with B's code; ambient 403/2231 recomputed). The crux premise (P3), invariance under B_{e01+e23} of F - P on ker(Y->H), is asserted, not derived. Without P3: <= 1988.
- G4a.1: (b). Complex sound. 262 absolute failure verified (13632 mod 65537 recomputed). A-0019 minors are not a recheck of it. Conditional zero = P6-type prediction; premises S1-S4 + Apery + unaudited return step (NOTE-23).
- G4a.3: (d) for the current seven-field upper-bound wording; corrections supplied.

## Files
scripts/ (8 scripts), results/ (checks, replays, corrections.md, input_hashes.txt, audit_artifact_hashes.txt), snapshots/paper3-src-20261120T0715Z/ (with SHA256SUMS.txt), scratch/replay-inputs.tgz (read-only copy of B5/B11-runtime/archive-work/note9 scripts, used for the cloud replays).

## Open for a follow-up
Write out and check route (a) or (b) for P3 (see §3.2). Urs decides the public wording (Option A recommended).

## Addendum 07:38Z
Early device runs wrote 26 *.cpython-310.pyc files into work/two-loop/chi9-seven/work/source/__pycache__/ (outside this folder). After Urs approved deletion, I deleted them. The empty __pycache__ folder remains (rmdir was denied). This is recorded in §8 of the report.
