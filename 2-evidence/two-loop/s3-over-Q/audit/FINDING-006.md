# FINDING-006: the proposed redactions break seal checks that the note's replay recipe expects to pass

**Severity:** should fix before release (replay instructions must be complete and correct for the *released* files; brief items 1 "Replay instructions" and 4).

**Location.** `REDACTIONS.md` §2/§3 and policy 5; note §8 (`src/sec-replay.tex` steps 1 and 3 and the closing sentence); `drafts/2-evidence/two-loop/s3-over-Q/README.md` §Redactions.

**What is wrong.** I matched every file with a proposed redaction line against every seal file in the mirror (COMMIT*, *.sha256, SHA256SUMS*, TRANSCRIPTS.sha256): 31 of the 53 files to be changed are sealed (script `tools/redaction_vs_seals.py`). Among them, files the replay checks:
- **Step 3** ("check each run's manifest"; PROOF-S3 §6 records "6/6 OK each"): `work/s3-run-p345/READOUT-67108819.txt` (line 5) and `work/s3-run-p345/p4/READOUT-67108777.txt` (line 5) are **automatic** path redactions (`/home/us13/…` → `~/…`) and are covered by `SHA256SUMS-67108819` and `SHA256SUMS-67108777`. After redaction step 3 gives 5/6 at each prime, with either the released or the `.original` manifest.
- **Step 1** ("Expected: 11 lines OK"): `char0/outbox/REPORT-four-primes.md` (l. 40), `char0/outbox/REPORT-char0.md` (l. 92) and `audit-parent/outbox/VERIFY-char0.md` (l. 70) are §3 manual candidates; each is sealed by a COMMIT file that step 1 checks. If any is approved, step 1 fails. (All three candidate lines look harmless to me — keyword hits in technical text — so declining them is the natural choice.)
- **Transcripts:** `STEP-3.txt`, `STEP-4.txt`, `STEP-4b.txt`, `STEP-5.txt` and `PROOF-S3-section6.md` are redacted, so the released `TRANSCRIPTS.sha256` verifies 15 of 20, not the "20 of 20 OK" the note reports (§8, first sentence).
- Also sealed and changed: `PROOF-S3.md`/`-DRAFT.md` (COMMIT-PROOF-S3*), `REPORT-classical-sign.md`, `REPORT-placement-check.md`, the p₁/p₂ `results/RUN-LOG.md`, `BENCHMARK.md`, `INTEGRITY.txt`, `CONTROLLER-GO.md` (p₂ results manifest), the staging package README/RUN-ON-* files.

Neither the note nor the draft README tells a replayer which checks will now fail and how to check the changed files instead. The README says "where a manifest covers a changed file, the manifest as produced is kept next to it as `<name>.original`" — that does not help, because the released file no longer has the original content.

**Suggested fix.**
1. Do not redact any file whose seal is checked by replay steps 1–3: decline the three §3 candidates above, and leave the two `READOUT-*.txt` files unchanged (their only redaction is the WSL home directory). Then steps 1–3 hold as written.
2. In note §8 and the s3-over-Q README, state exactly: "`TRANSCRIPTS.sha256` verifies 15 of 20 on the released files; STEP-3, -4, -4b, -5 and PROOF-S3-section6 had local paths rewritten; their original hashes are in `REDACTED-HASHES.tsv`." Similarly for `COMMIT-PROOF-S3*.txt`.
3. Do not rewrite COMMIT files; keep them as produced, and list each changed sealed file in REDACTED-HASHES.tsv with the seal that covers it.
