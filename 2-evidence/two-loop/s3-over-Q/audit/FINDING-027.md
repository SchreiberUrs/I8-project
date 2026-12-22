# FINDING-027: §8 replay text — the "16 of 20" count is conditional, step 3x writes into the evidence folder, and smaller points

**Severity:** minor. The replay as printed works (see the final report: every data output is byte-identical).

**Location.** `src/sec-replay.tex` l. 55–61, 71–75, 87–92, 112; draft s3-over-Q README l. 47; `replay-step4b.sh` l. 24.

1. **"TRANSCRIPTS.sha256 therefore verifies 16 of its 20 lines" (l. 112, README l. 47).** This holds for the automatic rewrites only. REDACTIONS §3 keeps a manual candidate with status "proposal" in `work/proof-over-Q/run-p1-p4/PROOF-S3-section6.md` l. 7 ("Run on Urs's notebook (Claude workspace VM, …)"), a file that TRANSCRIPTS.sha256 covers; if it is approved, the count is 15 of 20. The note states this conditional for `COMMIT-PROOF-S3.txt` but not for TRANSCRIPTS. Checked on my redacted mirror: 16/20, the failures STEP-3, -4, -4b, -5.
2. **Step 3x writes into the evidence folder.** `(cd s3-run-p2/results && one tar xzf units-67108837.tar.gz && …)` unpacks 6,720 files into the mirror, against l. 2 ("outputs go to a fresh folder O, never into the evidence folder"). Suggest `mkdir "$O/p2" && tar xzf s3-run-p2/results/units-67108837.tar.gz -C "$O/p2" && cp s3-run-p2/results/SHA256SUMS "$O/p2/" && (cd "$O/p2" && …)`, after checking where the archive's member paths start. (Not testable yet: the archive does not exist.)
3. **`replay-step4b.sh` guard.** Line 24 refuses an output folder inside `work/` and calls that "the evidence mirror", but the mirror root is `s3-over-Q/` (it also holds `archive/`). Compare against `$WORK/..`.
4. **Cost of step 4b.** "step 4b about a minute" (l. 110): `make_detector.py` took 40 s in the controller's run, 74 s in the writer's test and 97 s in mine (whole step 103 s). Say "one to two minutes".
5. **Step 6** is the only step with no "Expected" line. Suggest "Expected: exit 0; `RECOVERED-p1-p4.json` equal byte for byte to the recorded one (f1aa6ca2…)".
