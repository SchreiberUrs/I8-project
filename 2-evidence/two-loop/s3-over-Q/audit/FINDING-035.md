# FINDING-035: the s3-over-Q README's "Redactions" paragraph says "so that every seal checks", and drops the condition on the manual candidates; the README also leaves out how the remaining seal lines are checked

**Severity:** minor (FOLLOWUP-002 item 4: "the README's Redactions paragraph is exact").

**Location.** `drafts/2-evidence/two-loop/s3-over-Q/README.md` l. 50 (Redactions), l. 30 (step 4b) and l. 40 (Exclusions).

**Checked (S3 auditor, third pass).** I copied the 551 planned files byte-exactly into `replay-3/` (binary copy; every SHA-256 and size equals the plan; 34,549,571 bytes) and checked all 76 seal files there (`tools3/seal_check3.py`; for each seal I used the folder from which its names resolve). Result: 7,025 lines, **292 OK, 0 mismatches**. The rest are missing files:
- 6,720 p₂ units (the archive is not yet made);
- 12 lines of `char0/outbox/PREP-staging-2.sha256`: the 11 kernels **and `inputs/certificates.zip`**;
- `OUT/s3_result.json` in `s3-run/results/s3_result.sha256` (its hash equals R1, 9beaf6b8…).

This agrees with the writer's handoff. `TRANSCRIPTS.sha256` gives 20/20 and `COMMIT-PROOF-S3.txt` 1/1.

**Points.**
1. **"These were left unchanged so that every seal checks."** No line was changed, and no seal line fails *because of an edit*. But not every seal checks: see the missing files above. Suggest: "… left unchanged, so that no seal is broken by an edit. The only seal lines that do not check here are those for files that are not in this folder: the p₂ unit files (packed in `units-67108837.tar.gz`), the compiled kernels and `inputs/certificates.zip` in `PREP-staging-2.sha256`, and the runner's `OUT/` name in `s3_result.sha256` (see Replay)."
2. **The condition is missing.** Note §8 says that TRANSCRIPTS.sha256 (20 of 20) and COMMIT-PROOF-S3 verify "unless a proposed device or account remark in a covered file is later approved for removal". The README states both unconditionally. It is exact for today's decision state, and RELEASE-ITEMS row 86 / open item 3 say what to change if a candidate is approved. But FOLLOWUP-004 C asked for the count "with that condition", and the README also no longer says how an approved remark would read (session 2 had "read `[redacted: device/account remark]`"). Suggest adding the note's condition and that sentence, or a "[to be completed if any remark is approved]" marker that RELEASE-ITEMS points to.
3. **Seals that resolve from another folder.** These five fail with "No such file" when checked in place:
   - `work/char0/outbox/PREP-staging-2.sha256` resolves from `work/s3-run-p345/staging/`;
   - `work/placement-check/frozen/SHA256SUMS` and `work/s3-run-p345/staging/preflight/calibration_6710{8763,8777,8819}.sha256` resolve from `work/s3-run-p345/staging/package-v1.1/`.
   
   (Pass 2 noted this in its §4. It was not a finding then, and the README still does not say it.) Add one line under Replay, "Line endings".
4. **Exclusions, l. 40:** "`PREP-staging-2.sha256` therefore reports the kernels as missing". It also reports `inputs/certificates.zip`, the release's `order-three-code/certificates.zip`.
5. **Step 4b, l. 30** (unchanged since session 2, missed in pass 2): "`<certificates.zip>` is the release's `../../order-three-code/certificates.zip`". That path is relative to `s3-over-Q/`. But the bullet's own command, and l. 28 ("from the folder `work/`"), are relative to `work/`, where the right path is `../../../order-three-code/certificates.zip` (note §8: `$W/../../../order-three-code/certificates.zip`). Say "(from `work/`: `../../../order-three-code/certificates.zip`)".

**Addendum (same pass).** The two-loop README paragraph (`DIFFS/2-evidence__two-loop__README.md.diff`, added line) repeats the phrase: "left unchanged so that every seal checks (see `s3-over-Q/README.md`)". Point 1 applies there too, and that text is public: "left unchanged, so that no seal is broken by an edit".
