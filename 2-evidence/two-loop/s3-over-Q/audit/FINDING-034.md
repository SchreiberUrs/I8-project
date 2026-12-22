# FINDING-034: Appendix A of the note still says that "the public copy [of PROOF-S3] is redacted"

**Severity:** should fix (a false statement in the note; one-line fix). Not covered by any finding of pass 2: `seals-table.tex` was not touched in session 3.

**Location.** `src/seals-table.tex` l. 7 (Appendix A, first row; unchanged since session 2, identical to `tools/session2-src/seals-table.tex`): "`work/proof-over-Q/PROOF-S3.md` (sealed workspace version; the public copy is redacted) & 79a5f60e…".

**What is wrong.** Under decision C (FOLLOWUP-004: no path rewriting) and decision 2 (names stay), PROOF-S3.md is published exactly as sealed. Everything else in the release now says so:
- the s3-over-Q README, "Redactions": "Files are published as produced … the hashes quoted in PROOF-S3 and in the note are those of the files here";
- claim `T2-S3-theorem`: "published as sealed, 79a5f60e…";
- note §8, last paragraph.

**Checked (S3 auditor, third pass).** On my byte-exact mirror (`replay-3/`), `work/proof-over-Q/PROOF-S3.md` has SHA-256 79a5f60e…, and `COMMIT-PROOF-S3.txt` verifies. All 38 rows of the appendix match the mirror byte for byte (script output in `replay-3-out/`). Only the role text of this one row is stale.

A manual device remark in PROOF-S3 (REDACTIONS §2) is still a proposal. If it is approved, the copy will differ, and the appendix would then need the released hash as well.

**Suggested fix.** "`work/proof-over-Q/PROOF-S3.md` (published as sealed; COMMIT-PROOF-S3)". Add to RELEASE-ITEMS the instruction to change this row if a covered candidate is approved.
