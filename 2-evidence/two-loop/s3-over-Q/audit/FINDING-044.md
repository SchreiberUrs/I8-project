# FINDING-044: RELEASE-ITEMS row 1 gives a stale SHA-256 for the note PDF

**Severity:** minor (release bookkeeping; the controller copies files by this table).

**Location.** `work/release-s3/RELEASE-ITEMS.md` l. 7, row 1: "`1-papers/I8-two-loop-S3-note.pdf` | add | `I8-two-loop-S3-note.pdf` | 531230 | `066183e05b5d3f10…`".

**Checked (S3 auditor, third pass).**
- The delivered `work/release-s3/I8-two-loop-S3-note.pdf` has SHA-256 **fe0e9ac5b1324702…**, as the writer's handoff (Final checks) states. It does not match row 1.
- File times: `RELEASE-ITEMS.md` 11:50:46Z, the PDF and `tools/last-build.log` 11:50:57Z. So RELEASE-ITEMS was written before the last build, and row 1 holds the hash of the previous build: same size, 531,230 bytes. pdflatex output is not byte-reproducible (creation date, ID), so every rebuild changes the PDF hash.
- The other 58 rows with a source and a hash match their files.
- The text is stable. `pdftotext` of the delivered PDF and of my own rebuild from `src/` are identical: 728c568f…, the value in the handoff. In pass 2, RELEASE-ITEMS listed this text hash for row 1.

**Suggested fix.** Regenerate RELEASE-ITEMS after the final build, or have `build_note.sh` call `make_release_items.py`. Better still, list for row 1 both the PDF hash and the `pdftotext` hash (728c568f…), so that the row can be checked after any rebuild.
