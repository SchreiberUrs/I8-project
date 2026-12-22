# FINDING-003: the evidence for the target (9/512 and its sign) is only the controller's summaries; the sealed determinations are not in the plan, and two planned seals fail

**Severity:** should fix (concerns the conditional physical reading, not the theorem; but the note labels these items *checked*/*proved* and points to files a reader cannot verify).

**Location.**
- Note §3 (`src/sec-target.tex` lines 8, 11, 14–20): "the unit auditor (two sealed determinations)", "checked twice … COMPARISON-physical-reads.md", "sgn(K₅U) = −1 … checked by a second agent", "𝒯_geom … checked, several agents and two calibrations", "factor i … checked, two blind determinations", "ghost background … proved, two determinations with controller replays".
- `EVIDENCE-PLAN.md`, groups "E orientation" and "E unit and physical-read comparisons".

**What is wrong.** The plan publishes the controller's comparison files (`orientation/COMPARISON-sign.md`, `-pairing.md`, `-ghost-background.md`, `audit-units/COMPARISON-units.md`, `-physical-reads.md`) but none of the sealed reports or replay scripts they compare. Checked (S3 auditor) on the mirror copy:
- `work/audit-units/COMMIT-units.txt` and `COMMIT-units-2.txt` are planned, but the files they seal, `AUDIT-units.json` and `AUDIT-units-2.json`, are not: `sha256sum -c COMMIT-units-2.txt` → "AUDIT-units-2.json: FAILED open or read" (same for the first). The replay `audit_units.py` (+ `_out.json`, `followup1_checks.py`, `speeds_trace_frame.py`), which AUDIT-units.md §"Replay" tells the reader to run, is also not planned.
- Sign of 𝒯_geom and the factor i: `orientation/outbox/REPORT-normalization.md`, `REPORT-calibration.md`, `REPORT-pairing.md`, `REPORT-ghost-background.md` (+ their COMMIT files and `check_*.py`), `orientation-F/outbox/REPORT-sign-F.md`, `REPORT-pairing-F.md`, `calibration-F/outbox/REPORT-calibration-F.md`, `REPORT-phase-F.md`, `link-term/outbox/REPORT-classical-sign-C.md`, `REPORT-ghost-background-L.md` (+ COMMITs): none is planned. None of these folders is a blind area of the brief.
- Physical reads: `physical-reads-G2/outbox/*` and `physical-reads-F/outbox/*` are not planned, although `TWISTED-STATUS-ADDENDUM-04.md` lists their hashes with links (dead in the release).
- Some of the target chain rests on π0-agent files in `work/twisted/pi0/` (e.g. `CONVENTIONS-units.md`, `REPORT-pi0-T.md`, quoted in REPORT-classical-sign and AUDIT-units). Those must stay withheld, so that part can only be *reported*.

**Suggested fix.** Either
(a) add the sealed reports, COMMIT files and replay scripts listed above (after the controller confirms none of them is blind material), so that every *checked*/*proved* label in note §3 points to replayable evidence; or
(b) keep the plan and relabel in §3: "reported (controller's comparison; the underlying sealed reports are not part of this release)", and drop `COMMIT-units*.txt` or add the two JSON files so that no planned seal fails.
In either case say in §3 that the π0-agent inputs to the target chain are withheld (reported only).
