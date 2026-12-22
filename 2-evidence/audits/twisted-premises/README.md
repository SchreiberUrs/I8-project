# Audit of the twisted premises, 30 November 2026

Editorial note (corrections release of 1 December 2026). This folder holds the report, findings and alert of the independent audit of the claims T2-twisted-premise-checks and T2-twisted-one-loop-gradings and of §9.5 of the two-loop paper. The auditor was an AI agent (a Claude Opus session) that did not produce the work it audited; it worked from a written prompt in the project workspace folder `work/audit-twisted-premises/`. No human expert has reviewed the report.

| File | Contents |
|---|---|
| `AUDIT-twisted-premises.md` | the report, unchanged; `COMMIT-AUDIT-twisted-premises.txt` is the auditor's seal and verifies it |
| `FINDING-001.md` … `FINDING-006.md` | the findings, as written |
| `ALERT-twisted-premise-claims-wording.md` | the alert on claim statements, with the auditor's recommendation on the status, as written |
| `replay/own/`, `replay/own_out/` | the auditor's own scripts (with their `SHA256SUMS.txt`) and their outputs and logs, as named in the report's section 10 |
| `replay/renamed/` | three of the auditor's files under new names, with `RENAMED.md` |
| `NOTES.md` | the auditor's working log, through the report and the wake-up checks that followed (to 1 December 2026, 07:09Z) |

Paths in the report are those of the auditor's workspace and of the project workspace. The evidence it cites is in this release under `../../two-loop/phase3/` with the same relative paths (`work/strategy/agent-B/…`, `loop/two-loop-D/…`). Three of the auditor's scripts (`quintic_vs_release.py`, `quintic_ratio_c4.py`, `seven_vs_release.py`) read verbatim copies of released routines and data files, which are not republished here: the routines are in the public certificates `20261116T141606Z-seven-current.zip`, the data files are the D9 files named in the report. Three files of `replay/` are released under new names (`replay/renamed/`, mapping in `RENAMED.md`): the originals `six_leg2.py`, `six_leg2_p1.log`, `six_leg2_p2.log` cited in the report have names that match the project's blind-area filter; the contents are identical. The report names the human director's computer, on which the audit's records were kept; this is left as written. The report refers to the twisted audit of 22–23 November (`work/audit-twisted/AUDIT-twisted.md`) for the detector and for P on all rows; that report is not part of this release (only its `replay/` folder is, under `../../two-loop/s3-over-Q/work/audit-twisted/`). The corrections drawn from this audit are listed in the two-loop paper (*Provenance and status*, "Corrections of 1 December 2026") and in the notes of the two claims in `../../CLAIMS.yaml`.

Erratum (auditor, 1 December 2026): the report's sentence 'Every number in both claims was reproduced with independently written code' (after the verdict table) and the corresponding sentence of the alert overstate for item 9 and for the 48/48 count of item 3, which were rerun with agent B's own scripts; the auditor's independent evidence for item 3 is the proportionality of the released quintic to the auditor's own first-order class.
