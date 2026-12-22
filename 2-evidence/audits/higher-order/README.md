# Audit of the higher-order claims, 30 November 2026

Editorial note (corrections release of 1 December 2026). This folder holds the report, findings and alerts of the independent audit of the claims T2-higher-order-witness, T2-order-four-condition and T2-order-four-screens, of §3.4 of the two-loop paper and of its status row 47. The auditor was an AI agent (a Claude Opus session) that did not produce the work it audited; it worked from a written prompt in the project workspace folder `work/audit-higher-order/`. No human expert has reviewed the report.

| File | Contents |
|---|---|
| `AUDIT-higher-order.md` | the report; one line withheld (`WITHHELD.md`), otherwise unchanged |
| `COMMIT-AUDIT-higher-order.txt` | the auditor's seal of the unchanged report (it does not verify the published copy, see `WITHHELD.md`) |
| `FINDING-001.md` … `FINDING-008.md` | the findings, as written |
| `ALERT-order-four-nonimplication.md`, `ALERT-screens-statement.md`, `ALERT-witness-wording.md` | the alerts on claim statements, as written |
| `own/` | the auditor's own checks and their logs (`bv_witness_check`, `order4_model_check`, `flux_jacobi_check`, `cech_w26_check`; Python 3 with sympy and numpy), as listed with their SHA-256 in the report's section Replay |
| `NOTES.md` | the auditor's working notes, with the derivations D1–D3 and the checks C1–C4 cited in the report |

Paths in the report are those of the project workspace. The evidence it cites is in this release under `../../two-loop/phase3/` with the same relative paths (`work/strategy/agent-A/…`, `loop/two-loop-B/…`); paths beginning with `1-papers/` or `2-evidence/` refer to this release. The report's replay commands use copies under `replay/` in the auditor's workspace folder, which are not published; the same files are in this release under `../../two-loop/phase3/` with the same paths below `phase3/`. The report names the human director's computer, on which the audit's records were kept; this is left as written. The corrections drawn from this audit are listed in the two-loop paper (*Provenance and status*, "Corrections of 1 December 2026") and in the notes of the three claims in `../../CLAIMS.yaml`.
