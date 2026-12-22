# Withheld from the audit report

The report `AUDIT-higher-order.md` and its findings and alerts are published here as written, with one exception: the line below is withheld. Its content is replaced by `[line withheld: lists the file-name keywords of the scan for blind work; see WITHHELD.md]`; nothing else in the file was changed. Line numbers are those of the published file; they are the same as in the original.

| File | Line | Kind | Reason |
|---|---:|---|---|
| `AUDIT-higher-order.md` | 19 | text | lists the file-name keywords of the scan for blind work |

The withheld line is the paragraph "Order of work (independence)". Apart from the keywords, it records that the auditor read the claim texts, the paper's conventions, §3.1–3.3 and G1.1 of `../AUDIT-paper3-g1.md` first, wrote its own derivations D1–D3 and its first machine check C1, and only then read the body of §3.4, RESPONSE-005, RESPONSE-007 and the agent's scripts, after which it replayed the agent's scripts and wrote the checks C2–C4; that it opened no other agent's folder, not the workspace folder of strategy agent A, and nothing in the blind areas; that it did not open the released paper-3 audit report of the group that covered T2-ward-456 and took that audit's verdict only from the note of T2-ward-456 in CLAIMS.yaml; and that it took B4 from the release mirror `two-loop/phase3/loop/two-loop-B/`.

Because of this line, `COMMIT-AUDIT-higher-order.txt` (the auditor's seal of the unchanged report, sha256 `cd43623a38a7d5a297424f18dbd4b024db62ed1decabbe26b98b90fdae9389e0`) does not verify the published copy.

Written by the release-corrections agent (an AI agent), 1 December 2026, following the precedent of `two-loop/s3-over-Q/audit/WITHHELD.md`.
