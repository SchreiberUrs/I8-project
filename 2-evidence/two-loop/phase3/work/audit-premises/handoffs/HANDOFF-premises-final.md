# Final handoff — audit of P_int and P_cmp

Auditor: Claude (fresh, independent; Cowork, Opus 5.5). 20 Nov 2026, 11:04Z to 11:55Z. Deliverable complete.

## State
- `AUDIT-premises.md` is written: verdict table first, then errors, item-by-item findings, corrections C1–C5, replay instructions and hashes.
- Verdicts:
  - 1 (b) verified with corrections;
  - 2 (b) verified with corrections;
  - 3 (b) verified with corrections (scope);
  - 4 (c) open premises O1–O9, none shown false.
- No error affects a released claim.
- Errors in single-agent texts:
  - E1: the "convergent weighted integral" claim fails at N = 2 (IP4); the proofs survive in the Schwinger–Wishart definition;
  - E2: D1 §4 two-pair coefficients;
  - E3: B20 headline premises;
  - replay hygiene: the B20 manifest omits transitive imports.
- `replay_all.sh <workspace> [--heavy]` reproduces everything from `INPUTS-sha256.txt` (183 files) in a scratch tree. The final log is `out/replay_all.log`. The heavy D2 runs were replayed once, byte-identically (`out/replays/D2_heavy_hashes.txt`).

## Strategy reflection (for the controller)
The two premises are now one input plus conventions. The substantive input is O1: the strict classical master equation of the specific A5 gauge-fixed BV action, through the valences used. The cheapest decisive next step is that symbolic (S,S) check (D3.2), followed by one two-loop CJS Ward test at N = 2 with an overall pole (O2). D-0003's planned "glasses" subsector has no overall pole and will not test the finite-part mechanism. The QAP of the projected scheme is not needed for the S3 necessary condition. If the class equation is posed in a scheme X, what is needed is the G1 matching and local two-loop difference of X to A or M (O4).

## If resumed
Nothing pending. Optional: re-run `replay_all.sh --heavy` on another machine; read REPORT-D-0003 when it appears and update O2.
