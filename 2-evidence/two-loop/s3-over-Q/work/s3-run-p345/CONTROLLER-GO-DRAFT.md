# DRAFT — controller GO for primes 3–5 (not yet valid)

Controller, 26 Nov 2026, 12:25Z. **This draft becomes valid only when renamed to CONTROLLER-GO.md by the controller**, after (1) the second prime 67108837 has completed with 0 errors and its readout JSON exists, and (2) the controller has verified it.

- Approval: Urs, 26 Nov 12:21 Dubai (~90 CPU-hours, three orientation-2 runs).
- Preconditions met: bound proof verified (VERIFY-char0 e85dc792…); exchange X₂ = −X₁ over Q proved (REPORT-exchange d0f4a71b…); classical P exact over Q (REPORT-char0-classical ec23eacd…, verified).
- Run plan: `work/char0/outbox/RUN-PLAN-primes.md` (789e9100…). Preparation complete and sealed: `work/char0/outbox/PREP-primes-2.md` (1d02e506…): detectors and goldens for 67108819, 67108777, 67108763 in `work/s3-run-p345/staging/package-v1.1/`, each detector equal to the release on 262/262 rows, held-out goldens 2,820/2,820, orientation-2 placement checks 1,310/1,310, self-tests passed.
- Run: one prime at a time, in the order 67108819 → 67108777 → 67108763; `run_all.py --orientations 2`, five workers, from the staged package with `I8_PRIME` set; collect; readout with `--json READOUT-<prime>.json`; STATE.json and RUN-LOG.md in `work/s3-run-p345/` as for the second prime. Report errors at once; no change to frozen files.
- After the third: the controller runs char0's CRT/projection consumer (`check_projection.py`) on the five collections and writes the result.
