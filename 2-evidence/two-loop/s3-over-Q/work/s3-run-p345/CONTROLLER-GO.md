# Controller GO to the second-prime operator: the third prime only (67108819), gated start

From the controller, 26 Nov 2026, 18:30Z. This is a new instruction. It replaces `CONTROLLER-GO-DRAFT.md` in this folder, which is withdrawn and was never valid.

**Approval (Urs, 26 Nov 2026, ~22:30 Dubai): one prime, 67108819, orientation 2, five workers.** Cost, corrected from the second run: about 35 wall-hours on 5 of the machine's 12 threads, about 170 summed worker-hours. The earlier figure of ~90 CPU-hours for three primes was wrong (your RUN-PLAN-primes §cost had flagged it). **Primes 67108777 and 67108763 are not approved.** They need a new controller GO.

## 1. Gate — start only if all of these hold

Build a small gated launcher in the style of `operator-s3p2.py`. It waits, polling every 10 minutes, for the second-prime run to finish. Then it checks:

1. The second-prime run (67108837) is complete: 6720/6720 units, worker errors 0, collect succeeded, and the readout JSON/TXT are published in `work/s3-run-p2/`.
2. That readout gives verdict (a) of `work/twisted/shared/PREREGISTRATION-S3-ADDENDUM-05.md`: registered shape signs all +, read A₂ = Σ_s X_s[2]/4, all 31 conditions pass, and **c ≡ 22413303** (b³ ≡ 44695534) mod 67108837. Check this from the readout's own output; record the exact lines or fields used.
3. No file `work/s3-run-p345/STOP` exists.
4. The second run's launcher and workers have exited.

If 1 or 2 fails, do **not** start. Write `work/s3-run-p345/STATE.json` with status `gate-failed` and the reason, log it, and stop. A failed or different readout is a result to report, not an error to repair.

## 2. Run (once the gate passes)

- Use the package staged and sealed by char0: `work/s3-run-p345/staging/package-v1.1/` (inventory `work/char0/outbox/PREP-staging-2.sha256`, report `PREP-primes-2.md` 1d02e506…). Verify the inventory with `sha256sum -c` before copying. Use the 67108819 detector and golden named there. Make no change to frozen files.
- Use a fresh absolute output directory for this prime, with one launcher only. Run `python3 run_all.py --orientations 2 --workers 5` with `I8_PRIME=67108819` and the same thread limits and priority as the second run. Run the package self-test for this prime first if `run_all` does not.
- When it finishes: collect; then readout with `--json READOUT-67108819.json`. Keep the complete raw `per_shape` arrays, which the later CRT step needs.
- Publish to `work/s3-run-p345/`: STATE.json (every 10 minutes, same fields as for p2), RUN-LOG.md, the readout JSON/TXT, and the collection archive or its path with SHA-256.
- **STOP:** if `work/s3-run-p345/STOP` appears, stop the launcher and workers cleanly so that the run can resume, log it, and stop.
- After this prime is read out, stop. Do not start 67108777.

## 3. Report

Record the gated launcher's SHA-256 and the gate check in RUN-LOG.md before you end your turn. Report any error at once in RUN-LOG.md and STATE.json. The controller verifies the second-prime readout independently during its check-ins and writes STOP if it disagrees.
