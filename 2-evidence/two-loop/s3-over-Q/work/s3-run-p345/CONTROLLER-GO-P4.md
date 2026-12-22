# Controller GO to the second-prime operator: the fourth and last prime (67108777), gated start after the third

From the controller, 27 Nov 2026, 06:05Z. This is a new instruction. It replaces `CONTROLLER-GO-P4-DRAFT.md`, which was never valid. The third-prime instruction `CONTROLLER-GO.md` stays as it is; this GO only adds the next run.

**Approval (Urs, 27 Nov 2026, 10:02 Dubai): the fourth prime 67108777, orientation 2, five workers.** Cost: about 30–35 wall-hours on 5 of 12 threads, about 170 worker-hours.

**Why this is the last prime.** Four primes suffice for exact recovery of all 262 orientation-2 rows:
- char0 `work/char0/outbox/REPORT-four-primes.md` 4dbca223…;
- independently verified by audit-parent `work/audit-parent/outbox/VERIFY-four-primes.md` 600a5b49….

67108763 is **not** to be run.

## 1. Gate: start only if all of these hold

Build a gated launcher in the style of `operator-s3p3.py`. It waits, polling every 10 minutes, for the third prime to finish, then checks:

1. The third-prime run (67108819) is complete:
   - `work/s3-run-p345/STATE.json` reports 6720/6720 units, 0 worker errors and status done;
   - its collection, readout and manifest are published in `work/s3-run-p345/` (`s3_result_67108819.json`, `COLLECT-67108819.txt`, `READOUT-67108819.txt`, `READOUT-67108819.json`) with matching digests.
2. Its readout has the registered all-plus row (eps −1, signs +166 +256 +346 +355 +445) as the **only** passing hypothesis, with **"conditions satisfied 32 of 32; c = 26869742"**. That is the residue of 9/512 mod 67108819, computed by the controller as 9·512⁻¹ mod p.
3. No file `work/s3-run-p345/STOP` exists.
4. The third prime's launcher and workers have exited.

If 1 or 2 fails, do **not** start. Write `work/s3-run-p345/p4/STATE.json` with status `gate-failed` and the reason, log it, and stop. A different readout is a result to report, not an error to repair.

## 2. Run (once the gate passes)

- Use the char0-sealed staging `work/s3-run-p345/staging/package-v1.1/`. Check it against the inventory `work/char0/outbox/PREP-staging-2.sha256` before copying. Use the 67108777 detector and golden named there. Make no change to frozen files.
- Run the package self-test at 67108777 first.
- Use a fresh absolute output directory with a single launcher. Run `python3 run_all.py --orientations 2 --workers 5` with `I8_PRIME=67108777` and the same thread limits and priority as the third run.
- When it finishes: collect; then readout with `--json READOUT-67108777.json`. Keep the complete raw `per_shape` arrays.
- **Publish into the new subfolder `work/s3-run-p345/p4/`**, so that nothing of the third run is overwritten:
  - STATE.json (every 10 minutes, same fields) and RUN-LOG.md;
  - `s3_result_67108777.json`, `COLLECT-67108777.txt`, `READOUT-67108777.txt` and `.json`;
  - the archive and a SHA-256 manifest.
- **STOP:** if `work/s3-run-p345/STOP` appears, stop the launcher and workers cleanly so that the run can resume, log it, and stop.
- After this prime is read out, stop. There is no further prime.

## 3. Report

Before you end your turn, record the gated launcher's SHA-256 and the setup checks in `p4/RUN-LOG.md`. Report any error at once in `p4/RUN-LOG.md` and `p4/STATE.json`.

The controller then runs the four-prime recovery in two independent implementations: char0's `four_prime_bound.py --recover` and G1's `consume.py`. Both apply the detector exactly over Q.

For information only, not part of the gate: the residue of 9/512 mod 67108777 is 20840421.
