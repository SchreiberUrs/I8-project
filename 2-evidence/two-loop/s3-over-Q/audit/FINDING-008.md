# FINDING-008: self-test cost misread — the "2–223 s" are cumulative times; the whole self-test took about 4 minutes, not "7–10 min"

**Severity:** minor (a cost forecast; no effect on the proof).

**Location.** Note §6, rerun table row (c) (`src/sec-trust.tex` l. 31): "parts measured at p₂ take 2–223 s; about 7–10 min per prime in all [checked: read; total forecast]". Inherited from sealed PROOF-S3 §3 row (c).

**What is wrong.** In `package-v1.1/selftest.py` the clock `t0` is set once (l. 160) and every part prints `time.time() - t0` (l. 179–199): the printed values in `work/s3-run-p2/results/SELFTEST.txt` (2, 13, 59, 135, 215, 223 s) are **elapsed since the start**, not per-part durations. The measured self-test at p₂ therefore took about 223 s ≈ 3.7 min after kernel build. This agrees with the package README ("about 4 minutes", v1.1) and with the p₂ RUN-LOG (step 3 at 13:38:49Z, step 4 at 13:42:58Z: 4 min 9 s including setup). char0's `RUN-PLAN-primes.md` l. 103 also reads it as "223 elapsed".

**Suggested fix.** "(c) the package self-test at each prime: about 4 min (223 s elapsed at p₂, `SELFTEST.txt`) *(checked: read)*". The controller may note the slip in PROOF-S3 §3 (c) with the other two (FOLLOWUP-001 item 3; FINDING-001).
