# FINDING-024: "The run at each prime takes about a day and a half" — the first-prime run took about 2.9 days

**Severity:** minor.

**Location.** `src/sec-predictions.tex` l. 2 (§4, first sentence).

**Evidence (checked, S3 auditor).**
- `work/s3-run/RUN-LOG.md` l. 15: launch 2026-11-22T14:25:06Z.
- `work/s3-run/results/RUN-OUTPUT.log`, last lines: "15:57:24  4172.3 min; … done 100.0%", then "ALL 6720 WORK UNITS ARE DONE". The log clock is local time (UTC+4): 14:25Z + 4172 min = 25 Nov 11:57Z. So the p₁ run took 69.5 wall hours (both orientations, v1.0, five workers), about 2.9 days.
- p₂–p₄ (orientation 2 only): 34–36 wall hours each (note §4 table; §6 row (e) "about 35 wall hours").

**Suggested fix.** "The run at each prime takes about a day and a half of wall time with one orientation (p₂–p₄); the first prime, with both orientations, took about three days."
