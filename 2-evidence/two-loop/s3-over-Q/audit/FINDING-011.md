# FINDING-011: replay commands as printed in the note fail at steps 2 and 6 (the `one` wrapper is defined but not used); step 4b's script is not runnable in the mirror

**Severity:** should fix (brief item 1: "Replay instructions must be complete and correct").

**Location.** Note §8 (`src/sec-replay.tex` l. 4–5 define `one()`; l. 14–17, 24, 30–33, 39–40, 47–48 print the commands **without** it); step 4 l. 26 ("rebuild the detector as in `proof-over-Q/run-p1-p4/run-step4b.sh`").

**Evidence (checked, S3 auditor, on my copy of the planned mirror).**
- Step 2 exactly as printed, `python3 -B four_prime_bound.py | cmp - outbox/FOUR-PRIME-BOUND.json`: `four_prime_bound.py` calls `guard()`, which asserts niceness 19 and a single-CPU affinity → `AssertionError`, then `cmp: EOF on - which is empty`, exit 1. The note's "Expected: no output from cmp, exit 0" fails.
- Step 6 as printed (`--recover`): same `AssertionError`, exit 1; `RECOVERED-p1-p4.json` empty, so step 7 fails too.
- Steps 5 and 8 (`consume.py`, `followup1_tests.py`) pass without the wrapper (39/39, 20/20).
- With the wrapper, as in PROOF-S3 §5 (`one python3 …`), all steps reproduce the original transcripts (see the final report).
- Step 4 for p₄: `run-step4b.sh` has `WORK="$HOME/mnt/nLab materials/I8-workspace/work"` (a device path) and `OUT="$WORK/proof-over-Q/run-p1-p4"`; run from the mirror it either fails (path absent) or, once `WORK` is fixed, **overwrites the published `STEP-4b.txt`, `OUT-4.json` and `p4-readout/`**. I ran a copy with two lines changed (`WORK` = mirror `work/`, `OUT` = my own folder); it reproduced the controller's rebuilt detector byte for byte (5b92be11…) and `OUT-4.json` byte for byte. It also needs `python-flint` (0.9.0 worked; not pinned in the note) and `certificates.zip` placed at `work/s3-run-p345/staging/inputs/` (said in the draft README, not in the note).
- Notation: step 4 prints `readout.py Ri` "in `strategy/agent-B/stages/package-v1.1/`", where `Ri` must be a path from that folder (`../../../../s3-run-p2/results/s3_result.json` etc.); step 5 uses `F1`–`F4` and `R1`–`R4` without saying they are paths relative to `crt-consumer-G1/`. PROOF-S3 §5 has the same shorthand.

**Suggested fix.**
1. Print every command with the wrapper, as PROOF-S3 §5 does: `one python3 -B four_prime_bound.py | cmp - outbox/FOUR-PRIME-BOUND.json`, `one python3 -B four_prime_bound.py --recover …`, and say why: "char0's scripts refuse to run unless niceness is 19 and one CPU is allowed".
2. Give `R1`–`R4`, `F1`–`F4` once as explicit relative paths from `work/` and use `$PWD`-anchored variables, e.g. `W=$PWD; R1=$W/s3-run/results/s3_result.json; …`.
3. For step 4b give the three commands directly (make_detector.py with its four arguments; copy the package `*.py` and the new detector into a fresh folder; run `readout.py` there), with "write outputs to a new folder, not into `proof-over-Q/run-p1-p4/`", the `certificates.zip` location, and `python-flint 0.9.0`. Or publish a mirror-relative `replay-step4b.sh` next to the record.
