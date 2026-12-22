# FINDING-014: "the eight steps ran from 01:43:24Z to 01:43:34Z" leaves out that step 4 exited 1 and step 4b was added later

**Severity:** minor.

**Location.** Note §6 T4 (`src/sec-trust.tex` l. 20); compare §5 L3 (l. 48 of sec-method.tex), which does describe step 4b.

**Evidence.** `work/proof-over-Q/run-p1-p4/RUN-LOG.txt`: "STEP 4 exit 1" (01:43:27Z; STEP-4.rc = 1); `STEP-4b.txt` and `OUT-4.json` have file times 01:47Z; PROOF-S3 §6: "30 Nov 2026, 01:43–01:50Z". The sentence is literally true of the scripted eight steps, but a reader checking RUN-LOG will see a failed step not mentioned there.

**Suggested fix.** "… the eight scripted steps ran from 01:43:24Z to 01:43:34Z; step 4 stopped at p₄ for lack of a detector file and step 4b (rebuild, 40 s) followed at 01:47Z (RUN-LOG.txt, STEP-4.txt, STEP-4b.txt)".
