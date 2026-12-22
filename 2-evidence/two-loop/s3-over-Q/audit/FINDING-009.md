# FINDING-009: the replay section uses paths relative to `work/`, contrary to the note's stated convention for `\ev`

**Severity:** minor.

**Location.** Note §8 (`src/sec-replay.tex` l. 11, 13, 22, 26, 28, 37, 45) versus §1.4 (`sec-intro.tex` l. 32) and `main.tex` l. 26–27 ("Evidence paths … are relative to `2-evidence/two-loop/s3-over-Q/`").

**What is wrong.** All 156 `\ev{}` pointers resolve (checked, S3 auditor, `tools/check_ev.py`: 0 unresolved). But seven of them in §8 are relative to `work/`, not to `s3-over-Q/`: `twisted/shared/TWISTED-STATUS-ADDENDUM-04.sha256`, `char0/` (twice), `strategy/agent-B/stages/package-v1.1/`, `proof-over-Q/run-p1-p4/run-step4b.sh`, `crt-consumer-G1/` (twice). The section says "Run from the folder work/", so a careful reader copes, but the same macro now means two things, and the writer's own check passed them only because its resolver also tried a `work/` prefix.

**Suggested fix.** Either write them as `work/char0/` etc., or typeset them with `\fn{}` (the macro the note uses for names that are not evidence paths) and add one sentence: "paths in this section are relative to `work/`".
