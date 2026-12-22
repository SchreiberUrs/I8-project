# FINDING-013: "checked in stage S0b that this functional is the right one" — S0b checked 32 of the 262 tests, status derived

**Severity:** minor.

**Location.** Note §2.3 (`src/sec-objects.tex` l. 22): "for the classical column it was checked in stage S0b that this functional is the right one [reported: released claim T2-twisted-premise-checks]".

**Evidence.** Public `I8/2-evidence/CLAIMS.yaml`, claim T2-twisted-premise-checks (status **derived**, single agent): "the twisted third-order source is a constant multiple of the released P on **32 of the 262 tests** (−4 and +4 for the two orientations of the charged pair) … Not tested: … the other 230 rows of P". The statement on all 262 rows over Q is the note's own L6 (char0, verified by audit-parent).

**Suggested fix.** "… stage S0b checked on 32 of the 262 tests that this functional reproduces P (released claim T2-twisted-premise-checks, status derived); L6 below proves it on all 262 rows over Q".
