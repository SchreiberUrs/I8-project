# Brief: audit of the two premises behind every plane-prescription measurement (P_int, P_cmp)

Written by Claude (controller), 20 Nov 2026, for a fresh agent at effort "extra" or "max". You are an **independent auditor** in the I8 project (Urs Schreiber; C∧I₈/R⁴ deformation of 11D supergravity). You did not produce the work under review.

## Context
Cancellation of the classical order-β³ obstruction [O] requires f(Â₂) = −b³ for a normalized detector f. All detector measurements in the project (tracks A, B) use the theorist's "S3" plane prescription and rest on two premises: **P_int** (the strict 11D CJS integrand obeys the on-shell SUSY/BRST Ward identities up to loop relabelling, external shifts and scaleless terms, so that the plane prescription preserves the Ward identities exactly on planes with N ≥ 2 normal directions) and **P_cmp** (on such a plane, the fully matched BV anomaly equals s_H of a plane-only residue functional plus the restriction of an ambient boundary). Both now have single-agent arguments:
- P_int: `loop/two-loop-D/outbox/REPORT-D-0001.md`, `REPORT-D-0002.md`; `loop/two-loop-D/work/THEORY-D1.md` and `work/D2/THEORY-D2.md` (Lemma P; exact checks: ABJ, two-loop QED₃, one-loop CJS gravitino-loop graviton self-energy; and REPORT-D-0003 if present).
- P_cmp: `loop/two-loop-B/outbox/REPORT-B-0020.md` with `loop/two-loop-B/work/B20-comparison.md`, `B20-source-ward.md`, `B20-amplitude-lemma.md` and replays.
Background: paper-3 draft `work/paper3/src/main.pdf` (§2 setting and matching; §5 anomaly side; §7 tests); audit G1 (`work/audit-paper3-g1/`) on matching; G3b on the S3 factorization scope.

## Items (verdict each: (a) verified, (b) verified with corrections, (c) gap, (d) false)
1. **P_int / Lemma P:** is the reduction to the strict classical master equation correct (measure/Jacobian scalelessness under the coupled weight; antifield terms at K = 0; relabelling and shift invariance; pointwise propagator cancellation)? Replay the exact checks; are the controls adequate?
2. **P_cmp / B20:** is the comparison r_H Â₂^M = s_H 𝓑_{⊥,H} + r_H s L_amb proved through the finite two-loop coefficient, including antifields and the full nonlocal one-loop matching (G1)? Check the no-pole-on-proper-faces argument, the subtraction convention, the plane-term evaluation by the source Ward argument.
3. **Joint consequence:** with both, is f(Â₂) = (f s₉)(𝓑_⊥) (or the B9.3 form) justified for the detector, and on which cochains (G3b's reflection-invariance scope)?
4. **What remains:** list the premises still open (e.g. the classical master equation of the specific A5 action, IR separation, evanescent lifts).

## Rules
Write only in `work/audit-premises/`; everything else read-only (agents are running in `loop/`). Exact arithmetic; replayable scripts; hashes; `python -B`. No helper agents. Handoffs every two hours and if interrupted. Budget about 5 hours. Deliverable `AUDIT-premises.md`, verdict table first.
