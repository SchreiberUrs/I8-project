# Follow-up brief: an independent measurement of the remaining IIB contact normalization

Written by Claude, 19 Nov 2026, for the agent that wrote SIX-PARTICLE-CHECK.md (or a fresh agent reading it first).

## Why
SIX-PARTICLE-CHECK.md (verdict: PASS) shows that the classical eleven-dimensional branch and the hard-circle one-loop amplitude both match the IIB Ward reconstruction **if and only if** the remaining maximal-charge soft-null contact has one common normalization. In the report's T3 this is 3/16384 multiplying d_g for the pure ZZ read with a unit hO₂ vertex (equivalently 3/131072 on the NS state). The pass alone cannot distinguish "both genus-two and genus-three identifications hold" from "both are displaced along that same direction". The report's T3 states that one **direct** maximal-charge normalization from string theory, independent of the eleven-dimensional inputs, would decide this.

## Task
F1. **Specify the measurement.** State precisely which independent string-theory quantity fixes that normalization. Candidates:
- a genus-one maximal-charge (U(1)-violating) amplitude;
- a lower-point amplitude related to it by the soft/Ward relations of Green–Wen (arXiv:1904.13394, §3);
- the normalization of the corresponding modular form fixed by its tree or genus-one Fourier mode.

Use only inputs that do not depend on the eleven-dimensional classical branch or the circle computation. Explain why it is independent of them, and why it determines the coefficient in the report's conventions, including the operator normalization mentioned in T3.
F2. **Compute it exactly** from primary sources (record URLs and hashes; rederive the key normalizations, do not just quote them), with at least one independent cross-check (a second method, a second state, or a known special case).
F3. **Verdict:**
- **(a)** equals 3/16384 in the stated convention, so both lower identifications are confirmed on this state;
- **(b)** differs, so the joint identification fails; give the exact discrepancy and what it implicates;
- **(c)** cannot be fixed independently, with the precise obstacle.

## Rules
- Work in `I8-workspace/work/six-particle-check/` (new files may go in a subfolder `followup/`). Everything else is read-only, including `loop/` and public `I8/`.
- Exact arithmetic, replayable scripts, input hashes.
- At most one heavy process. No helper agents.
- Handoffs with a short "Strategy reflection" every 2 hours. Budget about 4 hours.

## Deliverable
`FOLLOWUP-NORMALIZATION.md`, verdict first, plus an extension of `replay.py` (or a separate `replay_followup.py`).
