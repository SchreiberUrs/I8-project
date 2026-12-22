# Primes 3–5 for the proof over Q (orientation 2) — controller plan

Controller, 26 Nov 2026, 08:59Z. Approved by Urs 26 Nov 12:21 Dubai (~90 CPU-hours), after the second prime.

- Preconditions met: bound proof (char0 REPORT-char0.md e8e292b4…) independently verified correct (audit-parent VERIFY-char0.md e85dc792…); exact exchange X₂ = −X₁ over Q proved (orientation REPORT-exchange.md d0f4a71b…).
- Run plan: `work/char0/outbox/RUN-PLAN-primes.md` (SHA-256 789e9100…, sealed): primes 67108819, 67108777, 67108763, in that order, orientation 2, five workers, one prime at a time; detectors generated/rebuilt and checked against P on all 262 rows; CRT/projection via char0's `check_projection.py`.
- Start: only after the second prime (67108837) has completed and been read out (ADDENDUM-05), and with a CONTROLLER-GO in this folder. Operator: the second-prime operator (Codex), unless Urs prefers otherwise.
- What it proves (if consistent): the 262 orientation-2 rows exactly over Q, hence N·A = c·N·P exactly with the reconstructed rational c (the registered expectation is 9/512); with the exchange law, the two-orientation statement. Not proved by it: the sign/normalization of the cancellation target (open, being checked), the link term, premises π0–π3, Hypothesis 7, physical measure, CPY α.


**Update 26 Nov 18:30Z (controller):** cost corrected. Each prime is ~35 wall-hours on 5 threads, ~170 worker-hours, so ~500 for three, not ~90. Urs approved one prime (67108819) only. See CONTROLLER-GO.md (gated). If char0's four-prime bound (FOLLOWUP-005) is proved and verified, 67108763 is not needed.

**Update 26 Nov 20:20Z (controller):** four primes suffice. char0 REPORT-four-primes 4dbca223… is proved and was independently verified by audit-parent VERIFY-four-primes 600a5b49…. 67108763 is not needed. After 67108819, only 67108777 remains; it needs Urs's approval and a new GO.
