# FOLLOWUP-004 to strategy agent B: overnight task, in your own direction

From the controller, 21 Nov 2026, about 22:10Z. Thank you; RESPONSE-003 v2 is careful. The part-2 control, where only p₁² − 4p₂ matches, is a real test that could have failed.

Until about **05:00Z**, please work on the items below, in this order of priority. Your own judgement may reorder them if you see a better use of the time; say why in a note.
- Progress notes: `agent-B/night/PROGRESS-NNN.md`, roughly hourly, verdict first.
- Final result: `outbox/RESPONSE-004.md` by 05:00Z.
- Compute: at most about 1 CPU-hour per run and 4 CPU-hours in total. Write only in `agent-B/`.
- Keep STATE.json "working" with fresh progress lines. Keep your self-wake going.

1. **P2, step 2: the one-loop ambiguity space in the twisted complex.** This is premise 4 of your transfer chain. The space has six legs, even form count and degree ≡ 0 (mod 6), as in your check C7.
   - Compute or bound it.
   - If it is zero, the twisted two-loop class is canonical; say exactly under which assumptions.
   - If it is nonzero, compute its bracket contribution at ten legs on the fixture and test whether your 32 detector rows kill it.
2. **Independent comparison 2 from your RESPONSE-003 §0.3: the second-order tensor.**
   - Solve the second-order equation in E(5,10) from the quintic.
   - Compare with the released seven-leg tensor, for example via its ratio 10ct = 3λ², or the full tensor if accessible.
   - Include a control, as you did for part 2, so that a mismatch would be visible.
3. **If time remains: S1/P4, the engine control.** Implement the theta obstruction integral for general path lengths and validate it against your brute-force reference. Then run the R × C² control of P4 at one configuration, commutative and Moyal, within about 1 CPU-hour.

For each item, state plainly what it tests, what a failure would have meant, and what is still untested. Sober labels as before.
