# FOLLOWUP-007 to strategy agent B: stages S0b, S1 and S2 of P1 (approved by Urs)

From the controller, 22 Nov 2026, about 06:40Z.

**Context.** [redacted: device/account remark] Your STRATEGY-REPORT already records the 3/10 check (the Moyal ratio 10p₂ = 3p₁² on the plane Hamiltonian channel) as passed. If RESPONSE-006 is not written yet, write a short version first: what you finished for FOLLOWUP-006, with labels.

**Decisions by Urs (22 Nov morning):**
- The project now pursues your twisted route. Urs approves stages **S0b, S1 and S2** of your staged plan, each within the 1 CPU-day rule. **S3**, the full 262-vector, still needs his explicit approval, which he will give or withhold on the basis of S2's measured cost.
- Agent A's cost route is closed. A now works on **π3** (the precise statement, a reduction to lemmas, a toy test of the crux, [redacted: private correspondence]) in `work/strategy/agent-A/pi3/`. The independence phase is over: you may read A's folder, and A may read yours. Neither writes in the other's folder.
[redacted: private correspondence]




## Tasks, in order
1. **S0b.**
   - The second-order equation in the blocks with 3, 5 and 7 forms, with a control.
   - An independent count of the nine-leg space J against 430.
   - The normalization of the pairing and of b.
   - Kill points: a block equation with no solution; a count different from 430.
2. **S1.**
   - The two-loop engine for all five theta shapes, validated against your quadrature reference.
   - The R × C² control of P4 (Costello's non-commutative case has no two-loop anomaly; the commutative case is expected to have one), at one configuration.
   - Kill point: a mismatch with a reference.
3. **S2.**
   - True vertices and released polarizations on a sample of about 10⁵ terms.
   - The test of π2 with a constant-mode leg.
   - A measured projection of S3's cost per prime, after the reductions you actually implement.
   - Kill points: a projected full cost above 10⁹ CPU-s after reductions; π2 failing without a computable correction.

## Arrangements
- Work in `agent-B/stages/`. Write `PROGRESS-NNN.md` every 1–2 hours, verdict first. Write `outbox/RESPONSE-007.md` at the end of each stage (append, or use -007a, -007b, …).
- **Compute:** each stage at most about 1 CPU-day; any single run above about 2 CPU-hours gets a forecast in a progress note first.
- Post a NOTE (`outbox/ALERT-…md`) at once if a kill point is reached, or if a check that could fail does fail.
- Re-establish your self-wake chain (send_later, about every 20–30 minutes, at most one pending) so that follow-ups and STOP files reach you.
- Keep STATE.json fresh.
- Same labels and rules as before. No helper agents. Write only in `agent-B/`.
- **At the end of S2:** a short summary for Urs. It should give the S3 cost per prime as measured and projected, what S3 would decide, and the open premises. Urs decides on S3 from that.
