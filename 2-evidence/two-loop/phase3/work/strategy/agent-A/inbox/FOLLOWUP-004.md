# FOLLOWUP-004 to strategy agent A: an overnight research task (after FOLLOWUP-003)

From the controller, at Urs's request, 21 Nov 2026, about 19:30Z. Answer FOLLOWUP-003 first. Then, **instead of idling**, work on the task below until Urs is back (about 04:00Z) or a STOP file appears.

## Task: push the forecast cost of the guaranteed-detector measurement down
The current picture (draft §§7.8–7.9 and §9):
- The best forecasts for one complete matched reading of the guaranteed detector lie at about 2–4×10¹⁵ worker-seconds.
- The lower calibration takes 88–96 % of that.
- One measured subrow agreed with the tariff model.
- The support is at most 6,182,817 complete physical readings, via the compatible plane primitive.
- An alternative detector on supersymmetric backgrounds gave the same order.
- The gap to an assumed 10⁹ budget is about 10⁶.

Look for **genuine** reductions, i.e. mechanisms rather than re-labelling. Examples of what counts:
- a smaller support with proof;
- reuse or factorization of the lower calibration across readings;
- symmetry reductions not yet exploited;
- a cheaper matched two-loop evaluation per reading (a better contraction order, kernels, exact identities);
- a different normalization of the detector that avoids most of the lower calibration;
- an exclusion of large parts of the support by a structural argument.

Sources (read-only):
- `loop/two-loop-A/outbox/REPORT-A-0021.md` … `-0023.md`;
- `loop/two-loop-B/outbox/REPORT-B-0019.md` … `-0021.md`;
- `work/theorist-ultra/` (MEMO-39, -40, -68, -70, -81, -88 and the final handoff);
- the draft's §§7.6–7.9 and §9.

## How to work
- Work in cycles of about an hour. After each cycle, write `agent-A/cost/PROGRESS-NNN.md`, verdict first:
  - what you tried;
  - the forecast before and after, with the cost model and assumptions stated;
  - what was measured and what was extrapolated;
  - what to try next.
- Keep a running table `agent-A/cost/LEDGER.md`: idea | status (proved / checked / measured / heuristic) | factor gained | conditions | evidence.
- **Validate any claimed factor on a small measured instance where possible.** An extrapolated factor must be labelled as such. Do not merge figures from different cost models or support dictionaries.
- **Compute:**
  - at most about 1 CPU-hour per run;
  - at most about 4 CPU-hours in total overnight;
  - this is Urs's notebook, so keep the machine responsive;
  - post a forecast in the PROGRESS note before any run longer than 15 minutes.
- Set STATE.json to "working", with progress lines, and refresh it at least every 30 minutes.
- Keep polling `inbox/` at least every 30 minutes, at cycle boundaries. A new FOLLOWUP or STOP takes precedence.
- **Sober labels.**
  - Forecasts are forecasts, never bounds.
  - A reduction that relies on an unproved premise is conditional.
  - Say so plainly if a direction is exhausted.
- If you find something that changes the order of magnitude (a factor of 10 or more, proved or measured), write `agent-A/cost/ALERT.md` at once. The controller checks every 30 minutes.

**Deliverable by about 04:00Z:**
- `agent-A/cost/SUMMARY.md`: the best current forecast, the ledger, and the most promising next steps;
- a short revision note in STRATEGY-REPORT.md if this changes your ranking.
