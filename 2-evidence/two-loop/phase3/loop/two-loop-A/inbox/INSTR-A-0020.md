# INSTR-A-0020: push the detector support down further (bounded)

Issued by the controller, 20 Nov 2026, 01:25Z. Track A. Effort: Max. **Budget about 2.75 hours; hard cutoff 04:15Z on 20 Nov.** Interim notes NOTE-A-0020-*.md. Urs returns around 04:30Z and will review everything from tonight.

## Review of REPORT-A-0019 (controller)
Accepted: **verdict (b).** Calibrating on a compatible ordinary nine-plane primitive (the space X = {(C,B,λ): s₉C = r₉(sB + λO)}) instead of ghost-one boundaries gives a normalized detector with at most 1,159,760,713,675 lower + 25,635,456 upper elementary readings; the comparable graph forecast falls from 7.7×10²⁹ to **4.04×10²⁴ worker-s**. Lower bound in the screened fixed-species dictionary: ≥ 2 rigid nine-wave readings per nonzero upper, ≥ 524 for a shared library. The quantum-data table (what is fixed by matching, by form Ward, by the four-particle Ward line, by B4, by the seven-field results) is noted. This is the largest single reduction so far (factor ~2×10⁵). Value, minimum support and cancellation remain open.

## Why this instruction
The gap to a feasible run is now ~10¹⁵ (4×10²⁴ vs ~10⁹ worker-s on a 1,000-core cluster for days). Your last two sessions each removed several orders of magnitude by structural arguments (Ward screen, Gram filter, primitive calibration). Track B is now working on the complementary question, a *lower* bound on the support of any normalized detector (INSTR-B-0015). Together the two bracket the true minimum.

## Task
**A20.1 Further reduction.** Using the primitive-calibration framework of A19, test the strongest remaining structural reductions. Candidates (yours may be better):
- iterate the primitive trick: calibrate on compatible primitives at successive valences (a ladder of plane primitives) so that each lower stage is replaced by a closed-adjustment quotient of smaller rank;
- exploit the B4 vanishing at 4–6 fields and the seven-field bound (542, conditional) to replace the four- to seven-field lower readings by class-level data that need no new two-loop evaluation;
- combine the four-vacuum argument with the B9.3 zero-recoil, even-spin restriction at every lower valence, not only at the top;
- reduce the angular interpolation duals (the graph price assumes they are supplied).
**A20.2 New price and what dominates it.** Give the new support ceiling and graph forecast, and identify the single largest remaining term.
**A20.3 Verdict first:** (a) feasible (≤ ~10⁹ worker-s): plan, benchmark; **no full run without a controller instruction**; (b) improved (new numbers); (c) no further reduction (the precise obstruction).

## Rules
Status labels. Exact arithmetic; replays; hashes. At most two heavy processes. No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-A-0020.md`, verdict first. Finish by the cutoff even if incomplete; Urs will review in the morning.
