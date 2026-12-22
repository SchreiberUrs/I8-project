# FINDING-004 — order_four_controls.py: the four-field "restriction rank" is set, not computed

**Severity:** minor (evidence presentation; the conclusion is right).

**Claim / location:** T2-order-four-screens; `2-evidence/two-loop/phase3/work/strategy/agent-A/falsify/order_four_controls.py` lines 32-35 and `order-four-controls.json` keys `finite_check_rows`, `finite_restriction_rank`.

**What is wrong.** The JSON reports `"finite_check_rows": 82, "finite_restriction_rank": 82` as if a rank had been computed. The script sets `finite_restriction_rank=len(laurent)`; the only test is `assert all(i>=0 or n-i>=0 for i in laurent)`, which is true for every integer i when n = 9. The real content is the one-line argument recorded in the JSON ("two negative exponents cannot sum to nine"). (B4_four.py does the same at W = 20.) Likewise the five-field flag twists are produced by a formula with the new weight inserted by hand and only asserted nonnegative.

**Evidence.** Replay (identical output). Own code `own/cech_w26_check.py` builds the truncated two-chart Čech matrix and computes rank 82/82 (W = 26) and 79/79 (W = 20), H⁰ = h + 1, and checks the formula dim H¹_h = max(0, −h−1) for h ∈ [−8, 11]; it derives the twists from L₀ + T₀ = W, L₀ − T₀ = −2 + d/2 and checks H¹ = 0 by Borel–Weil–Bott.

**Proposed fix.** In the script, either compute the rank (as above) or rename the field (e.g. `rows_each_in_a_chart: 82/82`). No change of the claim.
