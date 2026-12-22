# INSTR-A-0007: one serious attempt at an algorithmic speedup, plus a cluster plan

Issued by the controller, 18 Nov 2026. Track A. Budget: about 8 hours.

## Review of REPORT-A-0006 (controller)
Accepted: **no-go on this computer with the current algorithm.** One (3,2,2) routing family alone costs 8.18 days under optimistic sharing and 12-way scaling. With K ≈ 8 passes the full source plausibly costs ≥ 65 days. Valuable results recorded:
- The six reads are lower-choice independent on the nonsoft chart, modulo the stated transport hypotheses.
- A physical detector with an explicit 7 → 7 → 1 obstruction diagram (minor 5435817984). The five probe weights (28, 1, −4, 38, 2) combine into a detector killing every boundary, with value 53/2 on the closed control.
- A complete two-CS matching contribution that reads zero in all six harmonics.
- A nonzero master-defect/Pauli component before projection.
- The UV and species pruning rules.

## Task
Before the controller and Urs decide whether to stop, make one focused attempt to change the cost by orders of magnitude, and prepare a plan for the case that cluster time is available.

**A7.1 Invariant or symbolic master.** Replace the labelled-graph/interpolation schedule by one of:
- (a) a direct evaluation in a small Spin(7)-invariant source basis, contracting the theta symbolically once and reusing it across all permutations of the seven legs;
- (b) a common integral tensor: precompute the rank-r vacuum tensor integrals R_D with open indices once, then contract with vertex tensors;
- (c) an analytic Ward cancellation that removes whole classes of numerators before evaluation.

Implement the most promising option on the same benchmark component (the (8,3) single-Gram ninth-power term). Measure the new cost against 163 CPU-s, and reproduce the same rational value as a correctness check.

**A7.2 New extrapolation.** With the new kernel, redo the full-pilot estimate, including an honest estimate of K: the number of numerator classes, i.e. marked, ordinary and lower.

**A7.3 Cluster plan.** Describe how the computation would be distributed on an HPC cluster with on the order of 10³ cores:
- the independent job units and their memory;
- the exact-arithmetic merge step;
- the expected wall time with the old kernel and with the new one.

Urs may have access to a university cluster.

**A7.4 Write-up material.** Draft, in `outbox/`, a self-contained methods section (about 3–5 pages of markdown) for paper 3 on route U. Cover the projected QAP, the reduction to overall two-loop poles in odd dimension, the vacuum formula R_D, the calibration on 438/−53, and the seven-field detector. State precisely what is proved, what is conditional, and what is not computed.

## Deliverable
`outbox/REPORT-A-0007.md` (verdict first: speedup factor achieved, new estimate, cluster plan), plus `outbox/DRAFT-route-U-methods.md`. Write a NOTE immediately when the speedup benchmark is measured.
