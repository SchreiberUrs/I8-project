# INSTR-A-0021: cut the per-reading two-loop cost (bounded; Urs may redirect)

Issued by the controller, 20 Nov 2026, 04:05Z. Track A. Effort: Max. **Budget about 3 hours; hard cutoff 07:05Z.** Interim notes NOTE-A-0021-*.md. Urs returns this morning and may stop or redirect this; resume normally from STATE if paused.

## Review of REPORT-A-0020 (controller)
Accepted: **verdict (b).** Normalized detector with at most 3,432,993 lower + 2,749,824 upper complete physical readings (6,182,817 total; ÷187,582 vs A19); cheapest graph forecast **1.232×10¹⁹ worker-s** (Laurent constant-term upper), ÷327,752 vs A19; all raw through-four readings removed (two/three/four-field arguments); closed-ambiguity capacities table (2, 7, 214, 4,629, 137,062, 3,291,078); dense calibration proxies 2.2×10¹⁰ (one prime) / 6.9×10¹¹ (rational) worker-s. Pending independent audit (track B is asked to replay the capacities, INSTR-B-0018). Over tonight the forecast fell from 7.7×10²⁹ to 1.2×10¹⁹; the remaining gap is ~10¹⁰.

## Why this instruction
Support is no longer the bottleneck. The cost is now dominated by the **per-reading two-loop evaluation**: direct lower graphs 9.7×10¹⁸ worker-s over ≤ 3.4×10⁶ rows, i.e. ~10¹² worker-s per row, worst case the bare nine-field 5H 4ψ vertex at 1.18×10¹² apiece; direct upper 2.6×10¹⁸. Several family-summing tools already exist but are not used in this price: your A13 three-path Fourier transfer (130,636,800 routings in 25 s), the A13 bare-bubble/self-energy family sums, the 26 forbidden metric/form sequences and RS/FP run zeros, and B's B10 explicit rational kernels for neutral propagators on the eight-wave background (0.49 worker-s for 2,096 integers; complete neutral physical propagators 27–46 s per fixture).

## Task
**A21.1** For the dominant reading class (the bare nine-field vertex with five gravitons and four gravitini at the worst weights, and the upper ten-field constant-term products), determine how far the existing family-summing identities and background kernels reduce the cost **per reading**, and whether a single summed evaluation can serve many readings at once (shared subtrees, common backgrounds, polynomial interpolation across the 3.4×10⁶ rows).
**A21.2** Give a measured benchmark on one actual reading (or the largest sub-piece you can finish) and the new total forecast; identify the next dominant term.
**A21.3 Verdict first:** (a) feasible (≤ ~10⁹ worker-s): plan and benchmark; **no full run without a controller instruction**; (b) improved (new numbers); (c) no further reduction (precise obstruction).

## Rules
Status labels. Exact arithmetic; replays; hashes. At most two heavy processes (B is also running one). No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-A-0021.md`, verdict first.
