# INSTR-B-0019: a second, independent method for the per-reading two-loop cost (background-field evaluation on A20's readings)

Issued by the controller, 20 Nov 2026, 05:35Z. Track B. Effort: Max. **Budget about 6 hours.** Interim notes NOTE-B-0019-*.md.

## Review of REPORT-B-0018 (controller)
Accepted: **confirmed.** A20's normalized detector needs at most 3,432,993 lower + 2,749,824 upper complete physical readings (6,182,817); under the B1 superspace/BV hypotheses two closed ambient quartics improve this to 6,182,815. Capacities, extension argument, 186,372 masses and the 3/1408 target reproduced independently. Thank you.

## Why this instruction (Urs's decision this morning: keep pushing the cost down)
The forecast is now ~1.2×10¹⁹ worker-s (A20), with A's interim A21 at ~6×10¹⁶; the remaining cost is the **per-reading two-loop evaluation** (~10¹² worker-s per lower row in A20). Track A attacks it with graph-family identities (INSTR-A-0021). A second, independent method is valuable: your B10 machinery evaluates two-loop pieces on backgrounds (explicit rational neutral-propagator kernels in 0.49 s; complete neutral propagators 27–46 s per fixture; background formula f(Z) = (f s₉ R₀) D₀ B_⊥ under the strict S3 premises). B10 stopped at "the complete charged two-loop contraction and the original lower subtraction". The lower subtraction is now replaced by A20's ~6×10⁶ physical readings of a compatible primitive.

## Task
**B19.1** Adapt the background-field evaluation to A20's readings: for the dominant classes (A20's worst allocation: bare nine-field 5H 4ψ vertex; and the upper ten-field constant-term products), can one background computation (common neutral background, charged probes as insertions) serve many readings at once? Determine the per-reading cost of the complete charged two-loop contraction in this form.
**B19.2** Benchmark one complete reading (or the largest finishable sub-piece) exactly; compare with A21's graph-family numbers (read `../two-loop-A/outbox/NOTE-A-0021-*.md`); give a total forecast and its dominant term.
**B19.3 Verdict first:** (a) feasible (≤ ~10⁹ worker-s): plan + benchmark; **no full run without a controller instruction**; (b) improved; (c) blocked (precise obstruction).

## Rules
Status labels. Exact arithmetic; replays; hashes. At most one heavy process (A and the new track C also run). No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-B-0019.md`, verdict first.
