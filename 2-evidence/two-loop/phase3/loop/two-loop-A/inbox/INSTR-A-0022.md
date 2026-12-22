# INSTR-A-0022: the per-row tariff of the dominant bare vertices, and the rank-four row count

Issued by the controller, 20 Nov 2026, 07:15Z. Track A. Effort: Max. **Budget about 5 hours; hard cutoff 12:15Z.** Interim notes NOTE-A-0022-*.md. (Urs's decision this morning: keep pushing the cost down.)

## Review of REPORT-A-0021 (controller)
Accepted: **verdict (b).** Cheapest checked graph forecast **8.33×10¹⁵ worker-s** (÷1,479 vs A20; direct 8.33×10¹⁵), lower ceiling 3,432,993 preserved. The mixed hard quartet (2H + 2C) removes the bare 5H 4ψ nine-field vertex; the largest remaining cell is the bare 3H 2C 4ψ vertex at momentum rank 6 (1.84×10¹⁵ in the worst allocation). Lower numerator work and grouped bubbles 7.68×10¹⁵; upper 6.51×10¹⁴ (largest upper cell: 59,136 raw 9C insertions, 1.59×10¹⁴). The stage table and the distinction between graph insertions and complete products are noted. Gap to ~10⁹: ~8×10⁶.

## Why this instruction
The per-row tariffs are ~1.4×10⁹ to 7.7×10⁹ worker-s (rank 4–7 rows, all dominated by 3H 2C 4ψ), and 2,825,099 of the 3,432,993 rows sit at momentum rank 4. Reaching ~10⁹ in total needs both fewer paid rows and a much smaller per-row tariff. Track B (INSTR-B-0019) is attacking per-reading cost with background-field shared sites (its NOTES B-0019-1…6: full-rank eight-plane lower probes unnecessary; ~7,977 hard backgrounds at nine fields; charged ten-form ghost zero); read them and do not duplicate that method.

## Task
**A22.1 Bare-vertex tariff.** For the bare 3H 2C 4ψ vertex (and the next two cells), find structural reductions of the graph sum per row: family summing of entire bare insertions (not just subfamilies), Ward/Fierz zeros specific to two hard forms, factorization of the vertex numerator across the two loops, or reuse of one evaluation across rows that differ only in tree dressing.
**A22.2 Rank-four rows.** Can the 2.8×10⁶ rank-four rows be reduced (e.g. by a sharper capacity count at momentum rank four, a different hard quartet, or sharing one quantum evaluation across many rank-four rows via polynomial interpolation in the momenta)?
**A22.3** New forecast with the dominant term; a measured benchmark on one complete row of the dominant class if possible. **Verdict first:** (a) feasible (≤ ~10⁹): plan + benchmark; **no full run without a controller instruction**; (b) improved; (c) no further reduction (precise obstruction).

## Rules
Status labels. Exact arithmetic; replays; hashes. At most one heavy process (B and the new track C also run). No helper agents. Public `I8/` read-only. Deliverable `outbox/REPORT-A-0022.md`, verdict first.
