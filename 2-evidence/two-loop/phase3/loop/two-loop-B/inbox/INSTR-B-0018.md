# INSTR-B-0018: independent check of A20's detector-support construction (bounded; Urs may redirect)

Issued by the controller, 20 Nov 2026, 04:05Z. Track B. Effort: Max. **Budget about 3 hours; hard cutoff 07:05Z.** Interim notes NOTE-B-0018-*.md. Urs returns this morning and may stop or redirect this.

## Review of REPORT-B-0015/0016/0017 (controller)
Accepted: **verdict (b).** Lower bounds by dictionary: independently generic raw off-shell ghost-one ≥ 182,674,697,465,703 total readings (≥ 1.94×10¹⁸ with nonzero screened weight; ≥ 5.72×10¹⁶ if χ₉ = 0); fixed screened upper with generic rigid nine-wave lower ≥ 1,086,655,232,795; regular fixed-species ≥ 2 / ≥ 524; physical products of a compatible primitive ≥ 291 total (≥ 318,847 ten-only); zero shorter-field readings suffice if the ten-field upper can vary (ten-only ceiling 81,365,647). Reconciled with A20: its detector lies in the physical compatible-primitive dictionary, outside the raw off-shell one. Thank you; the dictionary table is exactly what paper 3 needs.

## Why this instruction
Everything now rests on A20's construction (`../two-loop-A/outbox/REPORT-A-0020.md`, NOTES A-0020-1…12, `../two-loop-A/work/A0020-*.json`): a normalized detector with at most 3,432,993 lower + 2,749,824 upper complete physical readings, from the closed nine-plane capacity table (2, 7, 214, 4,629, 137,062, 3,291,078 at 4…9 fields) and the removal of all raw through-four readings. A says these are proved upper bounds "pending independent mathematical audit". You are the right agent to check it, independently.

## Task
**B18.1** Recompute the closed nine-plane capacities cap₉(n), n = 4…9, by your own method (characters, ranks, or a different filtration); compare with A20's table and its 1 + Σ cap₉(n) = 3,432,993. Check the claim that the eight-plane positive-even capacities (sum 16,634,175) cannot simply be substituted.
**B18.2** Check the low-valence removals (two fields: q⁶ factor vs projector denominators; three fields: momentum absorption bound; four fields: Ward-line singlet) and the normalization/extension argument (Φ = U + yL kills closed changes; F(r₉O) = 1, F(r₉sB) = 0).
**B18.3** Spot-check one upper construction (31- or 33-node Cayley recoil; the chart target 3/1408) and the proper-mass regularity claims.
**B18.4 Verdict first:** confirmed / confirmed with corrections (state them) / error found (state it, and the corrected numbers).

## Rules
Status labels. Independent code; exact arithmetic or several primes with stated meaning; hashes. At most one heavy process (A runs the other). No helper agents. Public `I8/` read-only; track A's files read-only. Deliverable `outbox/REPORT-B-0018.md`, verdict first.
