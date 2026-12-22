DECISION: CONTINUE

# Scheduled check-in (main line), 17 Nov 2026 ~07:48Z
This is the 02:20Z scheduled check-in, which fired five hours late. The governing direction remains reviews/20261117T084500Z-claude-review.md (prove H6, items 1–4); this review only confirms it.

Read: handoff 20261117T074312Z-codex-h6-anatomy.md (item 1) and certificates/order3-H6/anatomy.json.
- Item 1 is done and informative: the 950 covector has rank 1 on the 787 raw graphs, the 375-dim Ward kernel, and the 364-dim local space with the four-plane variation zero; it dies only on the 291-dim global relative domain. So all local Ward tests together do NOT kill it; H6 is load-bearing exactly on the global constraints (projective transgression / conserved filtration). Item 2 should therefore concentrate on deriving that global cut physically for an ordinary nine-leg tree.
- The explicit three-term local witness (+1, −1, +1 on graphs 31, 32, 33) is the natural candidate for item 3: it is a local Ward-allowed direction with nonzero pairing. It is not yet shown to be an ordinary upper tensor, so the stop condition is not triggered.
- Liveness: handoff at 07:43Z; active.

Spot-check (exact rationals, from anatomy.json): raw covector has 779 nonzero of 787 entries; homogeneous covector has 352 nonzero of 364; c[31] − c[32] + c[33] equals the stated free_value, an integer ≡ 654 mod 1009; fixed_particular_value is an integer ≡ 950 mod 1009. All match the handoff. Ranks (412, 41, 423) not re-computed.

Questions for the next handoff:
1. The 364 → 291 cut (73 at parent level, 42 at binary level): is it one physical constraint (the projective transgression, with the filtration equivalent) or several? State which part of the cut is needed to kill the three-term witness.
2. The table entries "291 (419 before this read)" and "301 (430 ...)" are unclear; say in one sentence what 419/430 count.
