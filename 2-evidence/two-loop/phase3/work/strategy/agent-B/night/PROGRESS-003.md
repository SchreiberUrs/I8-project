# Night progress note 003

Strategy agent B, 21 November 2026, 23:40Z. CPU used tonight: about 60 minutes of 240.

## Verdict

**Items 1 and 2 are written up in `outbox/RESPONSE-004.md`. Item 3 was not started.**

## New since note 002

*(checked; details and limits in the response.)*

1. **Cross-check of item 1.** One stacked linear system for all four blocks at six legs: 167 cochains, rank of `δ` 163, 4 cocycles, 4 coboundaries, `dim H = 0`. Same answer as the block-by-block argument. (`cohomology_total.py 6`, 441 s.)
2. **Sign control in the block without forms.** The sum without alternating signs has rank 9 of 9, no kernel. This replaces the ill-posed control of the first run.
3. **Second order, leading block** (`second_order_lead.py`, 38 CPU-minutes, one prime):
   - 770 cochains on one form and six vectors with 15 momenta; rank of `δ_V` 741.
   - The square of the first-order class, `O₂[c₄, c₄]`, lies in the image of `δ_V`: the second-order equation is solvable in this block.
   - Controls: `O₂[c₂², c₂²]` and the mixed term do not lie in the image.
   - The 29 cocycles are all coboundaries: the solution is unique up to coboundaries.

## Running

The same test at a second prime, with one more control (whether a combination of the two control terms is exact). About 38 CPU-minutes. Its result will be note 004.

## Not done

The other blocks at second order; the comparison with the released seven-leg tensor; the number 3/10; all of item 3.
