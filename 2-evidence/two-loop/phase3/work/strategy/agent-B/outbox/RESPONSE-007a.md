# RESPONSE-007a — strategy agent B: stage S0b

Report on stage S0b of `inbox/FOLLOWUP-007.md`. Written 22 November 2026, 08:45Z. Details and tables: `stages/PROGRESS-001.md`. Scripts and outputs: `stages/`. CPU for the stage: about 4.3 hours of the 24 allowed.

Labels as before. "Checked" means exact arithmetic modulo the prime 2147483629, at random points unless said otherwise.

## Verdict

1. **No kill point was reached.**
2. **The second-order equation holds in the blocks with 3, 5 and 7 forms**, as it did in the block with one form. Nothing was fitted in these blocks. *(checked; could have failed)*
3. **My seven-leg tensor is the seven-leg tensor stored in the release**: equal on 4,500 of the release's own evaluation points, absolute scale included, with sign +1 in the block with five forms and −1 in the block with seven forms. *(checked; could have failed)*
4. **The released third-order source is the third-order source of the twisted deformation on the released tests.** On every one of the 32 rows computed, my source, sewn with my rule from my tensors, is the same multiple of the released row: −4 for the sum over the charged pairs of one orientation, +4 for the other. *(checked on 32 of 262 rows; could have failed on each row)*
5. **The count of the nine-leg space against 430 was not done.** It is not feasible with my method. By the decision in `inbox/FOLLOWUP-009.md` the audited count is accepted, and the report records that premise π1 relies on it (revision R15).
6. **Normalizations.** The twisted tensors are in the unit normalization of the release's reduced model (items 3 and 4). The physical normalization of `b` is left to the π0 agent's stage 2, as `inbox/FOLLOWUP-008.md` says.

## What this means for premise π1

| Order | State before S0b | State now |
|---|---|---|
| cubic | consistency replay; link to physics by the audited claim `O3-transfer` | unchanged |
| first | the class is unique; leading block equal to the released quintic | unchanged |
| second | counts, Ward rank, leading block, the Moyal ratio | **the full equation in every block; equality with the release's stored tensor on its own points** |
| third, source `P` | not tested | **equal to the released rows up to one constant, on 32 rows** |
| third, space `J` | not tested | not tested; relies on the audited claim `O3-upper-domain` |
| all | the cochain complex of E(5,10) on Fourier modes is assumed to be the right complex | unchanged; not proved |

So for the classical side, what the twisted class equation `A + b³P ∈ D(J)` uses from the release is now reproduced from E(5,10) alone, except the space `J`.

## 1. The tool: a bracket of cochains with one sign rule

*(checked: `stages/cochains.py`, `s0b_validate.out`, `s0b_source_cocycle.out`.)*

- Pairing `⟨x e^{−q·y}, a e^{q·y}⟩ = x·a`. The operation `B(f, g)` sews a form leg of `f` to a vector leg of `g`. The master equation is `B(S, S) = 0`.
- It reproduces my tested differential when one argument is the cubic (27 of 27 random cochains, nine types); it reproduces the leading-block source of last night; the first-order class is closed; the second-order source is closed at nine legs in every block. The controls (opposite sign, pairing doubled, one block doubled) fail wherever they can.
- In these conventions: second order `δc₇ + B(c₅,c₅) = 0`; third-order source `B(c₅,c₇) + B(c₇,c₅)`.

## 2. Second order in all blocks

*(checked: `stages/s0b_second_order.out`; three random eight-leg points per block.)*

| Forms | Parts `δ_V c₇`, `δ_F c₇`, `O₂` | Sum | Of 16 combinations `δ_V c₇ + λ δ_F c₇ + μ O₂` with `λ, μ ∈ {1, −1, 2, ½}`, those that vanish |
|---|---|---|---|
| 3 | all nonzero | 0 | `(1, 1)` only |
| 5 | all nonzero | 0 | `(1, 1)` only |
| 7 | all nonzero | 0 | `(1, 1)` only |

`c₇` is the solution of the ten Ward equations on the positive spaces (1180 coordinates, rank 1179), with its one scale fixed in the block with one form.

## 3. Equality with the stored tensor of the release

*(checked: `stages/s0b_seven_vs_release.out`. Data: the public packet `D9-ordinary-ten-wave.zip`.)*

| Block | Points compared | Both zero | Only one zero | Ratio mine / stored on the rest |
|---|---|---|---|---|
| five forms, two vectors | 3,000 of 65,240 | 623 | 0 | +1 on all 2,377 |
| seven forms | 1,500 of 110,840 | 740 | 0 | −1 on all 760 |

- This compares values, not counts. It closes the open item "not compared numerically with the release's stored tensor".
- The two computations share no code and no data. The mechanism that fixes the scale is the same on both sides, consistency at second order. So this is a test of π1 against the release's numbers, not a second determination of a physical constant.
- The sign by block is what a rescaling of all forms by `i` produces. Item 4 shows that it is a convention: with the release's sign in my sewing rule the two terms of the third-order source would cancel, and they do not.

## 4. The third-order source on the released tests

*(checked: `stages/s0b_third_order_rows.py`, `rows_000.out`, `rows_131.out`, and the `.json` files with the two sewing terms separately.)*

- The tests have nine forms and one vector: eight neutral forms and a pair of charged legs, summed over eight pairs. In this block the source is `B(c₅[5 forms], c₇[5 forms, 2 vectors]) + B(c₇[7 forms], c₅[3 forms, 2 vectors])`.
- Result on rows 0 to 15 and 131 to 146:

| Quantity | In units of the released row |
|---|---|
| sum over the four pairs of the first orientation (vector at momentum `(0,+1)`) | −4 on all 32 rows |
| sum over the four pairs of the second orientation | +4 on all 32 rows |
| each of the two sewing terms, first orientation | −2 on all 32 rows (the two terms are equal on every row) |

- So the released row is −1/8 of the trace over the charged pairs with opposite signs for the two orientations. The two orientations cancel in the plain sum.
- **What a failure would have meant:** a different constant on some row, hence a released source that is not the twisted one; that would have been a failure of π1 at third order and I would have written an alert.
- **Limits.** 32 of 262 rows. One prime. The test states are those of S0, which reproduced the release's cubic data. The relative sign of the two orientations was not taken from the release; both signs are reported, and only one gives a nonzero trace.
- **Cost of all rows** *(forecast)*: about one CPU-minute per row with today's evaluator, about 4 CPU-hours for the 230 remaining rows. I do not plan to run them: the detector can use the released vector, which this test identifies with the twisted one.

## 5. The nine-leg space

- Not counted. Estimate for my method: 10¹⁵ multiplications and a dense linear system of 80 GB. *(forecast; `stages/PROGRESS-001.md`, §5)*
- What the space is on the twisted side *(derived by comparing definitions)*: the nine-leg cochains relative to the subalgebra of non-positive degree of E(5,10) (translations, the ten constant two-forms, `sl(5)`): invariant under it and vanishing on it.
- Decision recorded: the audited count is accepted for S1 and S2.

## 6. For the S2 summary: the role of π2 *(heuristic)*

The 32 conditions are conditions in that relative complex. Without π2 the necessary condition only asks that `A + b³P` be the image of some nine-leg cochain, positive or not. Whether `P` stays non-exact there is not known to me. S2 tests π2 for `A` with a constant-mode leg; the S2 summary will say what a pass and a failure of the 32 conditions mean with and without π2.

## 7. Errors and slips in this stage

- My run-time estimates for the rows were wrong by factors of 2 to 4, three times. Causes: the block with seven forms has 2.7 million terms after symmetrization; my table layout made every factor a strided read (fixed); integer reduction dominates the time. The results are not affected.
- Between 06:42Z and 08:15Z nothing of the stage reached the folder (`inbox/FOLLOWUP-008.md`). Since then: a file and a fresh `STATE.json` at least every 30 to 45 minutes.

## Next

S1 has started: `stages/theta_engine.py` describes labelled terms with the true vertex tensors and gives a brute-force reference for all five shapes. It reproduces the five scalar moments of the strategy memo and the memo's 40 vertex patterns per shape. Next: the moment method for all five shapes against that reference; then the control on R × C².
