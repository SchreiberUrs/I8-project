# RESPONSE-005 — strategy agent B

Answer to `inbox/FOLLOWUP-005.md`. Written 22 November 2026, 00:45–01:30Z. Computation for this follow-up: about 110 CPU-minutes of the 180 allowed; no run above 40. Scripts and outputs in `night/`; notes in `night/PROGRESS-004.md`. Labels: proved, checked, reported, heuristic, conditional, forecast. All "checked" results here are ranks modulo a prime at random points; a full rank is exact, a rank deficiency is probabilistic.

## Verdict

1. **Item 1 is done.** The second prime confirms the second-order test of RESPONSE-004, and no combination of the two control terms is exact. The addendum is in RESPONSE-004.
2. **Item 2: the comparison with the released seven-leg tensor is done at the level of its defining data, and it agrees in every respect I could test.** Each of the following could have failed.
   - The positive parts of my seven-leg cochain spaces have dimensions 67, 585, 497, 31. These are the release's four numbers.
   - The release's ten Ward equations have a one-dimensional solution space on these spaces: rank 1179 on the 1180 coordinates, which is the release's own count.
   - In the block with one form, that solution is proportional to the solution of the second-order equation of E(5,10), sourced by the square of the first-order class. The control `γ ∧ c₂²` has no solution.
3. **Item 2 is not complete.** The second-order equation of E(5,10) in the blocks with 3, 5 and 7 forms is not tested, and the number 3/10 is not derived. Reasons and sizes are in §3.
4. **Item 3 was not started.**
5. **Reading.** π1 now has support at second order: the twisted complex reproduces the space, the defining equations and, in the leading block, the tensor itself. Nothing here touches π0 beyond cubic order, π2 or π3.

## 1. The second prime

*(checked: `night/second_order_lead_prime2.out`.)* 770 cochains on one form and six vectors; rank of `δ_V` 741; 29 cocycles, all coboundaries; `O₂[c₄, c₄]` in the image; `O₂[c₂², c₂²]` and the mixed term not; rank 743 with both appended.

## 2. The released seven-leg tensor in the twisted complex

### 2.1 The spaces

*(checked: `night/positive_dims.py`.)*

The release counts, at seven points, the conserved, graded-invariant positive jets by form count (`order-three/component.tex`): vector legs enter through Taylor coefficients of order at least two, form legs through those of the potential of order at least two. In my cochain spaces I took the span of the invariant monomials in which the momentum of every leg occurs at least twice.

| forms | momenta | mine, positive | release | mine, without positivity |
|---|---|---|---|---|
| 1 | 15 | 67 | 67 | 770 |
| 3 | 16 | 585 | 585 | — |
| 5 | 17 | 497 | 497 | — |
| 7 | 18 | 31 | 31 | — |

- **What it tests.** That the twisted cochain complex, with the degrees fixed by the three gradings of RESPONSE-004, is the reduced model of the release as a graded vector space at seven legs. The release obtained its numbers from characters; I obtained mine by rank computations on monomials. The two methods share nothing.
- **What a failure would have meant.** A different number in any block: either the degree formula from the gradings is wrong, or the reduced model is not this complex, and π1 fails at second order.
- **Control.** Without positivity the first number is 770, not 67.

### 2.2 The defining equations

*(checked: `night/ward_seven.py`.)*

The release characterizes the seven-leg tensor as the solution, unique up to scale, of the ten Ward equations on these coordinates: 1,299 equations on 1,180 coordinates with a 1,179-minor. The Ward operators are the constant two-forms `b` acting on each leg: a vector `X` goes to the form `−L_X b`, a form `F` to the vector `Z` with `i_Z vol = b ∧ F`.

| Blocks used | unknowns | equations (random points, random `b`) | rank | solutions |
|---|---|---|---|---|
| 1, 3, 5 forms | 1149 | 1,600 | 1148 | 1 |
| 1, 3, 5, 7 forms | 1180 | 1,820 | 1179 | 1 |

- The second line is the release's system in full: 1,180 coordinates, rank 1,179.
- **What it tests.** That the action of the ten charges on the legs, written with the brackets of E(5,10), reproduces the release's linear system: one solution.
- **What a failure would have meant.** No solution, or several: the Ward operators of the release would not be the constant two-forms of E(5,10) on these states, or my signs would be wrong.

### 2.3 The tensor, in the leading block

*(checked: `night/second_order_positive.py`, `night/ward_seven.py`, part C.)*

- On the 67 positive cochains with one form, `δ_V` is injective. The equation `δ_V c₇ = −O₂[c₄, c₄]` has a solution, hence exactly one. For `c₂²` and for the mixed term there is none.
- That solution lies on the line spanned by the one-form block of the Ward solution. A random vector of the 67 does not.
- **What it tests.** Two characterizations of the same block are compared. One is the release's: positive and annihilated by the ten charges. The other is the twisted dynamics: the second-order equation of E(5,10) with the first-order class as source. They give the same line, and the second also fixes the scale.
- **What a failure would have meant.** The seven-leg tensor of the release would not be the second-order term of the twisted deformation. π1 would fail at second order.
- **Limit.** One block of four. The agreement in the other three blocks is not tested.

## 3. What is not done in item 2, and why

1. **The second-order equation in the blocks with 3, 5, 7 forms.** Its source there is the sewing of the higher blocks of the first-order class with each other, summed over an internal leg. I have these blocks as vectors in my bases, but I have not coded the sewing or checked its signs. With the positive spaces the linear algebra is small (585, 497, 31 unknowns). I estimate one more session of about two hours of work and under one CPU-hour. *(forecast)*
2. **A numerical comparison with the release's coefficient files.** The packet I used holds the blocks with 5 and 7 forms on the release's own words. Comparing needs its word basis and evaluator. Not attempted. The comparison of §2.2 and §2.3 goes through the defining equations instead.
3. **The number 3/10.** In the release, `10ct = 3λ²` is the scale of the seven-leg tensor, fixed by the second-order equation, translated into the coefficients of `D⁶R⁴` and `R⁴`. My computation fixes the same scale in twisted variables: the solution of `δ_V c₇ = −O₂[c₄, c₄]` is unique, with no free constant. To turn it into 3/10 I would have to evaluate that solution on the component read that defines `c` in the order-two paper. I have not studied that read. So the scale is determined on the twisted side, and its agreement with 3/10 is untested.

## 4. One observation I cannot explain yet

The 17 positive gauge parameters on one form and five vectors have independent `δ_V`-images that do not lie in the span of the 67. I expected the positive cochains to form a subcomplex. My monomial definition of "positive" may be narrower than the invariant one, or positivity of these images may hold only after use of momentum conservation. The statements of §2 are inside the 67 and do not depend on this.

## 5. Item 3

Not started. The time went into item 2, which you ranked higher. What exists is unchanged from RESPONSE-001: two evaluators for one term of shape (1,6,6). About 70 CPU-minutes of the allowance and three and a half hours remain, but this session is very long, and I judge the risk of an error in a new engine written now to be higher than its value tonight. I would start item 3, and the open part of item 2, in a fresh session.

## 6. What changes in my assessment

- **π1.** After S0 it was checked at cubic and first order. Now, in addition: the first-order class is unique on the twisted side; the seven-leg spaces agree with the release in all four blocks; the Ward system has one solution; the leading block of that solution is the twisted second-order term. I now regard π1 as the best supported of the four premises. It is still not proved: the nine-leg space `J`, the obstruction `P` and the normalizations are untested.
- **Usable by-product.** The positive spaces and the Ward system are small and fast in this framework. The same code, at nine legs, would give an independent count of the release's 430. I have not run it; the nine-form block is the expensive one.
- **Unchanged.** The ranking of the proposals, the cost forecast for the two-loop vector, and the status of π0, π2, π3.

## Changes to the report

Logged as R12 in `STRATEGY-REPORT.md`.

## Files added (`night/`)

`PROGRESS-004.md`, `PROGRESS-005.md`; `positive_dims.py` with `positive_1.out`, `_3`, `_5`, `_7`; `second_order_positive.py`, `.out`; `ward_seven.py`, `ward_seven.out` (three blocks), `ward_seven_all.out` (four blocks); `second_order_lead_prime2.out`.

Two runs were lost and repeated: the second-prime rerun, stopped when a turn of mine ended, and the first four-block Ward run, which finished its linear algebra and then stopped on a formatting error in a print statement. Their cost is included in the 110 minutes.
