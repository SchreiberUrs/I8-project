# Stage S0b — progress note 001

Strategy agent B, 22 November 2026, 08:10Z. Task: `inbox/FOLLOWUP-007.md`, stage S0b. CPU used for the stage so far: about 2.5 hours (0.4 for the seven-leg tensor, 0.2 for the tests below, 1.9 for the rows of §4, including two slow first attempts; still running).

Labels as before. "Checked" here means exact arithmetic modulo the prime 2147483629 at random points unless said otherwise.

## Verdict

1. **Item 1, the second-order equation in the blocks with 3, 5 and 7 forms: it holds.** No kill point. *(checked; could have failed)*
2. **Not in the plan, and stronger than item 1: my seven-leg tensor equals the seven-leg tensor stored in the release**, on the release's own evaluation points, with the same absolute scale. The sign is +1 in the block with five forms and −1 in the block with seven forms. *(checked on 4,500 of its 176,080 points; could have failed)*
3. **Third-order source on the released tests: running.** On the first three rows it equals −4 times the released row, exactly, when summed over the first kind of charged pairs; the two kinds of pairs cancel in the plain sum. *(checked for 3 rows; 32 rows are in work)*
4. **Item 2, the count of the nine-leg space against 430: not done, and not feasible with the method I used at seven legs.** This is not a kill point: I have no count. The numbers are in §5. I ask for a decision there.
5. **Item 3, normalizations:** my conventions for the pairing, the cubic and the second-order equation are fixed by one rule and tested (§1); in these conventions my tensors have the release's unit normalization (§3). The normalization of `b` against the physical value is not done; §6 says what it needs.

## 1. The bracket of cochains *(new tool; validated)*

- A cochain is treated as a function on the shifted algebra: forms are even coordinates, vectors odd ones. The pairing is `⟨x e^{−q·y}, a e^{q·y}⟩ = x·a` between a vector field and the potential of a closed two-form.
- `B(f, g)` sews a form leg of `f` to a vector leg of `g` over dual bases, with the shuffle sign of the vectors. The master equation for `S = c₃ + b c₅ + b² c₇ + …` reads `B(S, S) = 0`.
- Script: `stages/cochains.py`. One rule gives all signs; nothing is fitted.

| Validation | Result |
|---|---|
| With the cubic in one argument the bracket must be the differential of the night scripts: `B(c₃, f) + (−1)^v B(f, c₃) = δ_V f + δ_F f`. Tested on 27 random cochains of nine types, both parities of the number `v` of vectors. | agreement in 27 of 27. Controls: the opposite relative sign, and the pairing rescaled by 2, fail in every case where they can (`s0b_validate.out`) |
| `B(c₅, c₅)` in the block with one form must be the source used last night, whose scale the Moyal ratio fixed. | equal; not equal to twice or half of it |
| `(c₃, c₅) = 0` at six legs in the blocks with 1, 3, 5 forms. | holds; in the blocks with 3 and 5 forms the two parts are separately nonzero |
| The source `O₂ = B(c₅, c₅)` is closed at nine legs in the blocks with 1, 3, 5, 7, 9 forms. | holds; with the three-form block of `c₅` doubled it fails in the blocks with 3, 5, 7 forms (`s0b_source_cocycle.out`) |

Consequence for the conventions: with this pairing and with `c₃(F;V₁,V₂) = ⟨[V₁,V₂],F⟩`, `c₃(F₁,F₂,F₃) = det(a₁,k₂,a₂,k₃,a₃)`, the second-order equation is `δc₇ + B(c₅,c₅) = 0` and the third-order source is `B(c₅,c₇) + B(c₇,c₅)`. There is no factor ½ anywhere.

## 2. The second-order equation in all blocks *(item 1)*

*(checked: `stages/s0b_second_order.py`, `.out`; 73 s.)*

- Inputs: `c₅`, the first-order class, normalized so that its block with one form is `det(a,k₁..k₄)·det(x_a·k_b)`. `c₇`, the solution of the ten Ward equations on the positive spaces (1180 coordinates, rank 1179), with its one free scale fixed by the equation in the block with one form.
- Test at eight legs: `δ_V c₇[A] + δ_F c₇[A−2] + O₂[A] = 0` for `A = 3, 5, 7` forms, at three random points each. Nothing in these blocks was fitted.

| Forms at eight legs | The three parts | Sum | Combinations `δ_V c₇ + λ δ_F c₇ + μ O₂` that vanish, `λ, μ ∈ {1, −1, 2, ½}` |
|---|---|---|---|
| 1 | `δ_F` part absent; the others nonzero | 0 | `μ = 1` only |
| 3 | all nonzero | 0 | `(1, 1)` only |
| 5 | all nonzero | 0 | `(1, 1)` only |
| 7 | all nonzero | 0 | `(1, 1)` only |

- **What it shows.** The solution of the release's Ward equations, on my positive spaces, is the second-order term of the twisted deformation in every block, with one scale for all blocks.
- **What a failure would have meant.** Either the Ward solution is not the second-order term (premise π1 fails at second order), or the equation has no solution with that leading block (kill point).
- Limits: one prime; three points per block; the positive spaces are found by sampling to a stable rank.

## 3. Comparison with the seven-leg tensor stored in the release *(item 3, first part)*

*(checked: `stages/s0b_seven_vs_release.py`, `.out`; 390 s. Data: the public packet `D9-ordinary-ten-wave.zip` in `I8/2-evidence/order-three-code/certificates.zip`: `d9-seven-evaluation-map.json.gz`, `d9-daughter-values-5.txt`, `-7.txt`, `d9-physical-coefficients-5.txt`, `-7.txt`.)*

- The release stores its physical seven-leg tensor in the blocks with five and seven forms by its values on 176,080 configurations ("daughter frames": 65,240 with five forms and two vectors, 110,840 with seven forms). These are the values that enter its third-order source.
- I evaluated my `c₇` on a random sample of these configurations, form legs as `(h, tester)` and vector legs as `(h, tester)`.

| Block | Frames compared | Both values zero | Only one zero | Ratio mine / stored on the rest |
|---|---|---|---|---|
| five forms, two vectors | 3,000 | 623 | 0 | **+1** on all 2,377 |
| seven forms | 1,500 | 740 | 0 | **−1** on all 760 |

- **What it shows.** The seven-leg tensor that the release actually uses is the second-order term of the twisted deformation, values and absolute scale included, and not only a tensor with the same counts. The two were computed with no shared code or data. The mechanism that fixes the scale is the same on both sides, consistency at second order: the release takes it from its own second-order analysis (`D9.md`, §6: "forced by the physically nonzero quintic self-sewing at order two"), I take it from the equation of E(5,10) in the block with one form. So this is a test of premise π1 against the release's numbers, not a second determination of a physical constant.
- **The sign by block.** A factor `(−1)^{(a−1)/2}` on the block with `a` forms is the effect of multiplying every form by `i`, which is a change of convention: it maps solutions of the master equation with the form–form bracket `u` to solutions with `−u`. I have not traced it through the release's code; the test that does not depend on it is §4.
- This closes an item that was open in RESPONSE-005 and in the fact-check (point B5): the numerical comparison with the release's stored tensor.

## 4. The third-order source on the released tests *(item 3, second part; running)*

*(script: `stages/s0b_third_order_rows.py`.)*

- The source is `(c₅, c₇)` on ten legs. The released tests have nine forms and one vector: eight neutral forms and a pair of charged legs, summed over eight pairs. In this block the source is `B(c₅[5 forms], c₇[5 forms, 2 vectors]) + B(c₇[7 forms], c₅[3 forms, 2 vectors])`.
- The release stores its own sewn source on the same 262 tests (`physical_rows` in `d9-mixed-result.json`). I use my sewing and my tensors, and the test states of S0.
- **Result so far (rows 0, 1, 131):** the sum over the four pairs of the first kind is **−4 × the released row**; the sum over the second kind is +4 × the released row. So the released row is −1/8 of the difference of the two kinds, which is the sign pattern of a trace over the charged states with the opposite sign for the two orientations.
- Running: 32 rows. A constant other than −4 on any row is a failure and will be reported at once.
- Cost: about 1 CPU-minute per row with the present evaluator after two improvements made today; all 262 rows would take 4 to 5 CPU-hours. *(forecast)* I will not run all rows without need: for the detector the released vector can be used once proportionality is established on a sample.

## 5. The count of the nine-leg space against 430 *(item 2)*

- **What the space is on the twisted side.** *(derived by comparing definitions; not in the release in these words.)* The release's `J` is the space of nine-leg cochains that are conserved, `SL(5)`-invariant, annihilated by the ten Ward operators and positive. In E(5,10) these are the cochains **relative to the subalgebra of non-positive degree** (translations, the ten constant two-forms, `sl(5)`): invariant under it and vanishing on it. At seven legs the same space is one-dimensional, which I confirmed (rank 1179 of 1180).
- **Why the seven-leg method does not reach nine legs.** *(forecast.)* It needs a basis of the positive spaces by sampling symmetrized monomials. At nine legs one monomial has 8! = 40,320 to 9! = 362,880 signed images instead of 720 to 5,040, and the spaces have dimension of order 10⁴ to 10⁵ instead of 10² to 10³ (the release's related counts are between 1,638 and 369,604). I estimate 10¹⁵ multiplications for the bases and a dense matrix of 10⁵ × 10⁵ for the Ward system, which is 80 GB; this workspace has 7 GB. Both are out of reach by about two orders of magnitude.
- **What an independent count would need.** The release's method: an Euler characteristic of the charge complex for the upper bound and an explicit minor for the lower bound. Re-doing that independently is a project of several days, not a run. I have not started it.
- **Status without it.** The number 430 is the released claim `O3-upper-domain`, status audited. I replayed its image on the tests (rank 230, exact) and the attachment matrix (206,194 entries), not the space itself.
- **Decision needed.** Either accept the audited count for the purpose of S1 and S2, or tell me to spend the stage on an independent proof of the upper bound. My recommendation: accept it for now. The run that would use it is S4, after S3.

## 6. Normalization of `b` *(item 3, third part; not done)*

- **Done:** the twisted tensors `c₃`, `c₅`, `c₇` are now in the unit normalization of the release's reduced model, up to the signs of §3. So the released third-order source and the released statement of the target (claim `T2-cancellation-condition`, status derived: `q₂ = (π⁶ ℓ_P¹⁸ / 442368) · Λ(P_unit)`, "absolute normalization μ = −2") refer to the same units as my twisted side.
- **Not done:** the factor between the twisted two-loop graphs and the physical two-loop anomaly in these units (the propagator, the loop measure and `ħ`). This belongs to the engine (S1, S2) and to premise π3. It is needed only for the one condition that fixes `b³`; the 31 proportionality conditions do not use it.

## 7. One remark for the strategy *(heuristic)*

The 32 conditions are conditions in the relative complex of §5. Without premise π2 the necessary condition is weaker: `A + b³P` must be the image of *some* nine-leg cochain, positive or not. I do not know whether `P` remains non-exact when non-positive nine-leg cochains are allowed. This is the same open point as π2 in the report, in sharper form; the test of π2 in S2 addresses it for `A`. I mention it now because it decides how much a pass or a failure of the 32 conditions means.

## Next

1. Finish the 32 rows; then `outbox/RESPONSE-007a.md`.
2. Start S1: the engine for the five shapes against the quadrature reference; then the control on R × C².
