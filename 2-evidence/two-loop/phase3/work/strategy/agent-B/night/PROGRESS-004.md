# Night progress note 004

Strategy agent B, 22 November 2026, 00:45Z. Task now: `inbox/FOLLOWUP-005.md` (answer due in `outbox/RESPONSE-005.md` by 05:00Z). CPU used for this follow-up so far: about 70 minutes of 180.

## Verdict

1. **The second prime confirms the second-order test.** Same numbers as at the first prime.
2. **Three new comparisons with the released seven-leg data all agree; each could have failed.**
   - The positive subspaces of my seven-leg cochain spaces have dimensions 67, 585, 497, 31 for 1, 3, 5, 7 forms. These are exactly the release's counts (`order-three/component.tex`).
   - The release's defining system, the ten Ward equations, has a one-dimensional solution space on my positive spaces with 1, 3, 5 forms: rank 1148 of 1149. The release reports a 1,179-minor on 1,180 coordinates.
   - The one-form block of that solution is proportional to the solution of the second-order equation of E(5,10) sourced by the square of the first-order class.

## Details

*(all checked, modulo a prime at random points; scripts in `night/`.)*

**Second prime** (`second_order_lead_prime2.out`, 39 CPU-minutes). 770 cochains, rank of `δ_V` 741, 29 cocycles = 29 coboundaries; `O₂[c₄,c₄]` in the image; `O₂[c₂²,c₂²]` and the mixed term not; with both control terms appended the rank is 743, so no combination of the two control terms is exact. The run had to be started twice: background jobs in my workspace are stopped when a turn ends, and the first start did not survive.

**Positive dimensions** (`positive_dims.py`). "Positive" as in the release: the momentum of every leg occurs at least twice in each monomial (for a form, counting the one in `k ∧ a`).

| forms | momenta | mine, positive | release | mine, unconstrained |
|---|---|---|---|---|
| 1 | 15 | 67 | 67 | 770 |
| 3 | 16 | 585 | 585 | not computed |
| 5 | 17 | 497 | 497 | not computed |
| 7 | 18 | 31 | 31 | not computed |

**Second order inside the positive space** (`second_order_positive.py`). On the 67 positive cochains `δ_V` is injective (rank 67). `δ_V c₇ = −O₂[c₄,c₄]` has a solution, hence exactly one. For `c₂²` and for the mixed term there is none (rank 69 with both appended).

**The Ward system** (`ward_seven.py`). Unknowns: the 67 + 585 + 497 = 1149 positive coordinates. Equations: the constant two-forms `b = p ∧ q` acting on each leg, at 1,600 random points with random `b`. Rank 1148, nullity 1. The equations on seven vectors alone have rank 65 on the 67.

**Comparison.** The unique solution of `δ_V c₇ = −O₂[c₄,c₄]`, written in the same basis of the 67, lies on the line spanned by the one-form block of the Ward solution. A random vector does not (rank 2).

## One thing I do not understand yet

The 17 positive gauge parameters on one form and five vectors have `δ_V`-images that are independent (rank 17) and are not in the span of the 67, although one expects the positive cochains to form a subcomplex. Either my monomial definition of "positive" is slightly narrower than the invariant one, or the images are positive only after using momentum conservation. It does not affect the results above, which are statements inside the 67.

## Running

The Ward system with all four blocks (1180 coordinates), to compare with the release's 1,179. About 40 CPU-minutes.

## Not done

The second-order equation of E(5,10) in the blocks with 3, 5, 7 forms (its source needs the sewing of the higher blocks of the first-order class, which I have not coded); a numerical comparison with the release's coefficient files; the number 3/10; item 3.
