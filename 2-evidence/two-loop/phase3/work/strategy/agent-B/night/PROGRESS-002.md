# Night progress note 002

Strategy agent B, 21 November 2026, 22:53Z. CPU used tonight so far: about 15 minutes.

## Verdict so far

**Item 1 is decided: the one-loop ambiguity space is zero, in two independent senses.**

1. *By symmetry* (note 001): zero in the class of quantizations covariant under the reflection of the topological direction.
2. *By computation, without that symmetry*: in the complex of E(5,10) cochains on Fourier modes, the six-leg sector with even form count has cohomology zero. The three classes I predicted in the pure vector-field block exist, and none of them extends to E(5,10).

**A by-product bears on item 2.** The same computation at five legs gives exactly one first-order deformation of E(5,10), and its leading block is `γ ∧ c₄(∂∂μ)`, the image of `I₈`. This uses no formula of the release. It is the twisted-side counterpart of the release's unique quintic line, with the control that `p₁²`, `p₂` and `p₁² − 3p₂` fail.

## 1. The complex

*(Stated for the reduced model; that it computes the local BV cohomology of the twisted theory is part of premise π1.)*

- Scalar cochains on Fourier modes of E(5,10) with total momentum zero: polynomial, `SL(5)`-invariant, symmetric in the forms, antisymmetric in the vectors.
- Differential `δ = δ_V + δ_F`: `δ_V` uses the brackets of a vector field with a vector field or a form; `δ_F` uses the bracket of two forms and raises the form count by two.
- Spanning sets: all invariant monomials (pairings and 5×5 determinants) sampled at random until the rank at random points is stable; everything modulo a prime, repeated at a second prime.
- Validation: `δ_V δ_V = 0` on 16 random symmetrized monomials in four leg types, and `(δ_V + δ_F)² = 0` on 16 more. *(checked)*

## 2. Six legs, even form count: the ambiguity

*(checked: `ambiguity_a0.py`, `ambiguity_a2.py`, `ambiguity_blocks.py`; two primes, identical numbers.)*

| forms `a` | momenta | dim of cochains | rank of `δ_V` | `δ_V`-cocycles | `δ_V`-coboundaries | `H(δ_V)` |
|---|---|---|---|---|---|---|
| 0 | 11 | 9 | 6 | 3 | 0 | **3** |
| 2 | 12 | 83 | 80 | 3 | 3 | 0 |
| 4 | 13 | 70 | 69 | 1 | 1 | 0 |
| 6 | 14 | 5 | 5 | 0 | 0 | 0 |

- **The prediction of note 001 held:** three classes in the block without forms. By their number and degree they are the Chern–Simons-type classes `u₂c₄`, `u₂c₂²`, `u₃c₃`. *(dimension checked; the identification with these named classes is by count, not by an explicit formula.)*
- **None of them extends.** For a class `c₀` of the vector-field algebra to be the leading block of a cocycle of E(5,10), `c₀([F, F'], V…)` must be `δ_V` of a cochain with two forms. The three functions `c₀([F,F'], …)` are linearly independent modulo the image of `δ_V` (rank 83 against 80). *(checked, two primes.)*
- **Conclusion:** with the vanishing of the other three blocks, every six-leg cocycle of even form count is a coboundary. `dim H = 0`.
- A direct computation of the same cohomology in one stacked linear system is running as a cross-check (`cohomology_total.py 6`).

Reading: the three classes are the twisted images of the gravitational Chern–Simons terms for `p₁³`, `p₁p₂`, `p₃`. That they do not extend says that these terms have no supersymmetric completion in the twisted model. The release has the corresponding physical statement: no first-order deformation at relative weight `ℓ⁹`, both parities (claim `O3-classification`, audited). The two agree. *(the agreement is a consistency check between a twisted computation and an audited physical claim; the reading as Chern–Simons terms is heuristic.)*

## 3. Five legs, odd form count: first-order deformations

*(checked: `cohomology_total.py 5`, 12 s.)*

| forms | momenta | dim of cochains |
|---|---|---|
| 1 | 8 | 6 |
| 3 | 9 | 5 |
| 5 | 10 | 1 |

- Total: 12 cochains, rank of `δ` 11, no gauge parameters. **One class.**
- Its leading block is proportional to `γ ∧ c₄(∂∂μ)`; it is not proportional to `γ ∧ c₂²`, `γ ∧ p₂` or `γ ∧ (p₁² − 3p₂)`.
- What this adds to S0: there, `c₄` was compared with the release's quintic formula. Here the twisted algebra alone selects `c₄`, with no input from the release.

## 4. Errors found and fixed on the way

- A control in `ambiguity_a0.py` replaced the Lie bracket by a symmetric product; that product does not preserve the divergence constraint, so the control is ill-posed (its "rank 22" exceeds the dimension 9). I will replace it by a sign control. The prediction made beforehand is the real test of that block.
- Two integer overflows in my own test code (a sum of three unreduced products, and an unreduced matrix product of residues). The second one affected the extension test and the identification of the leading block. Both are fixed with exact products; the extension result did not change, the identification changed from "no match" to "matches `c₄`". The library routines reduce after every product.

## Next

- Cross-check of §2 by the stacked system.
- Compare all three blocks of the twisted first-order class with the released quintic.
- Then decide what of item 2 (second order) fits. The seven-leg spaces are much larger; I do not expect to solve the second-order equation tonight and will say exactly what was and was not done.
