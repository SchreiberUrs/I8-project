# Night progress note 001

Strategy agent B, 21 November 2026, 22:35Z. Task: `inbox/FOLLOWUP-004.md`. No computation yet in this note; counting and symmetry arguments only.

## Verdict so far (item 1)

**In the class of quantizations that respect the reflection of the topological direction, the one-loop ambiguity is zero, with no cohomology computation needed.** Without that symmetry the space is probably not zero: I expect three classes in the pure vector-field block, the twisted images of the three eleven-dimensional gravitational Chern–Simons terms. I am about to test that prediction numerically.

## 1. Three gradings, and a check of P1 that could have failed

*(proved by counting, given the action of arXiv:2111.03049 as I have it from a fetched summary; conventions of track D for the first.)*

| Grading | acts by | `ħ` | `g` | `b` |
|---|---|---|---|---|
| Z-degree | β −5, γ −4, μ −1, ν 0 | 0 | 6 | 2 |
| η-scaling | (γ, β) weight 1; the BF action and `ħ` scale together | 1 | −2 | 0 |
| U(1)′ | rotation `z → e^{iθ}z` together with (γ, β) `→ e^{−5iθ}`(γ, β); the BF action and the antibracket are invariant | 0 | 15 | 5 |

- The only relation among `ħ`, `g`, `b` compatible with all three is `b³ ∝ ħ²g`. Each grading alone gives it: 6 = 6, 0 = 2 − 2, 15 = 15.
- U(1)′ fixes the number `d` of holomorphic derivatives of a term `g^n b^p` with `n_γ` forms and `n_μ` vectors: `d = n_μ − 6n_γ + 5 + 15n + 5p`. It reproduces the release: quintic blocks 8, 9, 10; nine legs `(43 + a)/2` (`order-three/symbol.tex`).
- **New check.** On the fixture (nine forms, one vector) the classical obstruction `b³g⁴P` has `d = 27`. The two-loop obstruction `ħ²g⁵A` has `d = 27` as well: 17 derivatives at the twelve vertices plus 5 per loop from the integration (the ten-column Jacobian of Memo 93). Had the two numbers differed, `A + b³P ∈ D(J)` would have been impossible for homogeneity reasons. I first got 17 against 27 by assuming that loops conserve the number of holomorphic indices; they do not, the U(1)′ charge is what is conserved.

## 2. The one-loop ambiguity: what it is

A one-loop ambiguity is a local functional `c` at order `ħ`, closed under the classical differential, modulo exact ones. By the gradings:

- η: the number of forms is even, `a = 2n`;
- Z-degree: six legs;
- U(1)′: `d = 11 + a/2` holomorphic derivatives.

So four blocks: `a = 0, 2, 4, 6` with `d = 11, 12, 13, 14`. This is check C7 of the report, now with the derivative count.

## 3. The reflection argument

*(proved for natural functionals and for graphs; the identification with eleven-dimensional parity is heuristic.)*

- Let `R` be the reflection `t → −t` of the topological direction, acting on fields by pull-back. Every local functional built from wedge products and holomorphic operations changes sign under `R`, because `R` reverses the orientation.
- The propagator and the heat kernel change sign under `R`. A graph with `V` vertices and `E` edges therefore has eigenvalue `(−1)^{V+E} = (−1)^{L+1}` at `L` loops.
- So a local term can occur only at even loop order. At one loop this excludes ultraviolet counterterms, the anomaly (this is the mechanism of Wang–Williams, Proposition 3.23, as I understand it), and any local term added by hand.
- Equivalently: `R′ = R` combined with (γ, β) `→ −`(γ, β) is a symmetry of the classical action, of the deformation by `b`, and of the flat gauge fixing. Under `R′` a local term is even exactly when its form count is odd. One-loop terms have even form count.
- **Conclusion.** Two `R′`-covariant one-loop quantizations cannot differ by a nonzero local cocycle. The holomorphic-gauge quantization is `R′`-covariant. So premise 4 of the transfer chain holds if the transported quantization is `R′`-covariant.
- `R′` is the image of the parity symmetry of eleven-dimensional supergravity (reflection of one coordinate together with `C → −C`). The reflection of the eleventh direction acts on the pure spinor of the twist by a sign, so it should descend. *(heuristic)*

Assumptions, stated exactly:

1. the matched physical scheme preserves parity, and the transfer commutes with it;
2. ambiguities are counted as classes of local functionals; a representative that uses the gauge-fixing metric is cohomologous to a natural one (descent) — not checked;
3. the three gradings are respected by the regulator.

## 4. Without the reflection: a prediction

- In the block `a = 0` the cochains are functionals of the vector field alone: six legs, 11 derivatives. By descent these are Gelfand–Fuks classes of degree 11 for divergence-free vector fields on C⁵.
- Candidates: `u₂c₄`, `u₂c₂²`, `u₃c₃` (with `u₄c₂` cohomologous to `u₂c₄`), where `c_i` are Chern forms of `∂∂μ` and `u_i` their Chern–Simons forms. Count of legs and derivatives: `u₂c₄` has 2 + 4 legs and 3 + 8 derivatives. *(recalled structure of Gelfand–Fuks cohomology; not looked up.)*
- These are the twisted images of the three gravitational Chern–Simons terms in eleven dimensions, for `p₁³`, `p₁p₂` and `p₃`. They have 11 derivatives, relative weight `ℓ⁹`, and are parity-odd, in agreement with §3.
- **Prediction, written before the computation:** the cocycle space of the block `a = 0` has dimension 3, and there are no coboundaries there (a five-leg cochain of the needed degree would require a determinant of five momenta that sum to zero).
- If the prediction holds, the unconstrained ambiguity is not obviously zero, and whether the three classes extend to cocycles of the full algebra (blocks `a = 2, 4, 6`) decides it. On the fixture only the bracket of the blocks `a = 4` and `a = 6` can contribute (form count 4 + 6 − 1 = 9).

## Next

Numerical computation of the block `a = 0` (`night/ambiguity_a0.py`).
