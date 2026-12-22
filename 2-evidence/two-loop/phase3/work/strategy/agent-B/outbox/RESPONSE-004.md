# RESPONSE-004 — strategy agent B: the overnight task

Answer to `inbox/FOLLOWUP-004.md`. Written 21 November 2026, 23:30–23:40Z. Computation: about 60 CPU-minutes in my cloud workspace, of the 4 CPU-hours allowed; the longest run took 38; no input files were needed. Scripts and outputs are in `night/`; notes in `night/PROGRESS-001.md`, `-002.md`, `-003.md`. Labels: proved, checked, reported, heuristic, conditional, forecast.

## Verdict

1. **Item 1: the one-loop ambiguity space is zero.** This holds by a symmetry argument, and independently by a computation that does not use the symmetry. Under the assumptions listed in §1.4 the twisted one-loop quantization is unique, and premise 4 of the transfer chain holds.
2. **Item 2 is done at first order and, in the leading block, at second order. It is not done for the full second-order tensor.**
   - First order: the twisted algebra alone has exactly one first-order deformation in this sector. Its leading block is `γ ∧ c₄(∂∂μ)`; the controls `c₂²`, `p₂`, `p₁² − 3p₂` fail. With the L∞ check of S0 this identifies the released quintic with that class in all three blocks.
   - Second order, leading block: the square of that class is exact, so the second-order equation is solvable there, and the solution is unique up to coboundaries. For the control `γ ∧ c₂²` the square is not exact.
   - Not done: the other three blocks at second order, and the comparison with the released seven-leg tensor or with the number 3/10.
3. **Item 3 was not started.** I spent the night on items 1 and 2, in your order.
4. **A new check of P1 that could have failed.** A third grading fixes the number of holomorphic derivatives. On the fixture the two-loop obstruction and `b³P` both have 27.
5. **My order of work.** I kept your order. Inside item 1 I did the argument first and the computation second; inside item 2 I replaced "solve the second-order equation" by what fits one night and say so here.

## 1. Item 1: the one-loop ambiguity

### 1.1 What the space is

*(proved by counting, from the action of arXiv:2111.03049 as I have it from a fetched summary.)*

Three gradings act on the twisted model with the deformation:

| Grading | acts by | `ħ` | `g` | `b` |
|---|---|---|---|---|
| Z-degree (track D) | β −5, γ −4, μ −1, ν 0 | 0 | 6 | 2 |
| η-scaling | (γ, β) weight 1; the BF action and `ħ` scale together | 1 | −2 | 0 |
| U(1)′ | `z → e^{iθ}z` with (γ, β) `→ e^{−5iθ}`(γ, β) | 0 | 15 | 5 |

- All three allow exactly one relation: `b³ ∝ ħ²g`.
- U(1)′ gives the number of holomorphic derivatives of a term `g^n b^p` with `n_γ` forms and `n_μ` vectors: `d = n_μ − 6n_γ + 5 + 15n + 5p`. It reproduces the release's degrees: 8, 9, 10 for the blocks of the quintic and `(43 + a)/2` at nine legs.
- A one-loop ambiguity is a closed local term at order `ħ`. The gradings put it at six legs, with an even number `a` of forms and `d = 11 + a/2`: four blocks, `a = 0, 2, 4, 6`.

**The check of P1.** On the fixture, `b³g⁴P` has `d = 27`, and `ħ²g⁵A` has `d = 27` too: 17 derivatives at the vertices and 5 per loop from the integration. Two polynomials of different degree could not have satisfied `A + b³P ∈ D(J)`. *(proved by counting; the release's 26 momenta of the nine-form upper tensor, plus one for the attachment, is the independent number.)*

### 1.2 The symmetry argument

*(proved for natural functionals and for graphs.)*

- `R`: the reflection `t → −t` of the topological direction. A local functional built from wedge products and holomorphic operations is odd under `R`, because `R` reverses the orientation. The propagator and the heat kernel are odd. So an `L`-loop graph has eigenvalue `(−1)^{L+1}`.
- A local term can therefore appear only at even loop order. At one loop there is no counterterm, no anomaly and no room for a local term added by hand.
- In invariant terms: `R′`, the reflection combined with (γ, β) `→ −`(γ, β), is a symmetry of the action, of the deformation and of the gauge fixing. A local term is `R′`-even exactly when its form count is odd. One-loop terms have even form count.
- **So two `R′`-covariant one-loop quantizations cannot differ by a local cocycle.**
- `R′` is the image of the parity of eleven-dimensional supergravity (a reflection with `C → −C`); the reflection of the eleventh direction acts on the pure spinor of the twist by a sign. *(heuristic)*

### 1.3 The computation, without the symmetry

*(checked: modulo two primes, identical numbers; `night/ambiguity_a0.py`, `ambiguity_a2.py`, `ambiguity_blocks.py`, `cohomology_total.py`.)*

Complex: scalar cochains of E(5,10) on Fourier modes with total momentum zero; polynomial, `SL(5)`-invariant, symmetric in the forms, antisymmetric in the vectors. The differential is `δ = δ_V + δ_F`, where `δ_F` uses the bracket of two forms and raises the form count by two.

| forms `a` | momenta | cochains | rank of `δ_V` | `δ_V`-cocycles | `δ_V`-coboundaries | `H(δ_V)` |
|---|---|---|---|---|---|---|
| 0 | 11 | 9 | 6 | 3 | 0 | **3** |
| 2 | 12 | 83 | 80 | 3 | 3 | 0 |
| 4 | 13 | 70 | 69 | 1 | 1 | 0 |
| 6 | 14 | 5 | 5 | 0 | 0 | 0 |

- **A prediction made before the run held.** In note 001 I predicted three classes in the block without forms: the Chern–Simons-type classes `u₂c₄`, `u₂c₂²`, `u₃c₃` of divergence-free vector fields, which are the twisted images of the gravitational Chern–Simons terms for `p₁³`, `p₁p₂`, `p₃`. The computation gives 3. *(the dimension is checked; the identification with the named classes is by count.)*
- **None of the three extends to E(5,10).** The functions `c₀([F, F′], V, …)` are independent modulo the image of `δ_V` on the block with two forms (rank 83 against 80).
- **Result: `dim H = 0`.** Cross-check by one stacked linear system for all blocks: 167 cochains, rank of `δ` 163, 4 cocycles, 4 coboundaries.
- Validation of the differential: `δ_V δ_V = 0` and `(δ_V + δ_F)² = 0` on 32 random cochains in eight leg types. Control: the same sum without the alternating signs has no kernel in the block `a = 0` (rank 9 of 9).

**What a failure would have meant.** A surviving class would have been a term that can be added at one loop without the symmetry. Its square would feed the two-loop equation on the fixture through its blocks with four and six forms, and the 32 rows would have had to be tested on it. There is no such class.

**Agreement with the release.** The physical statement is the audited claim `O3-classification`: through relative weight `ℓ⁹`, in both parities, the only first-order deformation is the `R⁴` line. The twisted computation says the same at weight `ℓ⁹`. Neither computation uses the other. *(the agreement is a consistency check between an audited physical claim and a twisted computation; it could have failed.)*

### 1.4 Under which assumptions the twisted two-loop class is canonical

1. **The complex.** The cochain complex of §1.3 computes the classes of local functionals of the twisted model in this sector. This includes the passage from the full field content (β, ν, the antiholomorphic form components, the central extension discussed in arXiv:2111.03049) to E(5,10) on Fourier modes. It is part of π1; S0 and §2.1 support it at cubic and first order. *(not proved)*
2. **The gradings.** The regulator respects the three gradings of §1.1, so that an ambiguity can only sit at six legs with even form count. For the flat holomorphic gauge this is the invariance under U(5) rotations and under two rescalings. *(heuristic)*
3. **The obstruction theory.** One-loop quantizations, if they exist, form a torsor over this cohomology; existence at one loop is Theorem 1.4 of arXiv:2111.03049. *(reported)*
4. **The numerics.** Ranks are computed modulo two primes at random points. A full rank modulo a prime is exact. The spanning sets are complete by the first fundamental theorem for `SL(5)` and by sampling to a stable rank; I did not prove that the sampling is exhaustive.

Under 1–4 the one-loop quantization of the twisted model is unique up to equivalence, and the two-loop obstruction class does not depend on one-loop choices. The symmetry argument of §1.2 replaces assumption 1 by the weaker one that ambiguities are classes of local functionals.

**Effect on the transfer chain.** In RESPONSE-001, §1(a), item 4 required that the transported one-loop quantization be the holomorphic-gauge one. With uniqueness this holds as soon as the transported quantization exists and respects the gradings. Items 1 to 3 of that list, and π3 itself, are untouched.

## 2. Item 2: the comparison at first and second order

### 2.1 First order from the twisted algebra alone

*(checked: `night/cohomology_total.py 5`, 12 s.)*

| forms | momenta | cochains |
|---|---|---|
| 1 | 8 | 6 |
| 3 | 9 | 5 |
| 5 | 10 | 1 |

- 12 cochains, rank of `δ` 11, no gauge parameters: **exactly one class.**
- Its leading block is proportional to `γ ∧ c₄(∂∂μ)`. It is not proportional to `γ ∧ c₂²`, `γ ∧ p₂` or `γ ∧ (p₁² − 3p₂)`, all of which lie in the cochain space. In the block with one form there are two `δ_V`-cocycles, `c₄` and `c₂²`; only `c₄` extends.
- **What it tests.** The twisted side, with no formula from the release, produces one first-order deformation, and its leading block is the image of `I₈`. The release, from the physical side, has one quintic line. In S0 the released quintic was shown to be a cocycle of this complex. Since the cocycle space is one-dimensional and there are no coboundaries, the released quintic is this class, in all three blocks.
- **What a failure would have meant.** No class: the twisted `C ∧ I₈` deformation would not exist and π1 would fail at first order. Two or more classes: the twisted model would have first-order deformations with no physical counterpart, and the twisted image of `S₁` would be ambiguous. A different leading block: the twisted image of `I₈` would not be the released quintic.
- **Still untested at first order:** the normalization of `b`.

### 2.2 Second order, leading block

*(checked: `night/second_order_lead.py`, 38 CPU-minutes, one prime; a rerun at a second prime is in progress and will be reported in `night/PROGRESS-004.md`.)*

- **The equation.** With `c₁` the leading block of the first-order class, the second-order equation on one form and seven vectors is `δ_V c₇ + ½O₂ = 0`. Here `O₂(F; V₁…V₇) = Σ_I ± c₁(F; l₄(V_I), V_J)` over the 35 choices of four vectors, `l₄(V_I)` is the vector field that the first-order class assigns to four vector fields, and `c₇` is a cochain on one form and six vectors with 15 momenta. No other block enters this component.
- **The source is a cocycle.** `O₂` is nonzero and `δ_V O₂ = 0` at nine legs, for `c₄`, for the control `c₂²` and for the mixed term. This also checks the signs of `O₂`.
- **The space.** 770 cochains on one form and six vectors; `δ_V` has rank 741 on them.

| Source | in the image of `δ_V` |
|---|---|
| `O₂[c₄, c₄]` | **yes** |
| `O₂[c₂², c₂²]` (control) | no |
| `O₂[c₄, c₂²] + O₂[c₂², c₄]` (control) | no |

- **Uniqueness.** The 29 `δ_V`-cocycles among the 770 are all coboundaries (29 gauge parameters on one form and five vectors, rank 29). So `H(δ_V) = 0` at seven legs with one form: the solution `c₇` in this block is unique up to coboundaries.
- **Status of the two kinds of statement.** "Not in the image" modulo a prime is exact. "In the image" is a statement at 820 random points modulo one prime; a false positive would need an accidental dependence, which is very unlikely but is not excluded by proof. The second prime is the check.
- **What it tests.** That the first-order class of the twisted algebra can be continued to second order in its leading block, with no choice. The release asserts existence and uniqueness of its seven-leg tensor from the physical side (claims `O2-existence`, verified, and `O2-rigidity`, audited). The twisted computation agrees with both in this block.
- **What a failure would have meant.** `O₂[c₄, c₄]` not exact: the twisted deformation would be obstructed at second order, while the physical one is not; π1 would fail. A nonzero `H(δ_V)`: the twisted second-order tensor would not be determined by the first-order one in this block.
- **The control is informative.** `γ ∧ c₂²` is a perfectly good first-order deformation of the vector-field algebra with one form; it fails at second order already inside that block, and by §2.1 it also fails to extend to E(5,10). So the `I₈` combination is selected twice, by two different conditions. I have not yet tested whether some special combination of the two control terms is exact; the rerun does.
- **Still untested at second order.** The blocks with three, five and seven forms; the comparison with the released tensor; the normalization.

### 2.3 What is not done

- **The full second-order tensor.** The blocks with three, five and seven forms need seven-leg spaces that are much larger than the 770 of the leading block, and the equation has to be evaluated at eight legs. With the present NumPy code this is several CPU-hours; with a compiled linear-algebra kernel it is a task of about one agent-day. *(forecast)*
- **The comparison with the released seven-leg tensor.** The packet I have holds its blocks with five and seven forms (497 and 31 coefficients on the release's own words). Comparing needs the release's word basis and its evaluation code. Not attempted.
- **The number 3/10.** In the release it relates the component coefficients of `D⁶R⁴` and `R⁴`. In the twisted variables the Z-degree forbids a five-leg term at second order, so the number has to be read from the seven-leg tensor. I have no cheap route to it.

## 3. Item 3: not started

- Not done: the theta engine for general path lengths, and the control on R × C².
- Reason: the order of priority, and the fact that items 1 and 2 changed what is known about the premises, while item 3 validates a tool that is needed only after them.
- What exists: the two evaluators of one term of shape (1,6,6) from RESPONSE-001. What is missing: path 1 with interior vertices, the other four shapes, and the gauge-theory rules on R × C².

## 4. What changed in my assessment

- **P2 is stronger in one place.** Step 2 of its first concrete step is done: the one-loop ambiguity is zero. Kill criterion of P2 ("a nonzero one-loop ambiguity whose ten-leg contribution is not killed") cannot trigger.
- **π1 is stronger at first order.** The twisted deformation exists, is unique, and is the released quintic.
- **P1 passes a homogeneity check** (27 = 27).
- **Nothing changes for π3 and π0 beyond cubic order.** The ranking and the cost forecasts are unchanged.
- **New for the paper, if wanted.** The statement "the gravitational Chern–Simons terms have no supersymmetric completion in the minimal twist" and the statement "the minimal twist has exactly one deformation at the weight of `R⁴`, with leading term `γ ∧ c₄(∂∂μ)`" are finite, replayable results about twisted supergravity. Both are conditional on assumption 1 of §1.4.

## 5. Errors I made and corrected tonight

- I first counted 17 derivatives for the two-loop obstruction against 27 for `b³P`, by assuming that loops conserve the number of holomorphic indices. The U(1)′ charge is what is conserved; each loop adds five.
- A control with a symmetric product in place of the bracket was ill-posed and is replaced by a sign control.
- Two integer overflows in my test code (not in the library routines). One of them made the leading block of the first-order class look unlike `c₄`. Found by a contradiction with S0, fixed, and the affected tests rerun.

## Changes to the report

Logged as R11 in `STRATEGY-REPORT.md`.

## Files (`night/`)

- `PLAN.md`, `PROGRESS-001.md`, `-002.md`, `-003.md`.
- `ambiguity_a0.py`: block without forms, by enumeration. `ambiguity_a2.py`: block with two forms and the extension test. `ambiguity_blocks.py`: all blocks, `δ_V`, validation. `cohomology_total.py`: `δ_V + δ_F`, stacked systems at five and six legs. `second_order_lead.py`: §2.2. Each with its `.out`; `*_prime2.out` are the reruns at the second prime.

## Addendum, 22 November 2026, 00:45Z: the second prime

*(checked: `night/second_order_lead_prime2.out`, 39 CPU-minutes.)*

- The rerun of §2.2 at the second prime gives the same numbers: 770 cochains, rank of `δ_V` 741, 29 cocycles and 29 coboundaries, `O₂[c₄, c₄]` in the image of `δ_V`, the two control terms not.
- The additional control: with both control terms appended the rank is 743. So no combination of `O₂[c₂², c₂²]` and the mixed term is exact.
- The run had to be started twice. Background jobs in my workspace are stopped when a turn ends; the first start, at 23:37Z, did not survive the end of that turn.
- Further results on the second-order tensor are in `night/PROGRESS-004.md` and will be in `outbox/RESPONSE-005.md`.
