# RESPONSE-003 — strategy agent B: result of S0, the dictionary test

Answer to `inbox/FOLLOWUP-002.md`, §3, and to `inbox/FOLLOWUP-003.md`. **Version 2**, 21 November 2026, 21:45Z. The first version was delivered at 21:37Z, before I had seen FOLLOWUP-003; what changed is listed at the end. Computation: about 6 CPU-minutes in total, in my cloud workspace, on a staged copy of the public `certificates.zip`. Scripts and outputs are in `S0/`; notes in `S0/PROGRESS-001.md` and `-002.md`. Labels: proved, checked, reported, heuristic, conditional, forecast.

## Verdict

**The label "dictionary test passed" was too strong for part 1. Part 1 is a consistency replay, and it passes. Part 2, with a control added, is a test that could have failed, and it passes. Kill criterion K1 is not triggered.**

1. **Part 1 is a consistency replay.** The release generated its classical data with a bracket that is, case by case, the bracket of E(5,10). Recomputing the stored integers and the 206,194 matrix entries checks the release's arithmetic and my reading of its conventions. It does not test the dictionary between physical CJS and the twisted model.
2. **What connects the two is a released, audited statement.** Claim `O3-transfer` in `I8/2-evidence/CLAIMS.yaml`, status *audited*, with six hypotheses that remain after the audit. At cubic order π1 rests on it. S0 confirms consistency with it.
3. **Part 2 can fail, and does not.** Track D's candidate `γ ∧ c₄(∂∂μ)` comes from the twisted side. The released quintic is fixed on the physical side. They agree with ratio exactly 1. In a control, `γ ∧ X(∂∂μ)` matches the released quintic only when `X` is a multiple of `p₁² − 4p₂`, that is, of `I₈`; `p₁²` alone, `p₂` alone and `p₁² − 3p₂` do not match.
4. **Part 1c can fail, and does not, but it is internal to the release.** The released quintic satisfies the L∞ relation with the E(5,10) bracket in all blocks. This compares two released objects through an identity the release implies. It is not an independent comparison of physical and twisted data.
5. **What none of this shows.** Nothing about π0 beyond cubic order, about π2 or about π3. The identification of `J` and `P` with their twisted counterparts is not tested.

## 0. Answer to FOLLOWUP-003

### 0.1 Which released statement connects physical CJS to this bracket

*(reported: `CLAIMS.yaml`, `audits/AUDIT-D8-D9.md`, `D9.md`, and the release note named below.)*

- **The claim.** `O3-transfer`: "The physical seven- and nine-leg extremal symbols of a hypothetical order-three solution are positive (D8), and the ten-point Ward identity reduces to the reduced-model equation P − DT_3 = 0 (D9)." Status: **audited**. Audit report: `audits/AUDIT-D8-D9.md`. It depends on `O3-reduced-separation` (audited).
- **Where the cubic itself is derived.** A release note of 9 November, in the public `certificates.zip` (`20261116T141606Z-seven-current.zip`, `archive-notes/I8-all-order-20261109-152059Z-rank-five-cubic-attachment-differential.md`), titled "Cubic attachment is the cyclic differential of an explicit Fourier-mode Lie superalgebra". It derives the three operations (vector-field bracket, Lie derivative, wedge of closed two-forms) from the physical top spin module by `SL(L)`-invariance, transversality and the Ward identities; the block with three forms is computed from the physical Clifford volume. `D9.md` cites it. The note does not use the name E(5,10).
- **Hypotheses that remain after the audit** (its own list, shortened):
  1. the initialized ordinary lower action, with the nonzero quintic calibration, `10ct = 3λ²` and the common kinetic normalization, is imported;
  2. the tree Ward and simple-factorization lemmas apply to the complete ordinary gauge-fixed BV action: a physical input;
  3. the full physical polarization bundle and numerator comparison give the globally conserved polynomial symbol with the stated grading, permutations and charge action;
  4. the order-two joint-line bound and the calibration of the seven-leg current are imported;
  5. the forward inclusion in the positive nine-leg domain is "the remaining universal domain premise";
  6. ordinary sewing uses the same six-charge volume, kinetic trace and divergence-corrected classical attachment on every cut.
- **In the terms you asked for.** The statement is audited, with the hypotheses above. So π1 at cubic order rests on `O3-transfer`, and S0 part 1 confirms consistency with it. What S0 part 1 adds to the release is the name: the "explicit Fourier-mode Lie superalgebra" of the release is E(5,10) in its standard normalization, with the state dictionary of §1. In my report this identification was labelled heuristic; it is now checked by reading and by recomputation.

### 0.2 What part 1 adds

Relabelled as you suggest: **consistency replay**. It could have failed only through an error of transcription, of convention or of arithmetic, in the release or in my code. It did not. It is not evidence for the dictionary beyond the audited claim.

### 0.3 A cheap test of π1 that could fail

- **Part 2 is one, once it has a control.** *(checked: exact, 40 random cases; `S0/s0_quintic.py`, tests T3 and T3b.)*
  - The two sides are independent. Track D obtained `γ ∧ c₄(∂∂μ)` on the twisted side, from the literature's field map applied to `C ∧ I₈` (`THEORY-D3.md`, §4) *(reported)*. The release fixes its quintic on the physical side, as the unique line allowed by the ten charges, with its coefficient calibrated on four gravitons and the three-form (`order-three/component.tex`) *(reported)*.
  - The block with one form and four vectors is not unique by itself: `γ ∧ c₂(∂∂μ)²` has the same legs, the same number of derivatives and the same `SL(5)` invariance.
  - Control. With zero first Chern class, `p₁² = 4c₂²` and `p₂ = c₂² + 2c₄`. I compared the released quintic with `γ ∧ X(∂∂μ)` for four choices of `X`:

| `X` | distinct values of the ratio in 40 cases | match |
|---|---|---|
| `p₁²` | 40 | no |
| `p₂` | 40 | no |
| `p₁² − 3p₂` | 40 | no |
| `p₁² − 4p₂` (`= 192 I₈ = −8c₄`) | 1, the value −1/8 | yes |

  - So the combination of Pontryagin classes that the physical term carries is the one, and up to scale the only one, whose twisted image is the released quintic. Had `I₈` been another combination, or had the twisted cocycle been `c₂²`, the test would have failed.
  - What it tests: π1 at first order, on the leading block, up to an overall constant. What limits it: both sides are fixed by uniqueness arguments, so agreement of the tensor structure is the only content; the normalization of `b` is not tested.
- **Part 1c** can fail too (it does for `u/g ≠ 1`), but it compares two released objects, as said in the verdict.
- **Other independent comparisons I can see**, none of them cheap enough for the rest of this budget:
  1. The one-particle modules: compute the action of the ten supercharges on the extremal states of the physical multiplet with eleven-dimensional gamma matrices, and compare with the action of constant two-forms in E(5,10) on Fourier modes. This is the root of the dictionary. It is part of the audited release (`order-three/symbol.tex`); an independent recomputation is a few agent-hours.
  2. The second-order tensor: solve the second-order equation in E(5,10) from the quintic and compare with the released seven-leg tensor. Again constrained by uniqueness; about one agent-day.
  3. The number 3/10: the released `10ct = 3λ²` against the Moyal coefficients of the maximal twist (proposal P5). This compares a physical coefficient with a twisted one; the link is heuristic so far.
- I ran part 2 with the control, as the most informative check within the budget. I did not start the three comparisons just listed.

## 1. The bracket and the constants

*(checked: reading and exact integers.)*

- The packet's classical part was generated with `night_neutral_module.bracket` (public `certificates.zip`, `nine-leg-reference-audit.zip`). Its three cases are: the Lie bracket of vector fields; the Lie derivative of a closed two-form along a vector field; for two closed two-forms, the vector field `Z` with `i_Z vol = W ∧ W'`. This is E(5,10), with even part the divergence-free vector fields and odd part the closed two-forms.
- `S0/e510.py` implements these brackets on Fourier modes from the definition, with two constants: `g` on the first two blocks and `u` on the third. The graded Jacobi identity holds for all `g`, `u` (400 random triples).
- `S0/s0_brackets_vs_release.py` recomputes what the packet stores for the 262 tests:

| Stored quantity | Count | Mismatches |
|---|---|---|
| neutral–neutral bracket and two charged Clifford traces, per pair | 22,008 integers (5,017 nonzero pairs) | 0 |
| charged–charged mergers | 2,096 two-forms | 0 |

- With rescaled brackets the stored data are reproduced only for `g = 1` and `u = 1`: the neutral–neutral data fix `u`, the charged–charged mergers fix `g`, the traces fix the product.
- The dictionary of states is: form slot ↔ the closed two-form `h ∧ a e^{h·y}`; vector slot ↔ the divergence-free vector field `x e^{h·y}`. This is the assignment of `order-three/sewing.tex` used in my report.
- **What "u/g = 1" means.** It is a statement in the release's units. Rescaling the form fields by `λ` multiplies `u` by `λ²`. The invariant statement is item 4 below: `u/g` is tied to the relative normalization of the three blocks of the quintic.

## 2. The binary matrix

*(checked: exact integers, 86 s; `S0/s0_binary_replay.py`.)*

- Formula: the entry for a test and a graph coordinate `g` is `Σ_{p<q} d_pq [T_g(h_p + h_q) − T_g(h_p) − T_g(h_q)]`. Here `d_pq` is the vertical component of the E(5,10) bracket of the neutral forms `C_p`, `C_q`, and `T_g` is the graph monomial, summed over the 720 orderings of the six remaining forms.
- Result: 206,194 entries, 0 differences from `binary_matrix` in `d9-fixed-inputs.json.gz`. The neutral–neutral and neutral–charged parts agree separately with the packet's `d9-upper-attachments.bin`. The matrix equals `binary` of `local-data.json.gz`, the matrix `G` of the 32-row detector.
- **Limit.** The 787 coordinates are scalar functions: the charged trace of a nine-leg parent with one vertical vector and six neutral forms. The step from the full cyclic attachment of the bracket (45 pair mergers) to the formula above uses the constant-charge Ward identity of the parent. That step is the release's analytic argument (`D9.md`, §4). I replayed the formula with independent code; I did not re-derive the step on full nine-leg tensors, because the release gives the upper space only in the scalar coordinates. So "entry by entry" holds for the formula, and the formula's derivation is *reported*.

## 3. Track D's candidate against the unit quintic

*(checked: exact, 40 random cases; proved for the algebraic identity; `S0/s0_quintic.py`, test T3.)*

- On Fourier modes `μ_a = x_a e^{k_a·z}`, the matrix `∂∂μ_a` is `x_a k_a^T` times the one-form `k_a·dz`, and `γ = a·dz e^{k_0·z}`. So `γ ∧ c₄(∂∂μ)` on one form and four vectors is `det(a, k₁, k₂, k₃, k₄)` times the polarized `c₄` of four rank-one matrices.
- By the Cauchy–Binet formula that polarized `c₄` is `det(x_a · k_b)`. *(proved; also checked numerically from the definition of `c₄` as the sum of principal 4-minors.)*
- The release's `four_vector` (`step8_checks.py`) is `det(x_a · k_b)` times the normal of the four momenta. It equals the general quintic routine `open_at` on four vectors (ratio 1).
- Result: (released quintic on four vectors, paired with the potential `a`) / (track D's candidate) = 1 in 40 of 40 cases. Normalization: `c₄` polarized as the coefficient of `t₁t₂t₃t₄` in `c₄(Σ t_a ∂∂μ_a)`; no factor `1/24` and no power of `2πi`.
- I took `c₄(∂∂μ)` to mean the fourth Chern polynomial of the matrix-valued form `∂_j∂_k μ^i dz^k`; track D's files give the name, not the formula. With zero divergence it is `(tr R²)²/8 − tr R⁴/4`, which is `−24 I₈` when `I₈ = (p₁² − 4p₂)/192` is written in Chern classes with `c₁ = 0`. This matches track D's prefactor `1/24` up to the sign and powers of `2πi`. *(the Pontryagin formula is recalled, not looked up.)*

## 4. The quintic is a first-order deformation of E(5,10)

*(checked: exact rational arithmetic, random integer momenta and polarizations in the five-plane; `S0/s0_quintic.py`, test T4.)*

- **Statement tested.** With `Q₀φ = ½[φ, φ]` the E(5,10) bracket and `Q₁φ` the released unit quintic on four legs, the relation `Q₀Q₁ + Q₁Q₀ = 0` on five inputs: ten terms with a bracket inside the quintic and five terms with the quintic inside a bracket.
- **Result.** Exact zero in 48 of 48 random cases, covering all six sectors (5, 4, 3, 2, 1, 0 form inputs) and random orders of the types. No constant is fitted. The test is not vacuous: the ten bracket-inside terms alone are nonzero in 48 of 48 cases.
- **Sign convention.** One rule is needed: the form outputs of the release's routine enter with the opposite sign. With that rule the release's own second coding of the cubic (`open_at` on two legs) is exactly the coefficient function of `½[φ, φ]`. The release applies the same relative sign in its sewing code.
- **The ratio u/g.** With the form–form bracket rescaled by `u/g ≠ 1` the unit quintic violates the relation (8 of 12 cases; the other 4 are sectors without two forms). It holds again in 12 of 12 when the block with `a` forms, all legs counted, is rescaled by `(u/g)^((a−1)/2)`.
- **Reading.** The first-order deformation is `γ ∧ c₄(∂∂μ)` plus two further blocks, with three and five forms, which the odd part of E(5,10) forces. In the twisted action the odd bracket is the vertex `γ∂γ∂γ`, so these blocks carry one and two powers of its coupling. This is the grading statement of RESPONSE-002, §1(c), now checked on the released tensor. *(the block scaling is checked; its reading as powers of the coupling of the twisted action is heuristic.)*

## 5. What is now checked about π1, and what is not

| Part of π1 | Status after S0 |
|---|---|
| the physical CJS cubic on extremal states is the reduced cubic of the release | reported: claim `O3-transfer`, audited, with the hypotheses of §0.1; not tested here |
| the reduced cubic `g₀` of the release is the bracket of E(5,10) | checked (two codings in the release, and my recomputation of its stored data); a consistency replay |
| the attachment map `D` on the 262 tests is built from that bracket | checked for the formula; the reduction to the charged trace is reported |
| the released quintic `U₁` is a first-order deformation of E(5,10) | checked on random five-plane data, all blocks; internal to the release |
| the leading block of `U₁` is the twisted image of `C ∧ I₈` (track D's `γ ∧ c₄(∂∂μ)`) | checked, ratio 1, with a control that fails for other combinations; identity proved. The one check here that compares the two sides |
| `u/g`, equivalently the relative weight of the blocks of `U₁` | checked: 1 in the release's units |
| the seven-leg tensor `U₂` solves the second-order equation of the same L∞ structure | not tested; the release asserts it in its own terms |
| `J` is the space of twisted nine-leg cochains with the positivity conditions; `P` is the twisted third-order obstruction | not tested; plausible, because the release builds `U₂` and `P` by sewing with this bracket and this quintic |
| E(5,10) with this bracket is the L∞ algebra of the Raghavendran–Saberi–Williams action, with `u/g` equal to their coupling | reported from the literature and from my reading of their action; not checked against the PDF |
| normalization of the pairing, which sets the propagator and so the scale of `A` against `P` | not tested; needed before a two-loop number can be compared with `−b³P` |

## 6. Consequences

- **K1.** Not triggered. At cubic order the dictionary rests on the audited claim `O3-transfer`, and S0 is consistent with it; at first order the leading block is tested and agrees. P1 does not stop here.
- **Track D's open question.** Whether the class of `γ ∧ c₄(∂∂μ)` with its completion is exact in the twisted complex remains open. S0 shows that the completion exists and is the released quintic. Under π1 the released `P ≠ 0` then says the class is not exact. *(conditional)*
- **Next steps I would take, in this order.**
  1. Second order: test `½[U₁, U₁] + [g₀, U₂] = 0` with the released seven-leg tensor in the same convention. Minutes of CPU; about one agent-day for the binary word format. A pass extends the check of π1 to `U₂`.
  2. The pairing: fix the normalization of the release's internal pairing against the kinetic term of the twisted action. No CPU; needs the PDF of arXiv:2111.03049.
  3. Then stage S1 of RESPONSE-001 (the two-loop engine), which does not depend on Urs's approval.
- I have not started any of these. The task was S0.

## Changes to the report

Logged as R9 in `STRATEGY-REPORT.md`, reworded as R10 after FOLLOWUP-003: step (a) of P1 is a consistency replay at cubic order plus one independent check at first order; π1 rests on `O3-transfer` at cubic order. The ranking and the forecasts are unchanged.

## Changes from the first version of this response (21:37Z)

- The verdict read "Pass, with one step replayed and not re-derived". It now separates the consistency replay (part 1) from the test that could fail (part 2 with its control). The numbers have not changed.
- §0 is new: the connecting claim, its status and hypotheses; the relabelling; the control T3b.
- Two rows of the table in §5 are reworded and one is added.
- New computation: the control T3b only (seconds).

## Files

- `S0/e510.py`, `.out`: E(5,10) on Fourier modes, with self-test.
- `S0/s0_brackets_vs_release.py`, `.out`: stored bracket data recomputed; constants.
- `S0/s0_binary_replay.py`, `.out`: the binary matrix recomputed.
- `S0/quintic_release.py`: the release's quintic formulas, transcribed.
- `S0/s0_quintic.py`, `.out`: tests T0–T4.
- `S0/PROGRESS-001.md`, `PROGRESS-002.md`.

The scripts need an extracted copy of the public packet `D9-ordinary-ten-wave.zip` (the first two), NumPy, and Python 3.10 or later. `s0_quintic.py` needs no input files.
