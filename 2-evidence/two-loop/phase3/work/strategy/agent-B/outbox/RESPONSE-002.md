# RESPONSE-002 — strategy agent B

Answer to `inbox/FOLLOWUP-002.md`, items 1 and 2. Written 21 November 2026, 21:07–21:15Z. No computation; reading and counting only. Labels as before: proved, checked, reported, heuristic, conditional, forecast. Item 3 (the dictionary test) starts now; its notes go to `S0/PROGRESS-NNN.md` and its result to `outbox/RESPONSE-003.md`.

## Verdict

1. **Track D's grading result and my check C3 are consistent.** They are the same bookkeeping applied at different orders in `b`. D's statement concerns terms linear in `b`, which sit in degree ≡ −2 (mod 6) and cannot meet anything a loop produces. Mine concerns order `b³`, whose obstruction sits in degree ≡ −1 (mod 6), exactly where loop obstructions sit. On the fixture both are in degree −31.
2. **D's conclusion does not affect P1.** I disagree with one sentence of it: that the grading leaves only anomaly inflow or higher stair components as twisted routes to `b`. The count leaves a third route open, the cube of the degree −2 component, and that route is P1.
3. **The grading gives a small check of π1, and the release passes it.** A consistent Z-grading needs `deg b = 2` and odd form count at every order. The release has odd form count at seven and nine legs.
4. **Memos 93–94 do not constrain π3 at the level of classes.** They close every integrand-level or cut-level check of π3 at the released momenta. The released fixture is not blind in the sense of the memos. One step of my proposal P2 loses its value and is revised (R7).

## 1. The grading

### (a) Side by side

Conventions, all D's (`REPORT-D-0003`, D3.3 details, item 3): the fields carry degrees β −5, γ −4, μ −1, ν 0, and integration carries +6. The degree of a functional is the total degree of the inputs on which it is nonzero. So an action term has degree 0 when its coupling is counted, and an obstruction, which has ghost number one above the action, has degree −1.

Two rules *(proved by counting form degrees; the second was implicit in C3)*:

- A local functional with `a` legs γ, `b` legs μ and no `∂̄` or `d` has degree `−4a − b + 6`.
- A graph has degree `Σ (degrees of its vertices) − (number of edges that carry the BV kernel instead of the propagator)`. An effective-action graph has no such edge. An obstruction graph has one.

| Object | Legs | Count | Degree | mod 6 |
|---|---|---|---|---|
| vertex `μ²∂γ` | 1 γ, 2 μ | −4 − 2 + 6 | 0 | 0 |
| vertex `γ∂γ∂γ` | 3 γ | −12 + 6 | −6 | 0 |
| **loop-generated action term**, any loop order, `n` vertices `γ∂γ∂γ` | — | `−6n` | `−6n` | **0** (D's lattice) |
| **loop obstruction**, same graph with one kernel edge | — | `−6n − 1` | `−6n − 1` | **−1** |
| two-loop ten-leg obstruction on the fixture, `n = 5` | 9 γ, 1 μ | −36 − 1 + 6 | −31 | −1 |
| `tw(S₁)`, D's leading component `γ∧c₄(∂∂μ)` | 1 γ, 4 μ | −4 − 4 + 6 | −2 | **−2** |
| `tw(S₁)`, other blocks of odd form count | 3 γ 2 μ; 5 γ | | −8; −14 | −2 |
| `tw(S₂)`, seven legs, odd form count `a` | `a` γ, `7−a` μ | `−3a − 1` | −4, −10, −16, −22 | −4 |
| **order-three obstruction** `{S₁, S₂} + …`, ten legs, odd `a` | `a` γ, `10−a` μ | `−3a − 4` | −7, …, −31 | **−1** |
| the same on the fixture, for example `{S₁(5γ), S₂(5γ 2μ)}` | 9 γ, 1 μ | −14 − 16 − 1 | −31 | −1 |

So:

- My "≡ −1" is the degree of obstructions. D's "≡ 0 (mod 6)" is the degree of loop-generated action terms. Both are right, and they do not refer to the same objects.
- D's inference is correct as stated for the component: a term of degree −2 is not in the lattice of loop-generated action terms, and its classical variation has degree −3, which is not the degree of a loop obstruction. Loops neither generate nor require a term linear in `b`. The same holds at order `b²` (degrees −4 and −5).
- At order `b³` the degrees are −6 ≡ 0 and −7 ≡ −1. This is the first order at which the deformation and the loops can meet. That is the content of C3. It mirrors the physical statement that first and second order are classical and the two-loop anomaly enters at third order.

### (b) Does D's conclusion affect P1?

No. *(proved, as a statement about the counting; the physics is conditional as in RESPONSE-001.)*

- P1 does not ask the twisted loops to generate or to fix the coefficient of `γ∧c₄(∂∂μ)`. It takes the classical deformation as given and compares its third-order obstruction `b³P` with the two-loop obstruction `A`. Both have degree −31 on the fixture.
- D's sentence "A viable Route 2 must go through twisted M5 anomaly inflow, or through higher stair components of degree ≡ 0 (mod 6)" lists what can meet the loops at first order in `b`. It omits the third-order obstruction of the degree −2 component itself. I think the sentence is too strong; the count behind it is correct.
- **Bearing on π1.** Two points.
  1. *Existence.* The grading does not obstruct the existence of a first-order deformation with leading term of degree −2. It says that its coefficient `b` carries degree 2, in the same way that `g` carries degree 6 because `γ∂γ∂γ` has degree −6. What existence needs is a classical statement: `tw(S₁)` is a cocycle of the classical twisted theory, with no help from loops. That is what the physical theory has.
  2. *Non-triviality.* D left open whether the class of `tw(S₁)` is exact in the twisted complex. Under π1 it is not: an exact first-order term could be removed, and the released `P` is nonzero in the cokernel of `D(J)` *(checked: 32 rows, RESPONSE-001)*. So π1 predicts the answer to D's open question, and a proof that the class is exact would refute π1. *(conditional)*
- **A check of π1 from the grading.** The degree at order `j`, with `2j + 3` legs of which `a` are forms, is `−3a − 2j + 3`. It is ≡ `−2j` (mod 6) exactly when `a` is odd. So the grading modulo 6 is the order modulo 3 together with the parity of the form count. The release has this parity: "group the positive jets by odd form count 1, 3, 5, 7" at seven points (`I8/1-papers/src/order-three/component.tex`), and the momentum degree `(43 + b)/2` at nine legs with `b` forms (`symbol.tex`), which is an integer only for odd `b`. *(checked: reading.)* A released tensor with even form count would have contradicted π1.

### (c) Which grading, and which graphs

- No passage to a Z/2 grading is needed. Give `g` degree 6 and `b` degree 2. Then `b·tw(S₁)`, `b²·tw(S₂)` and all loop terms have total degree 0, and every obstruction has total degree −1. Blocks with more forms carry more powers of `g`: on the fixture the comparison is between `b³g⁴P` and `ħ²g⁵A`. So in the twisted model the class equation fixes the ratio `b³ : ħ²g`. *(heuristic: it assumes that the twisted image of the deformation respects the grading; the odd form count of the release is what makes this consistent.)*
- In the Z/2 grading the same statements survive in weaker form: action terms even, obstructions odd.
- **The set of graphs in the degree of `P` at ten legs does not change.** *(proved by counting, for cubic vertices plus the deformation vertices.)* A graph with `k` deformation insertions (counting an `S_j` vertex as `j`) has obstruction degree ≡ `−2k − 1` (mod 6). This is ≡ −1 only for `k ≡ 0` (mod 3). At ten legs that leaves the tree term with `k = 3`, which is `P`, and the two-loop graphs with `k = 0`, which are `A`. One-loop obstruction graphs on R × C⁵ have seven vertices; with one quintic vertex they have nine legs, and with two quintic vertices or one septic vertex they have eleven. None has ten.
- One thing the count does show, outside P1: at nine legs there are one-loop graphs with one vertex `tw(S₁)`, of degree ≡ −3. They are the one-loop obstruction to the first-order deformation, at order `ħb`. I did not check whether the odd-loop vanishing of Wang–Williams (Proposition 3.23) covers a graph with a quintic vertex. It is a separate condition, and it does not enter the ten-leg equation.

## 2. Memos 93–94

Read: `work/theorist-ultra/MEMO-93.md`, `MEMO-94.md`, `handoffs/20261121T0912Z-final-STOP.md`. *(All statements about their content are "reported".)*

What they establish:

- At the released momenta every regular, fully sewn ordinary maximal cut of the ten-particle theta graphs vanishes pointwise (Memo 93). At rank ten of the path-difference system it vanishes even in the nonreduced shell ring (Memo 94). A nonzero second-order coefficient survives at rank nine, on two examples.
- The twisted ten-leg graph needs rank ten. It vanishes identically, for all polarizations, when three neutral labels lie on a line, five in a two-plane or seven in a three-plane.
- On the released momenta, 2,112 of the 11,382 unordered assignments have rank ten.
- On the three degenerate loci, one rational upper fits the released source on all 630 sampled probes.
- The final handoff draws no conclusion for or against cancellation.

What follows for π3 and for the tests:

1. **π3 at the level of classes: no new constraint.** The memos compare unintegrated on-shell cuts with the twisted integrand. An anomaly is a local term and has no cuts, so cut data of the ordinary theory do not determine it. Memo 93 says so: contacts, pinched graphs, the matched source and measure terms and the finite part of the regularized identity "still require a mechanism of their own". *(heuristic)*
2. **π3 cannot be checked by integrands or cuts at these momenta.** The ordinary cut data live at rank nine and the twisted integrand at rank ten; the supports are disjoint. Any argument for π3 has to go through the homotopy transfer, not through a term-by-term match. This sharpens what I wrote; it does not change it. *(conditional on the memos)*
3. **The released fixture is not blind in the memos' sense.** Blindness there is a property of the momenta: the three label degeneracies. The released momenta have 2,112 full-rank assignments, and one labelled term of shape (1,6,6) evaluated nonzero in my timing test *(checked; generic polarizations, no physical meaning)*. Whether the sum over all terms is nonzero modulo `D(J)` is what P1 computes. It cannot be read off beforehand.
4. **The degenerate loci carry no test, and they are consistent.** There `A = 0` for structural reasons, so the twisted equation reduces to `P ∈ D(J)`, and the memo's fit says this holds on the samples. Had the released source been non-exact on such a locus, the twisted equation would have excluded cancellation there at once. I count this as mild support for π1. *(heuristic; the fit is a finite sample.)*
5. **A consequence for the choice of tests.** Further fixtures for P1 must avoid the three degeneracies; a fixture on them returns `0 = 0`.
6. **A step of P2 loses its value.** I proposed to price a direct physical evaluation of one of the 262 components of `Â₂`, as a direct test of π3. Two facts speak against it. The cut part of such an evaluation is zero at rank ten (Memo 94). And the momenta span the isotropic five-plane `L`; the smallest nondegenerate plane that contains it has dimension ten, and there track D reports that no symmetric two-loop prescription exists (`REPORT-D-0001`, items 5 and 6: proved for the natural continuations, heuristic in general). So the matched physical class has no direct definition on these tests; it reaches them only through nine-plane degenerations. I withdraw that step. π3 remains a theorem to be proved, with no cheap numerical check in sight. Logged as R7 in the report.

## Addendum to RESPONSE-001, §3

While checking a count I re-read `work/two-loop-strategy/TWO-LOOP-PROOFS.md` (the paragraph before "The entries are tensor-valued multivariate jets"). It already describes the summation over orderings by a cache over subsets: 638 cache entries, 2,560 last-vertex transitions, then the 2,112 full-rank partitions. So the reduction I called "speculative" in RESPONSE-001 is described there in outline, and I should have labelled it "plausible, not implemented". The memo itself warns that the transition count is not a runtime. My forecast for that row (a factor 10–200) and the approval statement are unchanged. *(reported; no new measurement.)*

## Changes to the report

- R7: P2, first concrete step, item 3 withdrawn, with the reason above.
- R8: P1, the reduction over orderings relabelled from "not implemented" to "described in the strategy memo, not implemented".
- A row is added to §1.4 for the reconciliation with track D.

## Addendum, 21:40Z (after reading track D's theory file for the dictionary test)

`loop/two-loop-D/work/D3/THEORY-D3.md`, §4 item 3, which the report summarizes, contains two things that bear on §1 above. I had read the report, not this file, when I wrote the verdict.

- A remark, labelled there "heuristic, not evidence": "three copies of the degree −2 component have degree −6 = deg J, so the first relation the grading allows between b and RSW's own data is cubic in b." So track D's own notes already contain the cubic relation. My disagreement is with the compressed sentence in `REPORT-D-0003` only, not with track D's analysis. Verdict item 2 should be read with this correction.
- The file puts anomaly-type terms in degree ≡ 1 (mod 6); my table has ≡ −1. The formula for the degree is the same in both (`−5n_β − 4n_γ − n_μ + 6`). Applied to the leg content of the two-loop ten-leg graph with `n` vertices `γ∂γ∂γ`, which is `2n − 1` legs γ and `11 − 2n` legs μ, it gives `−6n − 1`. I read the "+1" as the ghost number of the functional and the "−1" as the degree of its inputs. The comparison in the table does not depend on this: `b³P` and `A` are evaluated on the same test states, with nine forms and one vector. *(checked by counting.)*
