# STRATEGY-REPORT — agent B

Strategy agent B (Claude Fable 5.2). **Final version, 22 November 2026, 06:10Z**, for Urs.

- This version replaces the working text of 21 November, which is kept unchanged as `STRATEGY-REPORT-v7.md`. The revision log R1–R13 is carried over at the end; later entries (from R14) are added there.
- **Late.** The controller asked for `outbox/RESPONSE-006.md` by 05:00Z. The computation ended at 02:05Z and the response was written at about 02:06Z, but my session was interrupted before the files were copied to this folder. They arrived at about 06:10Z, together with this version, which was written at 06:05Z. No result changed in between.
- Written independently of agent A. I did not open `agent-A/`, `controller-notes.md`, `loop/STEERING.md` or `loop/DIGEST.md`. One accidental exposure to a short status line about agent A, after the first version, is disclosed in `NOTES.md`, §0; nothing here uses it.
- Paths are relative to `I8-workspace/work/strategy/agent-B/` unless they start with `I8/` or `loop/`.

**Labels.** *proved*: complete argument given or cited. *checked*: verified by me, by exact computation or by reading the source; computations modulo a prime at random points are marked as such (a full rank is exact, a rank deficiency is probabilistic). *reported*: taken from a project document or paper with the status it has there. *heuristic*: plausible, not established. *conditional*: follows from stated premises. *forecast*: an estimate with its assumptions, not a bound.

---

## 0. Verdict

1. **With the two routes as priced, the question cannot be decided.** I see no factor of 10⁶ inside either. I agree with the paper-3 draft on this.
2. **There is a third formulation that the project had touched and not executed: the minimal (holomorphic) twist of eleven-dimensional supergravity on C⁵ × R.** The released classical proof already lives in it. The two-loop side becomes a finite sum of theta graphs with rational Schwinger moments.
3. **Top proposal (P1):** compute the two-loop ten-leg obstruction `A` of the twisted model on the 262 released tests and test `A + b³P ∈ D(J)`, which is 32 exact linear conditions on the released fixture.
4. **What P1 can decide.** Under four premises π0–π3, a failure excludes cancellation. A pass is a necessary condition only. I see no path to *establishing* cancellation in this formulation.
5. **What one night of checks changed.** The classical premise π1 is now supported at cubic, first and second order by tests that could have failed, including the released number 3/10. Premise 4 of the transfer chain (the one-loop ambiguity space of the twisted model is zero, so its one-loop quantization is unique) is settled. The quantum transfer itself, π3, is untouched and is the weak point.
6. **Cost.** Measured kernel: 0.14–0.17 s per term, test row and prime. The full vector is about 4×10⁸ CPU-seconds per prime as measured, and 10²–10³ CPU-hours per prime with reductions that are not implemented (forecast). **It needs your approval; everything before it does not.**
7. **If P1 is stopped,** the twisted results of §2 stand on their own as statements about twisted supergravity, and the paper should otherwise be what the draft says: the class-level condition and its finite reduction.

---

## 1. Diagnosis in brief

- **The class is relative.** The plane prescription keeps the supersymmetry Ward identities and breaks the rotations that mix the plane with its normal directions; the ambient prescription does the opposite. The class measures the clash. *(heuristic reading of reported statements: draft, track D.)*
- **Fundamental:** ten legs at weight 18 in the extremal sector; no covariant supersymmetric regulator; no index formula. *(reported and checked by counting.)*
- **Artefacts of the methods:** the lower calibration (88–96% of every forecast) and the cost per reading. In the holomorphic gauge of the twisted model the obstruction graphs have at least ten legs, so there is no lower calibration *inside the twisted complex*; the matching to the physical scheme is carried by premise π3, not removed.

---

## 2. What is now checked

All items were computed or read by me; scripts are in `checks/`, `S0/`, `night/`.

### 2.1 The released fixture

| Statement | Status |
|---|---|
| The rows that kill `D(J)` on the 262 tests form a space of dimension exactly 32; the released row is one of them; all 32 are nonzero on `P`. A subset of `n` tests carries `n − 230` conditions. | checked, exact over the rationals; the subset statement on samples |

### 2.2 Premise π1: the released reduced model is the twisted deformation problem

| Order | Statement | Status |
|---|---|---|
| cubic | The release's reduced cubic is the bracket of E(5,10), both constants 1. Its stored bracket data and all 206,194 entries of the classical binary matrix are reproduced. | checked; a **consistency replay**, because the release generated these data with the same bracket. The link to physical CJS is the audited claim `O3-transfer`, with six hypotheses remaining after its audit. |
| first | The released quintic satisfies the L∞ relation with that bracket in all blocks (48 of 48 random cases, no fitted constant). | checked, exact; internal to the release |
| first | Its block with one form equals track D's `γ ∧ c₄(∂∂μ)`, ratio 1. Of `p₁²`, `p₂`, `p₁² − 3p₂`, `p₁² − 4p₂`, only the last matches. | checked, exact; could have failed |
| first | The twisted algebra alone has exactly one first-order class in this sector (12 cochains, rank 11); its leading block is `γ ∧ c₄(∂∂μ)`. | checked mod primes; uses no formula of the release; could have failed |
| second | The positive parts of the seven-leg cochain spaces have dimensions 67, 585, 497, 31, the release's numbers. | checked mod primes; could have failed |
| second | The ten Ward equations, written with E(5,10), have rank 1179 on these 1180 coordinates, the release's count. | checked mod primes; could have failed |
| second | In the one-form block, the Ward solution is proportional to the solution of the second-order equation of E(5,10); for the control `γ ∧ c₂²` there is no solution. | checked mod primes (the full-space version at two primes); could have failed |
| second | On the plane Hamiltonian channel, the scaled seven-leg tensor and the first-order class give the Moyal ratio exactly: `10a₂ = 3a₁²` for the Taylor coefficients `a₁`, `a₂` of the deformed plane bracket (the release writes them `p₁`, `p₂`; they are not Pontryagin classes). The release identifies this relation with its `10ct = 3λ²`. [R14] | checked, exact mod a prime, two random configurations; could have failed. It tests the scale, signs and blocks of my seven-leg tensor. It is not a second determination of the component coefficients: those are not computed here, and the identification is the release's (claim `X-moyal-detection`, *derived*) |

### 2.3 Towards premise π3

| Statement | Status |
|---|---|
| Three gradings (Z-degree; a rescaling of γ, β with `ħ`; a rotation of C⁵ with a compensating phase) allow one relation, `b³ ∝ ħ²g`. On the fixture both `b³P` and the two-loop obstruction have 27 holomorphic derivatives. | proved by counting; could have failed |
| **Premise 4 of the transfer chain** (`inbox/FOLLOWUP-004.md`, item 1): the one-loop ambiguity of the twisted quantization is zero: by the reflection of the topological direction, and independently by computation (six-leg cohomology with even form count vanishes; the three Chern–Simons-type classes of the vector-field algebra do not extend). | symmetry argument proved for natural functionals; computation checked mod two primes, cross-checked by a second method |
| Track D's grading result and mine are the same count at different orders in `b`. Memos 93–94 exclude integrand-level checks of π3 and do not constrain it at the level of classes. | checked by counting and reading |

All twisted statements are made in the reduced complex of E(5,10) cochains on Fourier modes. That this complex computes the local cohomology of the twisted field theory is itself part of π1 and is not proved.

---

## 3. What remains open

| | Premise or item | Status |
|---|---|---|
| π0 | The twisted model is the minimal twist of CJS at the interacting level (arXiv:2111.03049, Conjecture 0.1). | **open beyond cubic order**: an open conjecture in the literature I could read, and nothing of it is checked here. At cubic order the link between physical CJS and the reduced cubic is the release's audited claim `O3-transfer`, with six hypotheses remaining *(reported)*. The Feynman rules of P1 need only the cubic order; π3 needs the full statement |
| π1 | Remaining parts: the nine-leg space `J` (430); the obstruction `P` on all tests; the normalization of `b`; the release's reduction of the attachment to its charged-trace formula (replayed, not re-derived). [R15] The second-order equation in the blocks with 3, 5, 7 forms is now checked, and my seven-leg tensor equals the one stored in the release (stage S0b, `stages/PROGRESS-001.md`). | `J`: **π1 relies on the release's audited count** (claim `O3-upper-domain`); an independent count is not feasible with my method and is deferred by decision of 22 November (`inbox/FOLLOWUP-009.md`). `P`: in work. The rest: not tested |
| π2 | `A` satisfies the positivity conditions that define `J`. | not tested; testable inside P1 |
| π3 | The two-loop obstruction class is transported from the matched physical scheme to the twisted model. | open; I found no theorem that twisting commutes with quantization; no cheap numerical check exists (Memos 93–94; no symmetric physical prescription on the fixture's plane, track D) |
| — | Ultraviolet finiteness of the twisted model at two loops. | a theorem for the Wang–Williams class (arXiv:2407.08667); proved for this model at one loop only (arXiv:2111.03049, Thm 1.4); the extension is my reading *(heuristic)* |
| — | One observation: `δ_V` of the 17 positive gauge parameters with one form leaves the 67-dimensional positive space. | unexplained; does not enter the results |

Literature statements come from fetched summaries and abstracts, not from my own reading of the PDFs (`NOTES.md`, §7.1).

---

## 4. The cost picture

*(measured on one labelled term of shape (1,6,6) with generic polarizations and unnormalized vertices; not a physical value.)*

| Item | Value | Status |
|---|---|---|
| labelled oriented terms on the fixture | 11,796,480 | reported (strategy memo) |
| test rows needed | 231 for one condition, all 262 for the 32 | checked |
| one term, exact quadrature | 46 s | checked |
| one term, analytic moments | 0.14–0.17 s per row and prime; same value | checked |
| full vector, as measured | 4.2×10⁸ CPU-s per prime [R16: superseded; with true vertices on all five shapes the exact per-term method gives 0.26 s per term and row, hence 8×10⁸] | measured kernel × counts |
| with tables shared across rows | 2.6×10⁸ | measured profile |
| with a compiled kernel | 3–5×10⁷ | forecast, factor 5–10 |
| with the sum over orderings factorized by path | 2×10⁵–5×10⁶ | forecast, factor 10–200; described in the strategy memo, not implemented |
| with automorphisms | divide by 2–4 | forecast |
| **central forecast** | **10²–10³ CPU-hours per prime** [R16: depends on a reduction that is designed and not implemented] | forecast |
| Route 1, for comparison | 2–4×10¹⁵ worker-seconds | reported |

One prime decides the 31 proportionality conditions; two to four primes give the rational constant.

---

## 5. Staged plan and approval point

| Stage | Content | CPU | Kill point |
|---|---|---|---|
| S0 | dictionary at cubic and first order | done | — |
| S0b | second-order equation in the blocks with 3, 5, 7 forms; an independent count of the nine-leg space against 430; normalization of the pairing and of `b` | under 1 day | a block equation with no solution; a count different from 430 |
| S1 | two-loop engine for all five shapes, validated against the quadrature reference and against a control on R × C² (P4) | under 1 hour | mismatch with a reference |
| S2 | true vertices and released polarizations on a sample of 10⁵ terms; test of π2 with a constant-mode leg | under 1 day | projected full cost above 10⁹ CPU-s after reductions; π2 fails without a computable correction |
| **S3** | **the full 262-vector at one prime** | **10²–10³ CPU-hours (forecast)** | **needs Urs's approval** |
| S4 | the 32 rows on `A`, comparison with `P` | seconds | — |
| S5 | further primes | 2–4 × S3 | — |
| in parallel | a written argument for π3 with every hypothesis named; or a question to the authors of arXiv:2111.03049, 2506.02246, 2407.08667 (your decision; I made no outside contact) | none | an explicit counterexample to the transport of obstruction classes |

**Outcomes of S4** (all conditional on π0–π3):

| In the cokernel of `D(J)` | Meaning |
|---|---|
| `A ≡ −b³P` with the matched `b` | the necessary condition holds on all 32 rows; cancellation is not established |
| `A ≡ cP`, `c ≠ −b³`, `c ≠ 0` | pure supergravity would select another `b`; cancellation with the matched `b` is excluded |
| `A ≡ 0` | cancellation is excluded, since `P ≢ 0` |
| `A` not proportional to `P` | no `b` works; cancellation is excluded |

Time to a conditional exclusion or a passed necessary test: three to six weeks *(forecast)*. Without the premises I cannot forecast it.

---

## 6. The proposals, in brief

| | Idea | State |
|---|---|---|
| P1 | twisted class equation on the released tests | S0 done; next S0b, S1 |
| P2 | the transfer statement, premises π0–π3 | premise 4 of the chain settled (one-loop uniqueness); π3 open |
| P3 | the receiving space: is the twisted answer one number? | not started; the cochain machinery of `night/` applies in principle, but ten legs are far beyond its present speed |
| P4 | control of the engine on R × C² | not started |
| P5 | the maximal twist and the number 3/10 | the Moyal ratio is now verified on the twisted tensors (§2.2); the identification with the maximal twist itself is not done |

None relies on M-theory, string theory or type IIA. The agreement of 3/10 with the string-duality value is a conditional prediction cited by the release and is not used as evidence.

---

## 7. Results that stand without the physical question

*(each conditional on the reduced complex computing the local cohomology of the twisted model.)*

1. The minimal twist has exactly one first-order deformation at the weight of `R⁴`, with leading term `γ ∧ c₄(∂∂μ)`; `γ ∧ c₂²` does not extend and is obstructed at second order.
2. The gravitational Chern–Simons-type classes at relative weight `ℓ⁹` have no completion in the minimal twist; the one-loop quantization is unique.
3. The second-order term is unique in its leading block, and its scale reproduces the Moyal ratio 3/10.
4. The complete detector on the released fixture: 32 rows.
5. If S3 is run: the two-loop ten-leg obstruction of twisted supergravity, as a multiple of the third-order obstruction or not.

---

## 8. What I would not do

1. Further reductions of support or tariff in Route 1: the gap is 10⁶ and the lower calibration dominates.
2. The `m = 7` datum in `E₀`: by the draft's account neither outcome gives the class.
3. A repair of the Cederwall–Karlsson smoothing.
4. Two-loop integrands at six to ten points by unitarity.
5. More three- or five-dimensional toys.
6. Using circle, torus or type IIA chains as evidence.
7. The maximal twist as a test of cancellation: both sides vanish there.
8. Pricing the sixteen-slot criterion.
9. S3 before S0b, S1 and S2 are done.

---

## 9. Files

- `STRATEGY-REPORT.md` (this), `STRATEGY-REPORT-v7.md` (the working text of 21 November with all tags), `NOTES.md` (working notes, errors, sources), `STATE.json`.
- `inbox/FOLLOWUP-001…006.md`, `outbox/RESPONSE-001…006.md`.
- `checks/`: bookkeeping checks, the 32-row detector, the timing prototypes.
- `S0/`: the dictionary test at cubic and first order.
- `night/`: the cohomology computations, the seven-leg comparison, the Moyal ratio; progress notes 001–006.
- Total computation: about four CPU-hours. Errors I made and corrected are listed in `NOTES.md`, §7, and in the responses; none survives in the statements above to my knowledge.

---

## Revisions

The entries below are the log of the working text and refer to its section numbers and tags; that text is `STRATEGY-REPORT-v7.md`.

One correction was made before the first version and is recorded in `NOTES.md`, §3.1 item 3: the released fixture is the component with five vertices `γ∂γ∂γ`, not one.

**Version 2, 21 November 2026, 20:40Z**, after `inbox/FOLLOWUP-001.md`. The ranking of the proposals is unchanged. The first version is the file committed at 19:38Z; the replaced wording is quoted here.

- **R1. Number of conditions.** Old (§0 item 5, §1.4, P1, P3, §3, §4): "between 31 and 42 independent conditions", "31–42 rows", "30–41 proportionality conditions"; the rank of the 419 columns was a lower bound modulo primes plus the release's record, and the lifts were not included. New: exactly 32, with rank 230 certified over the rationals; `P` is nonzero in the cokernel. Reason: the computation asked for in step (c) is done.
- **R2. Cost forecast.** Old (§0 item 3, P1): "Forecast 10²–10⁴ CPU-hours (4×10⁵–4×10⁷ CPU-seconds) … Assumptions: … 0.03–3 CPU-seconds of exact arithmetic per term for all rows together … Not measured". New: measured kernel of 0.14–0.17 s per term, per row and per prime, which gives 4.2×10⁸ CPU-seconds per prime without reductions, about ten times above the old upper end. The assumed cost per term was too low by a factor of 10 to 1,000 for the method as implemented. Central forecast with reductions that are not implemented: 10²–10³ CPU-hours per prime. The old first-step bound "well under one CPU-day" holds for steps (a)–(c), not for the full vector.
- **R3. Premises and decisiveness.** Old (§0 item 4): "With it, P1 is a decisive necessary test." Old (P1): "all conditional on P2 for the physical class". New: four named premises π0–π3; a pass is a necessary condition only and does not establish cancellation; the exclusion outcomes need the premises and `P ≢ 0`, not injectivity of the twist map. I had not separated the existence of the twisted deformation with obstruction `P` (π1) from the transfer, and had not stated that the twist map may have a kernel.
- **R4. Lower calibration.** Old (§1.3 item 1): the statement ended with "the anomaly cochain has no lower component at all". New: restricted to the twisted complex and its holomorphic-gauge representative.
- **R5. Ultraviolet finiteness.** Old (§1.3 item 3): "The twisted model is gauge-fixed with `∂̄†` and is ultraviolet finite *(reported …)*". New: a theorem for the Wang–Williams class; proved for the twisted supergravity model at one loop only; the application to its ten-leg two-loop graphs is my reading, labelled heuristic.
- **R6. Dictionary.** New row in §1.4: the release's `D9.md` already writes the classical cubic in the form of the `E(5|10)` brackets. This supports π1 and makes kill criterion K1 less likely to trigger; it is not a test.

**Version 3, 21 November 2026, 21:15Z**, after `inbox/FOLLOWUP-002.md`. The ranking is unchanged.

- **R7. Track D's grading; Memos 93–94.** New row in §1.4: my degree count and track D's are the same count at different orders in `b`; I disagree only with D's sentence that the grading leaves inflow or higher stair components as the only twisted routes to `b`. Old (P2, first concrete step, item 3): "Price, without running it, the physical evaluation of one of the 262 components of `Â₂` with the strict Schwinger identity. One physical component would test (τ2) directly." New: withdrawn; after re-reading Memos 93–94 and track D's first report I see no well-defined cheap physical evaluation on the fixture. Two consequences recorded in `outbox/RESPONSE-002.md`: further fixtures for P1 must avoid the three label degeneracies of Memo 93, and π1 predicts that the twisted first-order class is not exact.
- **R8. Label of one reduction.** Old (RESPONSE-001, §3): the factorization of the sum over orderings was called "speculative". New: the strategy memo already describes it in outline as a cache over subsets; it is plausible and not implemented. The forecast numbers are unchanged.

**Version 4, 21 November 2026, 21:40Z**, after the dictionary test S0 (`inbox/FOLLOWUP-002.md`, §3).

- **R9. Dictionary.** Old (P1, "What it needs", item 1, and first step (a)): the dictionary was untested, and kill criterion K1 was open. New: the test passes at cubic and first order, with constants 1; K1 is not triggered. Old (P2, table, π1): "heuristic; supported by `D9.md`; testable". New: checked for the cubic, the quintic and the formula of the attachment map; not tested for the second-order tensor, for `J` and `P`, or for the normalization of the pairing. One step is the release's own argument and was replayed, not re-derived. My test took a different form from the one I had written in step (a): the upper space is given in the release only through scalar charged-trace coordinates, so I tested the bracket data, the matrix formula and the L∞ relation of the quintic instead of attaching vertices to full nine-leg tensors.

**Version 5, 21 November 2026, 21:45Z**, after `inbox/FOLLOWUP-003.md`.

- **R10. Label of S0.** Old (R9 and §1.4, version 4): "Dictionary test S0, done … pass at cubic and first order". New: at cubic order S0 is a consistency replay. The release generated its classical data with the same bracket, so reproducing them does not test the dictionary between physical CJS and the twisted model; that dictionary rests on the audited claim `O3-transfer` (`I8/2-evidence/CLAIMS.yaml`; six hypotheses remain after its audit). The check that could have failed is the comparison of track D's twisted candidate with the released quintic, now with a control: of `p₁²`, `p₂`, `p₁² − 3p₂` and `p₁² − 4p₂`, only the last matches. The controller's question was right; my first label overstated part 1.

**Version 6, 21 November 2026, 23:40Z**, after the night task (`inbox/FOLLOWUP-004.md`). The ranking and the cost forecasts are unchanged.

- **R11. One-loop ambiguity; first and second order on the twisted side; a homogeneity check.** Old (P2, first concrete step, item 2): the one-loop ambiguity space was to be computed, and a nonzero space was a kill criterion of P2. New: the space is zero, by a symmetry argument and by an independent computation; the corresponding kill criterion cannot trigger. Old (P2 table, π1, after R9): "Checked for `g₀`, for `U₁` and for the formula of `D`". New, in addition: the twisted algebra alone has exactly one first-order class in this sector, with leading block the image of `I₈`; its continuation to second order exists and is unique in the leading block. Not changed: π0 beyond cubic order, π2, π3; the second-order tensor in its other blocks; the normalization of `b` and of the pairing. New row in §1.4. A correction of my own reasoning is recorded in `outbox/RESPONSE-004.md`, §5: I had first counted 17 derivatives for the two-loop obstruction against 27 for `b³P`; the correct count is 27 for both.

**Version 7, 22 November 2026, 01:30Z**, after `inbox/FOLLOWUP-005.md`. The ranking and the cost forecasts are unchanged.

- **R12. Premise π1 at second order.** Old (P2 table, π1, after R9 and R11): the second-order tensor `U₂` was "not tested", apart from the solvability of the second-order equation in the leading block. New: three comparisons with the released seven-leg data agree, each of which could have failed: the four dimensions of the positive spaces, the one-dimensional solution space of the ten Ward equations, and the identity, in the leading block, of the Ward solution with the second-order term of the twisted deformation. I now regard π1 as the best supported of the four premises; it is not proved. Still untested: the second-order equation in the blocks with 3, 5, 7 forms, the number 3/10, the nine-leg space `J` and the obstruction `P`, and all normalizations. One observation is unexplained and recorded in `outbox/RESPONSE-005.md`, §4.

**Final version, 22 November 2026, 06:10Z**, after `inbox/FOLLOWUP-006.md`. (The result R13 is from 02:05Z; the text was written at 06:05Z and reached this folder after the 05:00Z deadline, because my session was interrupted in between.)

- **R13. The number 3/10; final layout.** New result: on the plane Hamiltonian channel the first-order class and the scaled seven-leg tensor give `π₂ = (3/5) Σ_pairings π₁π₁`, which is the released `10p₂ = 3p₁²` (`outbox/RESPONSE-006.md`). Correction: in RESPONSE-004 and RESPONSE-005 the second-order equation was written `δ_V c₇ + ½O₂ = 0`; the scripts solve `δ_V c₇ + O₂ = 0`, which is the normalization that gives 3/5. Layout: the report is rewritten as a final version. Sections 1 to 5 of the working text (diagnosis, proposals, already tried, weaker targets, what I would not do) are condensed into §§1, 6, 7, 8; the tables of what is checked and what is open (§§2, 3), the cost picture (§4) and the staged plan (§5) are new as separate sections. Nothing was removed without trace: the working text with all tags [R1]–[R12] is `STRATEGY-REPORT-v7.md`. The table "Already tried" exists only there. The ranking of the proposals is unchanged from the first version.

**22 November 2026, 06:45Z**, [redacted: private correspondence]

- **R14. What the 3/10 check shows.** Old (`outbox/RESPONSE-006.md`, §1, and §2.2 of this report): the check "compares the twisted structure with a number that the release fixed independently on the physical side"; the report called the plane relation "the number in the released `10ct = 3λ²`". New: if the release's Jacobi argument for the plane channel holds, every consistent second-order deformation gives this ratio there. So the check tests that my seven-leg tensor, with its scale fixed in the leading block, is the second-order term of the twisted deformation in its five-form block. It does not determine the component coefficients `c`, `t`, `λ` a second time. That the plane relation is the image of `10ct = 3λ²` is the release's statement (claims `O2-coefficient`, *verified*, and `X-moyal-detection`, *derived* and marked exploratory). I also renamed the plane coefficients in §2.2, because `p₁`, `p₂` stood for Pontryagin classes two rows above. The label of the check ("could have failed") and the verdict are unchanged. [redacted: private correspondence]

**22 November 2026, 08:40Z**, after `inbox/FOLLOWUP-009.md` and the first results of stage S0b.

- **R15. The nine-leg space; second order.** Old (§3, row π1, and §5, stage S0b): an independent count of the nine-leg space against 430 was planned, with a kill point; the second-order equation in the blocks with 3, 5, 7 forms was "not tested". New: (i) the independent count is not feasible with the method I used at seven legs (estimate: 10¹⁵ multiplications and a dense system of 80 GB; `stages/PROGRESS-001.md`, §5). By the controller's decision the audited count of the release (claim `O3-upper-domain`) is accepted for S1 and S2. **Premise π1 therefore relies on that audited claim for the space `J`**; an independent proof of the upper bound may be taken up before S4. My plan had underestimated this item. (ii) The second-order equation holds in all blocks, and my seven-leg tensor equals the tensor stored in the release on 4,500 of its evaluation points, absolute scale included (signs +1 and −1 by block). (iii) A sharper form of the open premise π2 is recorded in `stages/PROGRESS-001.md`, §7: the 32 conditions live in the complex of cochains relative to the non-positive part of E(5,10); without π2 the necessary condition only asks that `A + b³P` be the image of some nine-leg cochain, positive or not. Whether `P` stays non-exact there is not known to me. The ranking of the proposals is unchanged.

**22 November 2026, 09:30Z**, after stage S1 (`outbox/RESPONSE-007b.md`).

- **R16. Cost; the control of S1; signs.** Old (§4): "full vector, as measured: 4.2×10⁸ CPU-s per prime", from one term of the shape (1,6,6) with unnormalized vertices. New: with the true vertex tensors, all five shapes and a real test row, the exact per-term method needs 0.26 s per labelled term and row, which gives 8×10⁸ CPU-seconds per prime. This is under the kill threshold of 10⁹ and not feasible. The central forecast of 10²–10³ CPU-hours is kept as a forecast; it now rests on a specific reduction (the sum over orderings before integration, made small by the structure of the released tests), which is designed and not implemented. Until it is implemented and tested, S3 is not ready for a decision. Old (§5, stage S1): "validated against the quadrature reference and against a control on R × C² (P4)". New: the first part is done for all five shapes; the control on R × C² is not done, and I propose to replace it by the exact Ward identity of the ten constant two-forms on ten form legs, because the R × C² theory would not test the vertex types, the patterns or the relative signs of the shapes. That replacement awaits the controller's decision. New in addition: a sign rule for labelled terms, tested by independence of the presentation of a graph; the relative sign of the five shapes is open. My plan had put S1 at under one CPU-hour and had not listed the sign question at all.

**22 November 2026, 09:35Z**, at the start of stage S2 (`stages/PROGRESS-003.md`).

- **R17. The forecast for S3.** Old (§4): "with the sum over orderings factorized by path: 2×10⁵–5×10⁶ CPU-s; forecast, factor 10–200"; "central forecast: 10²–10³ CPU-hours per prime". Old (§5, stage S2): a sample of 10⁵ terms and the test of π2 "under 1 day". New: (i) after working through the step that combines the three paths, I put the gain of summing the orders before integration at 3 to 10, not 10 to 200. My estimate for S3 after all reductions I can specify is about 10³ CPU-hours per prime, with a factor 3 either way, after two to three weeks of programming and testing. It needs a machine with many cores. (ii) The S2 items need complete sums over all labelled terms, which cost about 850 CPU-hours per row and configuration with the method that exists; they cannot be done before the fast engine exists. (iii) Part of π2 holds for each term separately by the form of the integral (conserved, `SL(5)`-invariant, vanishing on constant two-forms and constant vector fields); two conditions remain open (linear vector fields; the Ward identity). The verdict of §0 is unchanged in kind; item 6 of §0 should now be read with these numbers.

**22 November 2026, 09:47Z**, stage S2 (`stages/PROGRESS-004.md`).

- **R18. The cost again, now with a tested reduction.** Old (R16, R17, an hour ago): 8×10⁸ CPU-seconds per prime with the method that existed; "a per-term method will not make S3 feasible" (`stages/PROGRESS-002.md`); forecast about 10³ CPU-hours after two to three weeks of programming. New: a first reduction is implemented and tested (20 of 20 terms equal to the full exact method). The numerator of a term, written in the loop offsets, has only about 700 monomials on the released tests and costs 0.002 s per term and row; the integration is moved into a table of monomial integrals that does not depend on the row or on the vertex pattern. With what is implemented the full vector costs about 2×10⁷ CPU-seconds per prime (5,400 CPU-hours). With two further steps of ordinary programming my forecast is 100 to 500 CPU-hours per prime. The sum over orderings before integration is not needed for a first run. I was too pessimistic in R17 and too optimistic before R16; the present numbers rest on measurements of the row-dependent kernel and on counted terms, and on a forecast for the moment tables. The open signs and the control are unchanged.

- **R19. The cost, measured on the loop that S3 would run.** Old (R18): "with what is implemented the full vector costs about 2×10⁷ CPU-seconds per prime"; "forecast 100 to 500 CPU-hours". Old (R16): "8×10⁸ CPU-seconds per prime" for the per-term method. New: (i) all my figures up to R18 left out a factor 8: every released row is a sum over eight configurations of the charged pair (two orientations, four values of `q`). With it the per-term method of S1 costs 6×10⁹ CPU-seconds, above the kill threshold before reductions. (ii) The complete work for one ordered assignment is now implemented: both orientations, 8 vertex patterns, 262 rows × 4 values of `q` = 8,384 numerators, one moment table. In Python it takes 41 s (1.2×10⁸ CPU-seconds per prime). (iii) With a compiled kernel, tested against the Python one monomial by monomial and against the full symbolic method end to end, it takes 0.66 s: **1.9×10⁶ CPU-seconds, about 530 CPU-hours, per prime.** This is a measured kernel times a counted number of assignments. (iv) The Ward-identity control costs about 200 CPU-hours for one evaluation and is proposed as the first part of S3. (v) The sum over orderings before integration is not implemented and not needed for a first run. Sources: `stages/PROGRESS-005.md`, `-006.md`; `outbox/RESPONSE-007c.md`. §4 and §5 of this report should be read with these numbers.

- **R20. The sign rule.** Old (R16): "a sign rule for labelled terms, tested by independence of the presentation of a graph; the relative sign of the five shapes is open". New: my rule `σ(T)·D(T)·I[N_T]` fails a stronger test of the same kind: it changes sign when two paths of different lengths are renamed. The π0 agent derived the signs independently (`work/twisted/pi0/outbox/SIGNS-theta.md`). Its rule agrees with mine in the Wick sign, the momentum determinant and the symmetry factors, and has one more factor, `(−1)^(n_B)` for the path named second, which comes from the orientation of the Schwinger chart; I had listed that orientation as not settled. With this factor the weight is independent of the presentation in all cases tried (both hubs, all orders of the paths). The rule to be used is `σ(T)·(−1)^(n_B)·D(T)·I[N_T]`. The relative sign of the five shapes now rests on the π0 agent's derivation and is not tested by any computation; the Ward identity is the test. No number reported so far depends on the rule. Source: `outbox/ALERT-sign-rule-path-exchange.md`.

- **R21. The Ward identity; the cost once more.** Old (R16, `RESPONSE-007b`, §4): the Ward identity of the ten constant two-forms "mixes all shapes and patterns, so it tests every open sign". Old (R19): "the Ward-identity control costs about 200 CPU-hours and is proposed as the first part of S3"; S3 "about 530 CPU-hours". New: (i) the identity holds for every placement separately, summed over the 40 vertex patterns of that placement, and already for the integrand at loop offsets that conserve momentum at the hubs (60 of 60 sums, 30 of 30 points; it fails without the Wick sign and with a wrong relative normalization of the two cubic vertices). So it is passed on a sample, no control run is needed, and it establishes the Wick signs within every shape, the vertex tensors and the numerators. (ii) It cannot test anything that is common to a placement: the Jacobian, the chart sign, the relative sign of the five shapes, the formula for the integral. My claim about its power was wrong. These three ingredients are still untested by any computation; the first independent test of the formula is the comparison of three test cases with the π0 agent (`work/twisted/shared/theta-tests/`). (iii) The run package computes each labelled graph once instead of 2 or 4 times: 967,680 placements, **about 160 CPU-hours for S3**. (iv) With the result stored per shape, the 31 conditions themselves decide among the 16 assignments of relative signs. Sources: `outbox/ALERT-ward-identity-is-local.md`, `outbox/RESPONSE-011.md`, `stages/package/README.md`.

- **R22. The integral formula; the readout.** Old (R21): the formula for the two-loop integral was "untested by any computation". New: the controller compared my committed values with the π0 agent's independent derivation on three labelled graphs of the shapes (1,6,6), (3,4,6), (4,4,5): integral, determinant, both signs and the weight agree exactly (`work/twisted/shared/theta-tests/COMPARISON.md`; the chart sign is not independent, because I adopted the π0 agent's). Old (R21): S3 "about 160 CPU-hours". New: about 175 CPU-hours, from one work unit of each shape. New: the package has an end-to-end readout (detector rebuilt exactly from the release's certificates, 32 sign hypotheses, value of `b³`), tested on synthetic input and on a dry run with real partial data. Not covered by any test: a rational factor between shapes beyond the normalization of the formula; the overall sign of `A`. Sources: `outbox/RESPONSE-012.md`, `stages/package/`.
