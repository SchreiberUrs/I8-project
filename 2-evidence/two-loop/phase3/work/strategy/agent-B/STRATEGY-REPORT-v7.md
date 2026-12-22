# STRATEGY-REPORT — agent B

Strategy agent B (Claude Fable 5.2), 21 November 2026. Written independently of agent A; I did not open `agent-A/`, `controller-notes.md`, `loop/STEERING.md` or `loop/DIGEST.md`.

**Version 2**, 21 November 2026, 20:40Z: revised after `inbox/FOLLOWUP-001.md`. **Version 3**, 21:15Z: revised after `inbox/FOLLOWUP-002.md`. **Version 4**, 21:40Z: the dictionary test S0 is done (`outbox/RESPONSE-003.md`). **Version 5**, 21:45Z: its label corrected after `inbox/FOLLOWUP-003.md`. **Version 6**, 23:40Z: results of the night task (`outbox/RESPONSE-004.md`). **Version 7**, 22 November, 01:30Z: comparison with the released seven-leg tensor (`outbox/RESPONSE-005.md`). Changed passages carry a tag [R1]–[R12]; the old wording is kept in "Revisions" at the end. The first version was committed at 19:38Z. At 19:39Z I saw by accident a short status line about agent A (disclosed in `NOTES.md`, §0); nothing in the revisions uses it.

**Labels.**
- *proved*: complete argument, given here or in an audited project document that I cite.
- *checked*: I verified it myself, by an exact computation in `checks/` or by reading the cited source; I say which.
- *reported*: taken from a project document or a paper with the status it has there; I did not re-derive it.
- *heuristic*: plausible reasoning, not established.
- *conditional*: follows from stated premises.
- *forecast*: a cost estimate with its assumptions. Not a bound.

Paths are relative to `I8-workspace/` unless they start with `I8/`.

---

## 0. Verdict

1. With the two routes as priced, the question cannot be decided at the assumed budget, and I see no factor of 10⁶ inside either route. I agree with the draft on this.
2. I do not conclude "out of reach". There is a third formulation, which the project has touched three times and never executed: the **minimal (holomorphic) twist** of eleven-dimensional supergravity on C⁵ × R. The released classical proof already works in this sector. In it the two-loop side is a finite sum of theta graphs with twelve cubic vertices and exactly ten external legs, with rational Schwinger moments, no ultraviolet divergence and no lower calibration.
3. **Top proposal (P1):** compute the two-loop ten-leg anomaly of the twisted model on the 262 released tests and test `A + b³P ∈ D(J)` in the released reduced model. Forecast [R2]: 10²–10³ CPU-hours per prime with reductions that are not yet implemented; about 10⁵ CPU-hours per prime with the method as measured. Route 1 is forecast at 2–4×10¹⁵ worker-seconds. The full computation needs Urs's approval.
4. **Its weak point (P2)** [R3]: the step from the twisted class to the physical class `[Â₂]` rests on four premises, π0–π3 (§2, P2), none of which is a theorem. Under them a failure of P1 excludes cancellation. A pass is a necessary condition only: it does not establish cancellation, and I see no path to establishing it in this formulation. Without the premises, P1 is still a complete statement about twisted supergravity and worth publishing.
5. The released fixture carries exactly 32 independent conditions of this kind, not one [R1] (checked, §1.4): 31 do not involve `b`, and one fixes `b³`. A pass would therefore be far from accidental, and a failure would be sharp.
6. If P1 is killed at its first step, my assessment falls back to the draft's: out of reach with these means, and the paper should be the class-level condition and its finite reduction.

---

## 1. Diagnosis

### 1.1 What kind of class this is

- The plane prescription keeps the strict eleven-dimensional integrand and continues only the measure of the normal loop components. It preserves the strict Ward identities and breaks the rotations that mix the plane with its normal directions. The ambient prescription does the opposite. *(reported: draft §premises, audited as a conditional theorem with open premises O1–O9; track D, Lemma P.)*
- By `P_cmp`, `r_H Â = s_H B_⊥ + r_H s L_amb`. On a nine-plane the anomaly is absolutely exact, and the class is the part of the plane primitive `B_⊥` that has no eleven-dimensional lift. *(reported)*
- So the class is **relative**. It measures a clash between supersymmetry and eleven-dimensional covariance of local two-loop terms. Either symmetry can be kept alone. *(heuristic reading of the reported statements)*
- Consequence: no computation that keeps one of the two symmetries manifest and discards the other can see the class. A detector needs a rigid supersymmetry ghost and enough legs to see non-liftable structure.

### 1.2 What is fundamental

1. **The valence.** In the extremal sector the order-`j` tensor has `2j+3` legs *(reported: order-three paper, "The extremal coefficient")*, so a weight-18 obstruction has ten legs there. An `L`-loop obstruction graph of a topological-holomorphic theory on R × C⁵ with cubic vertices has `3L+4` legs. Both obey "legs − 4 = weight/3" *(checked: C1, C2 in `checks/feasibility_checks.py`)*. Ten legs is structural in this sector, not a weakness of the detector.
2. **No covariant supersymmetric regulator.** CJS has no off-shell formulation, and no higher-derivative regulator exists that changes the propagators and keeps supersymmetry. *(heuristic; the draft's Proposition on candidate schemes reports that none is available.)*
3. **No index formula.** The class is not of ordinary characteristic-descent type *(reported: draft, Route G, audited)*.

### 1.3 What is an artefact of the methods

1. **The lower calibration** (88–96% of every forecast). It arises because, in a covariant gauge and scheme, the anomaly cochain has components at every valence, and a row must be corrected by about 10⁶ lower readings to kill all boundaries. In the holomorphic gauge of the twisted model the obstruction graphs have at least ten legs, so the anomaly cochain has no lower component at all *(derived by counting from the graph condition quoted in `work/two-loop-strategy/TWO-LOOP-PROOFS.md`; checked C1)*. [R4] This holds inside the twisted complex, for the holomorphic-gauge representative `A`. It says nothing about the representative `Â₂` of a covariant matched scheme, which has lower components; the matching of the nonlocal one-loop functional in the draft's class equation is carried by premise π3, not removed.
2. **The cost per reading.** It comes from component Feynman rules with 256 states treated one by one and a reducible ghost tower. In the twisted model the ten-leg graphs use two field types, `μ` and `γ`, and two cubic vertices, `μ²∂γ` and `γ∂γ∂γ` *(checked: action of arXiv:2111.03049, fetched summary)*.
3. **The scheme troubles of the pure-spinor route.** They come from gauge-fixing the untwisted theory with a `b`-ghost and smoothing its singular operators. The twisted model is gauge-fixed with `∂̄†`. [R5] Ultraviolet finiteness to all orders is a theorem for the class of topological-holomorphic theories of Wang–Williams (arXiv:2407.08667, Theorem 1.1: kinetic term `∂̄ + d`, interactions at least cubic) *(reported: abstract and fetched summary)*. The twisted supergravity model has in addition the quadratic term `β∂_Ωμ` and a non-polynomial dependence on `ν`; for it the literature proves finiteness and absence of anomalies at one loop only (arXiv:2111.03049, Theorem 1.4) *(checked: fetched summary)*. That the ten-leg two-loop graphs are those of a theory in the Wang–Williams class is my reading: `β∂_Ωμ` commutes with the gauge fixing, the propagator pairs only `μ` with `γ` and `ν` with `β`, and a `ν` leg cannot be internal *(heuristic)*.

### 1.4 Why the twist is the natural home of the problem

| Fact | Status |
|---|---|
| The released proof splits spacetime as `L ⊕ Ce ⊕ L*`, `dim L = 5`, puts all momenta in `L`, and works with `SL(L)`-invariant tensors killed by ten charges; the charge space is `Λ²L` (`order-three/length.tex`). The minimal twist lives on C⁵ × R, with symmetry algebra `E(5|10)`: divergence-free vector fields and closed two-forms, so its constant odd part is also `Λ²` of a five-space. | reported (order-three paper; Raghavendran–Saberi–Williams arXiv:2111.03049; `MOYAL.md`, which already speaks of an `E(5,10)`-relative comparison); the identification of the complexes is heuristic |
| Slot modules: the form slot `L/h` is the top three-form, the vector slot `{x ∈ L*: x(h)=0}` is the vector-spinor (`order-three/sewing.tex`). These are the fibres of the twisted fields `γ` and `μ`. The strategy memo notes the same match. | reported |
| Leg law: `3L+4` legs per `L`-loop obstruction equals `2j+4` legs per order-`j` obstruction at equal weight. | checked (C1, C2) |
| Degrees (from track D, `REPORT-D-0003`, item 3): a functional with `a` legs `γ` and `b` legs `μ` has degree `−4a−b+6`. With odd form count, orders one, two and three sit in degrees ≡ −2, −4, 0 (mod 6); the order-three obstruction and every loop obstruction sit in degree ≡ −1 (mod 6). First and second order cannot meet a loop obstruction; third order can. | checked (C3), premise: track D's degrees |
| [R7] Reconciliation with track D (`REPORT-D-0003`, D3.3): loop-generated action terms sit in degree ≡ 0 (mod 6) and the leading component of the twisted first-order term in degree −2, so loops neither generate nor require a term linear in `b`. This is the same count as the row above, at first order. The grading modulo 6 is the order modulo 3 together with the parity of the form count; the release has odd form count at seven and nine legs (`component.tex`, `symbol.tex`). With `deg g = 6` and `deg b = 2` the grading stays a Z-grading. | checked by counting and by reading; details in `outbox/RESPONSE-002.md`, §1 |
| Odd-loop obstructions vanish for one topological direction (Wang–Williams). The physical theory has no one-loop pole in odd dimension. | reported |
| With more than one topological direction all obstructions vanish (Wang–Williams). The maximal twist, on C² × R⁷, sees no classical obstruction either: on the strict plane the deformation is the Moyal series, which is associative. | reported; the link is heuristic (P5) |
| The two-loop ten-leg graph with `j` vertices `γ∂γ∂γ` has `2j−1` external `γ` and `11−2j` external `μ`. The released fixture, nine three-forms and one vector-spinor, is the component `j = 5`. | checked (C3); matches the strategy memo's count |
| [R1] On the released fixture the 419 relative columns have rank 220 on the 262 tests, and with the eleven lifts the rank is 230. Membership in `D(J)` is exactly 32 independent linear conditions. The released row `a` is one of them. All 32 are nonzero on `P`, so `P ≢ 0` in the cokernel. A subset of `n` tests carries `n − 230` conditions (sampled). On the 787 unrestricted graph coordinates the rank is 262, so there the equation has no content, as the order-three paper says. | checked, exact over the rationals: `checks/fixture_detector.py` (rank of the 419 columns certified by 42 exact left-null rows), `checks/fixture_exact_flint.py` (rank with the lifts, kernel basis, values on `P`), `checks/fixture_lifts_modp.py` (independent recomputation of the lifts modulo a prime), `checks/fixture_subsets.py` (random subsets) |
| [R12] Seven legs, second order. The positive parts of the twisted cochain spaces have dimensions 67, 585, 497, 31 for 1, 3, 5, 7 forms, the release's four numbers. The release's ten Ward equations, written with the brackets of E(5,10), have one solution on them (rank 1179 of 1180, the release's count). In the block with one form that solution is proportional to the solution of the second-order equation of E(5,10) sourced by the square of the first-order class; for `γ∧c₂²` there is no solution. Not tested: that equation in the other three blocks; the number 3/10; the nine-leg space and `P`. | checked modulo primes at random points: `night/`, `outbox/RESPONSE-005.md` |
| [R11] Night task. (i) A third grading (rotation of C⁵ with a compensating phase of γ, β) fixes the number of holomorphic derivatives; on the fixture the two-loop obstruction and `b³P` both have 27. (ii) The one-loop ambiguity space is zero: by the reflection of the topological direction, and by computation of the six-leg cohomology of E(5,10) cochains with even form count (three Chern–Simons-type classes of the vector-field algebra exist and none extends). (iii) At five legs the twisted algebra has exactly one first-order class, with leading block `γ∧c₄(∂∂μ)`. (iv) Its square is exact in the leading block at second order, uniquely; for `γ∧c₂²` it is not. | (i) proved by counting; (ii)–(iv) checked modulo primes at random points: `night/`, `outbox/RESPONSE-004.md`; all conditional on the reduced complex computing the local cohomology of the twisted model |
| [R9][R10] Stage S0, done. At cubic order this is a consistency replay, not an independent test: the physical cubic is connected to the reduced cubic by the audited claim `O3-transfer`, with six remaining hypotheses. Results: the release's cubic is the E(5,10) bracket with both constants 1; its stored bracket data (22,008 integers, 2,096 mergers) and all 206,194 entries of the binary matrix are reproduced by independent code; the released unit quintic satisfies the L∞ relation with that bracket in all blocks; its block with one form and four vectors equals track D's `γ∧c₄(∂∂μ)` with ratio 1, and in a control only multiples of `p₁² − 4p₂` match (the one check that compares the twisted and the physical side and could have failed). Not tested: the second-order tensor, the identification of `J` and `P`, the normalization of the pairing. The reduction of the attachment to the charged-trace formula is the release's argument, replayed only. | checked, exact: `S0/`, `outbox/RESPONSE-003.md` |
| [R6] The release writes the classical cubic on these states as a vector bracket, a Lie derivative and a wedge product followed by volume duality, with two units `g` and `u` (`I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9.md`, §§3–4). These are the brackets of `E(5|10)` in arXiv:2111.03049, §2.2.1. | reported; the entry-by-entry comparison is the work order in `outbox/RESPONSE-001.md`, §2(a) |

In this formulation the class equation at ten legs is

    A + b³ P − D T = 0   for some T in J,

where `P` and `D` are the released source and attachment map, `J` is the released 430-dimensional upper space, and `A` is the two-loop ten-leg anomaly of the twisted model evaluated on the same tests. It is the released reduced model with one new vector. *(heuristic until the dictionary of P1, step (a), is tested.)*

---

## 2. Proposals

Ranked. None relies on M-theory, string theory or type IIA. Where such input could motivate an expectation, I say so; it is never evidence.

### P1. The twisted class equation on the released tests

- **Idea.** Evaluate the two-loop ten-leg obstruction of the Raghavendran–Saberi–Williams model on the 262 released tests. Project it to the cokernel of `D(J)` and compare with the projection of `b³P`.
- **Bottleneck addressed.** Detector cost, both parts: there is no lower calibration, and the per-reading cost is that of 12 cubic vertices with rational moments. It also sidesteps the definition of the scheme, because the holomorphic gauge needs no counterterms.
- **What it needs that is not available.**
  1. A tested dictionary between the released extremal data (`g₀`, `kU₁`, `D`, `J`, `P`) and the twisted fields and vertices `μ²∂γ`, `γ∂γ∂γ`, including normalizations. The field map of Hahner–Paquette–Raghavendran (arXiv:2506.02246) is the literature source; track D consulted it (`REPORT-D-0003`) and derived a candidate leading term `(b/24)∫γ∧c₄(∂∂μ)` for the twisted `S₁`, without fixing its normalization.
  2. The numerators of the five theta shapes. The strategy memo has the kinematic integrals in closed form and the counts (11,796,480 labelled oriented terms on the published fixture, before automorphisms and tensor zeros). No numerator has been generated. *(reported)* I replayed its five scalar moments *(checked, C5)*.
  3. A complete basis of the rows that kill `D(J)` on the fixture, with their values on `P`. Only one such row is released. [R1] Done: 32 rows, exact, in `checks/fixture-detector.json`.
  4. A check that `A` satisfies the release's positivity conditions, that is, that it vanishes on the constant translation modes and on the ten constant charges, as `P` does. The space `J` is defined by these conditions. If `A` violates them, `T` leaves `J` by a particular solution and the rows have to be corrected. That is still a ten-leg computation in the same model, but it must not be skipped. *(heuristic: I expect the conditions to hold, because the holomorphic gauge preserves translations and the constant shifts of `∂γ`; not checked.)*
- **First concrete step** (one agent-day, well under one CPU-day).
  - (a) *Dictionary test.* Attach the two twisted cubic vertices to the eleven released lifts and to a sample of the relative columns, evaluate on the 262 tests, and compare with the released columns of `D`, allowing one overall constant per vertex type. [R9][R10] Done in the form described in `outbox/RESPONSE-003.md`: a consistency replay at cubic order, one independent check at first order; K1 is not triggered.
  - (b) *Timing and positivity.* Generate the numerators of one shape, (1,6,6) with its 32 momentum partitions, on one test row. Measure the time per term. Evaluate the same shape with one leg replaced by a constant mode, as a first test of item 4 above. [R2] The timing is done for one labelled term with generic polarizations and unnormalized vertex tensors (`checks/timing_*.py`); the released rows, the true normalizations and the constant-mode test are not done.
  - (c) *Complete detector.* Add the eleven lifts to `checks/fixture_cokernel.py` and compute an exact basis of the left kernel of `D(J)` and the image of `P` in the cokernel. [R1] Done.
- **Forecast of the full cost** [R2]. Measured: one labelled term of shape (1,6,6) on one row at one prime costs 46 s by exact quadrature and 0.14–0.17 s by an analytic-moment method, which reproduces the quadrature value modulo the prime *(checked: `checks/timing_one_term.py`, `timing_moment_method.py`, `timing_moment_profile.py`)*. With 11,796,480 terms and 262 rows:

| Assumption | CPU-seconds per prime | Basis |
|---|---|---|
| analytic moments, numpy, nothing shared | 4.2×10⁸ | measured kernel |
| plus tables shared across rows | 2.6×10⁸ | measured profile |
| plus compiled kernel | 3–5×10⁷ | forecast, factor 5–10 |
| plus summation over orderings factorized by path | 2×10⁵–5×10⁶ | forecast, factor 10–200; [R8] described in outline in the strategy memo (subset cache), not implemented |
| plus automorphisms | divide by 2–4 | forecast |

  My central forecast is 10²–10³ CPU-hours per prime. One prime decides the 31 proportionality conditions; two to four primes give the rational value of the constant. Under one CPU-day needs a total factor of about 5,000 from the measured figure; I would not plan on it. Stages and kill points are in `outbox/RESPONSE-001.md`, §3; the full vector is the first stage that needs Urs's approval. Plus two to three agent-weeks for the dictionary, the engine and the sample stage.
- **Kill criteria.**
  - K1: step (a) fails for every field identification compatible with `sewing.tex` and every pair of constants. Then the released extremal sector is not this cubic model in the needed sense, and the proposal ends.
  - K2: step (b) gives a forecast above about 10⁹ CPU-seconds with no evident sharing between terms. [R2] Not triggered by the measurement: 4.2×10⁸ CPU-seconds per prime before reductions, with sharing across rows already visible in the profile.
- **What the result would mean** (all conditional on the premises π0–π3 of P2 for the physical class [R3]; the three exclusion outcomes do not need the twist map to be injective):

| Outcome in the cokernel of `D(J)` | Meaning |
|---|---|
| `A ≡ −b³P` with the matched `b` | the necessary condition holds on all 32 rows [R1]; cancellation survives its first quantitative test, and is not established by it [R3] |
| `A ≡ cP` with `c ≠ −b³`, `c ≠ 0` | pure supergravity would select another `b`; cancellation with the matched `b` is excluded |
| `A ≡ 0` | no anomaly on this component; cancellation is excluded, since `P ≢ 0` |
| `A` not proportional to `P` | no `b` works; cancellation is excluded |

- **Main risk.** The transfer (P2). Further risks: the equivalence of the model with the twist of CJS is Conjecture 0.1 of arXiv:2111.03049, supported there by consistency checks *(checked: fetched summary of the paper)*; the positivity of `A` (item 4 above); normalization errors of the kind the project has met before (factors 6 and 54), to be guarded by two independent normalization routes; only the form-count-nine component has released tests, and the other four components (`j = 1..4`) give further conditions for which no row exists yet.
- **Conditional physics.** None. That a consistent twisted M-theory should exist may lead one to expect `A ≠ 0`; that is a motivation, not evidence.

### P2. The transfer statement

- **Idea.** Prove or refute:
  - (τ1) there is a chain map `τ` from the local BV complex of CJS, with a constant pure supersymmetry ghost, to the twisted complex, with `τ(O) = P` modulo `D(J)`;
  - (τ2) for the matched pure breaking, `τ[Â₂] = [A]`.

  Given both, cancellation implies `[A] + b³[P] = 0` in the twisted complex, because a chain map sends exact cochains to exact cochains. The classical condition `χ₉` is not needed for this implication.

  [R3] Written out, (τ1) and (τ2) contain four premises:

| | Premise | Status |
|---|---|---|
| π0 | the twisted model is the minimal twist of CJS at the interacting level (arXiv:2111.03049, Conjecture 0.1) | open conjecture; "expected" in arXiv:2304.12371, §5.3.2; "conjectured" in arXiv:2506.02246, §2.2.4 *(checked: fetched summaries)* |
| π1 | the released `g₀`, `kU₁`, `U₂`, `D`, `J`, `P` are the components of the twisted deformation problem; in particular the twisted `C∧I₈` deformation exists and its third-order obstruction is `P` | heuristic; supported by `D9.md` (§1.4); testable. [R9] Checked for `g₀`, for `U₁` and for the formula of `D`; not tested for `U₂`, `J`, `P`. [R12] For `U₂`: its space, its defining Ward system and its leading block are now checked against the twisted complex; its other blocks, `J` and `P` are not |
| π2 | `A` satisfies the conditions that define `J` | heuristic; testable inside P1 |
| π3 | the two-loop obstruction class is transported: the obstruction of the family of matched one-loop quantizations, at ghost `= Q`, is the obstruction of the twisted model | open; I found no theorem that twisting commutes with quantization (`outbox/RESPONSE-001.md`, §1(a)) |

  The twist map may have a kernel. So a pass of P1 is compatible with a failure of cancellation by a class that the twist does not see. A failure of P1 excludes cancellation under π0–π3 and `P ≢ 0`; the latter is checked.
- **Bottleneck addressed.** The matching to component BV.
- **What it needs.** For (τ1): it is close to what the audited transfer statements D8 and D9 of the release already say for trees; it has to be restated as a chain map. For (τ2): an argument that obstruction classes are transported along a homotopy equivalence of classical BV theories when the lower-order quantization is unique. The inputs would be the released low-weight classification (no weight-nine deformation) and the vanishing of one-loop obstructions on both sides. I know of no written proof for this case.
- **First concrete step.**
  1. Write (τ1) and (τ2) on one page, with every hypothesis named.
  2. Compute the space of one-loop ambiguities in the twisted complex: six legs, even form count, degree ≡ 0 (mod 6) *(derived by counting; C7, under the assumption stated there)*. If it is zero, the twisted two-loop class is canonical. If not, compute its bracket contribution at ten legs and check whether the rows of P1(c) kill it. [R11] Done: the space is zero, under the assumptions of `outbox/RESPONSE-004.md`, §1.4. The kill criterion below about a one-loop ambiguity cannot trigger.
  3. [R7] Withdrawn. (First version: "Price, without running it, the physical evaluation of one of the 262 components of `Â₂` with the strict Schwinger identity. One physical component would test (τ2) directly.") The ordinary maximal cuts vanish at full rank at these momenta (Memos 93–94), and the smallest nondegenerate plane containing the fixture has dimension ten, where track D reports that no symmetric two-loop prescription exists (`REPORT-D-0001`, items 5 and 6). I see no cheap numerical check of π3.
  4. This is a question that the authors of arXiv:2111.03049, 2506.02246 and 2407.08667 could probably settle quickly. Whether to ask them is Urs's decision; I make no outside contact.
- **Forecast.** One to three agent-weeks of theory, negligible CPU. Uncertain; a proof may not be reachable at the project's standard of rigour.
- **Kill criterion.** A nonzero one-loop ambiguity whose ten-leg contribution is not killed by the rows of P1(c) and cannot be fixed by matching; or an explicit counterexample to the transport of obstruction classes.
- **Main risk.** The statement is true but stays unproved, so the result of P1 remains conditional on a mathematical premise. The second theorist found that ordinary maximal cuts at the released momenta vanish pointwise and carry only nilpotent data, while the twisted graph needs full rank (Memos 93–94) *(reported)*. This shows that the comparison is not a pointwise identity of integrands; it does not contradict (τ2), which is a statement about classes.
- **Conditional physics.** None.

### P3. The receiving space: is the twisted answer one number?

- **Idea.** Determine `H = Z/D(J)`, where `Z` is the space of values that genuine ten-leg cocycles can take on the tests. If `dim H = 1`, then `A ≡ cP` automatically, the 31 proportionality conditions [R1] are identities, and the twisted question is a single rational number `c`. If `dim H > 1`, the outcome "no `b` works" is possible and each extra dimension is an independent test.
- **Bottleneck addressed.** What a measurement has to deliver; and the open item "conceptual explanation".
- **What it needs.** The cocycle space `Z`, by the same character and rank methods that gave `dim J = 430`; or the corresponding relative Gelfand–Fuks cohomology of the jet algebra of the twisted model. Track D reduced the first-order version to "degree-11 Gelfand–Fuks cohomology with coefficients" and left it open *(reported)*. For formal vector fields on C⁵ the first nonzero degree is 11 = 2·5+1, where the classes are of Godbillon–Vey type *(recalled, not verified)*. This is the kind of generalized descent that the draft's Route G no-go leaves open.
- **First concrete step.** Character count of ten-leg cocycles in the form-count-nine sector on the fixture; rank of their evaluation on the 262 tests; `dim H`.
- **Forecast.** Three to six agent-days, a few CPU-hours.
- **Kill criterion.** `dim H` in the tens with no visible structure. Then P3 gives no reduction, and P1 keeps all its rows as independent tests.
- **Main risk.** The Gelfand–Fuks computation with coefficients is specialist work; the character route may reproduce only bounds.
- **Conditional physics.** None.

### P4. A control for the two-loop engine on R × C²

- **Idea.** Before trusting a ten-leg number, run the same theta-graph machinery where the literature fixes the answer. On R × C² the two-loop obstruction graph has six vertices, seven edges and four legs *(checked, C1)*. Wang–Williams expect a two-loop anomaly for topological-holomorphic Chern–Simons theory there *(reported, their introduction)*. Costello's non-commutative version has none (arXiv:1610.04144, Theorems 9.0.2–9.0.3, as recorded in `REPORT-D-0003`) *(reported)*.
- **Bottleneck addressed.** Trust in P1: signs, symmetry factors, the topological form `α_Γ`, the holomorphic Jacobian.
- **First concrete step.** Implement the theta obstruction integral for general path lengths and evaluate it for `gl(N)` on R × C², commutative and with the Moyal product, at one external configuration. About one CPU-hour.
- **Forecast.** Two to three agent-days.
- **Kill criterion.** The engine does not reproduce the literature's zero in the non-commutative case. Then P1 stops until the discrepancy is understood.
- **Main risk.** The literature results are stated in a different renormalization setup, with counterterms; the comparison may need care.
- **Conditional physics.** None.

### P5. The maximal twist as an anchor, and the number 3/10

- **Idea.** The Moyal bracket is `(2/h) sin(hP/2) = P − h²P³/24 + h⁴P⁵/1920 − …`. The ratios of its coefficients are 3/10 and 3/70, and 3/10 = (3!)²/5! *(checked, C6)*. These are the released strict-plane numbers `10p₂ = 3p₁²`, `7p₃ = p₁p₂`. The maximal twist of eleven-dimensional supergravity is Poisson–Chern–Simons theory on C² × R⁷ (Costello; proved by Hahner–Saberi, arXiv:2304.12371, for the pure-spinor theory) *(reported)*. If the twisted `R⁴` deformation is the first Moyal term, then the forced `D⁶R⁴` coefficient 3/10 and the invisibility of the obstruction on the strict plane both follow from associativity. *(heuristic)*
- **Bottleneck addressed.** None of the two computational ones. It fixes the normalization of `b` in twisted variables (`t² = 6βp₁` in `MOYAL.md`), which P1 needs, and it addresses the released open item `open-conceptual`.
- **First concrete step.** Compare the strict-plane product `exp(t det(k,l))` of `MOYAL.md` with the Poisson bracket of the maximal twist; check that the first-order deformation class in the weight of `β` is one-dimensional there.
- **Forecast.** One to two agent-days.
- **Kill criterion.** The twisted `R⁴` term is exact in the maximal twist, or is not the Moyal direction.
- **Main risk.** `MOYAL.md` already records that the literature "supplies no map"; the identification may hold only on the scalar sector.
- **Conditional physics.** None. Note that the maximal twist cannot decide the class equation: both sides vanish there.

---

## 3. Already tried

| Proposal | Closest earlier work | Status there | What is new here |
|---|---|---|---|
| P1 | Strategy memo, `TWO-LOOP-PROOFS.md`, "Exact two-loop Schwinger moments in the minimal twisted model" | kinematic integrals and counts; no numerator; lists three missing comparisons | pairing with the released `D`, `J`, `P` as the whole equation; no lower calibration; the complete cokernel (32 rows [R1]) instead of one row; cost forecast; the dictionary test as a first step |
| P1 | Track D, "Route 2" (`REPORT-D-0002`, `-0003`) | kill test undecided; found that loops stay in degrees ≡ 0 (mod 6) and never generate the first-order term; successor D4.3 not executed | the same grading applied at third order: the obstruction sits in degree ≡ −1, where loop obstructions live |
| P1 | Released claim `T2-cancellation-condition` (derived, unaudited) | scalar condition on the same row, conditional on `χ₉ = 0`; its left side was never priced | P1 computes the twisted counterpart of that left side |
| P2 | Second theorist, Memos 93–94 | ordinary maximal cuts vanish pointwise at the fixture; "the two theories keep different information" | a class-level statement instead of an integrand-level one |
| P2 | Pure-spinor route (draft §purespinor), parked on 21 November | no Ward-preserving scheme off the shelf; `E₀` admissibility open | not a repair of Cederwall–Karlsson; the twist is taken before quantization |
| P3 | Historical `H-rank-five-strategy`, "E(5,10)-relative CE comparison" (`MOYAL.md`) | all-order strategy, superseded by the obstruction | the same cohomology one degree up, for the receiving space of the anomaly |
| P3 | Draft, Route G no-go (audited) | no ordinary characteristic parent | Gelfand–Fuks secondary classes are outside its scope, as the draft itself notes |
| P4 | Three- and five-dimensional models (draft, App. calibrations) | toys with trivial class; five dimensions a null test | not a model of the class; a control of the graph engine in a case with a known answer |
| P5 | Released `X-moyal-detection` (derived) | Moyal series on the strict plane; functional `F`; candidate explanations refuted | identification with the maximal twist; explains why the strict plane is blind |

The paper-3 draft does not list the twisted formulation in "The state of the problem" or in "What remains". None of its closed routes is reopened by these proposals: the seven-field pilot, the four-particle test, the dense background-field evaluation, the Hamiltonian row, the charged torus cycle, eleven-dimensional unitarity cuts in the ambient scheme, and the Cederwall–Karlsson smoothing.

---

## 4. Weaker targets

If the physical question stays undecided, these are within reach and meaningful.

1. **A theorem about twisted supergravity.** "The minimal twist of eleven-dimensional supergravity has a two-loop obstruction at ten legs; in the cokernel of the classical attachment it equals `c` times the third-order obstruction of the twisted `C∧I₈` deformation", with `c` computed. This is P1 without P2. It is a finite, replayable result in an active area, and it states exactly which `b` the twisted theory admits. The authors of the model prove that its one-loop quantization is finite and anomaly-free and leave the quantization at higher loops, for nonzero coupling of `γ∂γ∂γ`, to future work (arXiv:2111.03049, Theorem 1.4 and the remarks after it) *(checked: fetched summary)*. In a brief search I found no published two-loop computation *(checked: three queries; not exhaustive)*.
2. **Why third order, two loops, ten points.** The leg law and the grading modulo 6 (§1.4) explain the coincidence at weight 18 inside the twisted model. This is cheap to write and needs only the dictionary of P1(a).
3. **The number 3/10.** P5.
4. **The complete fixture detector.** The 32 rows that kill `D(J)` and their values on `P` (P1, step (c)). A purely classical addition to the released order-three result. [R1] Computed; `checks/fixture-detector.json`.
5. **The paper as drafted.** The class-level condition, its finite reduction, the cost picture and the conditional predictions, with the twisted reformulation added as the first open item of "What remains".

---

## 5. What I would not do

1. **Further reductions of the support or tariff in Route 1.** The gap is 10⁶; the lower calibration is 88–96% of the cost; small factors do not change the verdict.
2. **The `m = 7` datum in `E₀`** (about 2000 CPU-hours). By the draft's own account neither outcome gives `[Â₂]`.
3. **A repair of the Cederwall–Karlsson smoothing.** No eleven-dimensional covariant lift is known, and success would still leave the comparison premise open.
4. **Two-loop integrands at six to ten points by unitarity.** The second theorist reached five points with a published integrand (Memos 100–107). Beyond that the integrands do not exist in the literature, and I see no bounded first step.
5. **More three- or five-dimensional toys.** Their classes are trivial or the detector does not transcribe.
6. **Using the circle, torus or type IIA chains as evidence.** They are conditional predictions.
7. **The maximal twist as a test of cancellation.** Both sides vanish there.
8. **Pricing the sixteen-slot criterion.** It is complete but strictly larger than any detector already out of reach.

---

## Files in this folder

- `STRATEGY-REPORT.md`: this report.
- `NOTES.md`: working notes, including the ideas I dropped and why (§3.3), and the papers I could read only as abstracts.
- `checks/feasibility_checks.py`, `.out`: exact bookkeeping checks C1–C7, under one second.
- `checks/fixture_cokernel.py`, `.out`: ranks on the released fixture, 33 seconds; reads the public release, writes nothing.
- Total computation for the first version: under two CPU-minutes.

Added with version 2 (about eight CPU-minutes):

- `inbox/FOLLOWUP-001.md` (from the controller), `outbox/RESPONSE-001.md`.
- `checks/fixture_detector.py`, `.out`, `fixture-detector.json`: the complete detector, exact.
- `checks/fixture_lifts_modp.py`, `.out`: independent recomputation of the eleven lifts modulo a prime.
- `checks/fixture_exact_flint.py`, `.out`: exact ranks and kernel with python-flint.
- `checks/fixture_subsets.py`, `.out`: conditions carried by random subsets of the tests.
- `checks/timing_one_term.py`, `.out`: one labelled term by exact quadrature.
- `checks/timing_moment_method.py`, `.out`, `timing_moment_profile.py`, `.out`: the same term by analytic moments, with a profile.

Added with version 3 (no computation):

- `inbox/FOLLOWUP-002.md` (from the controller), `outbox/RESPONSE-002.md`.
- `S0/`: progress notes of the dictionary test (kill criterion K1), in progress; its result will be `outbox/RESPONSE-003.md`.

Added with version 4 (about four CPU-minutes):

- `outbox/RESPONSE-003.md`; `S0/PROGRESS-001.md`, `-002.md`; `S0/e510.py`, `s0_brackets_vs_release.py`, `s0_binary_replay.py`, `quintic_release.py`, `s0_quintic.py`, with outputs.

Added with version 6 (about 60 CPU-minutes):

- `inbox/FOLLOWUP-004.md`, `outbox/RESPONSE-004.md`; `night/PLAN.md`, `night/PROGRESS-001.md` to `-003.md`; `night/ambiguity_a0.py`, `ambiguity_a2.py`, `ambiguity_blocks.py`, `cohomology_total.py`, `second_order_lead.py`, with outputs.

Added with version 7 (about two CPU-hours):

- `inbox/FOLLOWUP-005.md`, `outbox/RESPONSE-005.md`; `night/PROGRESS-004.md`; `night/positive_dims.py`, `second_order_positive.py`, `ward_seven.py`, with outputs.

## Revisions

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
