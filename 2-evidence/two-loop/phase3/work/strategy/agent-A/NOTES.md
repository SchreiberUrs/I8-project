# Strategy A working notes

**Checked — start gate.** GO released Phase 2. At the initial check around 18:33 UTC on 21 November, STOP was absent. The GO note reports writer update 4 complete at 18:25 UTC. All following file times are UTC on 2026-11-21.

| Workspace-relative file | Created | Last modified |
|---|---|---|
| work/strategy/GO | 18:31:02 | 18:31:02 |
| work/paper3/handoffs/HANDOFF-07-20261121T1825Z-writer4-final.md | 18:25:29 | 18:25:29 |
| work/paper3/src/sec-state.tex | 18:20:17 | 18:23:18 |

**Checked.** The newest returned source-tree entries included main.pdf, references.bib and sec-tests.tex at 18:23:18. The 20-minute quiet period had not elapsed. GO independently authorized the start.

## Writer update 4 and source checks

**Checked.** The GO note and the final handoff identify writer session 4. I read §0‴ of work/paper3/NOTES-for-Urs.md before the research chapters. The writer reports W4-1 to W4-4 applied, a 71-page draft rebuilt, and proposed tracker additions kept private. Section 9 is new, “What remains” is now §10, and Appendix D.11 contains the contour audit. I checked the draft PDF page count and the public PDFs (26, 75 and 32 pages for overview, order two and order three). The technical comparisons below use the TeX and claim records. I did not rerun their large computations.

**Checked — scope the writer left open.** E₀ admissibility, source matching, the other faces and the complete physical (7,1) datum are unresolved. The measured one-loop family orders do not cover all vertex pairs, the 710 N/ω patterns or a second prime. The two-loop minimal four-point sector has m ≥ 11. Some face-table rows concerning the bulk, original apex, fibre infinity, joint faces, and gauge/measure/ordering/sources were omitted for space. The smoothing claims distinguish bosonic samples from samples with a first fermionic partner, and distinguish the conditional eleven-dimensional measure from the ten-dimensional result. Simultaneous cyclic placements, higher barred degree, further triples, the jump-correlation calculation, further derivative terms and several assembly choices were outside the writer’s scope. The writer spot-checked a subset of third-party equations and left others unchecked. These are limitations of the source record. No missing writer item was assumed as an input.

**Checked — source order and locators.** After the writer’s notes I consulted the public README, overview, order-two and order-three papers and 2-evidence/CLAIMS.yaml, then the updated paper-3 draft. The draft references in the report are to work/paper3/src/. sec-state.tex, sec-remains.tex, sec-equation.tex, sec-tests.tex and sec-anomaly.tex set the comparison. sec-classical.tex distinguishes absolute and relative tests, sec-seven.tex gives the rank and scope of the seven-field fills, and sec-setting.tex specifies the BV category. The draft additions are proposals in work/paper3/CLAIMS-additions.yaml. The public status words have the meanings stated in the public claim index. “Checked” in my report may mean a check against that documentary record. “Proved” on the scalar results below refers to the supplied argument under its stated assumptions.

**Checked — independent cross-checks of scope.** Loop note names in this report expand as loop/two-loop-B/outbox/NOTE-B-0009-19.md and analogously for the other letters and numbers. NOTE-B-0009-18 is the intermediate 381-observation stage. NOTE-B-0009-19 records a universal first-height identity within its sector. NOTE-B-0009-22 gives the rank-three supported groups and their limitations. NOTE-B-0009-23 describes the physical-to-ordinary return and the hypotheses it needs. D1 already identified the component implication “absolute nine-plane classical nonzero implies exclusion”, conditionally. D3 records the missing executable source algebra and the cubic control. B13’s primitive-direction average addresses a compact torus modulus. I used these as factual records. I did not take instructions from the other research tracks.

**Checked — external source.** I inspected Michishita, arXiv:1606.08171v2, Eqs. (4.6)–(4.8), (4.15)–(4.16), (4.36) and (5.1) for the strict antibracket convention, open-algebra term and master action. The published action supplies an input to proposal 2. Its application to the specific gauge and kernels requires a separate identification. No external PDF was copied. [Primary source](https://arxiv.org/pdf/1606.08171)

## Ten-plane scalar tests

**Proved — distributional statement.** Let D₀ = dx and Dε = dx + εU + O(ε²) in distributions on the scalar normal line. Consider a universal linear two-loop functional on the two normal variables whose first jet on every separated Schwartz test is the first jet of Dε ⊗ Dε. This determines the distributional first jet, by density of finite sums of tensor products. Swapping the two loop labels gives the same one-loop functional. Pull back by S(x,y) = (x+y,y). The pullback of dx ⊗ U equals itself. If the first jet is routing invariant, U(x+y) ⊗ dy = U(x) ⊗ dy in the usual distributional pullback notation. Differentiating in y and changing linear coordinates gives U′ = 0. A distribution on the real line with zero derivative is a constant multiple of Lebesgue integration. The same argument works at the first nonconstant coefficient of a regular analytic family when factorization and invariance hold to that order. Multiplying the measure by a scalar cannot alter its ultraviolet degree. The assumptions do not cover graph-dependent extensions, an evanescent failure repaired after subtraction, or an identity required only on a finite set of CJS tests.

**Proved — candidate which drops factorization.** For a rapidly decreasing smooth test f on the two normal variables try the normalized ray functional

\[
 {\cal R}_s(f)=\frac{2(s-1)}{\Gamma(s)}
 \int_0^\infty r^{2s-1}\sum_{k\in\mathbb Z^2\setminus\{0\}} f(rk)\,dr .
\]

Here s is a Mellin variable, unrelated to the BV differential. For Schwartz f one may start at real s > 1. The lattice sum is exactly invariant under unimodular integer changes of routing. On a Gaussian exp(−xᵀAx) with A positive definite the radial integral gives (s−1) times the full binary Epstein sum Σ′(kᵀAk)⁻ˢ. The residue at s = 1 can be obtained directly: at small r the sum equals r⁻²∫f plus a lower-order term. Its normalized limit is ordinary integration. The large-r endpoint is harmless for Schwartz tests. These facts supply neither forest factorization nor a local extension to graph integrands.

**Proved — diagonal Gaussian control.** Classify square-lattice points by the two coordinates modulo 2. Both even contribute 4⁻ˢ times the square sum Z(s). Both of the same parity are the image of (m,n) ↦ (m+n,m−n) and contribute 2⁻ˢ Z(s). The two mixed parity classes have the same sum. Thus

\[
 Z_{\mathrm{diag}(2,1/2)}(s)/Z_I(s)
       =2^{-s}+2^{s-1}-\tfrac12 .
\]

The two matrices have determinant one. The ratio is one at s = 1 and its derivative there is (log 2)/2. A product of identical homogeneous one-loop Gaussian factors would give ratio one for every s. This gives an explicit shape dependence beyond the ordinary limit. It is an integrated scalar normal-kernel example.

**Proved — failure on a convergent product.** Put F(x) = (1+x²)⁻² and G(y) = (1+y²)⁻¹. Write H(r) = Σ′ F(rk₁)G(rk₂). At r ↓ 0, a product of one-dimensional Riemann sums gives H(r) = A/r² + O(1/r), with A = (∫F)(∫G) = π²/2. At r ↑ ∞, the rays k₁ = 0 supply B/r², with B = F(0)·2ζ(2) = π²/3. The k₂ = 0 rays are O(r⁻⁴) and the mixed rays are O(r⁻⁶). The error from the first set of rays is O(r⁻⁴). Thus the two endpoint coefficients differ.

**Proved — continuation convention and sign.** For this product the original unsplit Mellin integral has no common strip. Split the radial integral at 1 to define each endpoint meromorphically, and take their sum at the same s, without an extra subtraction for a subgraph. The leading integrals on (0,1) and (1,∞) continue to A/[2(s−1)] and −B/[2(s−1)], respectively. The rest is holomorphic near 1. The finite normalized value at 1 is A−B = π²/6. This prescription changes the ordinary value π²/2 of an absolutely convergent product. Giving G an extra positive falloff exponent, first evaluating at s = 1 and only then removing that exponent would instead preserve the ordinary value. The order of continuation is material. For a rapidly decaying even F and the same G, the missing term is 2ζ(2)F(0). No polynomial P realizes F(0) = ∫P(x)F(x)dx for all even test functions: tests supported away from zero force the even part of P to vanish there and hence everywhere. More general distributions or cancellations on a restricted physical test space are outside this argument.

**Checked — replay.** Run python -B check_rank_one.py in this folder. It verifies the parity identity on the first 256 norm shells with exact integer counts. For the endpoint check it uses rational lower and upper sums with explicit tail and rounding bounds. The intervals are displayed to nine decimal places below.

| r | Bounds on r²H(r), rounded for display |
|---|---|
| 1/64 | [4.928422223, 4.934558161] |
| 64 | [3.289807389, 3.289868478] |

**Checked.** Both endpoint tests passed, with 0.016 CPU-seconds reported on the final run. In the first run a coarse rational bound on π could not resolve the large-r tolerance. The final run uses finer rational bounds. The finite checks illustrate the asymptotic proof and do not constitute a CJS calculation. No heavy computations were run.

## Phase 3

**Checked.** Urs added follow-up rounds during Phase 2. After submitting the report I will use the state awaiting-followup, refresh it at ten-minute polls, and answer numbered requests in the matching outbox. Either STOP location takes precedence.

**Checked — FOLLOWUP-001.** Inspected the audit scope and the source files used in the A5 and D-sector tests. check_followup_001.py computes the rank-three symmetry pilot. check_followup_001_a5.py replays the archived source and verifies the stripped kinetic preimage. The latter reported 0.359 CPU-seconds after imports. The independent monitor picked up the same request at 18:57:27 UTC. Full analysis, literature locators and limitations are in outbox/RESPONSE-001.md. The strategy report logs its changed ranking.

## FOLLOWUP-002 · strict off-shell closure

**Checked.** The saved check_followup_002_a5.py differentiates the original frame and three-form SUSY rules and uses the three pre-existing A5 E polarizations as targets. The signed residuals were all zero. Changing the E sign gave 681, −16639/18 and −853. The saved replay took 0.391 CPU-seconds. Each intermediate replay took under one CPU-second. Primary conventions were checked in the in-memory TeX of Michishita arXiv:1606.08171v2, Eqs. (2.2)–(2.6), (2.12), (2.21)–(2.27), (3.2), (3.12), (3.20)–(3.21), (4.15)–(4.16) and Appendix A. The numerical comparison strips the explicit SUSY i and takes the derivative symbol to be p. The source, its preimage and all rational values are in the response and replay. No third-party file was saved.

## FOLLOWUP-003 · full vector-index sweep

**Checked.** The saved check_followup_003_a5.py took 2.406 CPU-seconds. The development replay took 2.344 CPU-seconds. The original A5 evaluator, held by its returning driver, agreed with independent direct SUSY variations for 121 of 121 ordered vector pairs at fixed spinor data. All sign mutations were visible. There were 110 e1 and 11 e0 kinetic preimages and eleven nonzero induced-SUSY contributions. The gate was written as a specification only. See the report, GATE-link2.md and outbox/RESPONSE-003.md.