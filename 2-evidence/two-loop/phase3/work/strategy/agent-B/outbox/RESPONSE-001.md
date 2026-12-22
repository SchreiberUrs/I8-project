# RESPONSE-001 — strategy agent B

Answer to `inbox/FOLLOWUP-001.md`. Written 21 November 2026, 20:00–20:40Z. Computation this round: about 8 CPU-minutes. Labels as in the report: proved, checked, reported, heuristic, conditional, forecast. Literature statements marked "fetched summary" come from machine summaries of the arXiv text, not from my own reading of the PDFs; the wording should be verified before it is quoted.

## Verdict

1. **P1 remains my top proposal, with a narrower claim.** The step from the twisted result to the physical class needs four premises, not two, and none of them is available as a theorem. A pass is a necessary condition only. A failure excludes cancellation under the premises, without needing the twist map to be injective.
2. **The fixture detector is complete.** The left kernel of `D(J)` on the 262 tests has dimension exactly **32**. The rank is certified over the rationals. The image of `P` in the cokernel is nonzero.
3. **The cost is now measured at the kernel level, and my first forecast was too optimistic at its unoptimized end.** One labelled term costs 46 s by brute force and 0.14–0.17 s with an analytic-moment method that I implemented and validated against the brute force. Without further reductions the full vector is about 4×10⁸ CPU-seconds per prime. The range 10²–10⁴ CPU-hours of the report holds only with reductions that are not implemented. The full vector needs Urs's approval.
4. **Decisiveness.** The best realistic outcome is a conditional exclusion of cancellation, or a sharpened question. There is no path to establishing cancellation in this formulation.
5. Three statements of the report were too strong and are revised (list at the end).

## 1. Stress test of P2

### (a) Which quantization is compared

What has to be true for the holomorphic-gauge quantization of the twisted model to be the twist of a matched quantization of CJS:

1. **A family through one loop.** The matched one-loop quantization of CJS exists and is unique with the rigid supersymmetry ghost kept as a parameter on the square-zero cone. *(heuristic; the draft gives no one-loop pole in odd dimension and no weight-nine deformation, for the sector without a constant ghost.)*
2. **A classical equivalence.** CJS with the ghost fixed at a square-zero value `Q` is equivalent, as a BV theory with its pairing, to the twisted model. This is Conjecture 0.1 of arXiv:2111.03049; see (d).
3. **Transport of obstruction classes along that equivalence.** The equivalence removes `Q`-acyclic pairs by an algebraic contraction, not an elliptic one. One needs that this produces no local two-loop term outside the image of the differential.
4. **The same one-loop data on the twisted side.** Either the one-loop quantization of the twisted model is unique, or the transported one is identified with the holomorphic-gauge one (P2, step 2 of the report).

If `[Â₂] ≠ 0` there is no supersymmetric quantum theory to twist. So (τ2) has to be a statement about obstruction classes: the obstruction of the family, evaluated at ghost `= Q`, equals the obstruction of the twisted model. Items 1 and 4 make both sides well defined; item 3 is the non-formal step.

**Is "twisting commutes with quantization up to homotopy" in the literature?** I did not find it as a theorem. *(checked: six searches and seven fetched summaries; not exhaustive.)* What I found:

| Source | What it says | Status |
|---|---|---|
| Costello, arXiv:1111.4234, overview | twisting is defined classically; a spectral sequence runs from the observables of the untwisted theory to those of the twist; "almost nothing about quantization", except uniqueness of quantization of minimal twists on C² | fetched summary; no theorem number located |
| Elliott–Safronov–Williams, arXiv:2002.10517, introduction, "Applications to Quantization" | does not claim that quantizing the twist equals twisting the quantization; anomalies of the twisted theories are left to future work; the 10d holomorphic twist has a one-loop anomaly | fetched summary |
| Budzik–Kulp, arXiv:2512.07771, eqs. (1.13), (2.22), (2.24), §2.3 | loop corrections of a supercharge are computed as higher brackets in the holomorphic twist; presented as a framework, checked at one loop against the generalized Konishi anomaly; no two-loop check | fetched summary |
| Costello–Li, arXiv:1606.00365 | twisted supergravity as a conjectural description; quantization of the twisted theory studied on its own | abstract |

So there is one-loop evidence in four-dimensional gauge theory, where a supersymmetric quantization exists, and a matching one-loop chiral anomaly in ten dimensions. There is nothing at two loops, and nothing for a case where the supersymmetry itself may be anomalous. Gauge-fixing independence of the space of quantizations is, as far as I recall, a theorem in Costello's book; I did not fetch it and give no theorem number.

### (b) Can τ lose the class?

Yes. *(heuristic, standard: a class of the untwisted theory can die in the spectral sequence to the twist.)* Consequences for the outcome table:

- **False negatives are impossible.** If cancellation holds, `Â₂ + b³O` is exact, a chain map sends it to an exact cochain, so `A ≡ −b³P` modulo `D(J)`. *(conditional on the premises of (c).)*
- **"A ≡ 0 ⇒ cancellation excluded"** needs exactly: τ is a chain map (τ1), `τ[Â₂] = [A]` (τ2), and `P ≢ 0` in the cokernel. The last is now checked: all 32 kernel rows are nonzero on `P`. Injectivity of τ is not needed. The same holds for the outcomes "`A ≡ cP` with `c ≠ −b³`" and "`A` not proportional to `P`".
- **A pass is a necessary condition only.** If `[Â₂] = −b³[O] + [W]` with `τ[W] = 0` and `[W] ≠ 0`, the twisted test passes and cancellation fails. The twisted test cannot see `[W]`, and it need not see the part of `[Â₂]` that the nine-plane detector of the draft reads.

### (c) The twisted deformation: a further premise

Yes. If τ is a morphism of the deformation complexes (an L∞ map, not only a chain map on ghost-one cochains), then the image of `S₁` is a first-order deformation of the twisted model and the image of `[O]` is its third-order obstruction. That the result is the released `P`, with the released `D` and `J`, is a separate classical statement. The chain is:

| | Premise | Status |
|---|---|---|
| π0 | The twisted model is the minimal twist of CJS at the interacting level (Conjecture 0.1) | open conjecture; see (d) |
| π1 | Dictionary: the released `g₀`, `kU₁`, `U₂`, `D`, `J`, `P` are the components of the twisted deformation problem; in particular the twisted `C∧I₈` deformation exists with obstruction `P` | heuristic; partly supported, see below; testable (work order in §2) |
| π2 | `A` satisfies the conditions that define `J` (soft and constant-mode legs) | heuristic; testable inside P1 |
| π3 | Transport of the two-loop obstruction class, (τ2) | open; (a) |

Support for π1 that I had not seen when I wrote the report: the release itself writes the classical cubic on these states as a vector bracket, a Lie derivative and a wedge product followed by volume duality, with two units `g` and `u` (`I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9.md`, §§3–4). These are the brackets of `E(5,10)` as given in arXiv:2111.03049, §2.2.1. *(reported.)* The ten-leg two-loop graphs use only the free theory and the cubic vertices. So for the Feynman rules π0 is needed only at cubic order, where it can be tested against the released `D`. For π3 it is needed in full.

### (d) Status of Conjecture 0.1

Still a conjecture in everything I could read. *(checked: fetched summaries.)*

- arXiv:2111.03049: stated as Conjecture 0.1; evidence is the free-level agreement, the identification of field components and the local character. Theorem 1.4 gives a finite, anomaly-free one-loop quantization and defers higher loops at nonzero coupling of `γ∂γ∂γ` to future work.
- arXiv:2304.12371 (Hahner–Saberi): the abstract says the paper "proves that Costello's description of the maximal twist is the twist of eleven-dimensional supergravity" and "provides a pure spinor lift of the interactions in the minimally twisted theory". For the minimal twist, §5.3.2 says the equivalence with the interacting model is expected by homotopy transfer and defers the computation to forthcoming work.
- arXiv:2506.02246 (Hahner–Paquette–Raghavendran), §2.2.4: the interactions "were conjectured (and numerous consistency checks performed)"; a pure-spinor construction is credited to Hahner–Saberi. No proof is claimed. The paper is classical.
- arXiv:2407.08667 (Wang–Williams): eleven-dimensional supergravity does not appear in the text I fetched.

A further link sits under π0: the equivalence of Cederwall's pure-spinor action with component CJS is described as expected, not proved, in arXiv:2304.12371.

## 2. First steps

### (c) Complete detector — done

*(checked; exact.)* Scripts in `checks/`: `fixture_detector.py` (pure Python, on Urs's computer, 34 s), `fixture_lifts_modp.py` (independent recomputation of the lift columns modulo a prime, 1 s), `fixture_exact_flint.py` (exact rational arithmetic with python-flint on a staged copy of the public `certificates.zip`, 98 s).

- `rank_Q(B) = 220`, certified: a nonzero 220-minor modulo a prime, and 42 independent integer rows `ell` with `ell·B = 0` exactly.
- `rank_Q[B | lifts] = 230`, exact (flint). The eleven lifts add rank 10. The stored 42×11 matrix of the release equals `ell·G·upper` exactly.
- **The left kernel of `D(J)` on the 262 tests has dimension 32.** An exact basis is in `checks/fixture-detector.json`, as coefficients on the 42 rows `ell`.
- The released row `a` lies in this kernel, and `a(P)` reproduces the released 1328-digit integer, 950 modulo 1009.
- All 32 basis rows are nonzero on `P`. The rows that vanish on `P` form a 31-dimensional space.
- Each of the 32 basis rows has support 231 of the 262 tests. A subset of `n` tests carries `n − 230` conditions: in random samples, 200 subsets of 230 tests carried none, 200 subsets of 231 tests carried one each, and 100 subsets of 240 tests carried ten each (`fixture_subsets.py`, 26 s). So a single condition needs 231 components of `A`, and all 32 need the whole vector. *(checked on samples; not proved for all subsets.)*

Consequence: `A + b³P ∈ D(J)` is 32 linear conditions. 31 of them do not involve `b`; one fixes `b³`.

### (b) Timing — done, with stated limits

*(checked: measured; not a physical value.)* `checks/timing_one_term.py`, `timing_moment_method.py`, `timing_moment_profile.py`.

- Object: one labelled oriented term of shape (1,6,6), five vertices `γ∂γ∂γ` and seven `μ²∂γ`, on the released momenta. The vertex tensors are my unnormalized reading of the cubic vertices; the polarizations are generic integers, not a released test row. The number has no physical meaning; it is nonzero.
- For every graph of this sector the numerator has degree 8 in the internal momenta, not 17. *(proved by counting vertex types.)*
- Brute force (exact quadrature, one prime, numpy): **46 s**, 2.4 million numerator evaluations at 19 μs each. The quadrature reproduces the scalar moment 1/633600 of the strategy memo.
- Analytic-moment method (coefficient table of the numerator, moment generating functions of the path averages, exact Dirichlet moments): **0.14–0.17 s** over repeated calls, same value modulo the prime. In a profiled call of 139 ms, 83 ms is the coefficient table of the numerator, which depends on the polarizations, and 54 ms is work that depends only on the momenta or can be arranged so. I use 0.14 s below.

### (a) Dictionary test — work order

- **Inputs** (public release, read-only): `D9.md` §§3–4 as above; inside `order-three-code/certificates.zip`, the packet `certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip` with `d9-fixed-inputs.json.gz` (test labels, `binary_matrix` 262×787, `relative_columns_numerator` 262×419), `d9-local-graphs.txt`, `d9-ordinary-cubic-frames.bin`, `d9-upper-attachments.bin` and the readers in `research-checkout/`; `1-papers/src/order-three/sewing.tex` for the waves; arXiv:2111.03049 §§1.2–1.3 and 2.2.1.
- **Computation.** (1) Write the binary bracket of `E(5,10)` on Fourier modes: vector fields `x e^{h·z}` with `x(h)=0`, closed two-forms `h∧a e^{h·z}`. (2) Form its full cyclic attachment to a nine-leg cochain, 45 pair mergers. (3) Evaluate it on each of the 787 local graph coordinates and each of the 262 tests, in the charged-trace convention of `D9.md`.
- **Comparison.** With `binary_matrix`, entry by entry, allowing two constants: one overall and the ratio `u/g`.
- **Pass:** two nonzero constants make all 206,194 entries agree exactly. The ratio `u/g` then fixes the coupling of `γ∂γ∂γ` relative to `μ²∂γ`. **Fail:** no such constants; this is kill criterion K1.
- **Second part.** Evaluate track D's candidate `γ∧c₄(∂∂μ)` on five extremal states and compare with the released unit quintic in its block with one three-form. Pass: proportional; the constant is the normalization of `b`.
- **Cost.** Minutes of CPU; one to two agent-days, mostly for the binary formats.

## 3. Stages, forecasts and approval

Inventory: 11,796,480 labelled oriented terms on the fixture *(reported: strategy memo; not recounted)*; 262 rows, of which 231 are needed for one condition and all for the 32.

| Stage | Content | CPU | Kill point |
|---|---|---|---|
| S0 | dictionary test (work order above) | minutes | K1 |
| S1 | compiled engine for all shapes and patterns, validated against the brute-force reference and the R × C² control (P4) | under 1 hour | mismatch with a reference |
| S2 | true vertices and released polarizations on a sample of 10⁵ terms; soft-leg test of π2 | under 1 day | projected full cost above 10⁹ s after reductions; or π2 fails without a computable correction |
| S3 | full 262-vector, one prime | see below | — |
| S4 | 32 kernel rows on `A`, comparison with `P`; one prime gives the 31 proportionality conditions | seconds | — |
| S5 | further primes for the rational value of `c` | 2–4 times S3 | — |

**S3 is the first stage that needs Urs's approval.** Forecasts for S3, per prime:

| Assumption | CPU-seconds | Basis |
|---|---|---|
| brute force | 1.4×10¹¹ | measured kernel × inventory × 262 |
| analytic moments, numpy, nothing shared | 4.2×10⁸ | measured kernel × inventory × 262 |
| plus tables shared across rows | 2.6×10⁸ | measured profile |
| plus compiled kernel | 3–5×10⁷ | forecast: factor 5–10, not measured |
| plus summation over orderings factorized by path | 2×10⁵–5×10⁶ | forecast: factor 10–200 from an operation count; not implemented |
| plus automorphisms | divide by 2–4 | forecast |

- Plausible: compiled kernel; sharing across rows; automorphisms of the theta graph.
- Speculative: the factorization over orderings. The numerator is a sum of 1,200 products of a path-2 factor and a path-3 factor, and the moment table is bilinear in the two generating functions, so the sum over the orderings on each path can in principle be done separately. I have not derived the memory-safe form.
- **Under about 1 CPU-day** (8.6×10⁴ CPU-s) needs a total factor of about 5,000 from the measured figure, that is, all of the above at the favourable end. I would not plan on it. My central forecast for S3 is 10²–10³ CPU-hours per prime.

## 4. Decisiveness map

| | Best realistic outcome | Premises |
|---|---|---|
| P1 | (i) excludes cancellation, if `A ≢ −b³P` modulo `D(J)`; otherwise (iii) | π0–π3 for (i); a pass sharpens only |
| P2 | (iii); it turns P1's outcome from a statement about the twisted model into a statement about `[Â₂]` | — |
| P3 | (iii); tells whether the twisted answer is one number | π1 |
| P4 | (iii); validates the engine | none |
| P5 | (iii); explains 3/10 and fixes the normalization of `b` | none for the classical statement |

- **Time-to-(i), conditional on π0 and π3 as stated premises:** three to six weeks. S0–S2 take two to three agent-weeks; S3 takes 10²–10³ CPU-hours; a written argument for π3 with all hypotheses listed takes one to three agent-weeks in parallel. *(forecast.)*
- **Time-to-(i) without premises:** I cannot forecast it. It needs a proof of Conjecture 0.1 and of the transport statement, neither of which exists in the literature I read.
- **Path to (ii):** none in this formulation. Establishing cancellation needs exactness of `Â₂ + b³O` in the physical complex. From the twist this would follow only with a classical theorem that τ is injective on the relevant ghost-one cohomology at weight 18, for example that this cohomology is spanned by `[O]`. The draft's seven-field bounds (up to 542) show how far that is.

## 5. Consistency with paper 3 and the literature

### (a) "No lower calibration"

It holds only inside the twisted complex, for the holomorphic-gauge representative `A`. It says nothing about the representative `Â₂` of a covariant matched scheme, which in general has components at seven to nine fields; the two differ by exact terms and by the transport of π3. It is compatible with the draft's class equation and is not a statement in the draft's category. The matching of the nonlocal one-loop functional is exactly what premises 1 and 4 of (a) have to carry across. My wording in §1.3 of the report was too loose and is revised.

### (b) Further literature; ultraviolet finiteness

- Read in addition *(fetched summaries or abstracts)*: Budzik–Gaiotto–Kulp–Wu–Yu arXiv:2207.14321 (two-loop Laman integrals for holomorphic theories on C², §§4.5–4.7); Gaiotto–Kulp–Wu arXiv:2403.13049; Wang arXiv:2401.08113 (finiteness on C^d; anomaly integrals and Laman graphs, §4.2); Budzik–Kulp arXiv:2512.07771; Elliott–Safronov–Williams arXiv:2002.10517; Costello arXiv:1111.4234.
- I found no two-loop anomaly computation for a theory with one topological direction. Wang–Williams state the expectation of a two-loop anomaly for Chern–Simons theory on R × C² and do not compute it.
- **Finiteness.** Wang–Williams, Theorem 1.1: perturbative renormalization of a topological-holomorphic theory on R^{d'} × C^d is ultraviolet finite to all orders; Proposition 3.23: odd-loop anomalies vanish for `d' = 1`; §3.3.2: anomaly integrals vanish unless the graph is Laman. *(reported: abstract, introduction and fetched summary.)* Their class has the kinetic term `∂̄ + d`, a graded field space and interactions that are at least cubic. The twisted supergravity model has in addition the quadratic term `β∂_Ωμ`, only a Z/2 grading and a non-polynomial dependence on `ν`. For this model the literature proves finiteness and absence of anomalies **at one loop only** (arXiv:2111.03049, Theorem 1.4).
- My reading: the term `β∂_Ωμ` commutes with the gauge-fixing operator, so the propagator is unchanged and pairs only `μ` with `γ` and `ν` with `β`; a `ν` leg can then never be internal, and the ten-leg graphs with external `μ`, `γ` are those of a theory in the Wang–Williams class. *(heuristic; the strategy memo makes the same remark.)* So finiteness at two loops is plausible for the model and not stated in the literature. The report is revised accordingly.

## Changes to the report

Logged under "Revisions" in `STRATEGY-REPORT.md` (R1–R6):

1. "31–42 conditions" becomes 32, exact.
2. The forecast for P1 is restated with the measured kernel; the unoptimized figure is about ten times above my earlier upper end.
3. The premise chain π0–π3 replaces "(τ1), (τ2)"; a pass is stated as a necessary condition only.
4. "No lower calibration" is restricted to the twisted complex.
5. "Ultraviolet finite" is restricted to what the literature proves.
6. The support for the dictionary from `D9.md` is added.

The ranking of the proposals is unchanged.

## Files added in this round

- `checks/fixture_detector.py`, `.out`, `fixture-detector.json`
- `checks/fixture_lifts_modp.py`, `.out`
- `checks/fixture_exact_flint.py`, `.out`
- `checks/fixture_subsets.py`, `.out`
- `checks/timing_one_term.py`, `.out`
- `checks/timing_moment_method.py`, `.out`
- `checks/timing_moment_profile.py`, `.out`
