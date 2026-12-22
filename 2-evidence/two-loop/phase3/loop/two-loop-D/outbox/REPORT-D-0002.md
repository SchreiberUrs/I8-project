# REPORT-D-0002 — P_int tested on CJS; Route-2 kill test

Track D (Claude worker), 20 Nov 2026. Instruction: INSTR-D-0002 (issued 09:55Z). Plan note: NOTE-D-0002-1 (09:58Z).

## Verdicts (first)

**D2.1 (P_int on CJS): passed where tested. The plane prescription keeps the CJS Ward identity identically in ε. The ambient strict prescription breaks it at O(ε).**

1. **Proved, at argument level (THEORY-D2, Lemma P).** For the plane prescription with N ≥ 2, P_int follows from one input: the strict eleven-dimensional classical master equation (S, S) = 0 of the gauge-fixed CJS BV action. Each failure channel named in the instruction is closed:
   - **measure / Jacobian / ΔS:** these are δ(0) insertions. The coupled weight is homogeneous of degree −2ε in the free loop momentum, so they are scaleless.
   - **open-algebra / antifield terms:** these are quadratic in the sources, so they drop out of (Γ, Γ) at K = 0. Their rigid-SUSY parts are O(ξ²).
   - **relabelling and shifts:** det Gram(P_W l) is invariant under unimodular relabelling and under shifts by H.
   - **non-scaleless remainders:** none arise. Propagator cancellation K(p)S(p) = 1 holds **pointwise**, because the plane prescription is a genuine weighted integral of the strict integrand. In the plane, ⟨l·l⟩_strict = l²; in the ambient prescription it is (11/D)·l².

   The last bullet is the only step where the ambient prescription fails.
2. **Checked exactly in a genuine CJS sector.** The test is the graviton self-energy from the strict eleven-dimensional gravitino loop:
   - Rarita–Schwinger action with vielbein, spin connection and background-covariant Γ·ψ gauge fixing at ξ = −9/4;
   - 32 × 32 Clifford algebra;
   - rank-4 loop-tensor numerators.

   The Ward identity checked is background-diffeomorphism transversality, k_α Σ^{αβ,γδ}(k) = 0.

   Results, as ε-exact rational functions over Q:
   - **Plane, H = span(k), N = 10:** **identically 0** in 4 of 4 gauge cases.
   - **Ambient:** an O(ε) failure, for example 41472 ε(52ε + 49)/((ε − 6)(ε − 5)), which vanishes at ε → 0.
   - **Non-gauge control:** nonzero, and equal in both prescriptions at ε = 0.
   - **Plane, H = span(e₁, e₂), N = 9, k = e₁ + e₂:** identically 0 again (2 of 2 gauge cases). Here the control is genuinely ε-dependent.
   - **Mutation control** (spin-connection sign flipped): fails at ε = 0 in both prescriptions, so the test is sensitive to vertex errors.
3. **Not done: the five- or six-wave SUSY identity and the two-loop four-wave identity in CJS** (NOTE-D-0002-1).
   - Track A's `work/` has no general strict-CJS Feynman-rule engine.
   - The full cubic-to-quintic CJS rules with the reducible ghost tower are thousands of diagrams, beyond a 5-h budget.
   - The two-loop pinch mechanism was checked exactly in the D-0001 QED_3 calibration, a toy model, not CJS.
   - So the gap is: Lemma P is a proof sketch, and its machine checks are one-loop CJS (this report) plus two-loop toy (D-0001).

   **No failing term was found, and Lemma P predicts none at N ≥ 2.** The only remaining premise of P_int is input (i), the strict classical master equation. That is a property of the classical CJS BV action (Michishita; track A's A5 rules), not of the regulator.

**D2.2 (Route-2 kill test): (c) undecided. Not killed by any cheap argument; one restriction found.**
- The candidate minimal-twist image of the I₈ part of S₁ is (b/24)∫ γ ∧ c₄(∂∂μ). This uses I₈|_{SU(5)} = c₄/24, which is exact Chern-class algebra.
- It passes every grading selection rule available (Z/2 parity, holomorphic scaling). The Z-grading is broken by J, so it gives no rule.
- The general "D-terms are Q-exact" argument does not apply, because eleven-dimensional R⁴ is BPS-protected (recall).
- Ten-dimensional twisted precedents, the twisted Green–Schwarz mechanisms of Costello–Li and of Ashmore et al., show twisted X₈-type couplings that are **not** exact.
- Restriction: Costello's Ω-background theory has a unique quantization up to two coupling redefinitions. In that frame the image of S₁ can only appear as a reparametrization of (ε, δ). Route 2 through the five-dimensional theory therefore needs an independent normalization of the couplings.
- Deciding the minimal twist is a specific Gelfand–Fuks computation with coefficients; see successors.

---

## D2.1 details

### Lemma P (THEORY-D2 Part 1). Status: proved, argument level
Statement, the six steps and status labels are in `work/D2/THEORY-D2.md`. Two points matter for every S3-based measurement:
- (a) The plane prescription needs **no evanescent algebra**: no continued γ-matrices, no Fierz continuation, no continued traces. It multiplies the strict integrand by a scalar weight.
- (b) Its only structural requirements are unimodular invariance and H-shift invariance of the weight, and scalelessness. These are exactly what the Ward-identity proof uses.

The ambient strict prescription differs in one place: the strict trace δ^μ_μ = 11 against the D-dimensional scalar measure. That mismatch breaks propagator cancellation at O(ε).

### Exact check: gravitino-loop graviton self-energy. Status: checked
Setup:
- Euclidean; symmetric vielbein e = 1 + H/2.
- Vertex terms: determinant, three curved-Γ terms, spin connection ω_{νab} = ½(k_b H_{νa} − k_a H_{νb}), and the five corresponding gauge-fixing terms.
- Propagator S9(p)/(9p²) with S9 = Γ_ρ p̸ Γ_σ + 9 p̸ δ_ρσ − 2(p_ρ Γ_σ + Γ_ρ p_σ). The script asserts exactly K(p)S9(p) = 9p²·1 at ξ = −9/4.
- Gauge mode: H₁ = k⊗ζ + ζ⊗k with random integer ζ. H₂ is a random integer symmetric matrix.
- Quantity: Σ(H₁, H₂)/I_bubble, exact in ε. Common constants (1/81, 32⁻², loop normalization) are dropped.

Arithmetic and assembly:
- Coefficients of the degree-4 loop polynomial are exact integers. They are obtained modulo 4 primes ≡ 1 (mod 4) and combined by CRT, with stability against 3 primes asserted.
- The modular step is used only to recover bounded integers. Implication: a stable CRT image is the integer.
- Assembly: interpolation in the Feynman parameter, then Γ-function ratios, exact in ε. A float cross-check of individual integrand values gives magnitudes of about 10⁹ and real values, as expected.

| case | plane (H = span(e₁), N = 10) | ambient strict | ε → 0 |
|---|---|---|---|
| gauge 1 | **0** | 41472 ε(52ε+49)/((ε−6)(ε−5)) | 0 / 0 |
| gauge 2 | **0** | −663552 ε(4ε−77)/((ε−6)(ε−5)) | 0 / 0 |
| gauge 3 | **0** | 41472 ε(4ε−77)/((ε−6)(ε−5)) | 0 / 0 |
| gauge 4 | **0** | −41472 ε(44ε−1839)/((ε−6)(ε−5)) | 0 / 0 |
| non-gauge control | −103624704/5 | −9216(3ε²−8036ε+67464)/((ε−6)(ε−5)) | both −103624704/5 |
| **H = span(e₁, e₂), N = 9, k = e₁+e₂:** gauge 5 | **0** | 1327104 ε(4ε−77)/((ε−6)(ε−5)) | 0 / 0 |
| gauge 6 | **0** | −331776 ε(32ε+1339)/((ε−6)(ε−5)) | 0 / 0 |
| non-gauge control | −18432(2788ε²−29378ε+75339)/((ε−6)(ε−5)) | 18432(1056ε²−17891ε−75339)/((ε−6)(ε−5)) | both −18432·75339/30 |
| **mutation control** (spin-connection sign flipped; gauge mode; N = 10) | −182919168/5 | −27648(651ε²−12433ε+39696)/((ε−6)(ε−5)) | both −182919168/5 ≠ 0 |

Results by plane:
- **N = 10 and N = 9:** plane **identically zero for all ε** in 6 of 6 gauge cases. The ambient strict prescription fails at exactly O(ε), with a common factor ε/((ε − 6)(ε − 5)). The denominator (ε − 5)(ε − 6) = (D − 1)(D + 1)/4 comes from the Γ-ratio normalization. The non-gauge controls are nonzero.
- **Mutation:** with the spin-connection sign flipped, transversality fails already at ε = 0 in both prescriptions. So the zeros are not automatic: they test the vertex.

Reading:
- At ε = 0 both prescriptions satisfy transversality. That is expected, since one loop in odd D has no poles. It is also a nontrivial check that the vertex is correct; the mutation row shows the test is sensitive to a wrong vertex.
- The plane prescription keeps the identity **for every ε**. The ambient prescription violates it at O(ε). At one loop this violation vanishes in the limit.
  - At two loops the same O(ε) mismatch multiplies 1/ε subdivergences and leaves finite local violations. This is the QED_3 pattern of D-0001, not recomputed here for CJS.
- Why the plane control is ε-independent for N = 10: with dim H = 1 and k ∈ H, every transverse numerator reduces through l_W² = l² − l_k² to the scalar bubble with integer-trace coefficients, plus scaleless tadpoles. The ratio to the bubble is therefore a constant. This is consistent with Lemma P step 2.
  - With dim H = 2 (N = 9) the H-direction orthogonal to k is integrated exactly and brings in D, so the plane-2 rows test a non-trivial ε-dependence.

### Not done in D2.1, and why
- A one-loop five- or six-wave SUSY identity and a two-loop four-wave BRST/SUSY identity in full CJS (graviton, three-form and gravitino legs) would need the complete gauge-fixed rules, including the three-form ghost tower and the higher vertices. That is not feasible in the budget (NOTE-D-0002-1).
- Lemma P reduces both identities, for the plane prescription, to input (i) plus properties of the weight that are checked here at one loop and in D-0001 at two loops.

## D2.2 details (THEORY-D2 Part 3)
Source read: Raghavendran–Saberi–Williams, "Twisted eleven-dimensional supergravity", arXiv:2111.03049v1 (Comm. Math. Phys. 402 (2023) 1103). PDF supplied by Urs, sha256 4c134b7b7372d15318b1593bd5bf6ad6c1ff9a28f18ac83e3f6902bf4a54468e. Metadata only.

Labelled claims:

1. **Literature.** The twisted theory is S_BF + gJ, with J = (1/6)∫ γ∂γ∂γ the twist of C∧G∧G.
   - The fields are β, γ, μ, ν.
   - The one-loop quantization is finite and anomaly-free (Thm 1.4). Higher loops are open.
   - R⁴ and C∧I₈ are not discussed.
2. **Proved.** I₈ restricted to an SU(5) structure is c₄/24, because with c₁ = 0, p₂ − p₁²/4 = 2c₄.
   - **Derived:** the natural leading image is tw(S₁) ⊃ (b/24)∫ γ ∧ c₄(∂A) with A = ∂μ. It is quintic, carries eight holomorphic derivatives, and is a (5,•)-form.
   - **Open:** the exact image and normalization need the physical-to-twisted field map (Hahner–Paquette–Raghavendran, arXiv:2506.02246, SIGMA 21 (2025) 100; abstract only).
3. **Checked by counting.** The candidate is Z/2-even and has the same holomorphic scaling weight as J and S_BF.
   - Its BF Z-degree is −2, against −6 for J.
   - The Z-grading is broken by J and cannot be restored by any U(1) acting on the field multiplets: the BF pairing forces a + b = 0 and the γ∨[μ, μ] term forces a + 2b = 0.
   - So no selection rule kills it.
4. **Recall, not verified.** Eleven-dimensional R⁴ is BPS-protected, not a full-superspace D-term, so the argument that D-terms are Q-exact for every supercharge does not apply.
5. **Literature (abstracts and secondary text).** In ten dimensions the twisted images of B∧X₈-type couplings are not exact: they cancel nonzero one-loop anomalies.
   - Costello–Li, arXiv:1905.09269 (type I Kodaira–Spencer theory coupled to holomorphic Chern–Simons theory, consistent only for SO(32)).
   - Ashmore–Murgas Ibarra–Strickland-Constable–Svanes, arXiv:2507.06003 (JHEP 03 (2026) 152).
   - Caveat: those couplings have gauge parts, whereas the eleven-dimensional c₄ is purely gravitational.
6. **Literature (Costello, arXiv:1610.04144, §9, read through a targeted text extraction).** On C² the five-dimensional Ω-background theory has no anomalies. At each order there are two deformation terms, absorbable into the couplings ε and δ.
   - **Inferred:** the Ω-background image of S₁ is at most a coupling reparametrization.
7. **Open, the decisive computation.** Decide whether (b/24)∫ γ ∧ c₄(∂∂μ) plus its nonlinear completion vanishes in the even local cohomology of S_BF + gJ.
   - By descent this is degree-11 Gelfand–Fuks cohomology of the jet L∞ algebra: divergence-free formal vector fields on C⁵ acting on the formal β, γ, ν modules, in the component linear in γ.
   - H^q(W₅) = 0 for 0 < q ≤ 10 (recall) makes c₄ a coboundary only with **trivial** coefficients. With γ-coefficients it does not, so the cheap argument fails.

## Successors
- **D3.1 (D2.1 continuation; needs track A).** Machine-check input (i) on the A5 action: verify (S, S) = 0 symbolically to the order used in the S3 measurements, cubic and quartic, including the antifield-quadratic terms. Lemma P makes this the only open premise of P_int for the plane prescription.
- **D3.2.** A two-loop CJS check of step 4 (scaleless δ(0) subloops under the **coupled** weight). Cheapest instance: the two-loop gravitino-sector contribution to the graviton two-point function at a single external momentum, plane versus ambient. G-functions are exact.
- **D3.3 (D2.2 continuation).** Compute the class in item 7 using Fuks's tables for W_n with tensor-field coefficients, or find it in the twisted M5 anomaly-inflow literature. Urs could supply PDFs of:
  - Costello, arXiv:1610.04144, §9 and §11;
  - Hahner–Paquette–Raghavendran, arXiv:2506.02246, the field-map section;
  - Elliott–Williams, "Holomorphic Poisson field theories" (arXiv:2008.02302), for the Gelfand–Fuks anomaly technology in twisted supergravity.

  If the class is nonzero, Route 2 survives and becomes "compute b as an obstruction coefficient in the twisted theory". If it is zero, Route 2 is dead in the minimal twist.

## Files (all in `two-loop-D/work/D2/`) and hashes
`work/D2/SHA256SUMS.txt` lists them; `sha256sum -c` passes on the device.

| file | role | sha256 |
|---|---|---|
| cliff11.py | Euclidean 11D Clifford algebra (32×32, integer entries) | e5f38e3a19d13e1f720e3f075b3bf5b1cc7dadf2f2a8511771a5da34cd342f07 |
| grav_rs_loop.py | main test (N = 10; 4 gauge cases + control) | d6e79e939d52535420eb1f8352f5c93a2d57a14e829e09ae13bc60b7dd5967ed |
| grav_rs_loop.out | results (result sha256 printed: 6fc68843001122456c24ddd80b16eac9155b55a0e118ba724d25d955db07779a) | 653cd6989293bb29c7417802667f07ce944d188a33220bca8ba0a7116cf18588 |
| grav_rs_loop.log | run log | e13ad25a93886a53003bb54d5555f6b98b2cc121349d0376023915d10f831581 |
| grav_rs_plane2.py | N = 9 variant + mutation control | 0b4f06094b3059c60d605484c4a7200c1241eaa02175ccb5e59ee147d17f59c5 |
| grav_rs_plane2.out | results (result sha256 printed: e0e0b2df3f815abb822351fc21128c745d70e75b13b75cf653bff0279612753b) | c7f494cd3ce686b6df2bdbf09ec4662cf66fc54e780cdbdb7c876f41decaad6d |
| grav_rs_plane2.log | run log | dc59926d128e4c064c357243b44b211b1922fffb3c88466c6b7eaede5ae8fac9 |
| grav_rs_post.py | exact Γ cancellation → rational functions of ε | 450a360a98dd0d6079aaef1aac8d9befda999ab44ef398433bced8eb33831764 |
| grav_rs_post.log / grav_rs_post2.log | post-processed tables (post sha256 c427a4fe… / 5245446f…) | 8fe16489…8f9565 / 9d0de75e…b942be |
| THEORY-D2.md | Lemma P, test description, D2.2 analysis | 6600a8c2545c7104039506cf806b73c20ccfbf0b4d60b2e76e875243ab16039e |
| rs_prop.py, rs_gauge.py | exploratory float fits for ξ (no result depends on them) | 133b9022…, 33c9b707… |

**Replays done on the device:**
- `grav_rs_post.py` on both `.out` files reproduces the post hashes c427a4fe022eb4f5… and 5245446f180fa11d….
- The exact propagator identity K(p)S9(p) = 9p²·1 is re-verified on random integer momenta (about 4 s).
- The heavy modular runs were done once in the sandbox, as one process.
- A `__pycache__/` folder in work/D2 is a harmless by-product. Deleting is not enabled in this session.

Replays:
- Full replay, in a sandbox, about 12 + 13 min, one process:
  - `python3 grav_rs_loop.py 4`, which writes `grav_rs_loop.out` with result sha256 6fc68843…;
  - `python3 grav_rs_plane2.py`.
- Light replay, on the device: `python3 grav_rs_post.py grav_rs_loop.out` (sympy only). Its post sha256 should be c427a4fe….
- `rs_prop.py` and `rs_gauge.py` are exploratory float fits used to find ξ. No result depends on them; the propagator is asserted exactly in `grav_rs_loop.py`.
