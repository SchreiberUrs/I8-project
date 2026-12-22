# THEORY-D2: P_int for the plane prescription, and the twisted image of S1

Track D, INSTR-D-0002, 20 Nov 2026. Working note behind REPORT-D-0002. Status labels: **proved** (argument written out here), **checked** (exact computation, script and hash given), **input** (assumed from another track or the literature), **literature** (read in the source, metadata only), **recall** (from memory, not re-verified), **heuristic**, **open**.

Notation as in THEORY-D1:
- H is the momentum plane, with m = dim H ≤ 9.
- W = H^⊥ has dimension N = 11 − m.
- The plane ("GR", = S3 two-normal) prescription weights an L-loop integrand by [det Gram(P_W l_1, …, P_W l_L)]^(−ε).
- All tensor and spinor algebra is strictly eleven-dimensional.
- The "ambient" prescription uses strict eleven-dimensional Wick contractions (δ with trace 11) with a D = 11 − 2ε dimensional scalar measure. In moment form: ⟨l_i l_j⟩ = δ_ij l²/D.

## Part 1. P_int reduces to the strict classical master equation (plane prescription, N ≥ 2)

**Lemma P (proved, argument level).** Let S be the strict eleven-dimensional gauge-fixed CJS BV action with sources K for the BRST variations, extended by a constant commuting SUSY ghost ξ. Assume:

> (i) **input:** the classical master equation (S, S) = 0 holds identically in eleven dimensions, as a polynomial identity of local functionals.

Then for every graph sum entering an on-shell Ward identity of rigid supersymmetry (linear in ξ, at K = 0) or of BRST decoupling, with all external momenta in H and N ≥ 2:

> the strict integrand satisfies the identity up to (a) unimodular relabelling of loop momenta, (b) shifts of loop momenta by external momenta, and (c) integrands that are scaleless in at least one loop momentum.

Consequently the plane-regularized identity holds **identically in ε**. This is P_int for the plane prescription.

**Argument.** We follow the diagrammatic proof of Slavnov–Taylor identities by pinch cancellation ('t Hooft–Veltman combinatorics, BV form). Each of the five failure channels named in INSTR-D-0002 is settled in turn.

1. **Algebraic core (input (i)).**
   - Contracting a vertex with the BRST/SUSY variation of one of its legs gives, by (i), a sum of two kinds of term:
     - (inverse propagator) × (vertex with that leg removed);
     - contact terms with the next-higher vertex.
   - This is a pointwise identity of eleven-dimensional polynomials in momenta, gamma matrices and polarizations.
   - The plane prescription changes no vertex, no propagator and no tensor algebra. It only multiplies the integrated graph by a scalar weight. So every such identity is used exactly as in eleven dimensions. There is no evanescent algebra and no Fierz or γ-matrix continuation.

2. **Propagator cancellation is pointwise (proved).**
   - The pinch terms need K(p)·S(p) = 1 inside the loop integral. In the plane prescription this holds pointwise, because the prescription is a genuine weighted integral over R^11 of the strict integrand.
   - At the level of moments this reads ⟨l·l⟩_strict = Σ_{a∈H}⟨l_a²⟩ + Σ_{i∈W}⟨l_i²⟩ = [(11 − N) + (N − 2ε)]·l²/D = l².
   - In the ambient prescription the same moment is (11/D)·l² ≠ l². This mismatch is the source of the ambient failure, at O(ε) per cancelled propagator.

3. **Relabelling and shifts (proved in THEORY-D1, Lemma 1).**
   - The pinch terms of graph G cancel against contact terms of graph G′ after a relabelling of loop momenta, which is a unimodular change of basis, and after shifts by external momenta.
   - det Gram(P_W l_1, …) is invariant under unimodular relabelling.
   - It is also invariant under shifts by vectors of H, because P_W k = 0.

4. **Measure, Jacobian and ΔS terms (proved).**
   - The quantum master equation term ΔS, the BRST Jacobian Str δ(sφ)/δφ, and field-dependent measure factors are all δ^(11)(0) times local polynomials.
   - Inside a graph they appear as a loop momentum l_j carried by no propagator. For fixed other momenta, det Gram is homogeneous of degree 2 in l_j: Gram(…, λ l_j, …) = λ²·Gram(…), because it is quadratic in each argument.
   - So the l_j integral is scaleless and vanishes, as in dimensional regularization. This includes subloop insertions at two loops.
   - This step needs N ≥ L. For N = 1 at two loops the coupled weight is identically zero and the prescription does not exist (THEORY-D1).

5. **Open algebra / antifield-quadratic terms (proved).**
   - The terms ½ K K E(φ) of the BV action are quadratic in the sources.
   - In the Slavnov–Taylor identity (Γ, Γ) = 2∫ δΓ/δφ · δΓ/δK at K = 0, they contribute only through δΓ/δK ∝ K, which vanishes.
   - For rigid supersymmetry their ξ-dependent parts are O(ξ²), so they are absent from identities linear in ξ.
   - After gauge fixing, the antighost-dependent quartic vertices that these terms induce are ordinary vertices of S. They are covered by step 1 and need no separate treatment.

6. **External legs (proved via THEORY-D1, Lemma 2).**
   - Self-energy insertions on on-shell massless external legs (p ∈ H complex null, p² = 0) are scaleless. Scalar plane integrals equal dimensional-regularization integrals as functions of the external invariants, and with p² = 0 there is no scale.
   - LSZ polarizations are strict eleven-dimensional and satisfy the strict linearized equations of motion.

**Corollary P.** Under the plane prescription with N ≥ 2, P_int holds for CJS once the strict master equation (i) holds. No failure channel remains among those listed in INSTR-D-0002 (measure, open-algebra/antifield term, Jacobian, non-scaleless remainder).
- **Ambient, by contrast:** step 2 fails at O(ε) per cancelled propagator. At one loop in odd D this gives an O(ε) violation, since no poles are present. At two loops, O(ε) × (1/ε subdivergence) gives finite local violations, as in the QED_3 calibration of D-0001.
- **Status:** proved at argument level. It is not machine-checked as a general theorem. The checks below test steps 1–3 and 6 exactly in a genuine CJS sector at one loop. D-0001's QED_3 test exercised steps 2–4 at two loops, in a toy model.

## Part 2. Exact check in the CJS gravitino sector (checked)

**Quantity.** The graviton self-energy Σ^{αβ,γδ}(k) from the strict eleven-dimensional gravitino loop.
- Action: the Rarita–Schwinger action with symmetric vielbein e = 1 + H/2 and spin connection ω_{ν ab} = ½(k_b H_{νa} − k_a H_{νb}) at linear order, plus a background-covariant gauge-fixing term ξ ψ̄_μ Γ^μ Γ^ν D_ν(Γ^ρ ψ_ρ).
- At ξ = −9/4 the propagator is S = [Γ_ρ p̸ Γ_σ + 9 p̸ δ_ρσ − 2(p_ρ Γ_σ + Γ_ρ p_σ)]/(9p²). This is verified exactly: K(p)·S9(p) = 9p²·1.
- Clifford algebra: 32 × 32 matrices with tr 1 = 32.
- The vertex has determinant, curved-gamma, spin-connection and gauge-fixing pieces, with a genuine rank-4 loop-tensor numerator.

**Ward identity.**
- The gauge-fixed gravitino sector is background-diffeomorphism and local-Lorentz covariant.
- Tadpoles (the seagull vertex and the BRST variation of the background field) are scaleless.
- Hence Σ(H₁ = k⊗ζ + ζ⊗k, H₂) = 0 for every ζ and H₂.

**Method.**
- Feynman parameter x; loop shift by x k, with k ∈ H.
- Exact coefficient extraction of the degree-4 loop polynomial: evaluation modulo four primes p ≡ 1 (mod 4) with i ↦ √−1 (mod p), CRT to Z, and stability checked against three primes.
- Interpolation in x; then Γ-function assembly, exact in ε.
- Modular arithmetic is used only to recover integers whose size is bounded and checked. The implication: if the CRT image is stable, it is the integer.

Results are in REPORT-D-0002 §D2.1, with scripts and hashes.

## Part 3. Twisted image of S1 (D2.2)

Facts read in Raghavendran–Saberi–Williams, arXiv:2111.03049v1 (**literature**; PDF supplied by Urs, sha256 4c134b7b…; metadata only):
- Fields: β ∈ Ω^{0,•}(X; S) (odd), γ ∈ Ω^{1,•}(X; S) (even), μ ∈ PV^{1,•}(X; S) (odd), ν ∈ PV^{0,•}(X; S) (even), on a Calabi–Yau fivefold X times a real one-manifold S.
- Action: S_BF + gJ with J = (1/6)∫ γ ∧ ∂γ ∧ ∂γ (Thm 1.1). J is the twisted image of C∧G∧G.
- The Z-grading is broken to Z/2 by J: deg J = ±6 in the BF grading (§1.3.2). There is no R-symmetry to regrade.
- Thm 1.4: there is a gauge fixing for which the one-loop quantization on C^5 × R is finite and anomaly-free (from GRW21). Higher loops are left to future work.
- The paper refers to Costello's argument that the Ω-background localizes the theory to a five-dimensional theory with an essentially unique perturbative quantization.
- R⁴ and C∧I₈ are not discussed.

**3.1 Candidate image (derived here; the normalization is open).**
- Under the minimal twist, the metric sector maps to μ, a divergence-free (0,•) vector field. Its 1-jet A = ∂μ (the Jacobian, sl(5)-valued since div μ = 0) plays the role of the connection, and ∂A plays the role of the curvature. The C-field maps to γ.
- On an SU(5) structure (c₁ = 0): p₁ = −2c₂ and p₂ = c₂² + 2c₄. Hence

  I₈ = (1/48)(p₂ − p₁²/4) = (1/48)(c₂² + 2c₄ − c₂²) = c₄/24  (**proved**: Chern-class algebra).

- The natural leading term of tw(S₁) is therefore

  tw(S₁) ⊃ (b/24) ∫ γ ∧ c₄(∂A),  A = ∂μ.

  This is quintic (one γ, four μ) with eight holomorphic derivatives. It is a (5,•)-form, so it needs no Ω.
- **Open:** the precise image and its normalization need the physical-to-twisted field map, discussed by Hahner–Paquette–Raghavendran (arXiv:2506.02246, SIGMA 21 (2025) 100; abstract read only).

**3.2 Selection rules do not kill it (checked by counting).**
- Z/2 parity: even. ✓
- Holomorphic scaling: net lower minus upper holomorphic indices is 1 + 4·(2 − 1) = 5, the same as J (1 + 2 + 2) and S_BF. ✓
- BF Z-degree:
  - The BF pairing fixes the base degree of μ at −1, with components μ^{1,i;j} in degree −1 + i + j and γ^{1,i;j} in degree −4 + i + j.
  - deg tw(S₁) = −4 − 4 + 6 = −2, while deg J = −12 + 6 = −6.
  - Since J already breaks Z to Z/2 and no compensating U(1) exists, this gives no selection rule.
  - Proof of the last claim: charges (a, b) on (β, γ) and (μ, ν) must satisfy a + b = 0 (BF pairing) and a + 2b = 0 (the γ∨[μ, μ] term), so a = b = 0.

**3.3 D-term argument does not apply (recall).**
- A full-superspace integral is Q-exact for every supercharge, so its twisted image would vanish automatically.
- The eleven-dimensional R⁴ invariant is believed to be BPS-protected, not a full-superspace D-term. This parallels type IIB, where R⁴, D⁴R⁴ and D⁶R⁴ are protected and D-terms start higher.
- So no general argument forces tw(S₁) to be exact. **Recall; not re-verified here.**

**3.4 Ten-dimensional precedents point to non-exact images of X₈-type couplings (literature, by abstract and secondary text).**
- Costello–Li, arXiv:1905.09269: in complex dimension 5, type I Kodaira–Spencer theory can be coupled consistently at the quantum level only to SO(32) holomorphic Chern–Simons theory. The one-loop anomaly is cancelled by a twisted Green–Schwarz mechanism.
- Ashmore–Murgas Ibarra–Strickland-Constable–Svanes, arXiv:2507.06003 (JHEP 03 (2026) 152): a holomorphic ten-dimensional supergravity, conjectured to be the SU(5) twist of 10D N = 1 supergravity with Yang–Mills, whose anomaly factorizes as in SO(32) and E8 × E8, with Green–Schwarz cancellation.
- In both, the twisted image of a B∧X₈-type coupling does a non-trivial job: it cancels an anomaly class that is not zero. So it is not exact.
- Caveat: those couplings have gauge parts. The eleven-dimensional c₄ is purely gravitational.

**3.5 Costello's Ω-background bound (literature: 1610.04144, §9, via a targeted read of the PDF text).**
- For the five-dimensional theory on C² × R there are no anomalies. At each order, the deformations are two independent terms that "can be absorbed by a change of coordinates in ε and δ".
- **Inferred:** in the Ω-background, the image of S₁ is at most a reparametrization of the two couplings. Route 2 run through Costello's five-dimensional theory can therefore only see b through a coupling map. That needs an independent normalization of δ, such as M2 Koszul-duality matching.

**3.6 What decides it (open).**
- The question is whether the class of (b/24)∫ γ ∧ c₄(∂∂μ) + (nonlinear completion) vanishes in the even local cohomology of S_BF + gJ.
- By descent this is a Gelfand–Fuks problem: degree-11 cohomology of the jet L∞ algebra at the origin of C^5 × R, i.e. divergence-free formal vector fields acting on the formal β, γ, ν modules, in the component linear in γ.
- Two facts bear on it:
  - H^q(W_n) = 0 for 0 < q ≤ 2n (**recall**, Gelfand–Fuks). So the Chern–Weil form c₄ is a coboundary in C^*(W_5) with trivial coefficients.
  - With γ-coefficients that conclusion does not transfer. The module of formal one-forms has non-trivial cohomology in E-weight 0.
- So the cheap argument "c₄ is exact in Gelfand–Fuks" does **not** settle tw(S₁). This is the computation a successor must do, or the twisted M5 anomaly-inflow literature must supply.

---

## Erratum (20 Nov 2026, track D, after AUDIT-premises.md; INSTR-D-0004 D4.2). Original text above is kept unchanged.

- **E1 (Part 1, step 2, "pointwise, because the plane prescription is a genuine weighted integral").**
  - At N = 2, with an overall pole, no ε exists at which the weighted integral converges (see the THEORY-D1 erratum).
  - Step 2 holds instead as the exact polynomial-in-ν identity G_P[p_e² F] = −∂_{α_e} G_P[F] (edge collapse) in the Schwinger–Wishart definition, checked independently by audit IP3.
  - The ambient defect is exactly +εΩ_e G_A[F].
- **C3 (step 5).**
  - Step 5 yields the **on-shell** Ward identities (K = 0).
  - The source-dependent plane Slavnov–Taylor identity used by S3 is a different statement: (S_H, Γ^P_2) + ½(Γ^P_1, Γ^P_1) = O(ε). It is supplied by B20-source-ward from the same input (i).
- **C3′ (end of Part 1).** "D-0001's QED_3 test exercised steps 2–4 at two loops" should read "steps 2–3". The fermions are massive, so no scaleless subloop occurs.
- **Step 4 status.** Correct as the flat-measure convention: δ(0) terms and polynomial tadpoles are zero.
