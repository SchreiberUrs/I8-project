# REPORT-ck-smoothing

Author: theorist (Fable), working alone in a sandbox. Date: 2026-11-21. **Version 2** (after checking against the PDF of arXiv:1212.5175v2, supplied by Urs once version 1 was out). §8 lists the changes.
Answers `BRIEF-ck-smoothing.md` (S1–S4). Follow-up to `REPORT-ck-measure.md`.

Labels: **proved** (argument complete here, numerics only as a cross-check), **conditional** (holds under a stated assumption), **heuristic**, **not done**.
All statements of arXiv:1212.5175 used below have been checked against the PDF (text and page images). "(reader)" now marks only arXiv:1412.5983, which I still have through a paraphrasing reader.

---

## 0. Verdict

1. **The translation is an exact projection (proved; S1).** For pure f̄ the nine-dimensional linear space N(f̄) = {c̸ f̄} lies inside the pure-spinor cone. CK's λ′ of (3.5) is the unique point of the cone in λ + εf + N(f̄). I write λ′ = π_f̄(λ + εf). The projector of (3.4) is the projector onto T_λ along N(f̄). (3.4) as printed, coefficients included, reproduces this projector to 10⁻¹⁴, and the closed form I derived for R is CK's (C.9).

2. **Near the Cartan locus and at both apexes the body of the smoothing is bounded at fixed ε > 0 (conditional on a transversality assumption (T), checked numerically; S2).** For every operator without λ-derivatives, the f-average of the translated coefficient converges absolutely, also when λ sits on the Cartan locus or at λ = 0. The threshold is a singularity dist⁻ᵏ with k < 14 for the induced volume on the auxiliary cone; CK's own count gives 11. The coefficient functions of each single b₀, b₁, b₂, b₃, R₀, R₁, R₂ lie inside either threshold (k ≤ 7).

3. **Prediction for C (S4).** On the normal line λ(t) = e₀ + t e₇ with contour partner λ̄ = e₃₁ + t̄ e₂₄, the smoothed b₀ and R₀ are of order t⁰ t̄⁰ with a generically nonzero value at t = 0. Pointwise in f the pole moves to η′(t, s) = 0. Off the contour the f-average exists for b₀, R₀ but is not holomorphic in t.

4. **"By construction" does not follow (proved as a statement about the construction; whether the extra terms cancel is not done; S3).** Two gaps, neither at the Cartan locus:
   - (a) The BRST-covariant form (3.7) is not rational in the auxiliaries. The θ-translation it generates contains log((λf̄ + ε ff̄)/(λf̄)) with a nonzero coefficient. The conjugated operator is discontinuous across a real hypersurface in f-space, so Stokes in the auxiliary variables has a wall term.
   - (b) Each λ-derivative in the smoothed operator (b₁ᴺ, b₂, b₃, R₂) brings a factor P(λ, f̄) at the original point, with simple poles on the complex hypersurfaces H(f̄) = {λ : (λf̄)·(λγ_abλ)(f̄γ^{ab}f̄) = 0}. Every H(f̄) contains the Cartan locus. The f-average of such a pole is not λ-holomorphic, so r·∂_λ̄ acts where the formal argument assumes it does not.

5. **What remains of the admissibility question (S3).** At ε > 0 the Cartan face is no longer where CK's consistency is decided; it has moved to an auxiliary face (walls and H(f̄)). Until that face is settled, CK-with-(3.7) cannot be used as a Ward-preserving reference. E₀ stays the only fully specified scheme, and C's test decides admissibility within E₀. If the auxiliary face turns out to be clean, then CK at ε > 0 is ε-independent, satisfies the Cartan Ward identities, and C's datum equals minus the scheme difference CK − E₀ on exact words (§5.2).

6. **The auxiliary measure (conditional).** (3.6) as printed constrains g and ḡ (gγ^a f = ḡγ^a f̄ = 0), so each has 23 components; the Q-invariant measure is then the induced Kähler volume with a Gaussian, and each auxiliary set adds +46 to the joint-apex exponent. The paper does not write out [df][df̄][dg][dḡ]. It claims the limits of (2.26) for one smoothing, including ξ^x with x > −23, which agrees with +46. It also describes the new variables as having the same properties as the first set; track C's C3.1 took that literally (saturation f⁷g⁹, net exponent 0). The two readings give opposite answers on the joint apex; (3.6) supports the first.

---

## 1. Sources and what was computed

**Read (PDF, v2):** arXiv:1212.5175, §2.2.2 with (2.20)–(2.26), §2.3.2 with (2.29)–(2.31), §3.2 with (3.2)–(3.7), §3.2.1, §3.3, App. C with (C.1)–(C.17). From the project: the brief, `REPORT-C-0012`, `INSTR-C-0013`, `AUDIT-C-contour`, `REPORT-E-0001`, `REPORT-E-0002`.

**Computed (sandbox, §7):** Euclidean 11D Clifford algebra on ℂ³² (numerical, double precision); the projection π, the projector P, their singular loci; evaluation on C's normal line; flow residues; an exact toy on the quadric cone in ℂ⁴ (rational arithmetic, plus one Monte Carlo average).

**Sandbox conventions.** γ^a Hermitian, {γ^a, γ^b} = 2δ^{ab}; C with Cγ^aC⁻¹ = −(γ^a)ᵀ, Cᵀ = −C. Bilinears ⟨u,v⟩ = uᵀCv, (uγ^a v) = uᵀCγ^a v, N_ab(u) = uᵀCγ_aγ_b u for a ≠ b. The barred spinor with upper index is χ = C⁻¹ conj(f), so that (λf̄) = ⟨λ, χ⟩ = Σ λ^α conj(f^α). Fock basis from five qubits. In this basis e₀ is a Cartan spinor, conj(e₀) = e₃₁, and e₀ + t e_k is pure and non-Cartan exactly for k ∈ {7, 11, 13, 14, 19, 21, 22, 25, 26, 28} (ten directions, the normal space ∧²ℂ⁵). So C's line is available verbatim, up to the normalisation of η (C: η = 32ts; mine: |η| = 32|t|² on the contour, log S02).

---

## 2. S1 — the smoothing written out

### 2.1 What CK state (PDF)

- (3.2): O(λ, λ̄) ↦ ∫[df][df̄] e^{−ff̄} O(λ′, λ̄′), λ′ = e^{iεfW}λ, λ̄′ = e^{iεf̄W̄}λ̄, both pure. f and f̄ are constant pure spinors (App. C: f̄ an arbitrary non-vanishing pure reference spinor).
- (3.3): W_α = P^β_α ω_β, P = 1 − P_⊥, with P the identity on tangent vectors.
- (3.4): P = 1 − (1/4α)(γ_a f̄)(λγ^a) − (1/2αβ)(γ_a f̄)(λγ^{ai}λ)(f̄γ_{bi}f̄)(λγ^b) + (3/4αβ)(γ_[ij f̄)(f̄γ_kl] f̄)(λγ^{ij}λ)(λγ^{kl}), with α = (λf̄), β = (λγ_abλ)(f̄γ^{ab}f̄).
- (3.5) = (C.17): λ′ = ν − ½(γ_a f̄) R^a_b(ν, f̄)(νγ^bν), ν = λ + ε, where the paper's ε^α is a spinor shift (εf^α in my notation). W̄ by exchanging barred and unbarred.
- (3.6): gγ^a f = ḡγ^a f̄ = 0; [Q, f] = 0, {Q, ḡ} = 0, [Q, f̄] = ḡ, {Q, g} = f.
- (3.7): O ↦ ∫[df][df̄][dg][dḡ] e^{−{Q, f̄g}} e^{iε{Q, gW + f̄V}} O e^{−iε{Q, gW + f̄V}}, V = W̄ with ω̄ replaced by s (footnote 16). The displayed formula prints f̄V̄ in both exponents; the text defines V and writes {Q, gW + f̄V}. The inconsistency is in the paper. I use V.
- Q = λD + rω̄ (2.27); s is the conjugate of r (N̄ = λ̄ω̄ + rs). So {Q, f̄V} contains f̄W̄ and {Q, gW} contains fW, as the text says, and {Q, f̄g} contains ff̄ + gḡ.
- The weight e^{−{Q, f̄g}} is said to act as the regulator of type (3.1) for the new set (f, f̄, g, ḡ); the new variables are described as having the same properties as the first set. The measure [df][df̄][dg][dḡ] is not written out; the construction is attributed to arXiv:hep-th/0609012.
- (2.26) and the text before it: the Cartan locus has real codimension 14 and the [dZ] measure removes two powers of σ, hence [dZ] ∼ σ¹¹dσ; the measure's λ⁷ contains two factors (λγ^(2)λ), (2.23). Limits: ξ^x with x > −23, σ^y with y > −12.
- One smoothing covers the limits of (2.26), at most η^{−11/2}; it is repeated with new variables if needed; the new variables belong to one operator.
- For O = b, the construction "seems to provide" an invariant b-ghost with {Q, b} = □, and is called impractical for loops. After (C.16) CK note that no term blows up at (λγ_abλ) = 0. There is no discussion of the poles at α = 0 and β = 0, of the direction dependence at the Cartan locus, or of ε → 0.

### 2.2 Geometric form (proved; logs S01, S03, S06)

**G1.** For pure χ: χᵀCγ_aγ^bγ_dχ = 0 for all a, b, d. Reason: γ_aγ^bγ_d = γ_a{}^b{}_d + δ-terms × γ^(1); the three-form bilinear is antisymmetric and the vector bilinear vanishes by purity. Hence every c̸χ is pure, and N(χ) = {c̸χ} is a linear subspace of the cone. Its dimension is 9 for generic pure χ and 6 for Cartan χ (rank of the 32×11 matrix (γ_aχ); numerics).

**G2.** For any ν ∈ ℂ³² the condition that ν + c̸χ be pure is linear in c:

  (νγ^bν) + 2 K^b_a c^a = 0, K^b_a(ν, χ) = (ν γ^bγ_a χ) = α δ^b_a + A^b_a, α = ⟨ν, χ⟩, A^b_a = (νγ^b{}_aχ) antisymmetric.

K has rank 9; its right kernel is the null two-plane of χ (the image of N_ab(χ)); the system is solvable for generic ν (residual 10⁻¹³). The solution defines π_χ(ν) = ν + c̸χ, the unique point of the cone in ν + N(χ).

**G3.** K(ν + n, χ) = K(ν, χ) for n ∈ N(χ), by G1. Consequences: α is conserved, ⟨λ′, χ⟩ = ⟨λ, χ⟩ + ε⟨f, χ⟩; the inverse of F: λ ↦ π_χ(λ + εf) is λ′ ↦ π_χ(λ′ − εf).

**G4.** dπ_χ at ν is P(π_χ(ν), χ), the projector onto the tangent space at the image along N(χ). The variation with the direction is δλ′ = P(λ′, χ) c̸ δχ. Both checked by finite differences (10⁻⁹).

**G5.** The flow of the vector field f·P(λ, χ)·∂_λ over "time" ε equals π_χ(λ + εf). Checked by Runge–Kutta integration (10⁻¹⁵). This is (3.5).

**G6 (spectrum).** For pure λ, χ the matrix A/α has eigenvalues 0, ±1 (twice each), ±μ (three times each), μ² = 1 − β/(8α²). On the nine-dimensional quotient K has eigenvalues α, 2α, 2α, and α(1 + μ), α(1 − μ) three times each. So det′K ∝ α³β³, and

  P = 1 − (γ_aχ) R^a_b (λγ^b), R = 1/α − A/(2α²) − 4A(A − α)²/(α²β).

R is the cubic polynomial in A that inverts K off the kernel (unique modulo the minimal polynomial of A). This agrees with the geometric projector to 10⁻¹⁴ and with (3.4) = (C.16) as printed to 10⁻¹⁴ (a three-parameter fit returns 1/4, 1/2, −3/4). With α = 1 and x = β/8 it is CK's (C.9) term by term, R = 1 − ((1+x)/2x)M + (1/x)M² − (1/2x)M³ with M = A; the spectrum is their (C.7)–(C.8). tr P_⊥ = 9, as in (C.10)–(C.12). The paper prints x = β/(8α); that is not dimensionless, and β/(8α²) is meant (α is set to 1 right after). The numerics confirm β/(8α²).

**In C's notation.** With λ, λ̄ on the contour and f̄ = conj(f):

  λ′ = λ + εf − ε (γ_a f̄) [K(λ + εf, f̄)⁻¹]^a_b (λγ^b f),
  λ̄′ = conj(λ′) = λ̄ + εf̄ − ε (γ_a f) [K(λ̄ + εf̄, f)⁻¹]^a_b (λ̄γ^b f̄),
  r′ = P̄(λ̄′, f)(r + εḡ) (pull-back of the form r = dλ̄; uses G4 and Qf = 0, Qf̄ = ḡ),

where K⁻¹ means the solution of the linear system of G2 (any solution; the ambiguity is in the kernel and drops out). (νγ^bν) = 2ε(λγ^b f) for pure λ, f.

### 2.3 The BRST-completed form (3.7) (conditional on V for V̄ and on the measure; (3.6) confirmed)

With Q = λD + rω̄, so that [Q, ω_β] ∝ D_β,

  {Q, gW} = (f − g ḡ·∂_f̄) P(λ, f̄) ω ± g P(λ, f̄) D.

So (3.7) moves λ along f·P (plus a part bilinear in g, ḡ) and moves θ along g·P(λ, f̄). {Q, f̄V} moves λ̄ along f̄·P̄ and r so that r′ = Qλ̄′.

**Auxiliary measure.** g ∈ T_f, ḡ ∈ T̄_f̄ (23 components each). The pair (f, g) parametrises the odd tangent bundle of the cone, whose coordinate measure is canonical and Q-invariant; likewise (f̄, ḡ). The weight is exp(−ff̄ − ḡg). The fermionic integral is Gaussian for any sources, and leaves e^{−ff̄} times the induced Kähler volume: ρ⁴⁵dρ radially, ρ¹³dρ transverse to the auxiliary Cartan locus.

**Structure of the smoothed operator.** For O with coefficients a(λ, λ̄, r) and derivatives D, ∂_x, ∂_λ:

  O_ε = ∫dμ(f) [ a(λ′, λ̄′, r′) · (D + θ-shift·∂_x) · (∂_λ pushed forward by F) ] + terms from pairs (g, ḡ).

The "body" is the first term with g = ḡ = 0. Plain (3.2) is the body alone; it is not BRST-covariant, which is why (3.6)–(3.7) are introduced.

---

## 3. S2 — boundedness and integrability at fixed ε > 0

### 3.1 Geometry near the Cartan locus (proved; numerics S00)

At a Cartan spinor the rank of (γ_aλ) drops from 9 to 6, the Zariski tangent space has dimension 26 > 23: the cone is singular along the Cartan locus. The normal cone is the affine cone over Gr(2,5) ⊂ ℙ(∧²ℂ⁵): one radial coordinate t and six fibre directions. This is C's chart. N_ab(λ) is linear in the normal coordinate, η ∼ |t|² on the contour. The holomorphic volume is t⁴dt ∧ (fibre), the induced volume is |t|¹²d²t (σ¹³dσ, codimension 14 alone), and CK's count for [dZ] is σ¹¹dσ because that measure removes two powers of σ ((2.26) and the text before it).

### 3.2 Operators without λ-derivatives: b₀, b₁ᴰᴰ, R₀, R₁ (conditional on (T))

**Claim B.** Let a be a coefficient, singular only on the Cartan locus, |a| ≲ dist⁻ᵏ there, of non-positive degree in λ. Then a_ε(λ) = ∫dμ(f) a(λ′, λ̄′) converges absolutely for every λ on the contour, including Cartan λ and λ = 0, if k < 14 and the degree is above −46. It is bounded on compacts.

Argument. (i) F is analytic in the ambient ν = λ + εf away from the forward poles. (ii) Assumption **(T)**: f ↦ λ′ is a local diffeomorphism at almost every f, in particular near almost every point of the preimage of the Cartan locus. Then that preimage has real codimension 14 and |N(λ′)| vanishes linearly on it; dist⁻ᵏ is integrable for k < 14. Numerics: the real 46×46 Jacobian is nonzero and positive in 24 of 24 random samples (S02 item 6). (iii) λ on the Cartan locus, f → 0: λ′ → λ and |N(λ′)|/|f| → 1.51 along a sample ray (S05); the measure ρ⁴⁵dρ makes this harmless. (iv) λ = 0: λ′ = εf exactly (S05), so a ∼ (ε|f|)^{deg}. (v) Forward poles: §3.4.

Not proved: (T) on the critical set of the map. A critical set through the preimage of the Cartan locus could lower the threshold by a bounded amount; it cannot bring it near k = 1.

**Orders.** As functions b₀, R₀ have k = 1. With r-forms in an orthonormal coframe each r costs two more: b_p and R_p have k = 1 + 2p (CK's bookkeeping; Karlsson, arXiv:1412.5983, fn 15, reader). So k = 1, 3, 5, 7 for p = 0..3.

**Thresholds.** CK say one smoothing covers the limits of (2.26); they count the auxiliary integration like [dZ]: σ-order 11, which is their η^{−11/2}, and ξ^x with x > −23. With the induced Kähler volume the σ-order is 13 and the radial limit is the same (degree above −46 in |f|). The difference of two is the two powers of σ that [dZ] removes. Both are far above 7.

### 3.3 What "one smoothing handles at most η^{−11/2}" means for C's sectors (proved, given §3.2)

The bound concerns a group of operators translated by the same auxiliaries. Such a group keeps its joint singularity, moved to the translated locus; the f-average removes it iff the joint order is within the threshold.

In C's chart forms are expanded in ds and the fibre differentials, so the r-components are regular and the joint order is the holomorphic pole order a in t. Absolute convergence against t⁴dt · s⁶ds on the contour needs a < 12, i.e. a ≤ 11. This is the same statement.

- Single factors: a = 1 (b₀, R₀), 2 (b₁, b₂, b₃, R₁, R₂), 3 (T). One smoothing each is ample.
- Whole words: C's critical terms sit at t⁻⁵ before pinning, and total orders in the two-loop minimal sector (4 b₀, 3 b₁ᴰᴰ, eight R₁) reach the twenties before numerator zeros. One auxiliary set for a whole word is not enough in general.
- **Per-operator smoothing with fresh auxiliaries closes the gap**: each factor becomes bounded, the product is bounded, and the pinned numerator has no t⁻⁵ term. There is nothing left to pin. This holds for the body of words made of factors without λ-derivatives; the two-loop minimal sector m = 11 is of this kind.
- Equivalent picture at fixed generic auxiliaries: the singular loci of different factors are distinct translates of the Cartan locus; each carries a pole of order ≤ 3 < 5; k of them meet in codimension 7k.

### 3.4 The new singular loci (proved; numerics S02, S03)

**Forward loci**, where λ′ → ∞: (λ + εf)·f̄ = 0 and the β-type zero of det′K(λ + εf, f̄). There |λ′| ∼ δ⁻¹. A coefficient of degree −d vanishes like δᵈ: numerically the b₀ coefficient ∼ δ^{1.00} and the R₀ coefficient ∼ δ^{2.00}. Including the θ-shift, each D contributes at most δ⁻¹ against the δ of the coefficient (b₀: δ⁰; b₁ᴰᴰ: δ⁰). Operators of positive degree, such as bare fields, would have poles here; CK do not smooth those.

**Backward loci**, at the original point: α = (λf̄) = 0 and β = (λγ_abλ)(f̄γ^{ab}f̄) = 0, independent of ε.
- They enter only through the push-forward of ∂_λ: (U ∂_λ U⁻¹ψ)(λ) = P(λ, f̄)·(…)·∂ψ(λ). One factor of P(λ, f̄) per λ-derivative.
- P has a simple pole at α = 0 with residue of rank 3, and a simple pole at β = 0 with residue of rank 2; the blowing-up directions lie in T_λ ∩ N(f̄). Geometrically F contracts the hypersurface H(f̄), which is ruled by lines in N(f̄)-directions, so F⁻¹ is not a morphism there.
- One λ-derivative (b₁ᴺ, b₂, R₂): the f-average is absolutely convergent (simple pole in real codimension 2). Two (b₃): 1/β² is only conditionally convergent; it is defined as a principal value because the locus is a complex hypersurface.
- H(f̄) contains the Cartan locus for every f̄, since β ∝ N(λ). On C's line β/t is constant; P(λ(t), f̄) stays bounded as t → 0 (norms 53.2 and 36.5 in two samples) but its limit depends on the direction (e₇ versus e₁₁ differ at order one). CK's remark after (C.16) is this boundedness; the direction dependence is not in the paper. So the averaged derivative terms are bounded and discontinuous at the Cartan locus. In C's chart: an additional 1/t in the fibre components per λ-derivative. Conjugation does not lower the t-order of the derivative terms.

**Auxiliary Cartan locus** (f̄ Cartan): N(f̄) drops to dimension 6, P is bounded and direction-dependent there, real codimension 14: no divergence.

**Auxiliary apex**: P is homogeneous of degree 0 in f̄; with ρ⁴⁵dρ nothing happens at f = 0 (see §3.2 (iii), (iv)).

**Joint apex** (conditional, verdict item 6): each auxiliary set adds +46 to the exponent under the Kähler reading, which is what the constraint in (3.6) and CK's claimed limit x > −23 give; 0 under C3.1's reading. Under the first the radially critical term does not survive at fixed ε; under the second it does, as C3.1 says.

### 3.5 The (g, ḡ)-completion (proved for the generator {Q, gW + f̄V}, i.e. with V for the printed V̄; S02 item 5, S04)

θ′ = θ + ε∫₀¹dτ g·P(λ_τ, f̄), λ_τ = π_f̄(λ + τεf). P(λ_τ, f̄) is rational in τ with a pole at τ* = −(λf̄)/(ε ff̄). For g = f the integrand is ∂_τλ_τ/ε and has no residue. For generic tangent g the residue is nonzero and lies in N(f̄):

- toy (quadric cone in ℂ⁴, exact): coefficient −[B(λ,g)B(f,f̄) − B(λ,f)B(g,f̄)] f̄ /(ε B(f,f̄)²), and the integral contains log((α + κ)/α), κ = εB(f, f̄); the sample gives log(898/495);
- 11D: residue norms 11.7 and 5.6 (two seeds) for generic g, 10⁻¹³ for g = f, radius-independent, in N(f̄) to 10⁻¹⁴.

Hence θ′, and through Q-covariance the (g, ḡ)-part of λ′, contain log((λf̄ + ε ff̄)/(λf̄)). The flow along real τ is discontinuous across the wall {f : (λf̄) real, −ε ff̄ ≤ (λf̄) < 0}, with jump 2πi × residue. The multivaluedness is intrinsic (monodromy around α = 0 and around the forward locus). These terms survive the fermionic integral whenever a g is paired with a ḡ: through r′ ∋ εP̄ḡ for operators with r and D (b₁ᴰᴰ, R₁), and through the (g ḡ)-part of λ′ for all operators including b₀.

A rational completion is not excluded. The obvious candidate m₀ = −ε(γ_a f̄)K⁻¹(λγ^b g) fails purity of λ′ at order gḡ by a term ∝ (f̄γ^(3)ḡ). **Not done**: existence of a rational completion.

---

## 4. S4 — prediction for C

Setting: λ(t) = e₀ + t e₇, λ̄(s) = e₃₁ + s e₂₄, s = t̄ on the contour, fixed ε > 0.

**P1 (pointwise in f, body).** For generic (f, f̄), b₀ and R₀ at (λ′(t), λ̄′(s)) are analytic at t = s = 0: order t⁰s⁰, value nonzero. Samples (ε = 0.5, |f| = 1): |b₀′| = 4.536, |R₀′| = 0.462, |η′| = 4.68 at t = 0, against 1.658/t and 0.177/t unsmoothed (my normalisation; ratios are convention-free). Second sample: 22.5, 2.20, 0.206.

**P2 (rational structure in t at fixed f, s).** λ′(t) has a simple pole at the root of α(t) = (e₀ + t e₇ + εf)·f̄ and at the β-type roots. η′(t, s) has no zero and no pole in a neighbourhood of t = 0, and (zeros − poles) = 1 in the whole t-plane (winding number, two seeds). The poles of the smoothed b₀, R₀ in t are the zeros of η′(t, s); the forward loci are zeros.

**P3 (after the f-average, on the contour).** Finite and continuous at t = 0, order t⁰ t̄⁰, generically nonzero. By covariance the value of the b₀ coefficient at a Cartan pair has the charge of (λ̄γ^i)_α; the simplest such structure is c(ε)·(λ̄γ^i)_α, and I see no reason for c(ε) to vanish (heuristic). Non-analytic terms from the auxiliary apex start at very high order (≳ |t|⁴⁵ by scaling; heuristic).

**P4 (off the contour).** For independent λ̄ the pole of the integrand lies on a real-codimension-2 set in f. The average of a simple pole (b₀, R₀) is finite; it is a Cauchy transform and is not holomorphic in t. Higher poles (R₁, b₁ and up) do not converge absolutely off the contour. A Laurent order in t of the averaged function is therefore not defined; compare pointwise in f, or on the contour.

**P5 (derivative terms, not asked but relevant to C13).** For b₁ᴺ, b₂, b₃, R₂ expect, pointwise in f, explicit simple poles at α(λ(t), f̄) = 0 and at β(λ(t), f̄) ∝ t, the latter at t = 0 itself, compensated in ambient components and visible as 1/t in fibre components.

---

## 5. S3 — consequences

### 5.1 What is established at ε > 0

- **E1 (conditional on (T)).** The Cartan and apex singularities of each single smoothed factor are removed with margin. For words of factors without λ-derivatives, with per-operator auxiliaries, the body of the integrand is absolutely integrable near the Cartan locus and C's pinned residue vanishes. This covers the body of the one-loop minimal sectors and of the two-loop minimal sector m = 11 (4 b₀, 3 b₁ᴰᴰ, eight R₁).
- **E2 (proved).** The body alone, (3.2), is not BRST-covariant: [Q, fW] = ∓f·P·D ≠ 0. A smoothed b that is only the body is not a b-ghost.
- **E3 (proved as structure; cancellation not done).** The covariant form (3.7) has the wall of §3.5 for every operator and the backward poles of §3.4 for the derivative terms. The identity {Q, b_ε} = □ is then established only up to
  {Q, b_ε} = □ + A_H − J_wall,
  where A_H collects r·∂_λ̄ acting on the averaged poles (a Cauchy-transform term: the average over f of the λ-holomorphic P(λ, f̄) is a projector onto T_λ along a λ̄-dependent complement; in the toy it is exactly the Hermitian-orthogonal projector, Monte Carlo deviation 0.01 at statistical error 0.007–0.01), and J_wall is the Stokes term in f-space from the discontinuity. Stokes in f̄ across the poles themselves gives nothing, because ḡ·∂_f̄ differentiates along the pole variable.
- **E4.** Therefore "CK-with-(3.7) satisfies the Ward identities of C's type by construction" is **not established** for any word, K-words and Λ-words alike, at one or two loops. What is established is that a failure, if there is one, is not a Cartan-face term of the kind C measures. It sits on the auxiliary face.

Correction to my first report, §4.3: boundedness of b_ε near the Cartan locus was named there as the single open condition. E3 adds two.

### 5.2 If the auxiliary face is clean (conditional)

Assume A_H − J_wall = 0 after averaging (or that a rational completion exists).

- b_ε is a b-ghost, ∂_ε b_ε = i{Q, [gW + f̄V, b_ε]}_avg, and the smoothed amplitude I(ε) is independent of ε for all ε > 0, each ε_i separately.
- The ε → 0 question is then one of uniformity, not of a limit. Matching the region dist ≳ ε (unsmoothed integrand) to the region dist ∼ ε gives
  I(ε) = E₀[W] + Σ_j c_j ε^{−j} + c₀ log ε + D[W] + o(1).
  ε-independence forces c_j = 0 and c₀ = 0 and gives CK[W] = E₀[W] + D[W]. D is determined by the scaling region, hence by the leading Cartan data of the word and the auxiliary distributions.
- For an exact word W = {Q, Ξ}: CK[W] = 0, so **C's E₀ datum is δ₀(Ξ) = E₀[{Q, Ξ}] = −D[{Q, Ξ}]**. A nonzero datum then says E₀ ≠ CK on that word. It refutes the premise E₀ ≡ CK (E-0001), not CK.
- Interpolating K-word: with h = b/□, h_ε = b_ε/□ and h_ε − h = [Q, h h_ε] (L1 of the first report), telescoping over slots gives E₀[W(b)] − CK[W] = Σ_j δ₀(K_j), K_j containing h h_ε = b b_ε/□² at slot j. Each term is a Cartan residue of the E₀ type. It is local in pure-spinor space. In momentum space it is a loop integral with one doubled propagator; nothing forces it to be polynomial in external momenta. Evaluating it needs the Taylor data of the averaged b_ε at the Cartan locus, which are not rational; C's exact methods do not supply them. Label: computable in principle, **not done**.
- Left open in this branch: track E's non-Cartan faces (collapsed propagators, short proper time, IR, routing, forests), unchanged; and uniformity of the ε-independence argument at those faces.

### 5.3 If the auxiliary face is not clean (conditional)

CK-with-(3.7) does not then define a Ward-preserving scheme by construction, and its value depends on how the walls and principal values are fixed. The natural definition is E₀: it needs no auxiliary data, it is independent of the regulator scale (L7 of the first report), and it treats all words uniformly. E_c is a cutoff with a scale and has no such invariance. Within E₀, C's test decides: datum zero on the required exact words means the Cartan face is clean for E₀; a nonzero datum is a Ward defect of the E₀-defined theory. In this branch that is a statement about the E₀ scheme and about CK only in so far as E₀ is taken as CK's definition.

### 5.4 Position relative to track E's table

The "Cartan" row splits. For a finite-width smoothing the tube term is absent (E1). The entries "zero-width contacts" and "inequivalence of CK smoothing and whole-word analytic extension" are replaced by: D[W] of §5.2, and a new row **auxiliary face** = {log walls, H(f̄), auxiliary Cartan locus, joint apex}. The joint apex is clean under the Kähler reading and critical under C3.1's.

---

## 6. Suggested next computations, and what is not done

- **N1 (reading; done in version 2 except the measure).** From the PDF: g is constrained by gγ^a f = 0; (3.7) prints V̄ against the text's V; Q = λD + rω̄. Still open, and not answerable from 1212.5175: how [df][df̄][dg][dḡ] is defined. The paper points to arXiv:hep-th/0609012 for the construction. This decides verdict item 6.
- **N2 (decisive, small).** In the toy of S04, with θ and Q = λ∂_θ + r∂_λ̄ included, compute A_H − J_wall for O = λ̄_i·(Euler field) at fixed ε. Exact or high-precision; two-dimensional auxiliary integrals.
- **N3.** Existence of a rational Q-covariant completion with pure λ′ (an obstruction computation at order gḡ).
- **N4.** 11D f-average of b₀ at a Cartan pair: the constant c(ε) of P3. Needs sampling the cone with the induced measure (cohomogeneity one under Spin(11)).
- **Not done here:** proof of (T) on the critical set; orders of b₁..b₃, R₁, R₂ beyond structure (no explicit evaluation of these operators in the sandbox); the K-word difference of §5.2; anything at the non-Cartan faces.
- Context only, not evidence: no M-theory or string-theory input was used.

---

## 7. Files, reproduction, hashes

Unpack `fable-ck-smoothing/`. Run from `scripts/` with `python3 -B <script> [seed]`; numpy 2.x, sympy 1.14. Each run takes under two minutes.

| script | content | log |
|---|---|---|
| `cliff11.py` | Clifford algebra, C, pure spinors, π, P | — |
| `S00_sanity.py` | ranks 9/6, tangent 23/26, conj(e₀) = e₃₁, the ten normal directions | `S00-sanity.json` |
| `S01_map.py` | G1–G5 | `S01-map-seed{20261121,7}.json` |
| `S02_loci.py` | projector poles, Cartan line, forward pole, normal-line values, τ-residue, Jacobian | `S02-loci-seed{20261121,7}.json` |
| `S03_structure.py` | spectrum of A, residue ranks, winding of η′ | `S03-structure-seed{20261121,7}.json` |
| `S04_toy.py` | exact toy: logarithm; Monte Carlo average of P | `S04-toy.json` |
| `S05_apex.py` | auxiliary apex, δλ′/δχ | `S05-apex.json` |
| `S06_formula.py` | closed form of R; fit of (3.4) | `S06-formula.json` |

SHA-256 of all files: `SHA256SUMS` in the archive.

---

## 8. Changes in version 2 (PDF check)

Version 1 was written from a paraphrasing reader. Urs then supplied the PDF of arXiv:1212.5175v2. I checked every statement of that paper used here against the PDF text and, for (3.5)–(3.7) and the definition of x, against page images. No result changed. Changes:

1. Reading status: "(reader)" removed for 1212.5175 throughout; kept for 1412.5983.
2. (3.6): the constraint gγ^a f = ḡγ^a f̄ = 0 is printed as I had it. N1 is answered on this point.
3. (3.7): V versus V̄ is an inconsistency of the paper (text V, display V̄), not of the reader.
4. x: the paper prints β/(8α). My chat message of the day attributed the missing square to the reader. That was wrong; the reader was faithful. β/(8α²) is meant.
5. My closed form for R is identified with (C.9), and the spectrum with (C.7)–(C.8).
6. The gap between my threshold 13 and CK's 11 is identified with the two powers of σ removed by [dZ] (text before (2.26), and (2.23)).
7. Added CK's remark after (C.16) on the absence of blow-up at the Cartan locus, and what it does not cover.
8. Verdict item 6 reworded: the paper does not define the auxiliary measure; it claims the (2.26) limits and describes the new set as having the same properties as the first.
9. From (2.30): b₁ = DD term plus N∂ term; b₂ has one ω, one D and one explicit factor (λγ^{ab}λ); b₃ has two ω and two explicit factors (λγ^{ab}λ)(λγ^{ce}λ). This confirms the count of backward projector factors used in §3.4 and verdict item 4(b): one for b₁ᴺ and b₂, two for b₃.

**Addendum to REPORT-ck-measure (first report).** Its citations of 1212.5175 hold against the PDF: (2.2), (2.22), (2.26), (2.30), (2.31), (3.1); the Fig. 1 caption; §2.3.2 (full b² calculation not performed); §3.4.2 with footnote 20. One addition. In §2.3.2 CK state the basis for b² = 0: after checking some terms they rely on the absence of a scalar cohomology class, so that no σ ≠ 0 with b² = {Q, σ} should exist. Lemma L2 of the first report gives such a σ, namely b³/□, which contains 1/□. With track C's b² ≠ 0 at order r¹ this locates the failure of that argument: b² is Q-exact with a nonlocal primitive. Label: proved (L2) plus C's computation; the statement about the scope of CK's argument is my reading.
