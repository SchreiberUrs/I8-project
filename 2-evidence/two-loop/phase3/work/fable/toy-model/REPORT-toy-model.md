# REPORT — Does the odd-dimensional two-loop "O(ε) numerator × 1/ε pole" mechanism produce a genuine supersymmetry anomaly in a toy model?

Prepared for Urs Schreiber, 20 November 2026, in answer to `BRIEF-toy-model.md`.
Author: Claude, working as an independent theorist in a separate environment. Inputs: the brief and
`paper3-draft.pdf` only. No helper agents. Scripts and logs are in `scripts/` and `outputs/`; `README.md`
says how to replay them.

---

## 0. Verdict

**(a) Trivial class.** In the toy models the mechanism is real, its coefficient is nonzero in every
continuation that modifies the spin or tensor algebra, and the resulting breaking of the supersymmetry Ward
identity is in every case the variation of a finite local functional. A finite local counterterm removes
it. One prescription, dimensional reduction in Siegel's original sense (algebra done in three dimensions,
only loop momenta continued), produces no breaking at all.

I analysed two three-dimensional N=1 supersymmetric gauge theories with all four features of the brief:

* **Model A**, N=1 supersymmetric QED (super-renormalizable; the only two-loop pole is the scalar mass);
* **Model B**, N=1 abelian Chern–Simons–matter theory without superpotential (marginal couplings; ε-tensor
  and odd Clifford traces enter at leading order).

The observable is the two-loop Ward identity on the classically flat direction φ = v/√2, in the form

    Θ  :=  V₂ − ½ (W₁′)²  =  0 ,

where V₂ is the two-loop effective potential and W₁ the one-loop effective superpotential (fixed by the
one-loop mass of the massless fermion). Θ is the zero-momentum scalar component of the paper's
Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁): V₂ comes from the first term, ½(W₁′)² from the one-loop self-bracket.

| model | prescription | one-loop data matched | defect Θ | class |
|---|---|---|---|---|
| A | DRED (D_s = 3, 3D algebra, momenta in d) | yes | 0, exactly in d, any gauge | — |
| A | naive continuation (vector and Clifford algebra in d) | yes | ½ · e⁴v²/(16π²) | trivial |
| A | projected-interaction continuation (HV/BM type) | yes | (1733/1680 + 113ξ/560 − ξ²/20) · e⁴v²/(16π²) | trivial |
| B | DRED | yes | 0, with V₂ = ½(W₁′)² = M³/(32π²κ) ≠ 0 | — |
| B | N1 (only the Kronecker trace continued) | yes | +½ · M³/(16π²κ) | trivial |
| B | N2 (ε ε = determinant of d-dimensional deltas) | yes | −4 · M³/(16π²κ) | trivial |
| B | cyclic continuation (odd traces vanish) | **no**: m_χ = 3M/(4πκ) becomes 0 | — | inadmissible |

(M = e v in Model A, M = v²/κ in Model B; ξ is the gauge parameter.) In each continued prescription the
1/ε pole and the logarithm cancel, and Θ is −1/(32π²) times the d-derivative of the pole numerator at d = 3:
an evanescent numerator times the overall sunset pole, nothing else.

**What this suggests for eleven dimensions**, in short (details in §6):

1. The mechanism has no cohomological content of its own. Its raw output is nonzero and prescription
   dependent (0, ½, 1733/1680 + … in one model; 0, ½, −4 in the other) while the class is zero throughout.
   A nonzero Route-U integrand in 11D is therefore expected whether or not [Â₂] vanishes.
2. The class is trivial in the toys for two reasons, and neither is available for CJS supergravity:
   a Ward-preserving prescription with matched one-loop data exists (verified here), and rigid, linearly
   realized off-shell supersymmetry has vanishing first cohomology on local functionals (proved in §5.2,
   checked by exact linear algebra). The same multiplet restricted to its stationary surface, the complex
   that underlies BV cohomology, is not acyclic. Off-shell closure is what makes the toys trivial.
3. Three structural statements of paper 3 are reproduced in the toy with explicit numbers: the one-loop
   self-bracket contributes a local two-loop term although there is no one-loop pole (Model B); a
   projected pole coefficient can vanish while the finite breaking does not (pole numerators proportional
   to d − 3); a cyclic continuation that kills the odd trace changes finite one-loop data and cannot be
   matched (Model B, m_χ).
4. In both toys the trace obstruction obstructs continuing the Clifford algebra, not regularizing. The
   prescription that never continues it is the symmetric one. Its 11D counterpart is well defined
   only below a rank threshold which the toy's two-loop local sector does not reach but the weight-18
   sector does (§6.3, heuristic).
5. The toy cannot produce answer (b) for structural reasons, so (a) here is weak evidence about 11D in
   either direction. A sharper calibration needs on-shell-only or local supersymmetry. The closest
   relative I can name is five-dimensional minimal supergravity with the A∧tr(R∧R) term: it has the same
   counting equation 3L + 2j = 6 as CJS with C∧I₈ (§6.4; suggestion, not computed).

---

## 1. The question, and the choice of models

The brief asks for a model with (1) odd dimension, no one-loop logarithms, genuine overall two-loop poles;
(2) supersymmetry broken at O(ε) by a naive continuation of the spin algebra; (3) a two-loop quantity where
evanescent numerators multiply overall poles; (4) a local cohomology in which "anomaly or removable" is
well defined.

**Is the question well posed?** Yes, with one sharpening. "What the mechanism produces" depends on the
prescription already at the level of the finite local term. The prescription-independent statement is the
class of Â₂ after matching lower-order data (paper 3, Proposition 3.4). I answer at the level of the class
and display the prescription dependence next to it.

**Why these models.** In a three-dimensional theory with only scalars and spinors (Wess–Zumino models,
sigma models) every gamma matrix in a diagram is contracted with a momentum, no γ^μ…γ_μ contraction
occurs, and a naive continuation (with tr 1 = 2 kept) coincides with dimensional reduction: the mechanism
is absent. It needs vector (or higher) fields. The two simplest N=1 gauge theories are:

* Model A, where the gauge coupling e² has dimension one. Two-loop divergences are then confined to a
  single operator, the scalar mass term e⁴φ̄φ, so the complete two-loop breaking is one number and the
  local sector can be listed by hand.
* Model B, where all couplings are dimensionless, the gauge propagator is ε_{μνρ}p_ρ/p², and odd traces
  tr(γ_μγ_νγ_ρ) = 2iε_{μνρ} contribute at leading order. This is the three-dimensional counterpart of the
  volume-form sector of CJS: the cyclic-continuation argument that forces tr Γ_{0…10} = 0 for d ≠ 11
  forces tr(γ_μγ_νγ_ρ) = 0 for d ≠ 3 in the same way.

Seven-dimensional maximal supergravity was not attempted: no tractable subsector was visible within one
session.

**What is computed.** I did not evaluate the insertion V₂[Δ_D; S_D] of Route U. I computed Γ₂ itself, in
each prescription, on a background that sees the whole local sector (Model A) or one component of it
(Model B), and read off the breaking from Â₂ = sΓ̂₂ + ½(Γ̂₁,Γ̂₁). By the regularized action principle the
two routes give the same class; the second is cheaper here and exhibits the pole numerators directly.

---

## 2. The detector: the effective potential on a flat direction

Both models have a classical flat direction φ = v/√2 along which the gauge symmetry is broken and
supersymmetry is not. The massless fluctuation h and a massless fermion χ₂ form a real scalar multiplet H,
the modulus. In any scheme that preserves the Ward identities the effective action of H at zero momentum
has the N=1 form with a superpotential W(H) and kinetic function K(H), so that

    V(v) = ½ (W′(v))² / K(v) ,        mass of the modulino = W″(v)/K(v) .

With W₀ = 0 and K₀ = 1 the loop expansion gives V₁ = 0, V₂ = ½ (W₁′)², and W₁″ = one-loop modulino mass.
This is a statement about the low-energy theory of the modulus multiplet, so it holds in Wess–Zumino gauge
with any gauge fixing; V₂ and the modulino mass are the leading nonvanishing terms and come out independent
of the gauge parameter in the scripts. Hence the two-loop Ward identity on this background is

    Θ := V₂ − ½ (W₁′)² = 0 .

If a prescription S has Θ_S ≠ 0, then its two-loop effective action differs from a symmetric one by
−∫ Θ_S(φ̄φ) plus terms invisible to a constant background, and

    Â₂ = − s₀ ∫ d³x Θ_S(φ̄φ) + … ,        removed by the counterterm  B = + ∫ d³x Θ_S(φ̄φ) .

**Odd dimension.** One-loop vacuum integrals have no pole, so V₁ and W₁ differ between two prescriptions
by O(ε) and agree in the limit, unless a prescription changes a numerator at O(1) (the cyclic continuation
of Model B does).

**The mechanism as a formula.** Every two-loop vacuum diagram reduces exactly to the sunset master I and
to products of tadpoles A (Appendix D):

    V₂ = Σᵢ cᵢ(d) I(mᵢ₁,mᵢ₂,mᵢ₃) + Σⱼ c′ⱼ(d) A(mⱼ₁)A(mⱼ₂) ,
    I = [1/(4ε) + ½ + ln(μ/(m₁+m₂+m₃))]/(16π²) + O(ε),   A(m) = −m/(4π) + O(ε),   d = 3 − 2ε.

Only I has a pole. Let P(d) = Σᵢ cᵢ(d) be the pole numerator. If a prescription S has the same integrands
as DRED up to terms of order d − 3, then

    Θ_S − Θ_DRED = −(1/(32π²)) · dP_S/dd at d=3 .                                   (2.1)

This is "O(ε) numerator × overall 1/ε pole" in closed form. Tadpole-squared terms (the figure-eight graph
and the collapsed sunsets) carry no pole and drop out, as in item 1 of Theorem 5.8 of paper 3. In all cases
below P_S(3) = 0: the physical pole vanishes while the finite breaking does not, the situation described
after Proposition 5.5 of paper 3.

---

## 3. Model A: N=1 supersymmetric QED in three dimensions

### 3.1 Definition

Fields: photon A_μ, Majorana gaugino λ, complex scalar φ and two-component Dirac fermion ψ of charge one.
Euclidean Lagrangian, with D = ∂ + ieA, bar(χ) = χᵀC:

    L = ¼F² + |Dφ|² + ψ̄ γ·D ψ + ½ λ̄ γ·∂ λ + e ( φ̄ λ̄ψ + ψ̄λ φ ) + gauge fixing .

There is no D-term and no superpotential. The Yukawa coupling is fixed by supersymmetry up to a phase that
can be absorbed in ψ. Parity (time reversal) is a symmetry with λ and ψ of opposite intrinsic parity, and
it forbids a superpotential altogether: W is odd, and gauge invariance allows only functions of Φ̄Φ. The
Higgs branch is therefore exactly flat in a symmetric scheme (stated as such in arXiv:2406.02679, §3.1),
and Θ = V₂.

On φ = (v + h + iG)/√2, ψ = (χ₁ + iχ₂)/√2, with M = e v: the photon and the Dirac pair (χ₁, λ) have mass
M; h and χ₂ are massless. In R_ξ gauge the longitudinal photon, the Goldstone G and the ghost have mass
√ξ M.

Features of the brief: (1) d = 3, one-loop integrals finite in dimensional continuation; the sunset has a
simple pole. (2) Continuing the vector index and the Clifford algebra to d dimensions breaks supersymmetry
at O(ε): the vector has d components instead of 3, γ^μγ_μ = d, and the Fierz identity needed for
invariance of the action fails. (3) The pole multiplies these O(ε) terms. (4) The two-loop local sector at
ghost number one is listed in §5.1.

### 3.2 Result

Seven two-loop vacuum diagrams (Appendix A). Let D_s be the trace of the Kronecker delta on vector
indices. **For every gauge parameter ξ = a², exactly in d** (script 02):

    V₂ = (D_s − 3) · e² · [ −M² I(M,M,0) − ½ A(M)² + ½ A(M) A(aM) ] .                (3.1)

One loop: V₁ = ½(D_s − 3) ∫_p ln(p² + M²).

* **DRED** (D_s = 3): V₁ = 0 and **V₂ = 0 identically in d**, although the individual diagrams are
  gauge dependent and have poles, logarithms and constants. The Ward identity holds at two loops.
* **Naive continuation, CDR** (D_s = d): V₁ = O(ε). In V₂ the factor d − 3 = −2ε meets the sunset pole:

      V₂ = e⁴v²/(32π²) = e⁴ φ̄φ/(16π²) + O(ε) ,   pole numerator P(d) = −e²M² (d − 3) .

  Finite, local, independent of ξ. In words: the missing 3 − d "ε-scalar" components of the photon.
* **Projected-interaction continuation, scheme H** (script 04, Appendix C): d > 3; bosons d-dimensional;
  d-dimensional Clifford algebra in which the volume element Γ_* of the physical 3-plane plays the role
  of γ₅ (it anticommutes with the evanescent gammas); a physical spinor is P₊Ψ; fermion kinetic terms are
  d-dimensional and all fermion interaction vertices carry γ̄_μ and P₊. This is the three-dimensional
  version of a cyclic projected-interaction continuation. Result:

      P_H(d) = (d−3)·(12a⁴d + 48a⁴ − 6a²d² − 48a²d − 141a² − 4d⁴ − 28d³ − 78d² − 68d + 253)
               / (4d(d−1)(d+2)(d+4)) ,
      V₂ = (1733/1680 + 113ξ/560 − ξ²/20) · e⁴v²/(16π²) + O(ε) .

  The gauge-parameter dependence is expected: the projection also breaks the gauge Ward identity by
  evanescent terms, so the Nielsen identity no longer protects the potential. The restoring counterterm
  is ξ-dependent. Scheme H rests on a single method (pole extraction plus averaging over evanescent
  directions, both validated separately). I re-derived one of its three fermionic pole coefficients by
  hand, that of diagram (d), 3(9d − 7)/(d(d−1)(d+2)); I have no second evaluation of the full number.

### 3.3 Checks (scripts 01–04)

* Masters: exact Γ-function formula for I(M,0,0), its Laurent expansion, the mass dependence against a
  numerical position-space integral, the reduction engine against a numerically integrated integrand.
* All seven integrands against explicit gamma matrices and index sums in n = 2, 3, 4, 5, 6 dimensions.
* The bosonic diagrams alone give the pole −4e⁴φ̄φ/(64π²ε), i.e. the coefficient f₂ₘ = −4e⁴ of the
  two-loop mass counterterm of the 3D abelian Higgs model at λ = 0 (hep-lat/9711048, eq. (B.36)).
* Pole, logarithm and constant cancel in DRED for arbitrary ξ: seven diagrams, no free parameter.

### 3.4 The class

By power counting the two-loop local terms of Γ₂ have weight e⁴ and dimension one: e⁴φ̄φ and e⁴A². The
second does not arise, because a constant gauge field can be shifted away in all three prescriptions
(§5.1). Hence, for S ∈ {CDR, H},

    Γ₂[S] = Γ₂[DRED] − κ_S e⁴ ∫ d³x φ̄φ ,      κ_CDR = 1/(16π²),   κ_H = (1733/840 + 113ξ/280 − ξ²/10)/(16π²),
    Â₂[S] = − κ_S e⁴ s₀ ∫ d³x φ̄φ = − κ_S e⁴ ∫ d³x ( φ̄ ξ̄ψ + ψ̄ξ φ ) ,      Â₂[DRED] = 0 ,

with ξ here the constant supersymmetry ghost and s₀φ = ξ̄ψ in the phase convention adapted to the Yukawa
term. The class is zero; the primitive is B = κ_S e⁴ ∫ φ̄φ, a finite scalar mass counterterm.

---

## 4. Model B: N=1 Chern–Simons–matter theory

### 4.1 Definition

Same matter multiplet, e = 1, and the N=1 Chern–Simons multiplet (A_μ, λ) with λ auxiliary:

    L = (iκ/2) ε_{μνρ} A_μ ∂_ν A_ρ + (σκ/2) λ̄λ + |Dφ|² + ψ̄ γ·D ψ + ( φ̄ λ̄ψ + ψ̄λ φ ) + gauge fixing .

κ is dimensionless (κ = k/2π for level k). σ = ±1 is the sign of the gaugino mass relative to the
Chern–Simons term; supersymmetry fixes it. I did not put it in by hand: both signs are computed and the
Ward identity selects σ = −1 in these conventions (σ = +1 gives V₂ < 0).

On the flat direction, M = v²/κ: the vector has one massive polarization of mass M, the pair (χ₁, λ)
describes one Majorana fermion of mass σM, and h, χ₂ are massless. Propagators are in Appendix B.

The classical flat direction is not protected here: the Chern–Simons term breaks parity, and a
superpotential W₁ ∝ sign(κ)(Φ̄Φ)²/κ² is allowed at one loop. It is generated. This is the known lifting
of N=1 moduli spaces by a one-loop superpotential (arXiv:1808.02184).

### 4.2 One loop: the superpotential (script 05)

The one-loop mass of the modulino χ₂ is finite and equal in DRED, N1, N2 as ε → 0:

    m_χ = 3M/(4πκ)      (exactly in d for DRED:  m_χ = (3 − 2d) A(M)/κ at σ = −1),

independent of the gauge parameter. With W₁ = w (Φ̄Φ)²/κ², W₁″ = 3wM/κ, this gives

    W₁ = (Φ̄Φ)² / (4πκ²) = π (Φ̄Φ)² / k² = M|M| / (16π) .

Three remarks. (i) A one-loop quartic superpotential of this kind is what the supergraph computation of
arXiv:1808.02184 finds for N=1 gauge theories (their eq. (3.15), with a Yang–Mills regulator). I could not
fix the relative normalization of fields and couplings from that paper, so I do not claim agreement of the
coefficient. (ii) The coefficient is scheme dependent in any case: W₁ has the form of the classical
marginal coupling η(Φ̄Φ)², so "W = 0" is a renormalization condition, and what the Ward identity relates
is V₂ and m_χ within one prescription. (iii) In magnitude M|M|/(16π) equals the one-loop superpotential
of a single scalar multiplet of mass M (which follows from the standard one-loop potential −|m|³/(12π)
per degree of freedom); a Chern–Simons vector multiplet also has one bosonic and one fermionic degree of
freedom. This is a plausibility remark, not a check.

### 4.3 Two loops: the Ward identity with a nonzero self-bracket

**DRED, exactly in d** (every sunset master cancels):

    V₂ = −(2σ+1)/2 · (M/κ) · A(M)²    →   σ = −1:   V₂ = M³/(32π²κ) = v⁶/(32π²κ⁴) .

    ½ (W₁′)² = m_χ² κ M/18 = M³/(32π²κ) .        Hence  Θ = 0 .

So the two-loop Ward identity holds in DRED, and it holds in the nontrivial form sΓ₂ + ½(Γ₁,Γ₁) = 0 with
both terms nonzero. The bracket term is local and finite, and there is no one-loop pole behind it. This is
the toy version of the remark after the class equation in §3.2 of paper 3: the one-loop self-bracket is
part of the pure two-loop breaking and must be counted exactly once.

### 4.4 Continued prescriptions

Three numbers encode how the vector and ε algebra is continued: D_s = δ_μμ; e₂ in
ε_{μνσ}ε_{μντ} = e₂ δ_στ; e₁ in (ε·p)² = −e₁ p²(δ − pp/p²), which enters the inversion of the kinetic
operator.

| prescription | D_s, e₂, e₁ | m_χ (ε→0) | 16π²V₂ · κ/M³ | Θ · 16π²κ/M³ |
|---|---|---|---|---|
| DRED | 3, 2, 1 | 3M/(4πκ) | ½ | 0 |
| N1 | d, 2, 1 | 3M/(4πκ) | 1 | +½ |
| N2 | d, (d−1)(d−2), d−2 | 3M/(4πκ) | −7/2 | −4 |
| CYC (odd traces set to zero) | 3, 2, 1 | **0** | −½ | not defined |

Pole numerators P(d)·κ/M³: 0 for DRED and CYC; −(d−3) for N1; (d−3)(d²+7d−14)/(2(d−2)²) for N2.

N1 and N2 are formal continuations, not consistent regularizations; they show that different ways of
continuing the ε-tensor algebra give different finite local terms, all with matched one-loop data, all of
the form (2.1), and all removable by a finite φ⁶ counterterm. Their difference is itself a coboundary.

### 4.5 The cyclic continuation is inadmissible

A cyclic trace on a continued Clifford algebra must annihilate tr(γ_μγ_νγ_ρ). In Model B this removes the
term γ_ν (γ·p) γ_μ ε_{μνσ}p_σ = 2i p² from the modulino self-energy, and m_χ drops from 3M/(4πκ) to 0. The
one-loop data are then not those of the theory. This is the toy counterpart of item 2 of Proposition 5.3
of paper 3 (the unprojected prescription kills the gravitino trace on a one-loop pentagon cut). Here the
witness is a single finite number rather than a cut; the momentum dependence of the lost term is of bubble
type and non-polynomial, which I state without computing it.

### 4.6 What was not done in Model B

* Only the zero-momentum scalar component of Â₂ is computed. The marginal sector contains further
  operators (fermion bilinears, derivative terms, gauge-sector terms). Their triviality rests on §5.2–5.3.
* No consistent projected (HV-type) continuation of Model B was computed. A pure Chern–Simons kinetic
  term is not regularized by continuing momenta to d > 3 with a three-dimensional ε: graphs such as the
  h–A–A sunset then contain scaleless evanescent integrations and vanish. A Maxwell term is needed as a
  regulator (hep-th/9206007), which makes the model a two-scale problem. Model A's scheme H is the
  projected analogue that was computed.

---

## 5. Why the class is trivial in the toy models

### 5.1 Model A directly: the two-loop local sector (script 07)

Rescaling all fields and the gauge ghost by 1/e puts the action in the form S̃/e², so an L-loop term with
n_f fields carries e^{2(L−1)+n_f}; the constant supersymmetry ghost ξ is not rescaled. For L = 2 and
dimension three the antifield-independent ghost-number-one monomials that are neutral Lorentz scalars are

    ξ ψ φ̄ + h.c.,     ξ λ A,     c ∂·A,     c φ̄φ,     c A²,     and two total derivatives.

c φ̄φ and c A² are odd under charge conjugation. ξλA and c∂·A are the two pieces of s₀(e⁴A²/2), and a
constant gauge field can be shifted away in all three prescriptions, so no A² term arises. What remains
is s₀(e⁴φ̄φ). Every admissible breaking at this order is therefore a multiple of s₀∫φ̄φ, whose
coefficient the effective potential measures. Antifield-dependent terms were not enumerated; for the
gauge-invariant prescriptions they are excluded by the argument of §5.3.

### 5.2 The general reason: rigid off-shell supersymmetry is cohomologically trivial

**Proposition.** Let supersymmetry be rigid and linearly realized on unconstrained superfields (any
dimension, any number of supercharges). Let Locₙ be the space of local functionals of field number n ≥ 1,
i.e. local densities modulo total derivatives. Then Locₙ is a free module over the exterior algebra Λ[Q]
generated by the supercharges, and the Wess–Zumino complex (Locₙ[ξ], ξ^αQ_α) with commuting constant ghosts
ξ has no cohomology in positive ghost number. In particular every consistent breaking Δ = ξ^αΔ_α, with
Q_αΔ_β + Q_βΔ_α = 0, is Δ_α = Q_αB with B local.

*Proof.* Let T be the supertranslation algebra and U its enveloping algebra. (i) The jets of an
unconstrained superfield Φ are U·Φ with no relations: a free U-module of rank one (Poincaré–Birkhoff–Witt,
with the covariant derivatives representing T). (ii) For a Hopf algebra, the tensor product of a free
module with any module is free, so the n-fold tensor power of the jet module is free for n ≥ 1. (iii) Local
densities of field number n are its graded-symmetric part, the image of an idempotent commuting with U,
hence a projective U-module. (iv) Passing to functionals is base change along U → U/(P) = Λ[Q], which
preserves projectivity; Λ[Q] is local and self-injective, so Locₙ is free and injective. (v) The
Wess–Zumino complex computes Ext over Λ[Q] of the trivial module into Locₙ, which vanishes in positive
degree for an injective module. □

*Check* (script 08). For one superfield with two supercharges in one dimension, exact linear algebra gives
dim H¹ = 0 for field numbers 1 to 4 at all weights tested (cocycle spaces of dimension up to 7).

*The contrast that matters.* The same multiplet restricted to the stationary surface of its free action
(auxiliary field set to zero, equations of motion imposed) carries an algebra that closes only on shell.
This weak (on-shell) complex is the one that underlies BV cohomology in non-negative ghost number. Script 08
finds it is **not** acyclic: dim H¹ = 3 at field number one, e.g. Δ_a = ε_ab ψ_b, which is a cocycle only because the
auxiliary field vanishes on shell. Such classes are invisible to loop corrections in the toy because an
off-shell formulation exists in which the Ward identity is linear and the breaking is an
antifield-independent functional subject to the Proposition. Where no off-shell formulation exists, nothing
plays that role.

*Scope.* The Proposition is proved for unconstrained superfields. For the gauge sector one applies it to
the superfield formulation with an unconstrained spinor gauge superfield and then uses the absence of
perturbative gauge anomalies in three dimensions. That second step is standard (hep-th/9507045 for the
Wess–Zumino-gauge treatment in four dimensions; hep-th/9609074 for the 3D N=1 Yang–Mills–Chern–Simons
theory) and I did not re-derive it. For Model A, §5.1 makes it unnecessary.

### 5.3 A Ward-preserving prescription exists, and the class is prescription independent

By Proposition 3.4 of paper 3, two admissible prescriptions with matched lower data have breakings that
differ by s₀ of the local difference of their two-loop actions. In the toys:

* DRED is Ward preserving on the detector by computation: Θ = 0 exactly in d for Model A, and in the
  form V₂ = ½(W₁′)² for Model B. For Model A, with §5.1, this is the full two-loop statement.
* The other prescriptions have the same one-loop data (script 05 for m_χ; trivially in Model A) and differ
  from DRED at two loops by the local terms listed in §0.

Hence their classes vanish and the primitives are those local terms. In these theories DRED is the
component image of N=1 supergraph D-algebra followed by d-dimensional integration; for Chern–Simons theory a
DRED-type prescription is known to obey the gauge Slavnov–Taylor identity to two loops (hep-th/9209005).
The quantum action principle for DRED is available in the consistent formulation of hep-ph/0503129; note
that the consistent formulation uses a quasi-three-dimensional space in which the odd trace cannot be
cyclic and nonzero (for any finite set of indices there is a further direction whose gamma matrix
anticommutes with γ_{μνρ}), so what I verified is DRED as a prescription on integrands, which at two loops
with no external vectors is unambiguous.

---

## 6. What this suggests for eleven dimensions

### 6.1 Statements about the mechanism that transfer

* **Nonzero, finite, local, prescription dependent.** Equation (2.1) is the whole mechanism in the toys.
  It gives ½ or 1733/1680 + … or −4 or 0 according to how the algebra is continued. Only its image in
  cohomology is meaningful, and no property of the raw number (sign, rationality, vanishing of the
  physical pole) indicates the class.
* **Pole numerators proportional to d − 3.** In all continued prescriptions the physical pole vanishes
  and the breaking is the derivative of the pole numerator. Route U's instruction to keep the continued
  numerator before projection is necessary; a pole computed after projection would give zero.
* **Only the theta skeleton.** Figure-eight graphs and tadpole-squared remnants of collapsed sunsets
  carry (d − 3) × finite and drop out.
* **The self-bracket is real.** Model B has ½(Γ₁,Γ₁) ≠ 0, local and finite, with no one-loop pole. A
  prescription must reproduce Γ₁ including such finite local pieces, or the comparison problem changes.
* **Cyclic continuations are not matched.** Model B shows it with one number.

### 6.2 The reasons for triviality, and why they stop at three dimensions

* *Cohomological vanishing (§5.2)* needs rigid supersymmetry, linear realization and unconstrained
  off-shell superfields. CJS supergravity has local supersymmetry, an algebra that closes on shell, and no
  off-shell formulation with finitely many auxiliary fields. Theorem I of the order-three paper,
  [O] ≠ 0, is itself a proof that the relevant H¹ is not zero. Script 08(B) shows in the smallest example
  how classes appear as soon as only the on-shell complex is available.
  The Proposition does apply verbatim to the rigid supersymmetry of any unconstrained superfield
  formulation, pure-spinor superfields included. There supersymmetry is manifest and cannot be anomalous
  by itself; the question moves to the master equation of the pure-spinor BRST operator and to locality
  (negative powers of the pure-spinor scalar), which is where §5.6 of paper 3 locates it. (Remark, not a
  result.)
* *A Ward-preserving prescription (§5.3)* exists in the toys because supergraph D-algebra exists. For CJS
  this is the open question of Remark 3.5 and §5.6 of paper 3.

### 6.3 A remark on dimensional reduction in the original sense (heuristic)

In both toys the prescription that works never continues the spin algebra: gamma matrices stay 2×2,
tr(γγγ) = 2iε, ε ε is a determinant of three-dimensional deltas, and only the loop momenta are
d-dimensional. The trace obstruction does not arise because nothing is continued. What can go wrong with
this prescription is Siegel's inconsistency: an identity of the integer-dimensional algebra that involves
more independent directions than d can hold. In D dimensions the first such identities antisymmetrize
D + 1 slots (Gram determinants of D + 1 vectors, Γ^{(D+1)} = 0, Schouten and Fierz identities). After
integration the loop momenta are replaced by the d-dimensional metric and external vectors, and a Gram
determinant of L loop momenta and D + 1 − L external vectors integrates to (d − D)(d − D + 1)/(d(d − 1))
times a Gram determinant of the external vectors (for L = 2): an evanescent factor that meets the pole.

* In three dimensions at two loops this needs two independent external vectors, each appearing twice.
  The two-loop local sectors of Models A and B (dimension at most three) do not contain such terms. The
  prescription is unambiguous there and, as computed, symmetric.
* In eleven dimensions at two loops it needs ten independent external vectors. Momenta and polarizations
  of the eleven-slot detectors of paper 3 supply them. The toy is below the threshold; the 11D target is
  above it.

So the toy calibrates continued-algebra prescriptions and says nothing about whether integer-dimensional
reduction of CJS is consistent at weight eighteen. If one wanted a symmetric scheme for CJS, the toy
suggests looking at this prescription rather than at cyclic continuations, and suggests that its failure,
if any, is confined to the Gram-determinant sector: terms in the theta-graph numerators proportional to
rank-twelve antisymmetrizers that contain both loop momenta. That is a finite algebraic question about
numerators. I have not examined it and do not know whether it is cheaper than the route priced in §7 of
paper 3.

### 6.4 What a sharper toy would need, and one candidate

The toy cannot return (b): its supersymmetry is rigid and has an off-shell formulation. A model able to
return either answer needs supersymmetry that closes only on shell (or local supersymmetry without a
complete set of auxiliary fields), a two-loop pole, and a classical deformation whose obstruction sits at
the two-loop weight.

*Five-dimensional minimal supergravity with the mixed term A∧tr(R∧R).* This is the usual "little brother"
of CJS: graviton, gravitino, graviphoton, a Chern–Simons term A∧F∧F, and a higher-derivative
Chern–Simons-type deformation with a supersymmetric completion (hep-th/0611329). Newton's constant has
length dimension three and the deformation parameter β length dimension two, so a graph with L loops and
total insertion order j has weight 3L + 2j. At weight six exactly (L, j) = (0, 3) and (2, 0) contribute:
the counting of Proposition 3.1 of paper 3, with the same matching β ∝ (ℏκ²)^{2/3}. The difference is that
the 5D deformation was constructed with off-shell (superconformal) multiplets, so it should exist to all
orders in β after eliminating auxiliary fields, and the cubic obstruction class should vanish. Two uses:

* as a control for the classical machinery of the order-three paper: run on this theory it should return
  a trivial class;
* as the closest setting in which the class equation reads 0 = 0 for a reason, namely off-shell closure,
  that is absent in eleven dimensions.

I have not checked how complete the off-shell formulation used in hep-th/0611329 is (the compensator
sector), nor computed anything in this model. This is a suggestion.

### 6.5 What the toy does not tell

It gives no evidence that [Â₂] ≠ 0 in 11D and none that [Â₂] = 0. It removes one possible misreading
(that the appearance of O(ε) × 1/ε terms is itself a sign of an anomaly) and one possible hope (that a
nonzero Route-U integrand could be recognized as cohomologically nontrivial without a detector).

---

## 7. Status of the statements

**Computed here, exact, replayable** (scripts in brackets):

* Model A: equation (3.1) for all ξ, exactly in d [02]; integrands verified by brute force in n = 2…6 [03];
  V₂ = 0 in DRED; V₂ = e⁴v²/(32π²) in the naive continuation; bosonic pole equal to the literature value.
* Model A, scheme H: P_H(d) and the finite term [04]. Single method; validations of its two ingredients
  included; one diagram re-derived by hand; no independent second evaluation of the total.
* Model B: V₂ in DRED exactly in d for both σ; m_χ; Θ = 0 for σ = −1; Θ for N1, N2; m_χ = 0 for CYC [05];
  propagators and integrands verified by brute force in n = 3 [06].
* Masters and reduction [01]. Sector enumeration for Model A [07]. H¹ = 0 off shell and H¹ ≠ 0 on shell in
  the two-supercharge example [08].

**Proved here by argument:** the Proposition of §5.2 (short homological proof; standard ingredients).

**Rests on stated assumptions:**

* The Lagrangians are the supersymmetric ones. I did not verify invariance of the actions symbolically.
  Evidence: mass matching; Θ = 0 in DRED with no free parameter (A) and with one binary choice σ (B), the
  latter relating two independently computed numbers (a two-loop vacuum energy and a one-loop mass); the
  literature value f₂ₘ = −4e⁴; exact flatness of the SQED Higgs branch.
* Effective potential in the N=1 form V = ½W′²/K in a symmetric scheme, and identification of χ₂ with the
  modulino (standard superfield statement).
* Completeness of the Model A sector: antifield-independent terms enumerated; antifield-dependent terms
  excluded only through §5.3.
* The regularized action principle for the continued prescriptions (Breitenlohner–Maison; hep-ph/0503129
  for DRED), and Proposition 3.4 of paper 3 for prescription independence.
* Extension of §5.2 to the gauge sector (literature).

**Heuristic or suggestion:** §6.3 (rank threshold for integer-dimensional reduction), §6.4 (five-dimensional
candidate), the pure-spinor remark in §6.2, and the statement in §4.5 that the lost one-loop term is
non-polynomial in momentum.

**Not done:** the fermionic and derivative components of Â₂ in Model B; a consistent projected continuation
of Model B; the direct evaluation of the insertion V₂[Δ_D; S_D]; anything in seven or five dimensions.

---

## 8. Literature used

Known results I rely on (arXiv numbers where they exist):

* D. Stöckinger, *Regularization by dimensional reduction: consistency, quantum action principle, and
  supersymmetry*, hep-ph/0503129.
* W. Chen, G. Semenoff, Y.-S. Wu, *Two-loop analysis of non-abelian Chern–Simons theory*, hep-th/9209005
  (dimensional regularization not gauge invariant at two loops; a DRED-type variant obeys the
  Slavnov–Taylor identity).
* G. Giavarini, C. P. Martin, F. Ruiz Ruiz, *Chern–Simons theory as the large-mass limit of topologically
  massive Yang–Mills theory*, hep-th/9206007 (dimensional regularization of Chern–Simons theory needs a
  Yang–Mills term).
* F. Ruiz Ruiz, P. van Nieuwenhuizen, *BRS symmetry versus supersymmetry in Yang–Mills–Chern–Simons
  theory*, hep-th/9609074.
* N. Maggiore, O. Piguet, S. Wolf, *Algebraic renormalization of N=1 supersymmetric gauge theories*,
  hep-th/9507045 (as cited in hep-ph/0503129).
* C. Choi, M. Roček, A. Sharon, *Dualities and phases of 3D N=1 SQCD*, arXiv:1808.02184 (one-loop
  superpotential, eq. (3.15); lifting of classical moduli spaces).
* G. Cuomo, L. Rastelli, A. Sharon, *Moduli spaces in CFT: bootstrap equation in a perturbative example*,
  arXiv:2406.02679 (§3.1: the moduli space of N=1 SQED with vanishing Chern–Simons level is exact).
* K. Kajantie, M. Karjalainen, M. Laine, J. Peisa, *Three-dimensional U(1) gauge+Higgs theory as an
  effective theory for finite temperature phase transitions*, hep-lat/9711048 (eq. (B.36)); M. Laine,
  hep-lat/9504001 (eq. (3)); K. Farakos, K. Kajantie, K. Rummukainen, M. Shaposhnikov, hep-ph/9404201.
* A. Rajantie, *Feynman diagrams to three loops in three-dimensional field theory*, hep-ph/9606216
  (three-dimensional sunset integral).
* K. Hanaki, K. Ohashi, Y. Tachikawa, *Supersymmetric completion of an R² term in five-dimensional
  supergravity*, hep-th/0611329 (cited from memory; used only for the suggestion in §6.4).
* Without arXiv numbers: W. Siegel, Phys. Lett. B 84 (1979) 193 and B 94 (1980) 37; P. Breitenlohner,
  D. Maison, Commun. Math. Phys. 52 (1977) 11; L. Avdeev, G. Grigoryev, D. Kazakov, Nucl. Phys. B 382
  (1992) 561 and L. Avdeev, D. Kazakov, I. Kondrashuk, Nucl. Phys. B 391 (1993) 333 (two-loop
  renormalization of Chern–Simons–matter theories in DRED; context only).

New in this report, to my knowledge: equation (3.1) and its consequences; the scheme-H value; the Model B
two-loop potential on the flat direction, its identification with ½(W₁′)², and the N1, N2, CYC comparison;
the remarks of §6. I did not search the literature for prior two-loop computations of exactly these
quantities.

---

## Appendix A. Model A: Feynman rules and the seven diagrams

Real components: φ = (v + h + iG)/√2, ψ = (χ₁ + iχ₂)/√2 with Majorana χᵢ. Then

    |Dφ|² = ½(∂h)² + ½(∂G)² + e A_μ[(v+h)∂_μG − G∂_μh] + ½e²A²[(v+h)² + G²] ,
    ψ̄ γ·D ψ = ½χ̄ᵢ γ·∂ χᵢ − e A_μ χ̄₁γ_μχ₂ ,
    e(φ̄ λ̄ψ + ψ̄λφ) = e (v+h) λ̄χ₁ + e G λ̄χ₂ ,
    gauge fixing: (1/2ξ)(∂·A − ξ e v G)² + c̄(−∂² + ξe²v(v+h))c .

Propagators (Euclidean, M = ev):

    ⟨A_μA_ν⟩ = (δ_μν − p_μp_ν/p²)/(p²+M²) + ξ p_μp_ν/(p²(p²+ξM²)),    ⟨hh⟩ = 1/p²,   ⟨GG⟩ = ⟨cc̄⟩ = 1/(p²+ξM²),
    ⟨χ₁χ̄₁⟩ = ⟨λλ̄⟩ = −iγ·p/(p²+M²),   ⟨χ₁λ̄⟩ = M/(p²+M²),   ⟨χ₂χ̄₂⟩ = −iγ·p/p² .

V₂ = ⟨L₄⟩ − ½∫⟨L₃L₃⟩ (connected, one-particle irreducible), momenta k + l + q = 0:

    (a) −e²M² ∫∫ Δ_μν(k)Δ_μν(l)/q²                                  [h A A]
    (b) −½e² ∫∫ (k−l)_μ(k−l)_ν Δ_μν(q)/(k²(l²+ξM²))                  [A h G]
    (c) −½e² ∫∫ Δ_μν(q) tr[γ_μ(−iγ·l)γ_ν(iγ·k)]/(l²(k²+M²))              [A χ₁ χ₂]
    (d) +e² ∫∫ (k·l + M²)/(q²(k²+M²)(l²+M²))                        [h λ χ₁, two contractions]
    (e) +e² ∫∫ k·l/((q²+ξM²) l² (k²+M²))                            [G λ χ₂]
    (f) +½ξ²e²M² ∫∫ 1/(q²(k²+ξM²)(l²+ξM²))                          [h ghost ghost]
    (h) ½e² ⟨A_μA_μ⟩(⟨hh⟩ + ⟨GG⟩)                                    [figure eight]

D_s enters through δ_μμ in (a), (c), (h). Reduced forms, per diagram, are printed by script 02; e.g.
(a) = e²[−M²(D_s−1) I(0,M,M) − a⁴M² I(0,aM,aM) + ½(a²−1)²M² I(0,M,aM) − ½A(M)² + ½(a²+1)A(M)A(aM) − ½a²A(aM)²].

## Appendix B. Model B: propagators

Kinetic kernel of the gauge field in the background (m² = v² = κM, gauge parameter ξ = ζM/κ):
K_μν = κ ε_{μνσ}p_σ + κM δ_μν + (κ/(ζM)) p_μp_ν. Its inverse:

    ⟨A_μA_ν⟩ = (M/κ)(δ_μν − p_μp_ν/p²)/(p²+M²) − (1/κ) ε_{μνσ}p_σ/(p²+M²) + (ζM/κ) p_μp_ν/(p²(p²+ζM²)) .

Fermion kernel on (χ₁, λ): [[iγ·p, v],[v, σκ]]. Its inverse:

    ⟨χ₁χ̄₁⟩ = (−iγ·p − σM)/(p²+M²),   ⟨χ₁λ̄⟩ = (v/κ)(iσγ·p + M)/(p²+M²),   ⟨λλ̄⟩ = (σp² − iMγ·p)/(κ(p²+M²)) .

The diagrams are those of Appendix A with these propagators; the odd parts contribute to (a) through
ε_{μνσ}k_σ ε_{μντ}l_τ = e₂ k·l and to (c) through tr[γ_μ (γ·l) γ_ν] ε_{μνσ}q_σ. Both inversions and all
integrands are verified with explicit matrices in script 06.

Modulino self-energy at zero momentum: Σ = ∫_p γ_ν⟨χ₁χ̄₁⟩γ_μ⟨A_μA_ν⟩ − ∫_p ⟨λλ̄⟩⟨GG⟩; the scalar part is m_χ.

## Appendix C. The projected continuation (scheme H)

Write p = p̄ + p̂ (physical 3-plane plus evanescent directions), Γ_* for the volume element of the 3-plane
(Γ_*² = 1, commuting with γ̄_μ, anticommuting with γ̂_μ), P± = (1 ± Γ_*)/2. With a d-dimensional kinetic
term iγ·k and a projected mass term MτP₊ (τ the flavour matrix exchanging χ₁ and λ, τ² = 1), the P₊ block of the
propagator is, by a Schur complement,

    S₊₊(k) = ( −i γ̄·k̄ k² + Mτ k̄² ) / ( k⁴ + M² k̄² ) ,      k̄² = k² − k̂² ,

and −iγ̄·k̄/k² for the massless χ₂. Between projected vertices only S₊₊ enters, and the Dirac algebra of the
numerators is the three-dimensional one in barred momenta. The bosonic sector is d-dimensional
(D_s = d). The difference to DRED consists of terms proportional to D_s − 3 and terms containing
k̂², l̂², k̂·l̂. Averaging over the evanescent directions (exact formulas from tensor reduction with
pairings, ranks 2, 4, 6; e.g. ⟨k̂²⟩ = (d−3)k²/d) turns the latter into (d − 3) × single-scale integrals,
so only their ultraviolet pole survives. The pole is the coefficient of M²/(k² l² q²) in the
large-momentum expansion of the integrand to order M²; this rule reproduces the sunset coefficients of
script 02 diagram by diagram.

## Appendix D. Masters and reduction

With x = k², y = l², z = q² and k·l = (z − x − y)/2 every scalar product is a combination of inverse
propagators. Partial fractions in x, y, z give either a sunset with three simple propagators, or a term in
which one line has collapsed, which factorizes into one-loop integrals after the angular average
⟨(k·l)^{2s}⟩ = (k²l²)^s (½)_s/(d/2)_s. Scaleless factors vanish. The coefficients are exact rational
functions of d. The sunset expansion is fixed by the exact formula

    I(M,0,0) = (M²)^{d−3} Γ(2−d/2) Γ(d/2−1)² Γ(3−d) / ((4π)^d Γ(d/2))

and by the finite three-dimensional statement I(m₁,m₂,m₃) − I(M,0,0) = ln(M/(m₁+m₂+m₃))/(16π²), both
checked in script 01.
