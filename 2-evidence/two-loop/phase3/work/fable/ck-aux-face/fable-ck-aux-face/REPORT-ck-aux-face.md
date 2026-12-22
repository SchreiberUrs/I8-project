# REPORT-ck-aux-face

Author: theorist (Fable), working alone in a sandbox. Date: 2026-11-21.
Answers `BRIEF-ck-aux-face.md` (A1–A4). Follow-up to `REPORT-ck-smoothing.md` (version 2).

Labels: **proved**, **conditional**, **heuristic**, **not done**.
**All four third-party papers used here were read from PDFs supplied by Urs** (text and, where it mattered, page images): arXiv:1212.5175v2, hep-th/0609012v2, 0903.3443v2, 1412.5983v3. Nothing in this report rests on the paraphrasing reader.

---

## 0. Verdict

1. **A2 — the auxiliary measure is the Kähler (Liouville) one (proved for D = 10 from the PDFs; for D = 11 conditional on CK meaning the construction they cite).** hep-th/0609012 (3.18)–(3.24) identifies g = df, ḡ = df̄ and defines the measure by expanding exp(−f̄f + df̄∧df) to the top form. 0903.3443 (3.32) writes the joint-apex count: each auxiliary set adds the full real dimension of the cone. In D = 11 that is +46. C3.1's net-zero count is not what these papers define. The joint apex is not critical at fixed ε.

2. **A1 — the wall does not cancel (toy; exact per sample, numerically integrated).** For a test function with a decaying λ-dependent coefficient, the (3.7)-smoothing defined by the exponentiated generator fails to commute with Q by an amount as large as the smoothed quantity itself (−0.187 against 0.136 at |λ| = ε, μ = 0.5). The integrand is, pointwise, a pure auxiliary BRST variation, so the defect is a Stokes term at the log wall.

3. **A1 — for the operator named in the brief the wall is absent and the defect is a Cauchy term in closed form (proved, toy).** For O = λ̄_i·E, E = λ∂_λ + θ∂_θ: U E U⁻¹ = E + εX is rational, so J_wall ≡ 0; and
 [Q, O_ε] − ([Q, O])_ε = ε²·(r·∂_λ̄ P(λ, λ̄))·∂_λ on functions of λ,
 with P(λ, λ̄) the Hermitian-orthogonal tangent projector. A_H and J_wall do not compete: they belong to different classes of operators. (A further Stokes term at the forward locus appears on θ, because λ̄_i grows; it is specific to this test operator.)

4. **Minimal modification (proved in the toy; A3 not done in 11D).** Replace the exponential by the rational Q-covariant lift θ′ = θ + ε·P(λ + εf, f̄)·g, λ′ := Qθ′. It keeps Q-covariance and purity and has no wall; the defect of item 2 drops below 10⁻³ (grid accuracy). A branch-cut or principal-value prescription cannot do this. The Cauchy term of item 3 is not removed by any choice of lift.

5. **Consequence for the loop.** In the toy, "(3.7) is Q-covariant after the auxiliary integration" is false as written, for two independent reasons. The 11D ingredients of both are established (previous report: nonzero log coefficient, backward poles, non-holomorphic average). So §5.3 of the previous report applies unless a rational completion is found in 11D **and** the derivative terms are treated separately: E₀ remains the only fully specified scheme, and C's test decides within E₀. For the sectors without λ-derivatives (C's minimal sectors) only the wall matters, and A3 in 11D is the one computation that could reopen the CK branch there.

---

## 1. What was read and computed

**Read from PDF.**
- hep-th/0609012: §3.2–3.4, (3.5)–(3.26); (4.1) and the sentence after it.
- 0903.3443: §3.2, (3.7)–(3.32), footnotes 2 and 3.
- 1412.5983: footnote 15 (each r comes with σ⁻² in supergravity). This closes the last reader-based citation of the previous report.
- 1212.5175: as in the previous report.

**Computed.** Quadric-cone toy in ℂ⁴ (the toy of S04), now with θ and with the auxiliaries as Grassmann variables: six generators (three for g ∈ T_f, three for ḡ ∈ T̄_f̄), exact algebra, exact Berezin integration. Integration over f by deterministic quadrature and, independently, Monte Carlo. Scripts and logs in §7.

**Toy conventions.** V = {q = 0} ⊂ ℂ⁴, B the polarisation of q. Barred spinors are kept as vectors: χ = J·conj(f), so (λf̄) = 2B(λ, χ). π_χ(ν) = ν − q(ν)χ/(2B(ν, χ)), P(λ, χ)v = v − χB(λ, v)/B(λ, χ). Q = λ∂_θ + r∂_λ̄ on (λ, θ, λ̄, r), extended by Qg = f, Qf̄ = ḡ. Weight exp(−t(κ + e)), t = 2, κ = B(f, χ) = |f|²/2, e = B(ḡ, g). Scalars: α₀ = B(λ, χ), α_ε = α₀ + εκ, b₀ = B(λ, f), u₀ = B(λ, g), v₀ = B(λ, ḡ), a = B(χ, g), c = B(f, ḡ), z = α₀/(εκ), s = |λ|/ε. The toy has the structure of the D = 10 projector of hep-th/0609012 (3.13), (3.14): one denominator (λ + εf)·f̄.

---

## 2. A2 — the measure

From hep-th/0609012:
- (3.18): gγ^m f = 0, ḡγ^m f̄ = 0, f and f̄ pure; each of f, f̄, g, ḡ has eleven independent components.
- After (3.19): Q acts as ∂̄ + ι_E on differential forms on the pure-spinor space, with g = df and ḡ = df̄. Q(f̄g) = f̄f + ḡg is the equivariant symplectic form.
- (3.22)–(3.24): the BRST-invariant smoothing is ∫ exp(−f̄f + df̄∧df) exp(iεQ(df·W + f̄V)) O, and the measure is obtained by expanding the exponential to the top-degree form; in components Ω Ω̄ Σ Σ̄ with Ω = d¹¹f/f³, Σ = f³d¹¹g. The extra factor (ff̄)³ of the non-invariant version (3.12) is stated to be absent.
- After (3.24) and at (4.1): O_ε = O + {Q, χ_ε}, and amplitudes are independent of ε "up to possible surface terms" (the paper's words).

From 0903.3443: (3.9) the same constraints, g "∼ df"; (3.29) the zero-mode integral with d²²f d²²g; (3.32) ∫d²²λ |λ|^(−2L) ∼ ε^(22−2L) becomes ∫d²²f d²²λ |λ + f|^(−2L) ∼ ε^(44−2L).

**Decision.** Kähler reading. The measure is the canonical one on the odd tangent bundle of the cone; the fermionic integral is Gaussian; no powers of f or g have to be supplied by the operator. Label: proved for D = 10. For D = 11: 1212.5175 cites this construction at (3.2), (3.6), (3.7) and prints the same constraints; it does not redefine the measure. Conditional on that.

**For C's minimal two-loop sector.** Each smoothed factor brings +46 to the joint-apex exponent. The radially critical term of the unsmoothed word is not critical at fixed ε. C3.1's count (16 + 16 − 39 + 7 = 0) presupposes unconstrained g and a saturation f⁷g⁹ from the operator; neither is in the papers.

---

## 3. A1 — the completed flow in the toy, exactly (proved; T01)

The vector field X = [Q, g·W + f̄·V] is

 X(λ) = f − χb/α − ḡu/α − χuv/α², X(θ) = g − χu/α, X(λ̄) = P̄(λ̄, f)f̄, X(r) = Q(X(λ̄)),

with α = B(λ, χ), b = B(λ, f), u = B(λ, g), v = B(λ, ḡ) at the running point. Its flow for "time" ε is

 θ′ = θ + εg + ρχ, λ′ = λ + εf + mχ + ḡρ, m = −(εb₀ + v_ερ)/α_ε, v_ε = v₀ + εc,
 ρ = ∫₀^ε dσ (α_ε/α_σ)^{e/κ} [ −u₀/α_σ + σb₀a/α_σ² + u₀a(V_σ − V_ε)/α_σ ], V_σ − V_ε = −∫_σ^ε (v₀ + sc)/α_s² ds,
 λ̄′ = π_f(λ̄ + εf̄), r′ = P̄(λ̄′, f)(r + εḡ).

ρ is an odd scalar, ρ² = 0. The factor (α_ε/α_σ)^{e/κ} is a nilpotent-shifted power: it expands in powers of e·ln(α_ε/α_σ). After the σ-integral, ρ is a polynomial in L = ln(α_ε/α₀) = ln(1 + 1/z), of degree three in the toy (the fermion count cuts the series off; my chat message said "up to four"), with poles 1/α₀ and 1/α_ε.

Checks against direct Runge–Kutta integration of X in the 64-dimensional Grassmann algebra (two seeds): α_ε exact to 10⁻¹⁵; q(λ′) = 0 to all nilpotent orders (10⁻¹⁵); λ′ and θ′ agree with the closed forms to 10⁻¹⁵.

**Berezin average (proved; T01).** For any odd w̄ linear in ḡ with ⟨w̄a⟩ = 0,
 ⟨w̄ρ⟩ = K_w·Λ, Λ = L/(tκ) − L²/(2t²κ²),
because exp(−te)·(α_ε/α_σ)^{e/κ} is again Gaussian with t shifted. In particular
 ⟨λ′⟩_g = λ + εf − εb₀χ/α_ε + [λ − (α₀/κ)f − χb₀(εκ − α₀)/(κα_ε)]·Λ (agreement 10⁻¹⁵).

**Branch structure.** L has branch points at z = 0 (backward locus) and z = −1 (forward locus). The flow along real time gives the principal branch, cut on z ∈ (−1, 0): the wall.

---

## 4. A1 — results

### 4.1 The wall, on a function where it occurs (T03)

Test function a = θ^j exp(−μ λλ̄). The coefficient decays, so the integrand vanishes exponentially at the forward locus. The component θ⁰r⁰ of Q(a_ε) − (Qa)_ε is

 Δ^j = λ^j⟨φ′⟩ − ⟨λ′^jφ′⟩ − μ⟨Θ^j(λ′·r′)φ′⟩, φ′ = exp(−μ λ′·λ̄′), Θ = εg + ρχ, r′ = εP̄(λ̄′, f)ḡ.

- **Pointwise identity (numerical, 10⁻¹⁰):** integrand = −Q_f(Θ^jφ′), with Q_f = ∂/∂η₁ + Σ η̄_k∂/∂y_k in a coordinate frame for T̄_χ, at a generic point with f and χ independent. So Δ is a pure Stokes term in the auxiliary space.
- **Value** (Δ = Δ(s, μ)·λ^j, ε = 1; quadrature in polar coordinates centred on the forward locus, two grids):

| s = |λ|/ε | μ | Δ, grid A | Δ, grid B | λ^j-coefficient of Q(a_ε) |
|---|---|---|---|---|
| 1 | 0.5 | −0.1860 | −0.1872 | 0.136 |
| 1 | 2 | −0.0398 | −0.0394 | −0.036 |
| 2 | 0.5 | −0.0404 | — | 0.019 |
| 0.5 | 2 | −0.1765 | — | −0.010 |
| 0.5 | 0.5 | −0.2871 | — | 0.249 |

- **Independent Monte Carlo** (80 000 samples, s = 1): −0.152 ± 0.025 at μ = 0.5, −0.034 ± 0.017 at μ = 2.
- **Check of the machinery at μ = 0** against an independent closed-form evaluation (§4.4): −0.11028 against −0.11045.

Conclusion: Δ ≠ 0, of the same size as the smoothed quantity. Label: the pointwise identity and the per-sample formulas are proved/checked exactly; the integrated value is numerical with the accuracy shown.

**Structure.** Δ is a smooth function of (λ, λ̄), nonzero at every λ, not concentrated on any locus of λ-space. It depends on s and on μ|λ|². **Scaling with ε at fixed λ: not determined.** The grid data cover s ≤ 2 only; for s ≳ 4 the terms are exponentially small at the μ used. Heuristically the wall region |(λf̄)| < ε(ff̄) has probability of order (ε/|λ|)² up to logarithms, and the map is displaced by O(|λ|) there.

### 4.2 The rational lift (proved; T03 with `CK_RATIONAL=1`)

For any odd ρ, put θ′ = θ + εg + ρχ and λ′ := Qθ′ = λ + εf + (Qρ)χ + ḡρ. Then
 q(λ′) = 2[εb₀ + (Qρ)α_ε + v_ερ] = 2·Q(α_ερ + εu₀),
using Qα_ε = v_ε and Qu₀ = b₀. So λ′ is pure iff ζ := α_ερ + εu₀ is Q-closed.

- ζ = 0: **ρ = −εu₀/α_ε**, i.e. θ′ = θ + ε·P(λ + εf, f̄)·g. Rational, Q-covariant by construction, pure to all orders, body unchanged.
- The exponentiated flow has ζ_flow ≠ 0, Q-closed, and all the logarithm sits in ζ_flow.
- Numerics with the rational lift: pointwise identity 10⁻¹⁰; Δ = −0.0004 (μ = 0.5), −0.0010 (μ = 2) on grid A, whose own weight sum is off by 0.3 %. Also Δ = +0.003 at μ = 0.

**Why a branch or principal-value prescription fails (proved).** The completed map is polynomial in L with nonzero leading coefficient. A combination of branches L − 2πin with weights summing to one is again a polynomial in L with the same leading coefficient, so it is still multivalued and still has a wall. The only cure is ζ without logarithm.

**What changes.** The rational lift is not exp of a Q-exact generator. The statement O_ε = O + {Q, χ_ε} is then a consequence of Stokes in f-space, which holds (no wall, forward locus suppressed for decaying O), instead of being formal.

### 4.3 The operator of the brief: O = λ̄_i·E (proved; T04, T04b)

E = λ∂_λ + θ∂_θ is the Q-invariant Euler field; [Q, O] = r_iE.

**(i) No logarithm.** The unbarred part X_unb of X has coefficients of degree 0 in (λ, θ), so [E, X_unb] = −X_unb, and X_unb commutes with the barred part. Hence
 U E U⁻¹ = E + εX_unb, X_unb = Y₁·∂_λ + (P(λ, χ)g)·∂_θ, Y₁ = P(λ, χ)f − ḡu₀/α₀ − χu₀v₀/α₀².
Backward poles 1/α₀ and 1/α₀²; no L. **J_wall ≡ 0 for this operator.**

**(ii) Fermionic average.** ⟨Y₁⟩_g = (1 − 1/(tκ))·P(λ, χ)f + λ/(tα₀) (Grassmann check 10⁻¹⁶).

**(iii) The ε² term.** H^k_i := ⟨f̄_i⟨Y₁⟩_g^k⟩_f is covariant and neutral, so H = h₁δ + h₂λ^kλ̄_i/|λ|² + h₃χ_λ^k(Bλ)_i/|λ|². Three contractions, from the moments E ρ² = 3 and E pp′ = E(1−p)(1−p′) = 1/4, give trace 3, λλ̄-contraction 1, third contraction 0, hence (h₁, h₂, h₃) = (1, 0, −2):
 **H = P(λ, λ̄)**, the Hermitian-orthogonal tangent projector, and O_ε ∋ ε²·[P(λ, λ̄)∂_λ]_i.

**(iv) The defect on functions of λ.** For ψ = ψ(λ) the auxiliary Stokes term vanishes identically (the integrand is odd in the fermions). The whole defect is the Cauchy term of the poles of ⟨Y₁⟩ at α₀ = 0. On that locus only the piece εf̄_i of λ̄′_i is neutral under the phase of f, so
 **([Q, O_ε] − ([Q, O])_ε)ψ = ε²·(r·∂_λ̄ P(λ, λ̄))^k_i ∂_kψ = −2ε²(Bλ)_i [r^k − χ_λ^k(λ·r)/|λ|²] ∂_kψ/|λ|².**
Smooth away from the apex, present at every λ, order ε², degree −1 in λ. Not a face term.

**(v) The defect on θ.** D₁ = −ε∫dμ Q_f(λ̄′_i(Pg)^j), a Stokes term in f-space. With λ^iλ̄_j/|λ|⁴ contracted, after the analytic phase average and closed-form radial integrals:

| s | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|
| D₁ | 8·10⁻⁶ | 1.24·10⁻⁴ | 1.71·10⁻³ | 1.54·10⁻² | 4.74·10⁻² |

It is supported on |α₀| > εκ, behaves like s⁴ for small s, and comes from the pole of λ̄′_i at the forward locus, which is there because the coefficient λ̄_i grows. For a decaying coefficient it is absent. (A direct grid evaluation of the same quantity is only conditionally convergent and accurate to about 10⁻²; it is kept in the log as a rough check.)

**(vi) Why no lift removes (iv) (proved as an argument).** A derivative term with a free index has to be tangential to the cone. A λ-holomorphic, covariant, degree-0 projection onto the tangent space does not exist: the complement must be chosen, and the only covariant choices involve λ̄. So the f-average of P(λ, f̄)∂_λ carries λ̄, and Q acts on it, whatever completes the map in (g, ḡ).

### 4.4 Test 0: the function θ (T02)

⟨θ′⟩ = θ, so covariance would need ⟨λ′⟩ = λ. With the formula of §3, the analytic phase average and a two-dimensional quadrature: ⟨λ′⟩ = (1 + A(s))λ,

| s | 0.25 | 0.5 | 1 | 2 | 4 |
|---|---|---|---|---|---|
| A, body | −0.2500 | −0.2500 | −0.2497 | −0.2416 | −0.1851 |
| A, completion | 0.3035 | 0.3801 | 0.3601 | 0.3149 | 0.2297 |
| A, total | 0.0535 | 0.1301 | 0.1105 | 0.0733 | 0.0446 |

Monte Carlo agrees for both parts. Here the coefficient does not decay, so wall and forward locus both contribute; the table is used as a calibration of T03 at μ = 0, and as the statement that the plain body average (3.2) changes λ by −25 % near the apex. With the rational lift the same quantity is 0.003 on grid A.

---

## 5. What lifts to 11D, and A3, A4

- **Lifts (proved earlier, 11D numerics):** the log coefficient is nonzero (residue of P(λ_τ, f̄)g in τ for generic tangent g); P(λ, f̄) has backward poles; its f-average is a projector along a λ̄-dependent complement. So both mechanisms of §4 are present in 11D.
- **Lifts as an argument (proved):** §4.3 (i): X_unb has degree −1 under the Euler field in any dimension, so N-type operators that are homogeneous of degree 0, such as E and N_ab, are conjugated rationally. §4.3 (vi) is dimension-independent.
- **Does not lift verbatim:** the linearity behind §4.2. In D = 10 and D = 11 the cone contains N(f̄), but (f̄γ_bγ^aγ_cḡ) ≠ 0 through the three-form bilinear, so purity of λ′ = Q(θ + εg + (γ_bf̄)ρ^b) is quadratic in ρ. The ansatz ρ^b ∝ K⁻¹(λγ^bg) fails at order gḡ (previous report, §3.5).
- **A3: not done.** Because A1 shows the wall does not cancel, A3 stays relevant. It is an obstruction computation at order gḡ, then g²ḡ², in the algebra of the constrained fermions, for D = 10 first (one denominator) and then D = 11.
- **Heuristic for 11D:** the wall defect of §4.1 is expected, since nothing in the toy computation used a cancellation that the toy could have missed and 11D could supply; the toy has the D = 10 structure.
- **A4: not done.**

---

## 6. For the other tracks

- **C.** Joint apex: use +46 per auxiliary set (§2). The CK branch of the previous report's §5.2 is not available at present; C's E₀ test stands on its own (§5.3 there).
- **D.** K-words that interpolate b and b_ε would need a Q-covariant b_ε. With (3.7) as written this fails in the toy. If D needs an interpolation, the w-free part with a rational lift is the only candidate, and it exists so far only in the toy.
- **E.** Add to the auxiliary face: (a) log wall: real, O(1) in the toy; (b) backward poles: Cauchy term ε²(∂̄P)∂ for each λ-derivative; (c) forward locus: harmless for decaying coefficients only. hep-th/0609012 itself allows for "possible surface terms" at (4.1).
- Context only, not evidence: no M-theory or string input was used. The toy is a model of the construction, not of the amplitude.

---

## 7. Files, reproduction

Unpack `fable-ck-aux-face/`. Run from `scripts/` with `python3 -B`; numpy 2.x, scipy 1.18. Each command takes under two minutes.

| script | content | logs |
|---|---|---|
| `grass.py` | Grassmann algebra on six generators; toy cone | — |
| `T01_superflow.py [seed]` | flow of X against closed forms; Berezin formula | `T01-superflow-seed*.json` |
| `T02_test0.py` | A(s): quadrature and Monte Carlo | `T02-test0.json` |
| `T03_test1.py s … mode …` | Test 1: `pointcheck`, `zquad`, `mc`; `CK_RATIONAL=1` selects the rational lift | `T03-*.json` |
| `sumparts.py` | sums the parts of a `zquad` run | — |
| `T04_operator.py` | brief's operator: ⟨Y₁⟩, H, rough grid for D₁ | `T04-operator.json` |
| `T04b_Sa_exact.py` | D₁ in closed form | `T04b-theta-probe-exact.json` |

Commands for the tables: grid A is `T03_test1.py S 10 24 0 zquad 12 32 LO HI` in two parts (0 5, 5 10); grid B is `… 12 32 0 zquad 16 44 LO HI` in three parts (0 4, 4 8, 8 12); Monte Carlo is `T03_test1.py 1.0 20000 4 20261121 mc`.

Oversight corrected during the work: the first version of T03 evaluated the barred projector in r′ at λ̄ + εf̄ instead of at λ̄′. The pointwise check exposes it. All logs shipped are from the corrected code.

SHA-256 of all files: `SHA256SUMS` in the archive.
