# THEORY-D4: two-loop Ward test with an overall pole (ghost-Pauli/three-form sector), N = 2 and N = 10

Track D, INSTR-D-0004, 20 Nov 2026. Status labels are as in THEORY-D2 and D3. The plane prescription is used in its Schwinger–Wishart definition, as corrected by AUDIT-premises E1.

## 1. Sector and Ward identity

**Action (strict S; a sector of the Γ·ψ-gauge CJS action).**
- The local-SUSY Faddeev–Popov ghosts c, c̄ have operator Γ^μ δ_c ψ_μ = D̸ c − (1/288) Γ^{νρσλ} G_{νρσλ} c (**proved**: Γ^μ Γ_μ{}^{νρσλ} = 7 Γ^{νρσλ}, and Γ^ν Γ^{ρσλ} G_{νρσλ} = Γ^{νρσλ} G_{νρσλ}).
- They couple to the three-form C (G = dC) with the background-covariant Lorenz gauge fixing, in a background vielbein e = 1 + H/2.
- The ghosts are Dirac and commuting; the overall sign is irrelevant.

**Ward identity (proved).**
- For every value of the Pauli coupling g the action is background-diffeomorphism and local-Lorentz covariant.
- So the O(g²) part of the background two-point function is separately transverse: Σ(H₁ = k⊗ζ + ζ⊗k, H₂) = 0.
- Tadpoles and graphs with both legs at one point are scaleless (flat measure).

**Graphs (proved).**
- At O(g²) there are two topologies:
  - **dumbbells**: two ghost loops joined by a C line. The ghost loop carries Γ^(4) times an odd number of Γ's, and the 11-index trace needs more directions than exist, so these vanish identically.
  - **sunsets**: ghost line A (x→y), ghost line B (y→x), C line (x–y).
- Background insertions go on x, y, A, B or C. With ordered pairs and both orderings on a common line, that gives **26 graphs**:
  - 2 sunsets;
  - 12 nested graphs (vertex plus line);
  - 6 same-line graphs, nested with a doubled propagator;
  - 6 genuine **kites** (insertions on two different lines).
- Every graph is routed, by unimodular relabelling and H-shifts, into the kite family D₁ = l₁², D₂ = (l₁+k)², D₃ = l₂², D₄ = (l₂+k)², D₅ = (l₁−l₂)².

**C line (proved).**
- The C line enters only through ⟨GG⟩. Without an insertion, ⟨GG⟩₀ = Π(p)/p² with Π = PPᵀ and P = p∧.
- An insertion contributes −⟨GG⟩₀ V ⟨GG⟩₀, with V = ½ tr H − 𝓗 coming from √g G².
- The gauge-fixing variation drops out, because every term contains ∂·C and ⟨G ∂·C⟩₀ ∝ (p∧)(p∧) = 0. The C ghost tower decouples.

**Signs and phases (derived).**
- With H = iH′, every insertion carries one common factor i, which is stripped.
- The relative sign is −1 for a line insertion (ghost or C) and +1 for a vertex insertion.

## 2. Exact numerators (checked)

**Rules, all with integer entries.**
- Ghost propagator numerator: q̸.
- Ghost vertex, scaled ×8: 4 tr H q̸ − 4 (Hq)̸ + Σ(k_b H_{νa} − k_a H_{νb}) Γ^ν Γ^a Γ^b.
- Pauli vertex: Γ^A with A an ordered 4-form index; with a background, Γ(Ṽ e_A), where Ṽ = ½ tr H − ½ 𝓗.

**Pointwise checks.**
- The ghost vertex satisfies V = K(q+k)T − T̄K(q) exactly (`d4_rules.py`). T and T̄ are the Lie derivative plus the compensating Lorentz rotation.
- Clifford forms, checked exactly (`d4_cliff_check.py`):
  - Γ(Πω) = ½(p² Y − p̸ Y p̸);
  - Γ(Vω) = ½ Σ H_ab Γ^a Y Γ^b;
  - Γ(Ṽω) = ¼(tr H Y + Σ H_ab Γ^a Y Γ^b).
- The fast evaluator, which writes the kernels through F₄(Y) = Σ_B Γ^B Y Γ^B, equals the direct 4-form evaluator on all 26 graphs and all four cases (`d4_crosscheck.py`).

**Kinematics.**
- k = e₀. Polarizations are sparse integer matrices on span(e₀, e₁, e₂).
- Loop momenta: l₁ = (u₁, x₁₁, x₁₂, s, 0, …) and l₂ = (u₂, x₂₁, x₂₂, t₁, t₂, 0, …).
- The numerator is an integer polynomial in these 9 variables, of degree 4, 6 or 8.
- It is reconstructed by Newton interpolation on the simplex lattice, mod two primes, then CRT. The integer polynomial is then verified against direct evaluation mod a third prime at 64 random points per graph.
- The spectator dependence is converted exactly to the Gram invariants c₁₁ = s², c₁₂ = st₁, c₂₂ = t₁² + t₂², using O(8) invariance; non-invariance is asserted absent.

## 3. Prescriptions (Schwinger–Wishart)

After the Schwinger shift, the transverse parts are centred Gaussian with covariance K (2×2), because k has no transverse part. Each prescription is therefore an exact linear map from monomials to polynomials in the D-dimensional transverse Gram s (D − 1 = 10 − 2ε), obtained by matching moment polynomials in K (`d4_moments.py`).

- **plane2 (N = 2: H = span(e₀, e₃…e₁₀), W = span(e₁, e₂))**
  1. O(2) average of the x-part (exact) gives h(b).
  2. b is Wishart_ν with ν = 2 − 2ε.
  3. H′ (the spectators) is exact Wishart₈.
  4. Match to Wishart_{D−1}.
- **plane10 (N = 10: H = span(k))**
  1. O(10) average of (x-part)(c-part) (exact, n = 10) gives h₁₀(b).
  2. b is Wishart_ν with ν = 10 − 2ε, which equals D − 1.
- **ambient**: every transverse component exact (10 dimensions), with a D-dimensional scalar measure.
- **regmut (regulator mutation)**: plane2 with ν′ = 2 − ε in the W block, while the measure keeps D − 1 = 10 − 2ε.

Remark (**derived** from the definitions): for the two-point function k ∈ H, so at N = 10 the plane is H = span(k) and plane10 is the exact O(10) reduction continued to ν = D − 1. That is ordinary dimensional continuation of the loop momenta with a strict 11D Clifford algebra, which serves as the reference scheme. The new content of the test is plane2: only the 2-plane W is continued, the 8 spectator directions H′ stay strict, and the polarisations have components in W.

Checks (`d4_moments.py`):
- all four maps coincide at ε = 0;
- l_⊥·l_⊥ = s₁₁ holds exactly in plane2 and plane10;
- ambient gives 10/(D−1) and regmut gives (8+ν′)/(D−1).

## 4. Integrals (checked)

The family reduction is in `d4_ibp.py`, exact at a rational ε or as a truncated series in ε:
- **Triangle rule:** (D − 2a₅ − a₁ − a₂)F = a₁[F(1⁺5⁻) − F(1⁺3⁻)] + a₂[F(2⁺5⁻) − F(2⁺4⁻)].
- **Factorised base case:** (l₁·l₂)^m by the transverse angular average in D − 1 dimensions.
- **Nested base case:** exact one-loop tensor bubble with respect to the inner external momentum, then a G-function with a non-integer index.

Results are expanded on Γ(jh)-monomial classes. Two classes occur:
- **fact** = Γ(−h)²Γ(h)⁴/Γ(2h)², finite at ε → 0;
- **nest** = Γ(−2h)Γ(h)³/Γ(3h), with a simple pole at ε → 0 from Γ(−11 + 2ε).

Validation:
- The symmetries F(a) = F(a₃,a₄,a₁,a₂,a₅) = F(a₂,a₁,a₄,a₃,a₅) hold exactly on 40 random index sets, including numerators. These symmetries take different reduction paths.
- The factorised and nested base cases agree where both apply.
- **Known values** (`d4_kite_check.py`): the master kite F(1,1,1,1,1) = 2G(1,1)[G(1,2) − G(2,3−h)]/(D−4) and the sunset F(1,0,0,1,1) = G(1,1)G(1,2−h) agree with the reduction to 10⁻⁵⁰ at ε = 1/13, 2/7 and −3/11. Here the closed forms are evaluated directly with mpmath Γ, independently of the class bookkeeping.

## 5. Results and non-vacuity

The results are tabulated in REPORT-D-0004. Two observations belong to the method:
- **The poles are shared by all schemes.** All four prescriptions coincide at ε = 0 (`d4_moments.py`), so every group's 1/ε coefficient is the same in every scheme. Scheme differences enter at O(ε) × pole, hence finite.
- **The cancellation is non-trivial (checked, `d4_breakdown.py`).** Grouped by topology (sunset, nested, same-line, kite), each group of the gauge cases carries an overall 1/ε pole and a finite part about 10² times larger than the ambient violation. The poles cancel only in the sum of all four groups, kites included.

## 6. ε → 0 expansion

`d4_limits.py` (v2) expands the Γ-classes with the exact first-order rules
- Γ(a + bε) = Γ(a)(1 + bψ(a)ε + …),
- Γ(−n + bε) = (−1)ⁿ/(n! bε)(1 + bψ(n+1)ε + …).

It writes the 1/ε and ε⁰ coefficients in closed form (π, γ_E; the ln 2 terms cancel inside each class). v1 used `sympy.series` and was too slow once a pole survived. v1 and v2 agree exactly on gauge1 (`d4_limits_gauge1_v1.json`).
