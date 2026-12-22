# THEORY-D5: gravitino Pauli sector at two loops (D5.1) and strict spectator directions at N = 2 (D5.2)

Track D, INSTR-D-0005, 20 Nov 2026. Status labels are as in THEORY-D2/D3/D4. The plane prescription is used in its Schwinger–Wishart definition (AUDIT-premises E1). The integrals, moment maps, assembly and limits are those of D4 (THEORY-D4 §3–6), reused unchanged.

## 1. D5.1: sector, coupling and decomposition

**Action (strict S).** This is the O(g²) part of the Γ·ψ-gauge CJS action in a background vielbein e = 1 + H/2. It contains:
- the D2 gravitino sector: Rarita–Schwinger term plus the background-covariant gauge fixing ξ ψ̄_μΓ^μΓ^νD_ν(Γ^ρψ_ρ), with ξ = −9/4. The propagator numerator is S9 and the RS–graviton vertex is 32V(q, k, H). Both are copied verbatim from `work/D2/grav_rs_loop.py` into `d5_rs.py`;
- the three-form C with the background-covariant gauge fixing of D4;
- the CJS gravitino–three-form Pauli coupling.

The gravitino is treated as a Dirac vector-spinor. A Dirac theory with these covariant vertices is itself background-covariant, so the Ward test is valid as stated.

**Pauli identity (checked, exact: `d5_pauli_check.py`).**
ψ̄_μ(Γ^{μνρσλτ}ω_{ρσλτ} + 12 Γ^{ρσ}ω^{μν}{}_{ρσ})ψ_ν = 12 ψ̄_μ(Γ^μ Y Γ^ν − Γ^ν Y Γ^μ)ψ_ν, with Y = Γ(ω) = Σ_A ω_A Γ^A.
- It is verified for three random integer 4-forms and all (μ, ν), in the exact Gaussian-integer representation.

**Decomposition (proved).**
- Write the coupling as a P₁ − b P₂, with P₁^{μν} = Γ^μ Y Γ^ν (that is, (Γ·ψ)‾ Y (Γ·ψ)) and P₂^{μν} = Γ^ν Y Γ^μ. CJS is a = b = 12.
- With every gamma and form index curved, each of P₁ and P₂ is separately background-diffeomorphism and local-Lorentz covariant.
- So for all (a, b) the O(g²) two-point function a²Σ₁₁ − ab Σ₁₂ + b²Σ₂₂ is transverse, and hence so is each of Σ₁₁, Σ₁₂ and Σ₂₂.
- Here Σ₁₂ is the sum tr[P₁ … P₂ …] + tr[P₂ … P₁ …] over both vertex orderings.

**Pauli-H vertex (derived).** All indices are curved, e^μ_a = δ − ½H and det e = 1 + ½trH. Scaled ×4:
4P_H(ω) = P(4Ṽω) − 2[a((HΓ)^μ Y Γ^ν + Γ^μ Y (HΓ)^ν) − b((HΓ)^ν Y Γ^μ + Γ^ν Y (HΓ)^μ)], with Ṽ = ½trH − ½𝓗 and (HΓ)^μ = H_{μa}Γ^a.
- **Vertex mutation:** 𝓗 → −𝓗 in the 4-form part, as in D4.

**Graphs (proved).**
- The same 26 sunset-type graphs as D4, with the same routing into the kite family and the same degrees (4, 6, 8). S9 and V are linear in momentum, like the ghost rules.
- **Dumbbells vanish identically.** Each one-loop half has an odd number of Γ's. An odd 11D trace is ε-type and needs 11 distinct directions, but only l, span(e₀, e₁, e₂) and the 4 form indices are available (at most 8).
- Graphs with two insertions at one point are scaleless.
- Signs are as in D4: (−1)^{#line insertions}.
- Scales: S9 ×9 per gravitino propagator, RS vertex ×32, Π ×2, C-insertion ×2, Pauli-H ×4.

## 2. [P₁P₁] reduction (proved; checked)

**Reduction to 32×32 traces.**
- Let 𝒥 = (Γ^μ)_μ be the 352×32 column of gammas and 𝒥̃ the 32×352 row; 𝒥_H and 𝒥̃_H are the same with (HΓ)^μ.
- Then P₁(Y) = 𝒥Y𝒥̃. Hence tr₃₅₂[P₁(Y)𝒮_B P₁(Y′)𝒮_A] = tr₃₂[Y Ŝ_B Y′ Ŝ_A], with effective lines Ŝ = 𝒥̃_α 𝒮 𝒥_β.
- So the C-line kernel (F₄ and the Π-identities of D4) applies unchanged.
- A Pauli-H vertex adds two terms, −2 Y with α or β switched to H on the adjacent line end.

**Line identities (checked, exact: `d5_pauli_check.py`; proved by Clifford algebra).**
- 𝒥̃S9(q) = −4q (scalar row) and S9(q)𝒥 = −4q.
- 𝒥̃S9(q)𝒥 = −4q̸ and 𝒥̃_H S9(q)𝒥 = −4(Hq)̸.
- (𝒥̃_H S9(q))_s = AΓ_s + 9(HΓ)_s q̸ − 2trH q_s, with A = trH q̸ − 2(Hq)̸.

**Consequences for the effective lines.**
- Lines with one RS insertion reduce to Σ r_ρ c_σ V^{ρσ}(q) with r, c as above.
- Lines with two insertions reduce to (r·V₁) S9 (V₀·c).
- The momentum dependence of V is affine, V = V₀ + Σ q_a V_a. The block tensors are precontracted, so every effective line is a GEMM plus a few 32×32 products.

**What the reduction does and does not probe.** The full 352-component structure (S9 and every term of the RS–H vertex) enters through these contractions. The middle propagator of a same-line double insertion enters with its full vector-spinor structure. The Pauli vertex enters only through its Γ·ψ projection; that is the defining restriction of the [P₁P₁] piece.

**Validation (checked, exact, mod p).**
- `d5_validate.py` compares the fast evaluator with the direct 352-dimensional evaluator (`brute`).
- `brute` builds every Pauli vertex as a 352×352 matrix per 3-form index c of the C-line factorisation and multiplies full 352×352 line operators.
- Result: equal (up to the known factor 2^{1+n_C}) on **all 26 graphs** of gauge1, and on the vertex graphs of the mutation case.

## 3. [P₁P₂] and [P₂P₂] (open; reduction written, partly validated)

**[P₁P₂] reduction.**
- (P₁ₓ, P₂ᵧ): Σ_{ρσ} tr₃₂[Y (a^B_ρ g′_L^σ) Y′ (g′_R^ρ b^A_σ)], with a^B = 𝒥̃_{g_R(x)}𝒮_B (free column) and b^A = 𝒮_A𝒥_{g_L(x)} (free row).
- (P₂ₓ, P₁ᵧ) is the mirror expression.
- The index sums collapse whenever a half-line is a scalar row or column (−4q). They stay at 11 or 121 kernel calls when both half-lines carry insertions.

**Validation and cost.**
- `fast_p1p2` in `d5_core.py` equals the brute-force value on the graphs tested (A|B, C|C, x|y, x|A, A|x).
- The cost is 121 BLAS-F₄ kernel calls per point for the kites A|B and B|A, and 11 × (C-line term pairs) for the C-carrying kites: about 5·10⁸ flops per point, so about 1 CPU-hour per kite graph. Generation was therefore not attempted this session.

**[P₂P₂].** A crossed four-index contraction (11⁴ index combinations per kernel). It needs a Clifford-basis kernel:
- in the basis {Γ^A, |A| ≤ 5}, F₄ and the membership-restricted F-maps are diagonal, and multiplication by Γ^μ is a signed permutation;
- so the index sums become gather/scatter operations of 1024-vectors instead of 1024×1024 matrix products;
- this needs compiled code (gcc is available) for speed.

This is the main item for the next session.

## 4. D5.2: one explicit strict H′ coordinate at N = 2 (ghost-Pauli sector)

**Variables.**
- l₁ = (u₁, x₁₁, x₁₂, y₁, s, 0, …) and l₂ = (u₂, x₂₁, x₂₂, y₂, t₁, t₂, 0, …): 11 variables.
- y = e₃ component, a strict direction of H′. The spectators s, t₁, t₂ live in e₄…e₁₀ and are converted to O(7) Gram invariants.

**Moments (`d5g_moments.py`).**
- plane2: O(2) average of the W block, then Wishart_ν with ν = 2 − 2ε; y exact Gaussian; spectators Wishart₇. Matched to Wishart_{D−1}.
- plane10: exact O(10) moments of (x)(y)(c).
- ambient: exact Gaussian in all 10 transverse directions.
- regmut: ν′ = 2 − ε.
- Checks:
  - all four schemes agree at ε = 0;
  - l⊥·l⊥ = s₁₁ in plane2 and plane10;
  - **consistency with D4 (checked, exact):** for every D4 monomial with an 8-dimensional spectator Gram, the expansion c₁₁ → y₁² + c₁₁′ (etc.) gives identical maps (1712 checks).

**Generator.** `d5g_fast.py` is D4's fast generator with 11 variables. For gauge1 the x|y and x|A numerators equal D4's after the same expansion (`d5g_probe.py`, checked exact).

**Polarisations (gaugeH).**
- H₁ = k⊗e₃ + e₃⊗k, a gauge vector purely in H′, and H₂ = sym(e₀e₃) + sym(e₁e₁).
- Only the reflection-even pairing H₁_{03}H₂_{03} survives.
- A one-graph probe is nonzero in ambient (`d5g_probe.log`).

## 5. Results (summary; details and tables in REPORT-D-0005)

**[P₁P₁], gauge1 (checked, exact).**
- plane2 = plane10 = 0 through ε³, at ε = 1/7, and at 40 rational ε.
- ambient: finite violation 1796910334π/301253676709147036875; regmut: exactly ½ of it.
- Group poles (units π/87028926967125): sunset 12684, nested −25368, same-line 16030, kite −3346. They cancel only in the sum.
- plane10 = 0 is the end-to-end check of the new rules, since ordinary momentum continuation must preserve the identity.

**[P₁P₁], gauge2 (checked, exact).** plane2 = plane10 = 0 (series, ε = 1/7, 40-point scan). ambient: finite 15649432π/32442703645600450125; regmut: exactly ½ of it.

**[P₁P₁], non-gauge control (checked, exact).** Every scheme has the same nonzero pole, 14120312π/55257753854642625.

**[P₁P₁], vertex mutation (checked, exact).** Every scheme gets the pole −896π/29009642322375. It sits only in the vertex-insertion groups: sunset 4228 → 2996, nested −8456 → −8120 (units π/29009642322375).

**D5.2, gaugeH (checked, exact).**
- plane2 = plane10 = 0 (series, ε = 1/7, 40 points).
- gaugeH is the O(10) image (e₁ → e₃, e₂ → e₁) of D4's gauge1, so the O(10)-invariant schemes (ambient, plane10) reproduce D4 exactly, group by group.
- plane2 and regmut are not O(10)-invariant and differ from D4. For example, the plane2 sunset finite part is −9.553·10⁻¹⁰ against −9.732·10⁻¹⁰, and the regmut series differs from O(ε²) on. So the plane2 zero for a strict-direction polarisation is a separate cancellation.
