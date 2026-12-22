# REPORT-ck-measure: the two-loop measure of the Cederwall–Karlsson pure-spinor prescription

Theorist (Claude), 21 Nov 2026, 13:36–15:00 (UTC+4). Brief: `BRIEF-ck-measure.md`. Own sandbox, no helper agents, no access to the project machines. Interim findings 0–6 went to Urs in chat as they arose; this report supersedes them.

Labels:
- **Proved:** a complete argument under the stated premises; where marked *(checked)*, also verified exactly in the sandbox.
- **Conditional:** premises listed.
- **Heuristic:** plausibility only.
- **Not done.**
- **(reader):** a statement about a third-party paper as returned by the web reader, which paraphrases. I could not see the PDFs. Equation and footnote numbers of those papers are the reader's.

**Correction to the brief.** arXiv:2305.19898 is Ben-Shahar–Guillen (superspace expansion of the 11D linearized superfields). The Cederwall–Karlsson loop paper is arXiv:1212.5175; M1 is taken from it.

**Papers.** No paper is missing for the arguments below. What is missing is verbatim sight: 1212.5175v2, 1412.5983v3, 1703.05116v2 and 2212.13653v1 were read through the reader; of 2006.06022 and hep-th/0509120 only the abstracts. Item D1 lists the textual facts that C should confirm against the PDFs.

Notation is C's: Q = q + s with q = λD, s = r∂_λ̄; b = b₀ + b₁ + b₂ + b₃ (CK eq. 2.30); R^a = R₀ + R₁ + R₂; η = (λγ^{ab}λ)(λ̄γ_abλ̄); M_ab = (λ̄γ_abλ̄); V = the D-vector of b₀ (b₀ = V·D); G = bδ/□; B[Y] = STr_reg([Q,Y]) the boundary functional of the regulated λ-integration; Λ-word = C's Ward word with one leg replaced by a gauge parameter; m = integrand r-degree; n_Θ = number of regulator rows; K = m + n_Θ; channel Ω∘Q^{23−K}.

## 0. Verdict

1. **CK's text does not fix one two-loop integrand. It fixes Feynman rules and regulators, and it identifies different assemblies of them by using b² = 0.** *(reader, checked twice)* CK use {b,b} = 0 in the Fig. 1 caption, to join two propagators by Q into one ("since {Q,b}=p² and {b,b}=0"), and in §3.4.2. They say in §2.3.2 that the full calculation was not performed. Karlsson (1412.5983, App. C) verified bb = 0 at r⁰ only and writes that she "deem[s] it extremely likely"; her D-count (4.11) and §3.1 use it. With C's b² ≠ 0 at r¹, these identifications fail by explicit Q-exact terms (item 3).

2. **M1 (the prescription, assembled; §2).** *Conditional on the reading.* One global Z with regulator e^{−λλ̄−rθ}; one b on each of the n + 3 internal lines; loop variables (p^I, D^I, N^I, N̄^I, S^I) and a regulator e^{{Q,χ_I}} per loop; a line shared by both loops carries the sum of the loop variables. *Proved by exact enumeration under C's capacity rules (checked: the rules reproduce C's corrected sector table to the last digit):* at four points only the planar and non-planar double boxes fill the 9 + 9 normal D^I slots; the minimal sector is m = 11 with a single operator multiset (4 b₀, 3 b₁ₐ, all eight loop-side R = R₁, externals R₀), 81 + 108 patterns. Twelve choices are left open or are fixed only through b² = 0 (§2.4).

3. **M2 (boundary terms from the choices; §3–4).** *Proved (checked).* Any two propagators h, h′ with {Q,h} = {Q,h′} = 1 satisfy h′ − h = [Q, h h′]. So "order of b's", "b² terms", "slice", "which b-ghost" and CK's own η-smoothing are one mechanism: each changes the integrand by [Q, K] with K = h h′ on one line, and adds Ward words of one type, **K-words**: the diagram with one propagator replaced by the ghost-number −2 insertion K, inside the same B that C computes. *Proved:* the regulator scales (ρ in e^{−ρ(λλ̄+rθ)}, k and the ratio in χ_I) add no boundary terms at all. Changing the shape of χ does add words.

4. **M4 (b² inside the function class; §5).** *Proved (checked on a toy).* b² = {Q, b³/□}; the only denominator outside the η-class is □ on the same line. C's "new denominator" (gλ)·x of REPORT-C-0006 is a multiple of □ for x = V. Moreover the η-class has no Q-cohomology at all: ξ_η = η⁻¹M_ab(λγ^{ab}θ) has qξ_η = 1, so every closed operator is exact in the class. Exactness is therefore not the question; pole orders are, and they are measured by B on K-words. There is no separate algebraic obstruction. *Not decided:* a primitive that is both local and manifestly supersymmetric. *Observation:* the Berkovits–Guillen quartet argument yields no primitive, because its homotopy annihilates b.

5. **M3 (what argument decides; §6).** *Proved:* C's supersymmetry localization and parity rule extend verbatim to every insertion built from b, Q, □⁻¹, R, T, and to any loop order; only even K contributes. *Proved, given the enumeration:* at two loops and four points m ≥ 11, so the rule "sector m carries t̄^{7−m}" excludes nothing, and the localization filtration starts at Ω∘Q¹¹. *Heuristic:* for one-loop K-words C's counting gives the same threshold m = 7 as for Λ-words. Vanishing classes that are proved are listed in §6.4. Everything else needs computation; the residual cases are named in §6.5.

6. **What the E₀ test tests (§4.3).** *Conditional.* CK's own cure for the η-poles (their eq. 3.7) commutes with Q and fixes □, so it replaces b by another b-ghost b_ε. If b_ε and the smoothed vertices are bounded at the Cartan locus, CK-with-(3.7) satisfies every Ward identity of this type at ε > 0 by construction, and C's E₀ defect measures the difference "E₀ minus CK's smoothing" through the K-words interpolating b → b_ε. Whether b_ε is bounded is open. It is first on D's list because it decides what a nonzero E₀ number means.

7. **Bearing on the three outcomes of the brief.** Nothing here decides between them. It changes what each requires. "CK admissible" needs B = 0 on K-words as well as on Λ-words. "CK well-defined but breaking" yields a representative of Â₂ only up to the K-word values; that is harmless at class level iff those values are local functionals. Nonlocal K-word values would mean the prescription is not one object.

## 1. What was computed

Three scripts, exact arithmetic, all in the zip (§9):
- `M01_lemmas_check.py`: the operator identities of §3 on random finite-dimensional graded complexes with b² ≠ 0, over Q, three seeds; 33 of 33 checks pass at each seed.
- `M02_class_acyclic_toy.py`: the acyclicity of the η-class and the failure of the quartet homotopy at weight 0, symbolically on a small non-minimal toy.
- `M03_sectors.py`: pattern counts by r-degree under C's capacity rules, for the one-loop pentagon (validation), pentagon K-words, and two-loop skeletons.

No boundary term B was evaluated. No 11D tensor was built.

## 2. M1: the prescription, written out

### 2.1 What CK state *(reader)*

- **Action** (2.2): S = κ⁻²∫[dZ] (½ψQψ + ⅙(λγ_abλ)(1 − (3/2)Tψ)ψR^aψR^bψ). ψ has ghost number 3 and is its own antifield (footnote 11).
- **Measure** (2.22): [dZ] = d¹¹x d³²θ [dλ][dλ̄][dr], ghost number −7.
- **Convergence** (2.26): ξ^x needs x > −23 (ξ = λλ̄); σ^y needs y > −12, with σ² ~ η/ξ² and [dZ] ~ σ¹¹dσ. This agrees with C's chart: t⁴dt for [dλ], dt̄ for the pinned r, and s⁶ for the six fibre r's. Karlsson's footnote 15 (each r carries σ⁻²) is C's rule "each integrand r costs one t and one t̄".
- **Global regulator** (3.1): e^{{Q,χ}} = e^{−λλ̄−rθ}, χ = −λ̄θ. §3.2.1 says it may be inserted anywhere before the superspace integration. The text does not say whether it appears once per diagram or once per vertex; one global Z remains after the δ-functions, so I take it once.
- **Propagator** (2.29), Fig. 2: G = (b/□)δ(Z − Z′), Siegel gauge, with {Q,b} = □ and bψ = 0 on shell. It is ultralocal in the pure-spinor variables.
- **Vertices** (§3.1): one [dZ] per vertex. R^a and T act on the connected fields and, CK say, may be moved between them by partial integration.
- **Loops** (3.9)–(3.13): each δ(0) is replaced by loop variables ζ^I = (p^I, D^I, N^I, N̄^I, S^I) with shifts ∂ → ∂ + ∂^I etc.; regulator e^{{Q,χ_I}}, χ_I = −k(N S + N_ab S^ab), k > 0; the measures (3.10) are called schematic; the net effect is λ⁷ d⁹D^I d¹¹p^I per loop, so nine D^I per loop must come from the integrand. A propagator shared by several loops depends on all their loop variables (footnote 17).
- **η-poles** (3.2), (3.7): each singular operator is smoothed with its own auxiliary (f, f̄, g, ḡ); one smoothing handles at most η^{−11/2}; consistency is asserted, not proved (§3.2.1).
- **r-conversion** (3.14): r is traded for D through the loop regulator once the r-power exceeds 23 + 9L (§3.3.2). By CK's own count (4.5) this is not triggered at L = 2 with four legs. Karlsson replaces the bound 23 by an effective cap r¹⁵.
- **Two loops** (§3.4.2, Fig. 3): at most three propagators contribute D²: one per loop and one shared.

### 2.2 The assembled two-loop expression *(my assembly; conditional on 2.1 and on C's reading C4.2, C5.2.1)*

For on-shell Q-closed externals Ψ₁ … Ψ_n:

A₂ = Σ_Γ |Aut Γ|⁻¹ ∫∏_e dτ_e ∫d¹¹p¹ d¹¹p² ∫[dZ] e^{−λλ̄−rθ} ∏_{I=1,2} ∫[dD^I][dN^I][dN̄^I][dS^I] e^{{Q,χ_I}} · W_Γ.

- Γ runs over the two-loop graphs built from the cubic vertex (λγ_abλ)ψR^aψR^bψ and the quartic vertex with T, both **symmetrized over their legs**.
- W_Γ is the symbol of the contraction: on each internal line e the operator b(D + D_e, ∂ + ip_e, N + N_e)·e^{−τ_e□_e}, with (D_e, p_e, N_e) = Σ_I ε_{eI}(D^I, p^I, N^I) and ε_{eI} ∈ {0, ±1}; every derivative also acts on all coefficient functions and externals downstream (C's ⋆-product).
- After the N, N̄, S integrals each loop contributes U(D^I)/det B (REPORT-C-0005 C5.2.1), regular and nonzero at the Cartan locus.
- In "theta" form: three chains of operators G V(Ψ) G V(Ψ) … G joined at two inner cubic vertices. Chain 1 carries ζ¹, chain 2 carries ζ², chain 3 carries ζ¹ + ζ².
- All b's, R's and T sit at the same point (λ, λ̄, r). There is one Cartan locus, and the E₀ defect formula of NOTE-C-0012-1 applies unchanged with Ω the two-loop coincident kernel.

Where the b-ghosts sit: one on every internal line, n + 3 of them at two loops (n + 3 − q with q quartic vertices). The moduli are the Schwinger parameters τ_e with flat measure. Since [b, □] = 0, the position of b relative to e^{−τ□} on its line is immaterial *(proved)*.

*Remark (from memory, not re-read).* Berkovits' non-minimal multiloop prescription, in its particle limit, has 3L − 3 b-insertions on the vacuum skeleton and integrated vertex operators on the lines. It is related to the form above by turning G V G into integrated vertices {b, V}. Moving a b past an integrated vertex {b, V₁} costs [b, {b, V₁}] = [b², V₁], so this equivalence also holds only up to b²-terms. The brief asks for CK's prescription; I take the field-theory form above as that.

### 2.3 What is forced at four points *(proved by enumeration; `M03_sectors.py`)*

Rules used, all C's (REPORT-C-0005 C5.2.6, C-0007 C7.2.1, erratum in C-0008): r-degree and normal-D^I capacity of b₀ (0, 1), b₁ₐ (1, pair rule), b₁N (1, 0), b₂ (2, 1), b₃ (3, 0), loop-side R₀ (0, 0), R₁ (1, 1), R₂ (2, 0); x terms b₁ₐ in the same loop variable supply x + 1 together; outer vertices with one R on the external leg and one on a loop leg. Two-loop additions, both the symmetry arguments of CK §3.4.1 applied per loop variable: (i) the two rows of a b₁ₐ double on the shared chain may not both go to a variable whose own chain already has a double; (ii) the two R₁ rows of one vertex may not both go to the same variable.

- **Validation.** For the one-loop pentagon these rules give 55, 401, 2045, 7400, 21830, 53055, 110847, 200215, 318665, 447825, 561205, 626498 patterns at m = 4 … 15, 2,304,212 at m = 16 … 23, total 4,654,253, and the ω-free row 55, 401, 1335, 2695, … This is REPORT-C-0008's corrected table exactly.
- **Skeletons.** Write (n₁, n₂, n₃) for the numbers of outer vertices on the three chains. With four legs, (2,2,0) (planar double box) and (2,1,1) (non-planar) fill the slots. (3,1,0), (4,0,0) and (3,0,1) do not: a triangle or bubble sub-loop cannot supply nine rows. Relabelling which chain is shared gives the same counts (checked).
- **Saturation.** At most 18 rows are available, which is Karlsson's (4.11): 10 + 2j. Exactly 18 are needed. So nothing is free on the loop side.
- **Minimal sector.** m = 11, one operator multiset: 4 b₀ and 3 b₁ₐ (one on each chain), all four outer loop-side R = R₁, all four inner R = R₁, all four external R = R₀. Patterns: 81 planar, 108 non-planar. All D's are loop D's, so this sector factorizes as (θ-integral of the legs) × (kinematic determinant), as C's m = 4 sector did.
- **Higher sectors** (planar): 486 at m = 12 (324 with one external R₁, 162 with a second b₁ₐ on a chain), 1917 at m = 13, 5292 at m = 14, 11646 at m = 15. The only freedom is external R₀ → R₁, R₂; b₀ → b₂; extra b₁ₐ acting once on the fields.
- **More legs.** Five legs: m ≥ 10. Six legs: m ≥ 9.
- These capacity rules are statements in the Grassmann algebra of the loop D's and do not use b² = 0. CK's and Karlsson's *momentum* (UV) counts do use it; that is for track E.
- Diagrams with the quartic vertex have one line fewer and should fail the count at four legs. *Not enumerated.*

### 2.4 Choices the prescription leaves open

| # | choice | how CK fix it | status |
|---|---|---|---|
| O1 | which b-ghost: CK (2.30), Berkovits–Guillen, Guillen 2212.13653, the adjoint b† | (2.30); Q-equivalent b's treated as interchangeable (cf. their 2.33) | genuinely open once b² ≠ 0 |
| O2 | b/□ or bQb/□² on a line | identified in Fig. 1 by b² = 0 | differ by b²Q/□² |
| O3 | the slice: ker b or im(bQ) | Siegel gauge | ker b is not preserved by b/□; im(bQ) is (§3, L3) |
| O4 | which end of a line b acts on (ordering of ∂_λ against coefficients) | not discussed | b versus b†; open until b† is computed |
| O5 | which legs R, T act on at a vertex | said to give the same result after partial integration | use the symmetrized vertex; placements differ by T-terms and regulator terms |
| O6 | converting to a worldline form with integrated vertices | not used | costs [b², V₁] |
| O7 | external representatives (Siegel gauge on legs) | bψ = 0 on shell | C's Λ-words (C5.1) |
| O8 | global regulator: scale ρ, shape of χ, where it sits in the word | may be inserted at any point (§3.2.1) | scale: no effect (L7); shape and position: χ-words |
| O9 | loop regulator: k, ratio of the two terms, measure normalization | k > 0; measure schematic | k and ratio: no effect (L7); normalization = C's ω-slice |
| O10 | treatment of η-poles: (3.7) with ε and number of repetitions; or E₀; or E_c | (3.7) | (3.7) is itself a change of b (§4.3); E₀/E_c are schemes |
| O11 | r-conversion (3.14) and the r-cap | threshold 23 + 9L; Karlsson: cap 15 | not triggered at four legs by CK's count |
| O12 | loop-momentum routing and UV cut-off on τ or p | power counting only | not a Cartan matter; track E |

## 3. Lemmas

Throughout: Q odd, Q² = 0; b odd; {Q,b} = □; [□, b] = [□, Q] = 0. Brackets are graded. A "propagator" is an odd h with {Q,h} = 1 on off-shell lines, e.g. h = b/□.

**L1 (change of propagator).** *Proved (checked).* If {Q,h} = {Q,h′} = 1 then h′ − h = [Q, h h′].
Proof: Q h h′ − h h′ Q = (1 − hQ)h′ − h(1 − Qh′) = h′ − h. ∎
More generally every Q-closed operator X is exact off shell, X = [Q, hX]. So the propagators form an affine space over the exact operators, and it is convex.

**L2 (b² and b³).** *Proved (checked).* [Q, b²] = 0 and {Q, b³} = □b². Hence b² = {Q, b³/□}.
Proof: {Q,b³} = {Q,b}b² − b{Q,b}b + b²{Q,b} = □b². ∎
At order r¹: (b²)₁ = {q, (b³)₁}/□ with (b³)₁ = b₀·(b²)₁. In C's notation (b²)₁ = rW·D, and, up to a multiplicative term that q annihilates, this is C's σ = ψ^{XY}D_XD_Y with the auxiliary spinor x = V: then (gλ)·x = (gλ)·V = {q, b₀} is a multiple of □.

**L3 (the square-zero propagator and its slice).** *Proved (checked); Lagrangian property conditional on b = b†.* Put h̃ = hQh = bQb/□². Then {Q,h̃} = 1 and h̃² = 0, although h² = b²/□² ≠ 0. Further hQ and Qh are complementary projectors, im(h̃) = im(hQ) = im(bQ), and h̃ inverts Q on im Q. So h̃ is the propagator of the slice L_b = im(bQ). If b is self-adjoint for the BV pairing, L_b is Lagrangian: it is isotropic because Q h² Q = 0, and complementary to the isotropic im Q.
Proof of h̃² = 0: (bQb)(bQb) = b·Q b² Q·b = b·b² Q²·b = 0, using [Q,b²] = 0. ∎
Consequences. (a) b·(b/□) = b²/□ ≠ 0: b/□ does not preserve ker b (C6.1 item 4b). (b) CK's Fig. 1 identity fails by an exact term: b/□ − bQb/□² = b²Q/□² = [Q, b³Q/□³]. (c) Both b/□ and bQb/□² are legitimate propagators; only the second belongs to a slice.

**L4 (the η-class is acyclic).** *Proved (checked on a toy).* Let ξ_η = η⁻¹M_ab(λγ^{ab}θ). Then qξ_η = η⁻¹M_ab(λγ^{ab}λ) = 1. Put ρ_η = sξ_η, which is nilpotent, and H = ξ_η(1 + ρ_η)⁻¹. Then QH = 1, and H has η-poles only and is polynomial in r and θ. Hence every Q-closed operator X satisfies X = [Q, HX] inside the η-class.
This is REPORT-C-0005 C5.1 item 2 with the Cartan denominator instead of λλ̄. By order count ξ_η ~ t̄/(t t̄) = 1/t on the contour, like a Cauchy kernel. The primitive HX is local but depends on θ explicitly, so it does not commute with the global supercharges.

**L5 (the quartet homotopy gives nothing on b).** *Proved.* Let K̄ = λ̄·∂_r. Then {s, K̄} = N̄ := λ̄∂_λ̄ + r∂_r and {q, K̄} = 0, so [Q, K̄X] = N̄X for closed X. For N̄-weight n ≠ 0 this gives a primitive K̄X/n with no new pole *(checked on the toy)*. But every term of b has N̄-weight 0 (η^{−(p+1)} carries −2(p+1), L^{(p)} carries +2(p+1); this is C2.1's β + ρ = 0), and K̄ annihilates b: K̄ turns one factor (λ̄γr) of L^{(p)} into a second M, and L^{(p)} is antisymmetrized over its index pairs (CK 2.31, reader; C's L₁ = MP − PM agrees). So K̄(b²) = 0.
*(reader)* Berkovits–Guillen argue after their (3.21) that {b,b} = R^αG_α is BRST-trivial because the cohomology is independent of R; Guillen 2212.13653 asserts {b,b} = QΩ and sketches it. Neither gives Ω. By L4 exactness is true but empty; by L5 the quartet route produces no primitive of bounded pole order.

**L6 (K-words on cuts).** *Proved under C5.1's premises P1–P4.* Change the propagator on one line e from h to h′ and take the residue on the poles of all other internal lines (the quadruple cut for a pentagon; all lines but e at two loops). Then
Res[A(h′_e) − A(h_e)] = Res B[Γ_e[K]], K = h h′,
where Γ_e[K] is the diagram with line e carrying K.
Proof: as C5.1. [Q,K] = h′ − h; Q commutes with the vertices on closed legs; each [Q,G] = 1 is a contact term that removes a pole of the residue; the remainder is STr_reg([Q,·]). ∎ *(The telescoping, signs and contact terms were checked in finite dimensions, where B = 0.)*
Without the cut the contact terms cancel between graphs by the master equation, as for any change of gauge fixing. *Not re-derived here.*

**L7 (regulator scales).** *Proved by change of variables; premises P1–P4 of REPORT-C-0002 C2.1.*
(a) C's scaling S″: (λ, λ̄, r) → (sλ, sλ̄, s²r), θ, x, D, loop D^I fixed, is a legitimate change of variables (r is a Berezin variable). It preserves the contour and the constraints. Measure × integrand is invariant because every operator, the minimal externals, the loop measure and the loop regulator have weight minus ghost number zero (C2.1), and the total ghost number is zero. The regulator goes to e^{−s²ρ(λλ̄+rθ)}. Hence the regulated integral of any word, and its E₀ defect, are independent of ρ, provided the Cartan scheme commutes with S″. E₀ on a degree-0 normal coordinate (t = λ₇/λ₀ on C's lines) does. With a coordinate of degree d the finite part shifts by −2d·log s times the residue at u = 0 of the integral itself.
(b) Rescaling (S^I, N̄^I) has unit Berezinian (23 fermions, 23 bosons), so k drops out. U/det B depends only on T_λ and the ω-slice, since both U and det B pick up the same determinant under a change of the map u; so the ratio of the two terms of χ_I drops out.
Corollary: C need not scan ρ or k. A dependence on them would signal an error or a pole at u = 0.

**L8 (localization, general form).** *Proved, as REPORT-C-0008 C8.1 item 1.* Let X be any word, at any loop order, whose operators lie in the algebra 𝒜 generated by b, Q, □⁻¹, R^a, T, (λγ_abλ) with θ-independent coefficients, and whose legs carry momenta summing to zero. Then pointwise in (λ, λ̄)
Ω(Q_{ε₁}⋯Q_{ε_k} X) = ±Ω^{[(ε₁·r)⋯(ε_k·r)]}(X).
Proof: every element of 𝒜 commutes with q_ε; the loop variables and loop regulators are q-invariant; only rθ in the global regulator fails to commute; the θ-Berezin integral of a total supercharge variation vanishes. ∎ K = h h′, b³/□ and b³Q/□³ lie in 𝒜. The primitive HX of L4 does not.

**L9 (parity).** *Proved.* Count Grassmann parity in (θ, r, D^I, S^I). There are 55(L + 1) Berezin integrations. Physical legs are odd; b, T, Q are odd; R, (λγλ), the regulators and K = h h′ are even. For a Λ-word with even Λ, and for a K-word with all legs physical, at any L and any n, with or without quartic vertices, the integrand has the right parity iff K = m + n_Θ is even. For the amplitude itself K = 23. So Ω∘Q^{23−K} ≡ 0 for odd K for all words considered here. (In the pinned defect formula the pin takes the place of one ε; the rule in terms of K is unchanged.)

**L10 (a Q at the closing point).** *Conditional on the loop-variable reading of C5.2.1; not validated numerically.* If a word ends with Q next to the closing point, Q enters through its symbol λ·D^I + r·N̄^I. The first term is annihilated by the 23 U-rows, because λ ∈ T_λ and ∂_λ-operators to its left keep it in T_λ. The second contributes only by contracting an N^I through the regulator's N N̄ Gaussian. So such a word vanishes in every ω-free sector, and otherwise equals the sum over N-carrying operators of the word with that N removed and one extra r.

**L11 (closed words).** *Proved; the second sentence uses C2.1's corollary that E₀ has no apex term.* If Y is Q-closed away from the singular loci then B[Y] = STr_reg([Q,Y]) = 0. In terms of the defect formula: the residue density ĝ_{−5,0} of a closed word integrates to zero over the Cartan locus (a global residue theorem), though it need not vanish pointwise. This is a control for any integrated residue, and a caution for pointwise ones.

## 4. M2: the boundary terms from the choices

### 4.1 Summary

| choice (§2.4) | is the change Q-exact? | primitive on the line | Ward words added | label |
|---|---|---|---|---|
| O1 which b-ghost, b → b′ | yes | K = b b′/□² | K-word Γ_e[b b′/□²] | proved (L1, L6) |
| O2/O3 b/□ → bQb/□², slice | yes | b³Q/□³ (or h h̃ = b²/□² − b³Q/□³) | Γ_e[b³Q/□³]; by L10 only ω-type sectors | proved (L3); L10 conditional |
| "the b² terms" | yes, b² = {Q, b³/□} | b³/□ | the same family | proved (L2) |
| O4 b → b† | yes | b b†/□² | K-word; absent if b† = b | proved (L1); b† not computed |
| O5 vertex placement | exact on closed legs plus contact | T on a leg | T-word: one vertex replaced by the T-structure on a physical leg | conditional (R^a first order; (λγ_abλ)[R^a,R^b] ∝ {Q,T}, C4.1 item 4) |
| O6 worldline form | yes | [b³/□, V₁] | Γ with [b³/□, V₁(Ψ_j)] inserted | proved algebra; prescription from memory |
| O7 external gauge | yes | Λ | C's Λ-words | C5.1 |
| O8/O9 regulator scales ρ, k, ratio | no change at all | – | none | proved (L7) |
| O8 shape or position of χ | yes | ∫₀¹ds e^{−s{Q,χ}} δχ e^{−(1−s){Q,χ}} | χ-word: the word with that insertion at the closing point | proved algebra; not analysed further |
| O10 η-smoothing (3.7) | yes, it is b → b_ε | b b_ε/□² and the analogue at vertices | interpolation K-words | conditional (§4.3) |
| position of b along its line | no change | – | none | proved |
| O12 routing, UV cut-off | not a Cartan matter | – | – | track E |

So no choice is "Q-exact only up to terms outside the function class". Each is exact with a primitive in 𝒜; what remains is whether B vanishes on that primitive.

### 4.2 The K-words in a form D can evaluate

- **Object.** For the pentagon: the chain V(Ψ₁) G V(Ψ₂) G V(Ψ₃) G V(Ψ₄) G V(Ψ₅) K_e with all five legs physical, on the quadruple cut of the four G's, line e off shell. K_e = b b′/□_e² is two consecutive b-operators with the same line momentum and a number □_e⁻². C's engine needs nothing new for this.
- **Quantity.** The same as for Λ-words: the pinned double-Laurent coefficient ĝ_{−5,0} of the coincident kernel (NOTE-C-0012-1), then the integral over the Cartan locus.
- **Grading.** L8 and L9 apply: channels Ω_K∘Q^{23−K}, K even.
- **Legs.** All five legs are physical, so the leg factor is O(t⁵) instead of O(t⁴) (REPORT-C-0009 C9.1a item 1).
- **θ-factor.** Five closed odd legs need an odd number p = n_Θ + n_act of extra θ-rows, where n_act counts external R₁. With p = 0 rows the θ-factor is ∫d³²θ of a product of closed legs, which vanishes (C6.2 item 8, proved). For vacuum-type legs C observed that at least three insertions are needed (C8.2, C9.2). *So p ≥ 3 for vacuum legs (C's observation, not a theorem).*
- **Sectors** (`M03_sectors.py`, generic b′, i.e. the rows of b′ independent of those of b): m_min = 3 with 20 patterns; 210 at m = 4; 1560 at m = 5; 7699 at m = 6; 30323 at m = 7, of which 7700 have n_act = 2 (2600 ω-free).
- **b²-type insertions** (b′ sharing b₀ and b₁ₐ with b): the D³ part of b₀b₁ₐ + b₁ₐb₀ cancels and (b²)₁ = rW·D supplies one row. Then m_min = 5 by hand (heuristic count). The generic table is an upper bound for this case.
- **b³Q/□³** (O2/O3): use L10 after it is validated; the word lives in ω-type sectors only.

### 4.3 CK's smoothing is a change of b *(conditional on (3.6)–(3.7) as read)*

(3.7) conjugates an operator by e^{iε{Q, gW + f̄V}} and integrates over (f, f̄, g, ḡ) with the weight e^{−{Q, f̄g}}; Q acts on the auxiliaries by (3.6). The map O ↦ O_ε therefore commutes with Q, and it fixes □. So {Q, b_ε} = □: b_ε is a b-ghost, and b_ε − b = [Q, b b_ε/□] by L1. The same holds for the vertex operator (λγ_abλ)R^a⊗R^b smoothed as a whole.

Consequences:
- If b_ε and the smoothed vertices are bounded near the Cartan locus for ε > 0, then B ≡ 0 on all words at ε > 0. The smoothed amplitude is ε-independent, gauge invariant, and independent of the choice among smooth b's. CK-with-(3.7) then passes every test of the type C runs.
- In that case, by L1 and L6 applied line by line, A_{E₀}[b] − A[b_ε] is the E₀ boundary functional on the K-words interpolating b → b_ε (and their vertex analogues), and the E₀ Λ-defect is the gauge variation of that difference. A nonzero E₀ defect would then say that E₀ is not CK's scheme. It would not say that CK breaks the Ward identity.
- Boundedness is not established. One smoothing handles at most η^{−11/2} *(reader)*; the projector inside W has denominators (λf̄) and (λγ_abλ)(f̄γ^{ab}f̄) *(reader, their eq. 3.4)*; REPORT-C-0003 C3.1 found the critical term moving to the joint apex, conditionally. These three points are the same open question seen from three sides.

## 5. M4: b² inside the function class

**Answer.** Yes, and the question as posed is empty; the sharpened question is open in one respect.

1. *Proved (L2).* b² = {Q, b³/□}. The primitive is supersymmetric and has η-poles only; it is non-local only through □ on the same line, which every internal line carries anyway. Its pole order exceeds that of b² by one b. C's denominator (gλ)·x is this □ for x = V.
2. *Proved (L4).* Inside the unrestricted η-class every closed operator is exact, b² = [Q, H b²], with a local but θ-dependent primitive. So "exact in the η-class" carries no information. CK's actual class is (2.26), integrability. It is not closed under products, and membership of a primitive in it is exactly the statement B = 0 on the corresponding word.
3. **The obstruction.** There is no algebraic obstruction class. The only possible obstruction is B on the K-words of §4. That is the boundary-term source the brief asks for, and it is already in the list.
4. *Not done.* A primitive that is local and supersymmetric. Because □b² = {Q, b³}, the class of b² in the local supersymmetric algebra is □-torsion. It vanishes iff b³ restricted to k² = 0 extends to a Q-closed local operator. At a fixed null momentum, and among all linear operators rather than those of 𝒜, there is no obstruction, by degree: on-shell cohomology sits in ghost numbers 3 and 4 only (conditional on that standard count), and b² lowers ghost number by 2. This primitive is not needed on loop lines. It would matter only for statements on cut or external lines.
5. *Status of the literature (reader).* CK: b² = 0 expected, not computed. Karlsson: r⁰ only. Berkovits–Guillen: {b,b} ≠ 0 but BRST-trivial, by the quartet argument (see L5); they add that this "may be good enough for consistency" and should be investigated. Guillen 2212.13653: {b,b} = QΩ asserted, Ω not given. The abstract of 2006.06022 makes no {b,b} statement; I did not read further.

## 6. M3: what argument can decide

### 6.1 Localization
*Proved (L8).* It extends to K-words and T-words, at any loop order. It does not extend verbatim to χ-words (χ = −λ̄θ does not commute with q_ε; each variation adds a term with ε·λ̄), nor to words built with the θ-dependent primitive H of L4.

### 6.2 Parity
*Proved (L9).* Only even K, for all words and all loop orders. Two loops, four legs: the minimal sector m = 11 with no regulator row is K = 11 and vanishes. The filtration is Q¹¹, Q⁹, …, Q¹ (K = 12, 14, …, 22).

### 6.3 The counting rule
- **Two loops.** *Proved given §2.3.* m ≥ 11 at four legs, ≥ 10 at five, ≥ 9 at six. C's rule gives a positive power t̄^{7−m} only for m ≤ 6. So the rule bounds nothing at two loops. If C's two heuristics extend additively (one t per integrand r; pinned t̄-order floor 0), the minimal sector has Ω/(det B)² ~ t^{−11} with t̄⁰ present: the pair (a, b) = (−5, 0) is allowed, six orders above the leading pole. *Heuristic.*
- **One-loop K-words.** *Heuristic.* The C10.3 rule, with the K-line columns counted like b₀ and b₁ₐ columns, gives normalized order −8 at m = 3; with legs t⁵, Ω_K/det B ~ t^{−m} again. If the pinned t̄-order is 7 − m as C measured for Λ-word families, the first sector that can reach (−5, 0) is m = 7, the same threshold as for Λ-words. With p ≥ 3: sector (m, n_Θ) = (7, 1) with two external R₁, channel Q¹⁵. The "one extra cancellation" behind 7 − m is unexplained, so this must be measured for the K-line.
- Karlsson's cap r¹⁵, if it holds for the integrand r-degree, leaves m = 11 … 15 at two loops, four legs. *(reader; not checked.)*

### 6.4 Classes that vanish, proved
1. All words in channels with odd K (L9).
2. All words on Q^k-descendant configurations with k > 23 − m_min (L8 with the enumeration): k ≥ 13 for the two-loop four-point Λ-word, and k = 12 by item 1.
3. Words whose legs are all closed, in any sector with n_Θ = 0 and no D acting on a leg: the θ-factor is ∫d³²θ of a product of closed legs and vanishes (C6.2 item 8).
4. Regulator-scale words: ρ, k, ratio (L7).
5. Closed words, integrated (L11).
6. *Conditional (L10):* the slice word b/□ versus bQb/□² in ω-free sectors.

### 6.5 Residual cases that need computation
- R1. Is b_ε bounded at the Cartan locus (§4.3)?
- R2. Is b† = b?
- R3. Pinned orders, then ĝ_{−5,0}, of one-loop K-words at m = 7 (b′ = Berkovits–Guillen b, or b† if different).
- R4. The slice word in ω-type sectors (after L10 is validated).
- R5. T-words, if C continues with an unsymmetrized vertex.
- R6. The two-loop minimal sector: orders first, value only if the orders allow and the cost is acceptable.
- R7. Every integrated residue: none exists yet for any word.

## 7. M5: specification for D

Ordered by what each decides per unit cost. "Orders" means t-order of Ω/det B at fixed generic λ̄ and pinned coordinate t̄-order on the contour, by C's methods (C0009_e1orders, C0011_sorders with the pin of NOTE-C-0012-1).

**D1. Reading check (about 1 hour; C has the PDFs).** Confirm: (a) 1212.5175 Fig. 1 caption uses {b,b} = 0 to join two propagators; (b) §2.3.2: full b² calculation not performed; (c) footnote 20 and the use of {b,b} = 0 in §3.4.2; (d) the exact form of (3.6)–(3.7) and of the projector (3.4); (e) 1412.5983 App. C, footnote 17, and the rules behind (4.11); (f) 1703.05116 (3.21) and the argument after it; (g) 2212.13653 §3.2. *Meaning:* any mismatch changes verdict 1 or §4.3 and should be reported before D2–D8.

**D2. Is b_ε bounded? (about 1 day).** Chain: none. Evaluate b₀,ε and R₀,ε from (3.7) on C's normal line as t → 0 at fixed ε: the Gaussian average over (f, f̄) of b₀ at the translated spinors, including the projector's denominators. *Expected:* b₀ ~ σ⁻¹ against an f-measure of 14 real normal dimensions, so finite if the projector poles are integrable. *Bounded:* CK-with-(3.7) is Ward-exact at ε > 0; C's E₀ numbers measure E₀ against CK's scheme (R1). *Not bounded or not integrable:* (3.7) does not define the amplitude; E₀ or E_c is the definition and C's test is the test.

**D3. b² data (about half a day; extends C0005_bb).** Compute (b²)₁ and (b²)₂ for CK's b. Check: (i) with x = V the denominator (gλ)·x in C6.1's ψ is a multiple of □; (ii) {Q, b³} = □b² at r¹ and r² on a superfield, as in C0005_bcheck; (iii) K̄b = 0 with K̄ = λ̄·∂_r; (iv) pole orders on the normal line of (b²)₁, (b²)₂, (b³)₁. *Expected:* t-pole of (b²)₁ at most 3. *Meaning:* fixes the pole budget of every b²-type insertion. A failure of (ii) would mean {Q,b} = □ or [□,b] = 0 fails somewhere and C4.1 needs rechecking.

**D4. The adjoint b† (about half a day).** With respect to the unregulated measure, compute b − b†: the terms where ∂_λ in N acts on the coefficient functions. *Zero:* O4 is closed; b/□ has a symmetric kernel. *Nonzero:* it is Q-closed; the Feynman rules see ½(b + b†); add the K-word with K = b b†/□².

**D5. One-loop K-words, orders (half a day to one day).** Chain: V(Ψ₁) G V(Ψ₂) G V(Ψ₃) G V(Ψ₄) G V(Ψ₅)·(b b′/□_e²), five physical Gaussian legs, quadruple cut, b′ = Berkovits–Guillen's b (C has it to r¹) and b† if D4 finds it different. Use the symmetrized vertex or record the placement. Families: m = 3 … 7 from the M03 table, ω-free first. *Expected (heuristic):* t-order ≥ −m; pinned t̄-order 7 − m; nothing can reach (−5, 0) before m = 7; at m = 7 the candidate is (7, 1) with n_act = 2 in channel Q¹⁵. *If some m ≤ 6 family has pinned t̄-order ≤ 0 at t-order ≤ −5:* the K-line breaks C's pattern and K-words are more singular than Λ-words; go to D6 at that m.

**D6. One-loop K-word value (gate: 1 CPU-day).** ĝ_{−5,0} for the cheapest allowed family of D5 at one prime, with the controls of D9; the closed-word control of L11 needs fibre integration first. *Zero for all tested families:* evidence that the pentagon cut does not depend on the b-choice. *Nonzero after integration over the Cartan locus:* CK's one-loop cut depends on the b-ghost; then decide locality in the external momenta. Local: a finite counterterm ambiguity, harmless for [Â₂]. Nonlocal: "CK ill-defined" in the brief's sense.

**D7. The slice word (half a day after validation).** Validate L10 against brute force on Λ(θ) ⊗ Λ(r) with a toy N-sector, as C validated the r-sector rules. Then the word for b/□ versus bQb/□² is: b³ on line e, Q at the closing point, i.e. the sum over N-carrying operators with that N removed and one extra r. *Expected:* zero in all ω-free sectors; first contributions at effective r-degree about 7 (hand count: (b³)₁ on line e, one N removed elsewhere, the rest b₀ and R₁). *Meaning:* decides whether CK's Fig. 1 identification is harmless inside B.

**D8. Two loops, minimal sector, orders only (price first).** Planar double box on its seven-line maximal cut, Λ-word, sector (11, 1): 81 patterns, factorized as (θ-factor with one regulator row) × (kinematic side). The kinematic side is a determinant with 18 normal D-rows against 2 × 23 U-rows, and an r-sector with 11 operator rows, the pin, one regulator row and 10 ε's. Evaluate the sum over r-assignments as a mixed discriminant (of order 2¹² determinants per pattern; an estimate) instead of 12! terms. Measure t-order and pinned t̄-order at one fixture. *Expected (heuristic):* t^{−11}, t̄⁰. *If t̄-order > 0:* a two-loop suppression exists that the counting does not predict; report at once. *If as expected:* (−5, 0) is allowed and the two-loop defect is a genuine open number; its value is beyond the present engine unless the leg factor and the determinant structure reduce it.

**D9. Controls for everything above.** (i) ρ- and k-independence of any computed coefficient (L7). (ii) Parity: odd-K channels vanish (L9). (iii) Closed words integrate to zero (L11). (iv) Relabelling of the shared chain at two loops gives the same result.

## 8. Notes for the other tracks, and what was not done

- **For C.** The denominator remark in L2 (x = V). The caution in L11: a nonzero pointwise ĝ_{−5,0} does not imply a nonzero defect. C's vertex V(Ψ)φ = (λγ_abλ)(R^aΨ)(R^bφ) is one placement of the symmetrized vertex (O5).
- **For E.** CK §3.4.2 and Karlsson (4.11), §3.1 use b² = 0 to limit how many b's depend entirely on the loop momenta. With b² ≠ 0 at r¹ that step of their UV count needs redoing. The locality question for K-word values (verdict 7) belongs with the comparison premise.
- **For the auditor.** L7 and L11 are independent checks on any contour reading: scale-independence of every defect, and vanishing of the integrated residue of closed words.
- **Not done.** Any evaluation of B. The local supersymmetric primitive of b². The two-loop orders. The quartic-vertex graphs. The contact-term cancellation off the cut. A verbatim check of the papers. The first-quantized (Berkovits-type) prescription beyond the remark in §2.2.
- **Strategy (short).** The cheapest decisive step is D2: it tells whether CK's own regulator makes all boundary terms vanish, and hence whether C is testing CK or testing E₀. D4 and D5 are cheap and tell whether the one-loop cut is already ambiguous. Two-loop values are far; two-loop orders (D8) are near.

## 9. Files and reproduction

Python 3.13, sympy 1.14 for M02 only; no other dependency. One process.

| command | output | runtime |
|---|---|---|
| `python -B scripts/M01_lemmas_check.py SEED logs/M01-lemmas-seedSEED.json` (SEED = 20261121, 7, 424242) | 33 checks, all pass at each seed | 2 s |
| `python -B scripts/M02_class_acyclic_toy.py logs/M02-class-acyclic-toy.json` | 15 checks, all pass | 6 s |
| `python -B scripts/M03_sectors.py logs/M03-sectors.json` | sector tables; reproduces C-0008's table | 85 s |

| file | SHA-256 |
|---|---|
| `scripts/M01_lemmas_check.py` | 7c338f4e271adeab08ebfe07606d83210dd2bec38e22ec3423772caf57914ed7 |
| `scripts/M02_class_acyclic_toy.py` | 31489d2d6202762cd7a8fc72d026b866f462a7844e880b91ea92cbe7ab61ec62 |
| `scripts/M03_sectors.py` | 1acdc746358129eca9d8b61eeb8cea3722ae23b201b610913590084f41e629e6 |
| `logs/M01-lemmas-seed20261121.json` | 66e89fa40023a9b875e29de98df474b23b2a22405d60857e0948482a9148b0c5 |
| `logs/M01-lemmas-seed7.json` | 56bb1e6d6f7bee2b9522fd0d8477d505d24ec0958a8a1613329420759999ca32 |
| `logs/M01-lemmas-seed424242.json` | 8d448783168e6a4f97141cd4000d8748ae8df9dc10a2567d304c16a8eecd19ee |
| `logs/M01-lemmas-seed*.log` (identical) | 68f7fe67e808ce1202051239a4291445da5c4e2a59faa10ffbb4c8ca25cdf1ff |
| `logs/M02-class-acyclic-toy.json` | 1c3b844adb463251ee67addc601abcbd232af1b753922d5d00ddac48b07ecdc6 |
| `logs/M02-class-acyclic-toy.log` | 8159799734fecb37ab6c5649c7841ada6e5125b305888768d2905954e6ac3477 |
| `logs/M03-sectors.json` | bf14e29bf5f9410595fb42420676adeb167efeb5b17949f66e6dce14fad410b7 |
| `logs/M03-sectors.log` | 62f03ed08de039afad915322a0210c71ab75c5c21f35b77497a6d560387b0cb6 |

Literature (metadata only; no PDFs included): Cederwall–Karlsson arXiv:1212.5175v2 (eqs. 2.2, 2.22, 2.26, 2.29–2.33, 3.1–3.14, Figs. 1–3, footnotes 11, 17, 20, §3.4, §4) · Karlsson arXiv:1412.5983v3 (App. C, eq. 4.11, footnotes 15, 17, §3.1) · Berkovits–Guillen arXiv:1703.05116v2 (eqs. 3.6–3.8, 3.21, §3.4, §4) · Guillen arXiv:2212.13653v1 (eqs. 3.27–3.31, §3.2) · Guillen arXiv:2006.06022 (abstract) · Berkovits hep-th/0509120 (abstract) · Ben-Shahar–Guillen arXiv:2305.19898 (abstract).
