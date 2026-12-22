# Audit of the twisted premises: T2-twisted-premise-checks and T2-twisted-one-loop-gradings

Auditor: twisted-premises auditor, a Claude Opus session (AI agents under human direction). Folder `I8-workspace/work/audit-twisted-premises/`. Written 30 November 2026, 17:27–19:05Z (notebook clock, `date -u`).

Labels: **proved** = I followed or gave the argument; **checked** = I recomputed it (with my own code unless "replay" is said); **reported** = taken from a source without checking; **conditional**, **heuristic**, **open** as in the project rules.

Order of work: I read agent B's texts (STRATEGY-REPORT R1–R22, RESPONSE-002…007a, stages/PROGRESS-001) for the specification, and wrote my own code for E(5,10), the cochain spaces, δ, the Ward operators, the second-order source and the Moyal channel **before** opening any of B's scripts (NOTES.md records the order). Afterwards I read B's scripts for comparison and replayed four of them. All computation ran single-core in my own cloud workspace; nothing heavy ran on Urs's notebook.

## Verdict

| # | Statement (claim) | Verdict | One-line reason |
|---|---|---|---|
| 1 | First order: exactly one class at the weight of R⁴, 12 cochains, rank 11, no gauge parameters (premise-checks) | **verified** | Own code, two primes: dims 6/5/1 from exhaustive spanning sets, rank δ = 11, kernel 1; "no gauge parameters" is now **proved** by a counting argument. Existence of the cocycle (rank ≤ 11) remains probabilistic. |
| 2 | Leading block γ∧c₄(∂∂μ); of X = p₁², p₂, p₁²−3p₂, p₁²−4p₂ only p₁²−4p₂ ∝ I₈ matches | **verified** | Own kernel vector: one-form block ∝ det(a,k₁..k₄)det(k_a·x_b); c₂², p₁², p₂, p₁²−3p₂ not proportional; two δ_V-cocycles (c₄, c₂²) in that block. |
| 3 | The released quintic satisfies the L∞ relation in all blocks (48/48), hence is this class | **verified** | Replay of s0_quintic.py identical; independently, the release's own `open_at` (copied verbatim) is proportional to my unique kernel vector in all three blocks, with the block signs (−1)^{(a−1)/2} that the release itself uses. |
| 4 | Its one-form block equals track D's γ∧c₄ "with ratio 1" | **verified with corrections** | Exactly det(a,k)det(k·x) (exact rationals, 40 points); "ratio 1" is B's normalization of c₄, track D writes b/24. The content is proportionality (FINDING-001). |
| 5 | Positive seven-leg spaces 67, 585, 497, 31 | **verified** | Own code (sampled spanning sets, rank stable over the last 416 (seven forms) to about 2,100 draws): 67, 585, 497, 31. Same positivity definition as B; numbers equal the release's character counts. |
| 6 | Ten Ward equations: rank 1179 on 1180 | **verified** | Own Ward operators from (δc)(b,…): 1,800 equations, rank 1179, one solution, nonzero in all blocks; blocks 1,3,5: 1148 of 1149. |
| 7 | One-form block of the Ward solution solves the twisted second-order equation; control γ∧c₂² has no solution | **verified** (positive space and full space) | Positive space: δ_V injective on 67, O₂[c₄,c₄] in the image and on the Ward line, controls not (68, 69). Full space (770 cochains): rank δ_V 741, 29 cocycles = 29 coboundaries (H(δ_V) = 0), O₂[c₄,c₄] in the image, controls not (743 with both). |
| 8 | 10a₂ = 3a₁² on the plane Hamiltonian channel; what it tests (R14) | **verified** | Own c₅ and own c₇: π₂/Σπ₁π₁ = 3/5 exactly, two configurations, positive sign (sign convention checked against the Lada–Markl L∞ relation). The claim and R14 state its scope correctly. |
| 9 | Consistency replay (S0 part 1): 22,008 integers, 2,096 mergers, 206,194 entries | **verified** (replay) | s0_brackets_vs_release.py and s0_binary_replay.py rerun on the public D9 packet: outputs identical. It is a consistency replay, as labelled. |
| 10 | S0b (claim note): twisted c₇ equals the released tensor (±1 by block, a convention) | **verified** | My own c₇ equals the stored tensor on 600 five-form and 300 seven-form frames, ratio exactly 1 in **both** blocks, absolute scale included; B's −1 is B's convention. (P on 32 rows: covered by the 22–23 Nov audit.) |
| 11 | One-loop uniqueness (a): reflection parity (−1)^{L+1}, "proved for natural functionals" | **verified with corrections** | Argument correct (proved). It excludes ambiguities among reflection-covariant quantizations; R′ ↔ 11d parity is heuristic; non-natural functionals need a descent lemma (FINDING-005). |
| 12 | One-loop uniqueness (b): six-leg cohomology 167 / 163 / 4 / 4; three CS-type classes do not extend | **verified** | Own code, two primes, exhaustive spanning sets for 0, 2, 4 forms: 9/83/70/5, δ_V ranks 6/80/69/5, H(δ_V) = 3/0/0/0, stacked 167/163/4/4, extension test 80 → 83. H = 0 is exact given dim 167. |
| 13 | The four assumptions of RESPONSE-004 §1.4 | assessed | (1) premise; (2) justified for the flat U(5)-invariant gauge fixing, part of π3 for the physical scheme; (3) standard obstruction theory, given RSW Thm 1.4 (reported); (4) checked: exhaustive at 5 and 6 legs (a ≤ 4), sampled elsewhere. §4 below. |
| 14 | Gradings: obstruction at order b³ and every loop obstruction ≡ −1 mod 6 in track D's grading | **verified with corrections** | Proved by counting for all loop orders, in the input-degree convention; track D's own file writes ≡ +1 (ghost number) for the same objects (FINDING-002). |
| 15 | 27 holomorphic derivatives for b³P and A on the fixture | **verified** | b³g⁴: 1−54+5+60+15 = 27 = 26 (release's (43+a)/2 at a = 9) + 1; also deg c₅ + deg c₇ = 10+17 = 18+9 = 27; A: 17 at the vertices, U(1)′ charge 75 gives 27 (assumes a U(1)′-covariant regulator). |
| 16 | Text versus evidence (claims, §9.5) | **verified with corrections** | Six minor wording findings (001–006); none changes a number or a status downward. |

**Findings:** six, all minor (FINDING-001 … 006), and one alert on claim wording (ALERT-twisted-premise-claims-wording.md). **No error of substance was found in either claim.** Every number in both claims was reproduced with independently written code.

---

## 1. First order (§2 of the prompt)

**Setting (my code, `audit/e5.py`, `audit/cochains.py`).** Legs are divergence-free vector fields x e^{h·y} (h·x = 0) and closed two-forms d(a e^{h·y}) = h∧a e^{h·y}. Brackets from the definition: [V₁,V₂] = (x₁·h₂)x₂ − (x₂·h₁)x₁; [V,F] = L_V F with potential (x·h_F)a − (x·a)h_F; [F₁,F₂] = Z with i_Z vol = F₁∧F₂ (u = 1). **Checked:** graded Jacobi on all eight type triples, graded antisymmetry, divergence-free outputs, and δ² = 0 for the Koszul-signed CE differential on random gauge-invariant cochains (`audit/test_e5.py`).

Cochains: SL(5)-invariant, multilinear, gauge-invariant in the potentials, total momentum zero, antisymmetric in vectors and symmetric in forms; h-degree m with a potential counted 0 (a form carries one momentum); #determinants = (a + m − n_V)/5. **Spanning sets are exhaustive** where feasible: all invariant monomials (pairings ⟨x_i, c⟩ and 5×5 determinants of covectors; products det(vectors)·det(covectors) are pairings) with each a_j antisymmetrized with one designated occurrence of h_j. Completeness: first fundamental theorem for SL(5), plus Koszul exactness (f(h,a) linear in a with f(h,h) = 0 is Σ F_kl G^{kl}) for the gauge invariance (**proved**).

**Results (checked, primes 2³¹−1 and 10⁹+7, identical; `audit/first_order.py`):**

| item | B | mine |
|---|---|---|
| four-leg gauge parameters (a=1,m=7; a=3,m=8) | none | 21 and 150 generators, dimension 0 and 0 |
| five-leg cochains (a=1,m=8; 3,9; 5,10) | 6, 5, 1 | 238/489, 731/4,760, 1,166/33,562 monomials/generators → 6, 5, 1 |
| rank δ on the 12 | 11 | 11; δ vanishes on even form counts |
| kernel | 1 | 1 |
| δ_V-cocycles in the one-form block | 2 (c₄, c₂²) | rank δ_V = 4 on 6 → 2; c₄ and c₂² are δ_V-cocycles |
| leading block | ∝ γ∧c₄ | ∝ det(a,k₁..k₄)·det(k_a·x_b) (one ratio on 60 points) |
| controls | c₂², p₂, p₁²−3p₂ fail | c₂², p₁², p₂, p₁²−3p₂ not proportional; p₁²−4p₂ = −8c₄ proportional |

Polarization (my derivation): for traceless rank-one M_a = x_a k_aᵀ, the t₁t₂t₃t₄ coefficient of c₄(Σt_aM_a) is det(k_a·x_b) (Cauchy–Binet), that of c₂² is 2Σ_{pairings}T(ab)T(cd), T(ab) = (k_a·x_b)(k_b·x_a); with c₁ = 0, p₁ = −2c₂, p₂ = c₂² + 2c₄.

**"No gauge parameters" is exact (proved).** (1,3,7): one determinant of five distinct covectors from {a₀,h₀,…,h₃}; either a₀ is paired and only four symbols remain, or it is det(a₀,h₀,h₁,h₂,h₃) = 0 since Σh = 0. (3,1,8): two determinants, each with ≤ 3 momenta (four momenta are dependent), one pairing with ≤ 1, so the h-degree is ≤ 7 < 8.

**The released quintic (checked; `audit/quintic_vs_release.py`, `audit/quintic_ratio_c4.py`).** I copied the release's routines verbatim from the public certificates (`20261116T141606Z-seven-current.zip`: `open_at`, `adapted`, `states` from `work/second-night/mixed_checks.py`, `sg`, `U` from `night_two_plane_density.py`, `det`, `dot`, `four_vector` from `step8_checks.py`; copies and SHA256 in `replay/release/`) and evaluated them in exact rationals at random integer points, scalarized as dot(open_at(4 legs), pol(5th leg)). Against my unique kernel vector: one distinct ratio per block and per choice of output leg; relative factors F1V4 : F3V2 : F5V0 = +1 : −1 : +1 (output a form leg), i.e. (−1)^{(a−1)/2}. That is the block sign the release itself applies in its sewing (`mixed_checks.py`, factor `(-1)**((b-1)//2)`), the effect of F → iF (u → −u, an orientation convention). With a vector as output leg the signs follow the Koszul rule. So the released quintic is the unique class in all blocks. The one-form block equals det(a,k₁..k₄)det(k_a·x_b) exactly (40 exact points, both `open_at` and `four_vector`).

**Replay (checked):** `S0/s0_quintic.py` output identical apart from timing (T4: 48 of 48 exact zeros, sectors 0–5 forms; u/g controls as stored). `S0/e510.py` identical.

## 2. Second order (§3)

**Positive spaces (checked; `audit/seven_bases.py`, `seven_bases_F7.py`, `second_order_lead.py`).** Positivity: every leg has h-degree ≥ 2, a form counting its own momentum (potential of Taylor order ≥ 2), as in the release and as in B's `positive_dims.py`. Exhaustive enumeration is infeasible here (one-form block 269,845 monomials, three-form block > 10⁷ generators), so spanning sets are sampled until the rank is stable for max(2000, 3·dim) further draws (400 for the seven-form block):

| block | release | B | mine (draws; last increase) |
|---|---|---|---|
| 1 form, m=15 | 67 | 67 | 67 (2,200; 102) |
| 3 forms, m=16 | 585 | 585 | 585 (4,800; 2,698) |
| 5 forms, m=17 | 497 | 497 | 497 (3,000; 963) |
| 7 forms, m=18 | 31 | 31 | 31 (450; 34) |

**Ward system (checked; `audit/ward7.py`).** W_b c = Σ_i (−1)^{#vectors before i} c(…,[b,z_i],…), derived from (δc)(b, z₁…z_n) for c vanishing on b; b = u∧w random simple two-forms; [b,V] = form with potential −((u·x)w − (w·x)u), [b,F] = vector Z^j = det(eʲ,u,w,h,a). 1,800 equations (120/720/700/260 configurations with 0/2/4/6 forms): **rank 1179 on 1180, one solution, nonzero in all four blocks**; blocks 1, 3, 5 only: rank 1148 of 1149 (B's first line).

**Leading block (checked).** O₂(F;V₁…V₇) = Σ_{|I|=4} sgn(I,J) c₅(F; l₄(V_I), V_J), l₄ from c₄ through the pairing x·a. On the 67 positive cochains: rank δ_V = 67 (injective); O₂[c₄,c₄] in the image; O₂[c₂²,c₂²] and the mixed term not (rank 68 each, 69 together). The solution and the one-form block of the Ward solution span one line (a random vector does not). Without positivity (`audit/second_order_full.py`, B's night setting): the one-form, six-vector space at m = 15 has dimension **770** (sampled, 3,600 draws, last increase at 925); δ_V has rank **741** at 830 eight-leg points, so 29 δ_V-cocycles; the 29-dimensional gauge space (one form, five vectors, m = 14) has δ_V-rank 29, so H(δ_V) = 0 and the solution is unique up to coboundaries; O₂[c₄,c₄] is in the image, O₂[c₂²,c₂²] and the mixed term are not, rank 743 with both appended. All equal to B's night numbers (RESPONSE-004 §2.2 and addendum).

**Sign of the second-order equation (checked).** The vector–form part of my δ_V on the c₄ cochain equals the Lada–Markl term Σχ⟨[l₄(V_I),V_k],F⟩ (not minus it), and the Lada–Markl coefficients (−1)^{i(j−1)} are +1 for (i,j) = (2,6), (6,2), (4,4). So δ_V c₇ + O₂ = 0 is the L∞ relation at order b² in my conventions.

**10a₂ = 3a₁² (checked; `audit/moyal_own.py`).** With my c₅ (one-form block normalized to det·det) and my c₇ = λ·(Ward solution), λ from δ_V c₇ = −O₂, on B's channel (plane Hamiltonians X_f, X_g, four transverse forms with linear coefficients as t² Taylor coefficients): first-order outputs ∝ J(k+l), no transverse part, all six pairs nonzero; second-order output has no Taylor coefficient below t⁸, ∝ J(k+l); **π₂/Σ_{pairings}π₁π₁ = 3/5** in two random configurations, positive sign. **What it tests:** that c₇ with the scale fixed in its one-form block is the second-order term in its five-form block on this channel, and all signs between first and second order. It does **not** determine c, t, λ; the identification with 10ct = 3λ² is the release's (O2-coefficient, X-moyal-detection). The claim's note and R14 say exactly this (**text matches evidence**).

**S0b, seven-leg tensor against the release (checked; `audit/seven_vs_release.py`).** On the release's daughter frames (`d9-seven-evaluation-map.json.gz`, `d9-daughter-values-5/7.txt` with the denominators of `d9-physical-coefficients-5/7.txt`): five-form block, 600 random frames, 123 both zero, none with only one zero, ratio mine/stored = **1** on all 477 others; seven-form block, 300 frames, 165 both zero, ratio **1** on all 135 others. My c₇ equals the stored tensor with absolute scale and no block sign; B's +1/−1 is B's convention, as the claim's note says.

## 3. One-loop uniqueness (§4)

**(a) Reflection (proved; FINDING-005).** R: t → −t. A local functional built from operations commuting with R* (∧, ∂, ∂̄, d_R, contraction with Ω) is R-odd (orientation). With ∂̄* + d_R* (d_R* has two Hodge stars, R-invariant) propagator, heat kernel and BV kernel are R-odd; a connected graph with E = V+L−1 edges has eigenvalue (−1)^{V+E} = (−1)^{L+1}. One-loop counterterms and the one-loop obstruction are R-even, so no natural local term arises at one loop. In invariant form R′ = R∘((γ,β) → −) leaves all RSW terms and γ∧c₄ invariant; with the η-scaling a one-loop term has even form count, hence is R′-odd. **For which functionals:** natural ones (no explicit dt, ι_∂t, orientation of R). Extending to all local cocycles needs that every class has a natural representative (then R* = −1 on cohomology and R-even cocycles are exact): standard in outline (descent along the topological direction), not proved in the evidence. The conclusion holds among R′-covariant quantizations; R′ ↔ 11d parity is heuristic (RESPONSE-004 §1.2).

**(b) Six-leg cohomology (checked; `audit/six_leg.py`, `six_leg2.py`, primes 2³¹−1 and 10⁹+7).** First I re-derived the sector from the three gradings: η gives n_γ = 1 − L + 2n, so at L = 1 the form count is even; Z gives n_μ = 6 − 2n (p = 0), hence six legs and a = 2n ∈ {0,2,4,6}; U(1)′ gives d = 11 + a/2 (**proved**). Order ħb^p terms cannot reach the grading of b³g⁴ (η forces n = 4.5), so only p = 0 ambiguities matter for A.

| forms a | momenta | cochains (generators, exhaustive) | rank δ_V | δ_V-cocycles | coboundaries (gauge dim) | H(δ_V) |
|---|---|---|---|---|---|---|
| 0 | 11 | 9 (2,228) | 6 | 3 | 0 (0) | 3 |
| 2 | 12 | 83 (138,401) | 80 | 3 | 3 (3) | 0 |
| 4 | 13 | 70 (2,650,908) | 69 | 1 | 1 (1) | 0 |
| 6 | 14 | 5 (sampled) | 5 | 0 | 0 | 0 |

Gauge-parameter blocks exhaustive (85 / 3,343 / 45,122 generators). Stacked δ = δ_V + δ_F: **167 cochains, rank 163, 4 cocycles, 4 coboundaries, H = 0**. Extension: δ_F of the three form-free classes raises the rank of δ_V(two-form block) at 140 seven-leg points from 80 to 83, so none extends. All equal to B's numbers at both primes. Exactness: δ² = 0 identically, so coboundaries ≤ cocycles ≤ 167 − 163 = 4 ≤ coboundaries; **H = 0 is exact given dim C₆ = 167** (the only probabilistic input; spanning sets for a ≤ 4 are exhaustive). Agrees with the released O3-classification (no first-order deformation at weight ℓ⁹), which neither computation uses.

## 4. The four assumptions of RESPONSE-004 §1.4 (§4, last item)

| | Assumption | Assessment |
|---|---|---|
| 1 | The reduced complex (scalar E(5,10) cochains on Fourier modes, total momentum zero) computes the local cohomology of the twisted model in this sector | **Premise** (part of π1), not checkable cheaply. It packs: the Gelfand–Fuks-type reduction of holomorphic-topological local cohomology to cochains of the jet algebra (standard in outline); replacing the full BV content (β, ν with the non-polynomial ν-dependence, Dolbeault and de Rham resolutions) by E(5,10); and dropping the L∞ central extension of the flat-space symmetry algebra (RSW Thm 0.2/2.1, cocycle ⟨μ∧μ′,α⟩ at z = 0; **reported**, machine summary only). Supported, not proved, by every agreement with the release (counts, Ward rank, tensors equal). |
| 2 | The regulator respects the three gradings | **Justified** for the flat U(5)-invariant holomorphic gauge ∂̄* + d_R* with heat-kernel regularization: Z is the cohomological degree; η-scaling is loop counting with the field rescaling; U(1)′ is a rotation, an isometry of the flat metric, with the phase compensated on (γ,β). B labels it heuristic; for the matched physical scheme it is part of π3. |
| 3 | One-loop quantizations form a torsor over this cohomology | **Justified as standard** obstruction–deformation theory (Costello's framework), given existence at one loop (RSW Thm 1.4: a gauge fixing with finite, anomaly-free one-loop quantization; **reported**, machine summary). Premise: that the RSW model, non-polynomial in ν and with β∂_Ωμ, fits the framework. |
| 4 | Spanning sets complete by sampling | **Checked:** exhaustive enumeration (with FFT and Koszul, **proved** complete) reproduces 0/0 at four legs, 6/5/1 at five legs and 9/83/70 at six legs; the six-form block and all seven-leg spaces are sampled (by B and by me) and agree with the release's character counts at seven legs. Remaining probabilistic part: evaluation at random points. |

## 5. Gradings (§5)

With track D's degrees (β −5, γ −4, μ −1, ν 0, integration +6; THEORY-D3 §4 item 3): γ∂̄μ, β∂̄ν, β∂_Ωμ, ν^kμ²∨∂γ have degree 0 and gJ has 0 with deg g = 6. Propagator contractions keep the degree, a BV-kernel edge (Δ) lowers the input degree by 1, ħ has degree 0. So **action-type terms ≡ 0 and obstructions ≡ −1 (mod 6) at every loop order** (proved by counting, for a Z-graded regulator). With deg b = 2, k deformation insertions give −2k−1: −3, −5, −7 ≡ −1 for k = 1, 2, 3, so order three is the first meeting point. Track D's text has ≡ +1 for anomaly-type terms: the ghost-number convention for the same objects (FINDING-002).

27 derivatives: b³g⁴ on nine forms and one vector, d = n_μ − 6n_γ + 5 + 15n + 5p = 1 − 54 + 5 + 60 + 15 = 27; the release's nine-leg degree (43+a)/2 = 26 at a = 9, plus one for the cubic attachment; my c₅, c₇ degrees give 10+17 = 18+9 = 27 for the two sewing terms. A = ħ²g⁵: 12 vertices (7 μ²∂γ, 5 J), 13 edges, external 1 μ + 9 γ, 7 + 10 = 17 derivatives at the vertices; U(1)′ charge 75 gives 27, i.e. +5 per loop (one μ and one γ fewer external legs: −1 + 6). **Checked by counting**; for A it assumes a U(1)′-covariant regulator.

## 6. Exact versus probabilistic (§6)

See FINDING-006 for the full list. In short: all full ranks and dimension lower bounds are exact; "no gauge parameters" is now exact by a counting proof; H = 0 at six legs and "at most one first-order class" are exact given the dimension counts 167 and 12; the dimension upper bounds, the existence of the first-order cocycle, the one-dimensional Ward kernel, "O₂[c₄,c₄] in the image" and the Moyal ratio as an identity are probabilistic (random points; two primes for five and six legs, one for seven). The released quintic's L∞ check is exact arithmetic at 48 random points (a randomized identity test), corroborated by its proportionality to my kernel vector. A deficiency certificate over ℚ (an identity δc ≡ 0) is not cheap here: it needs an exact upper bound on the dimension of the target cochain space, i.e. a character computation like the release's.

## 7. Text versus evidence (§7)

- Claim T2-twisted-premise-checks: correct in substance. "ratio 1" (FINDING-001); "the quintic comparison exact" and the scope of the control (FINDING-006). The note's description of R14 and of S0b matches the evidence; S0b's sign "+1/−1, a convention" is confirmed (my c₇ has no sign).
- Claim T2-twisted-one-loop-gradings: correct in substance. Convention of "≡ −1" (FINDING-002); scope of (a) (FINDING-005). The note lists all four assumptions.
- Paper §9.5 (ii)–(v): (ii) "ratio 1" (FINDING-001); (iii) matches the evidence, including the R14 sentence; (iv) incomplete reason and two of four assumptions (FINDING-004); (v) convention (FINDING-002). The consistency-replay paragraph matches the replays.
- STRATEGY-REPORT §3 "unexplained observation": explained (FINDING-003).
- RSW: I could not open the arXiv text (no access from the cloud shell); every RSW statement here is **reported** through a machine summary, as in the release.

## 8. Findings

| file | severity | subject |
|---|---|---|
| FINDING-001 | minor | "ratio 1 to track D" is a normalization convention; the test is proportionality |
| FINDING-002 | minor | "≡ −1 mod 6 in track D's grading": track D writes +1 (ghost number) |
| FINDING-003 | minor | B's unexplained observation on positive gauge parameters explained (positivity is preserved only for g_{≤0}-invariant cochains) |
| FINDING-004 | minor | §9.5 (iv): incomplete reason for the vanishing; two of four assumptions dropped |
| FINDING-005 | minor | scope of the reflection argument (reflection-covariant quantizations, natural functionals) |
| FINDING-006 | minor | exact vs probabilistic; "no gauge parameters" certified; control's scope |
| ALERT-twisted-premise-claims-wording | — | claim-statement wording changes (001, 002, 005); possible status "verified" |

Own slips, caught and fixed (none affects a reported number): an int64 overflow in one control; a memory blow-up of exhaustive generator lists (rewritten as a stream); a sampler that stopped at the first failed random draw (caught when a block came out with dimension 3 instead of 9, and once 55 instead of 770); timestamps estimated instead of read from the notebook clock before FOLLOWUP-001 (corrected in NOTES.md).

## 9. Not checked

- J (430) and P on all 262 rows: covered elsewhere (22–23 Nov twisted audit, items 4–5), not redone. The 32-row S0b statement for P likewise.
- RSW Conjecture 0.1, Theorems 0.2, 1.4, 2.1: not read in the source (reported).
- The full second-order equation in the 3-, 5-, 7-form blocks (B's S0b) was not re-solved as an equation; it is supported by the Moyal channel and by my c₇ = released tensor.
- B's night scripts other than e510/s0_quintic were read, not rerun (my own code covers their numbers).

## 10. Replay commands and cost

Cloud workspace (`/home/claude/audit/`), Python 3.13, numpy 2.2, python-flint 0.9. Copies of my scripts (with SHA256SUMS.txt) are in `replay/own/`, their outputs and logs in `replay/own_out/`, the copied release routines in `replay/release/`, agent B's copied scripts in `replay/agentB/`, the copied D9 data files in `replay/d9/`.

```
python3 test_e5.py                                   # Jacobi, delta^2 = 0
python3 first_order.py 2147483647 777                # 5 legs; also: 1000000007 4242
python3 quintic_vs_release.py ; python3 quintic_ratio_c4.py   # needs replay/release/*.py
python3 six_leg2.py 2147483647 99 ; python3 six_leg2.py 1000000007 4243
python3 seven_bases.py 2147483647 3,5 ; python3 seven_bases_F7.py 2147483647 400
python3 second_order_lead.py 2147483647              # also writes the one-form positive basis
python3 ward7.py 2147483647
python3 moyal_own.py
python3 -I seven_vs_release.py                       # needs replay/d9/ data files
python3 second_order_full.py 2147483647
# replays of agent B (copies in replay/agentB/):
python3 -B e510.py ; python3 -B s0_quintic.py
python3 -B s0_brackets_vs_release.py <extracted D9 packet> ; python3 -B s0_binary_replay.py <extracted D9 packet>
```

CPU: about 2.2 CPU-hours (estimate from the run logs) in the cloud workspace (cap 8), no single job above 1 CPU-hour; on the notebook only file reading, copying and zip extraction (a few CPU-minutes, `nice -n 19`).
