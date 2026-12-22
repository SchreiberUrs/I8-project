> Editorial note (release of 22 Nov 2026): copy of the audit report `work/audit-premises/AUDIT-premises.md` from the project workspace; the same file is at `two-loop/phase3/work/audit-premises/AUDIT-premises.md`. Paths in the report are relative to the workspace, which `two-loop/phase3/` mirrors; paths beginning with `I8/` refer to the release. Absolute local paths and passages about private correspondence are replaced by relative paths or bracketed markers (see `two-loop/phase3/README.md`). The report text is otherwise unchanged. The auditor was a single AI agent; no human expert has reviewed the report.

# Audit of the two premises behind the plane-prescription measurements (P_int, P_cmp)

Auditor: Claude (Cowork session, model Opus 5.5), fresh and independent. I produced none of the work under review (tracks A, B, D, the theorist memo, the paper-3 writer).
Brief: `work/audit-premises/BRIEF-audit-premises.md` (sha256 `aa0bcd02…`). Work period: 20 Nov 2026, 11:04–11:55 UTC.
Inputs: 183 files, hashed on the shared machine at 11:32Z (`INPUTS-sha256.txt`). Every computation ran on copies in an isolated cloud sandbox. Nothing outside `work/audit-premises/` was written. No helper agents were used.

## 1. Verdict table

| Item | Verdict | Summary |
|---|---|---|
| **1. P_int / Lemma P** (REPORT-D-0001/-0002, THEORY-D1, THEORY-D2) | **(b) verified with corrections** | The reduction of P_int, for planes with N ≥ 2 normals at two loops, to the strict 11D classical master equation is correct, provided the plane prescription is *defined* by its Schwinger–Wishart form: O(W) average, then two-vector Wishart moments polynomial in ν = N − 2ε, with scaleless (flat-measure) tadpoles. The identities that carry the proof hold exactly: (i) edge collapse G_P[p_e²F] = −∂_{α_e}G_P[F] identically in ν; (ii) the ambient defect is exactly +εΩ_e G_A[F]. I checked both independently on a two-loop theta with open normal indices (IP3). **Corrections.** (1) The stated justification "a genuine weighted integral over R¹¹×R¹¹, convergent for ε in an open region" is false in the case that matters: at N = 2 the Gram-zero angular integrability needs Re ε < 1/2, while UV convergence of any graph with an overall pole of weight twenty needs Re ε > 5. The windows are disjoint (IP4). The argument must run in the Schwinger–Wishart definition, as B20 does. (2) P_int as stated (on-shell, K = 0) does not give the source-dependent plane identity that S3 uses. That identity is supplied by B20-source-ward from the same master equation. (3) THEORY-D1 §4 (Lemma 3) has wrong two-pair coefficients (−3/8, 1/8); the correct values are (−1/4, 1/4) at N = 2 (IP1; first found by B). Lemma 3 is superseded by B20 and is not load-bearing. **Controls.** All of D's checks replay exactly (7 D1 scripts; the two heavy CJS runs byte-identical). They test the regulator mechanism: ABJ at one loop, two-loop QED₃ at N = 2, and the one-loop CJS gravitino loop at N = 10 and 9 with a mutation control. They do not test the master equation of the CJS action, rigid supersymmetry, step 4 (scaleless subloops under the coupled weight) at two loops, or any CJS sector at N = 2. These remain open (D-0003 in progress). |
| **2. P_cmp / B20** (REPORT-B-0020, B20-comparison, -source-ward, -amplitude-lemma) | **(b) verified with corrections** | The identity r_H Â₂^M = s_H 𝓑_{⊥,H} + r_H s L_amb is established through the finite two-loop coefficient, with antifields and with the full nonlocal one-loop functional, under the inputs B lists. I checked the steps one by one. (i) A and P agree at ε = 0, open indices included (IP3), and differ at first order by 2ε∂_ν𝒲_ν (IP2). (ii) No pole arises on proper faces: every proper loop subgraph of a two-loop 1PI graph has one loop, with half-integral exponents in odd D, also in P, where Wishart moments are polynomial in ν. So an O(ε) numerator change survives only as residue × change. (iii) The plane term vanishes by a labelled-Wick Slavnov–Taylor argument with sources, exact edge collapse, scaleless traces, and an O(ε) Legendre mismatch that is pole-free. (iv) The full one-loop functional agrees in A and P, and in M given A5's regularity at ε = 0, so G1's matching holds among them automatically. All 14 B20 recomputations reproduce their receipts; manifest 114/114; `consistency()` passes. **Corrections and scope.** (1) The M − A step rests on A5's single-agent claim that the projected rules are regular at ε = 0 with ambient O(ε) terms (G1's H2, unaudited). It can be bypassed (item 3). (2) The subtraction must be the *common strict* pole C₀/ε, or a common ambient lift. A plane-dependent lift, such as P's own ν-dependent pole, would remove 𝓑_⊥ from the difference. This belongs in the definition of 𝓑_⊥. (3) The plane identity A^P_{2,H} = 0 needs any common finite one-loop counterterm to obey the one-loop Slavnov identity (M₁ = 0 suffices). B20's "a common nonzero finite lower counterterm" must be qualified accordingly. (4) Continuation from Euclidean real planes to the complex and null planes used by the detector holds because 𝓑_{⊥,H} is polynomial in h_W. The definition must be this continuation, not a re-derivation with indefinite W. (5) Replay hygiene: the B20 manifest omits transitive imports (B18_flags.py, B18_geometry.py, B19_curves.py, B19_price.py), which only the B19 manifest covers. |
| **3. Joint consequence** f(Â₂) = (f s₉)(𝓑_⊥) and the B9.3 form | **(b) verified with corrections (scope)** | Given items 1–2: f(r₉Â₂) = (f s₉)(𝓑_⊥) for **every** row f that annihilates restricted ambient boundaries, including antifield and source columns. No reflection condition is needed for this form. Under cancellation posed in any scheme X matched to M (equal nonlocal Γ̂₁, local two-loop difference), (f s₉)(𝓑_⊥) = −b³. The QAP of the projected scheme is **not** used in this necessary condition. The **B9.3 form** (f s₉ R)D₀𝓑_⊥ needs the cochain to be invariant under the stabilizer of H₉ including the tangent–normal reflection g (G3b). 𝓑_⊥ has this invariance, because the strict vertices are SO(11)-covariant and the normal operation (O(W) average, then Wishart derivative) depends on W only through h_W. So the B9.3 form is valid for 𝓑_⊥, provided R is chosen g-equivariant (or composed with avg_g) and D₀ is applied to the covariant family 𝓑_{⊥,H(t)} by analytic continuation. It is **not** valid for a graph-dependent normal choice, a single-normal variant, or anything that breaks the O(W) average. |
| **4. What remains** | **(c) open premises (none shown false)** | (O1) the strict classical master equation of the *specific* A5 gauge-fixed BV action, through the valences used (about 14), with antifield-quadratic and higher terms, reducible form tower and nonminimal pairs: not machine-checked (D3.2). (O2) A two-loop CJS test of P_int with an overall pole, at N = 2. D-0003's "glasses" subsector has no overall pole. (O3) Regularity of the projected scheme M at ε = 0 (A5). (O4) For the scheme X in which cancellation is posed: G1 matching and locality of the two-loop difference to A or M. (O5) IR separation and the common auxiliary-mass treatment in A and P. (O6) Common strict subtraction and ambient evanescent lifts (G1's H3). (O7) One-loop finite counterterms s-closed (M₁ = 0). (O8) Flat-measure convention used consistently. (O9) Analytic continuation in the plane (argued here; sound). The classical side of the detector (A12 row, B9.3 descent; G3b) was not re-audited. Not needed: χ₉, the QAP of M, string or torus premises. |

## 2. Errors found

- **Released claims:** none affected. Nothing in the public `I8/` folder depends on P_int or P_cmp.
- **Single-agent texts (to correct before citation):**
  - E1. THEORY-D1 §2 and §3 (and REPORT-D-0001 item 1, THEORY-D2 step 2) assert that the plane prescription is a genuine weighted integral, convergent in an open ε-region. At N = 2 this is false for every graph with an overall pole (IP4). The proofs remain valid once the prescription is defined by its Schwinger–Wishart moments, or with independent analytic propagator powers; see §3.2.
  - E2. THEORY-D1 §4, Lemma 3: the coefficients α′ = −(N+1)/(N(N−1)(N+2)) and β′ = 1/(N(N−1)(N+2)) are the derivatives *minus* the rank-one sphere value 1/(N(N+2)). They violate both linearised trace identities. The correct values are α′ = −2/(N(N−1)(N+2)) and β′ = 1/((N−1)(N+2)), that is (−1/4, 1/4) at N = 2 (IP1; first found in NOTE-B-0020-1). The "random rank-ρ projector" form of Lemma 2(i) and Lemma 3 is consistent through two projector factors with open W-indices (IP1(b), N = 2, 3, 4). Beyond that it must be replaced by "O(W) average, then Wishart", because e₃ of a 2×2 projector vanishes while the formal value is ρ(ρ−1)(ρ−2)/6 (B20-projectors). D's QED₃ code uses at most two projector factors and is therefore valid.
  - E3. REPORT-B-0020 states P_cmp as verdict (a), "proved". It is correct as a conditional theorem. The inputs O1, O3 and O5–O8 are part of the statement and should appear in the headline, not only in B20-source-ward.
- **Replay hygiene:** B20-manifest.json does not list B18_flags.py, B18_geometry.py, B19_curves.py and B19_price.py, which the B20 scripts import transitively. Only the B19 manifest pins them. I added them to my input list (`INPUTS-sha256.txt`), and the B20 recomputations pass on a tree built from that list alone.

## 3. Item 1: P_int and Lemma P

### 3.1 What is claimed
Lemma P (THEORY-D2, Part 1) concerns the plane prescription with N ≥ 2 normals at two loops. It states that the strict CJS integrand satisfies every on-shell SUSY/BRST Ward identity up to (a) unimodular relabelling, (b) shifts by external momenta in H and (c) scaleless integrands, given one input: the strict 11D classical master equation (S,S) = 0 of the gauge-fixed BV action. Consequently the plane-regularised identity holds identically in ε (Theorem A of THEORY-D1).

### 3.2 The correct framework (correction E1)
For two loop vectors with normal parts in W (dim N), the weight [det Gram(P_W k, P_W l)]^(−ε) has a non-integrable angular singularity on k_⊥ ∥ l_⊥ unless Re ε < (N−1)/2. Exactly, E_θ[(sin²θ)^(−ε)] = Γ(N/2)Γ((N−1)/2−ε)/(Γ((N−1)/2)Γ(N/2−ε)); IP4 checks this closed form numerically at N = 2, 3, 4. Under joint scaling the weight is λ^(−4ε), so a graph of overall degree ω converges only for Re ε > ω/4. For the nine-plane (N = 2) the windows are disjoint for every ω ≥ 2. Every graph contributing to a weight-twenty residue has ω = 20 (IP4 table). There is therefore no ε at which the "genuine weighted integral" exists.

The prescription is nevertheless well defined, and Lemma P's steps hold, in the form B20 uses:
- Gaussian Schwinger integration over H (dimension m) is exact.
- The normal part of the numerator is averaged over O(W), rewritten through the Gram invariants u, v, w, and evaluated with two-vector Wishart moments, which are polynomials in ν, at ν = N − 2ε.
- The scalar factor is det A^(−(m+ν)/2).
- At N ≥ 2 the three invariants are algebraically independent, so the definition is unambiguous.

For integer ν every identity used in the proof is an identity of honest Gaussian integrals. Both sides are polynomial in ν after stripping det A^(−ν/2), so the identities hold for all ν. Loop momenta with no propagator (δ(0)-type terms) are assigned zero. This is the flat-measure convention of dimensional regularisation. It is consistent with the weighted-integral picture, because at fixed outer l the inner weight factorises as |h l|^(−2ε)·|P_{W∩(hl)^⊥}k|^(−2ε) (Gram/Bartlett factorisation, IP4(c)), which is homogeneous in k and angularly integrable for Re ε < (N−1)/2 (for N = 2 the inner factor has one normal and needs Re ε < 1/2).

### 3.3 The six steps
| Step | Verdict | Notes |
|---|---|---|
| 1 Algebraic core (input (i)) | correct | P is a linear functional on polynomials in the components of genuine 11D vectors. It therefore respects **every** strict 11D polynomial identity (Fierz, Schouten, Γ^{(11)} ∝ 1), and these are exactly the identities modulo which (S,S) = 0 holds. This is the substantive advantage over the projected scheme, whose O(ε) breaking (B3's witnesses) comes from these identities. |
| 2 Propagator cancellation | correct (with E1) | Not "pointwise in a convergent integral" but an exact polynomial-in-ν identity G_P[p_e²F] = −∂_{α_e}G_P[F], with the boundary being the collapsed graph under the same rule. **IP3** verifies it independently on a theta with p ∈ H, open normal indices contracted with fixed external normal vectors, and all three edges. The plane identity is exact in ν, and the ambient defect is exactly +εΩ_e G_A[F], Ω_e = ∂_{α_e}log det A. B20-edge-collapse adds 5,040 + 5,040 checks (replayed). |
| 3 Relabelling, H-shifts | correct | The Wishart moments transform covariantly under GL(2,ℤ). External shifts are in H by construction. |
| 4 Measure, Jacobian, ΔS | correct as a convention | Homogeneity of degree 2 in each loop momentum (Lemma 1(c)) makes these terms scaleless. This needs N ≥ L. Tested only in models without such subloops: QED₃ is massive and the one-loop CJS check is at one loop. **Not exercised at two loops** in any check so far. |
| 5 Antifield-quadratic terms at K = 0 | correct for the stated P_int; insufficient for S3 | In a canonical gauge-fixed frame, the master equation at K = ∂Ψ/∂φ gives S_gf,i R′^i = 0, with the open-algebra terms inside R′. The terms quadratic in K drop at K = 0 as D says. S3 and P_cmp, however, need the plane Slavnov–Taylor identity **with sources**, (S_H,Γ^P_2) + ½(Γ^P_1,Γ^P_1) = O(ε). That is B20-source-ward: the labelled Wick identity applied to R^i e^{−I/ħ} with the full S kept before differentiation. An on-shell Ward identity does not fix the source derivatives (B20 states this too). Correction (2) in the table. |
| 6 External legs | correct | Massless self-energies on null legs in H are scaleless. |

### 3.4 Replays (exact; cloud sandbox; Python 3.13, sympy 1.14.0, numpy 2.5.3)
| Script (track D) | Expected | Reproduced |
|---|---|---|
| gr_identities.py | b5f884c7… | identical |
| normal_wishart.py | 7305bb63… (.out 0e41dfc2…) | identical |
| vva_gr.py | edef2bda… (.out 3c2174f0…) | identical |
| vva_remnant2.py | a677bb82… (.out c7674923…) | identical |
| vva_detector.py | 42617932… (.out f4d97385…) | identical |
| qed3_twoloop.py | 5475c063… (.out 361f785f…) | identical |
| qed3_diag.py | per-diagram ±0.669781… at ε = 1/1000 | identical |
| grav_rs_loop.py 4 (heavy, 17 min) | result 6fc68843…, .out 653cd698… | **byte-identical** |
| grav_rs_plane2.py (heavy, 13 min) | result e0e0b2df…, .out c7f494cd… | **byte-identical** |
| grav_rs_post.py on both outputs | post c427a4fe…, 5245446f… | identical |

The tables of REPORT-D-0001 §6b and REPORT-D-0002 §D2.1 were rechecked arithmetically (IP5):
- (ε−5)(ε−6) = (D−1)(D+1)/4;
- all six gauge rows vanish at ε → 0;
- the controls agree between the two prescriptions at ε = 0;
- QED₃ gives 2π/5, −2π/9 and 10π/9.

### 3.5 Are the controls adequate?
- **ABJ (one loop, 4D, N = 2):** a good calibration of the *concept*. Exact plane Ward identities hold, and the anomaly sits entirely in the plane remnant, recovered from residues alone.
- **QED₃, two loops, N = 2:** the only check at two loops with an overall simple pole in odd D. It exercises steps 2–3 and cross-graph cancellation, but with massive fermions, so no scaleless subloop (step 4) occurs. It is a toy, not CJS.
- **CJS gravitino loop → graviton self-energy (one loop):** a genuine CJS sector with rank-4 tensor numerators, exact in ε. The mutation control fails at ε = 0, which shows the test is sensitive to vertex errors. Its scope:
  - the identity tested is background-diffeomorphism transversality (BRST of the background field), not rigid supersymmetry;
  - it is one loop, so the coupled weight never appears, and only N = 10 and 9 are used;
  - it tests the background covariance of the Rarita–Schwinger action, not the master equation of the full CJS BV action.

**Conclusion.** The controls are adequate for "the plane rule does what Lemma P says". They are not adequate for "the strict CJS integrand obeys the identity", which Lemma P reduces to the master equation without testing it. D-0003 is in progress. Its plan (NOTE-D-0003-1) chooses a two-loop "glasses" subsector with **no overall pole**, so it will test O(ε)-exactness of the coupled weight but not the finite-part mechanism.

## 4. Item 2: P_cmp and B20

### 4.1 Statement checked
Fix a nondegenerate H with dim H ≤ 9 and N ≥ 2. Let M be A5's projected flat-measure scheme, A the strict ambient Wick rule with scalar factor U^{−11/2+ε}, and P the plane rule. Then

    Γ^M_{2,fin} − Γ^A_{2,fin} = L_amb (ambient local),   Γ^A_{2,fin}|_H − Γ^P_{2,fin} = 𝓑_{⊥,H} = Res Σ_G 𝒥_G[2∂_ν𝒲_ν|_N],

and hence r_HÂ^M_2 − A^P_{2,H} = r_H sL_amb + s_H𝓑_{⊥,H}. With A^P_{2,H} = 0 this gives P_cmp.

### 4.2 Step-by-step
1. **A and P at ε = 0, and the first-order difference.** At ν = N the averaged Wishart moments are the honest N-dimensional Gaussian moments, so A and P coincide coefficient by coefficient, open indices included. IP3 checks this ("plane_at_nu2_equals_ambient_at_eps0"). Both use the same scalar factor, so the difference is (𝒲_N − 𝒲_{N−2ε}) = 2ε∂_ν𝒲_ν + O(ε²). IP2 verifies the S3 multiplier H_{λ₁} + 2Σ_{a≤λ₂}1/(2a−1) on every GL₂ type through h = 6 with general symbolic K, and the marked value 6 det K.
2. **No pole on proper faces.**
   - In a connected two-loop 1PI graph, every proper loop subgraph has one loop.
   - At a proper face, U factorises to leading order. The numerator moments, including the Wishart moments in P (polynomial in ν, with K = adj A/(2U)), change exponents only by integers. The face exponent is therefore a − (11−2ε)/2 + integer, half-integral at ε = 0, so there is no pole. In P the hard loop sees N − 1 normals and the same total dimension 11 − 2ε (B20's conditional formula; IP4(c)).
   - The overall scale integral gives Γ(integer + 2ε): a simple pole with a polynomial residue.
   - Products of one-loop factors (figure-eights) have no pole. Their O(ε) cross-correlation is harmless.

   The argument is correct on IR-separated, nonexceptional data. Its conclusion: an O(ε) numerator change contributes exactly residue × change.
3. **Subtraction convention (correction 2).**
   - Γ^A_fin − Γ^P_fin = 𝓑_⊥ holds when A and P subtract the *same* counterterm: the strict residue C₀/ε, or a common ambient lift C(ε)/ε. Subtracting in P the pole with its own ν-dependent tensors, 𝒲_{N−2ε}·r/ε, would make the two finite parts equal and remove 𝓑_⊥ from the difference.
   - A lift C(ε) = C₀ + εC₁ contributes −C₁, ambient if the lift is ambient.
   - M's own lift is ambient, because it is built in M's covariant tensor algebra, and is absorbed in L_amb.

   This convention is implicit in S3 ("the same full strict two-loop pole") and in B20 ("common strict subtraction"). It should be written into the definition of 𝓑_⊥.
4. **M − A.** This step relies on A5:
   - the projected rules specialise at ε = 0 to the strict 11D rules, including closed spinor traces and the barred orientation;
   - they are polynomial in the complementary dimensions k = −2ε and t = +2ε.

   This is plausible by construction and supported in one sector: the three-prescription Chern–Simons sector has A − M independent of the plane, computed two independent ways, and the receipts are additive (IP5). It remains A5's single-agent claim (G1's H2, open). It is needed only if the anomaly is defined in M (see item 3).
5. **One-loop functional and G1 matching.** At one loop there is no pole and the numerators agree at ε = 0, so the full nonlocal Γ₁, source derivatives included, agrees in M, A and P after common finite local terms. The replayed source-bubble fixture gives 1447π^{3/2}(p²)^{13/2}/221184 in all three. The bracket ½(Γ̂₁,Γ̂₁) therefore cancels in the difference, and G1's matching condition holds among M, A and P automatically. For any other scheme it remains a hypothesis.
6. **Restriction commutes with s and with BV joins.** The contracted momentum is a sum of momenta in H, and the field-index pairing stays eleven-dimensional. Correct.
7. **Plane term A^P_{2,H} = 0.** I checked the labelled Wick identity 𝖶[φ^iF] = v^i𝖶[F] + ħG₀^{ij}𝖶[∂_jF] and its use: it gives the connected identity J_i⟨R^i⟩ = ⟨S_{,i}R^i − ħ Str δR/δφ⟩ with sources kept.
   - The first term vanishes by the strict master equation (O1).
   - The second is a polynomial tadpole, zero in the flat-measure convention, also inside a second loop (hard-loop factorisation).
   - Edge collapse is exact in P (IP3).
   - The connected-versus-1PI mismatch for trees joining two one-loop blocks is O(ε) and pole-free (the replayed forest-bubble value ±π³(p²q²)^{9/2}ε/120795955200).
   - The 1/ε part gives s_HC₀|_H = 0, and the finite part gives A^P_{2,H} = 0 with minimal strict subtraction.

   Correction 3: a common finite one-loop counterterm C₁ enters (S,C₁) at one loop and (C₁,Γ₁) at two loops. It must satisfy the one-loop Slavnov identity (be s-closed up to transported canonical changes). M₁ = 0, which G1 justified from the released weight-nine classification, satisfies this.
8. **Continuation in the plane (correction 4).** 𝓑_{⊥,H} is polynomial in the momenta and in h_W = 1 − P_H, so it is rational on the nondegenerate locus of the complex Grassmannian. Real Euclidean planes are Zariski-dense there. The cochain identity, which is polynomial in the momenta, therefore extends to complex, Witt and null charts such as H(t). The definition at such planes must be this continuation; an "O(W) average" over an indefinite W does not exist.

### 4.3 Replays (B20)
- Fourteen of fourteen `B20_*.py --verify` recomputations pass: inputs, projectors, four_graviton, pauli, source_bubble, cs_volume, cs_contact, projected_cs, cs_evanescent, conditional, forest_bubbles, edge_collapse, wick_sources and comparison_tests.
- B20-manifest.json: 114 of 114 entries hash-equal.
- `B20_replay.consistency()` passes.
- The manifest (b7b81d69…) and the receipt (5adece25…) match the report.
- The B19 predecessor check was not run, because its 319-entry closure was outside the brief.

### 4.4 Benchmarks: what they show
- **Four-graviton scalar double boxes.** The A − P difference is zero trivially (numerator 1). The benchmark checks only the pole normalisation, which reproduces 438/−53. B says so.
- **Chern–Simons sector, three prescriptions, two methods.** Ambient-local, independent of the plane: a good check of the M − A and A − P mechanics.
- **Pauli sunset.** Zero on one nine-plane, nonzero on another, scaling as t². This shows that 𝓑_⊥ carries genuine plane dependence in a strict CJS family, so the measurement is not trivially zero.
- **Antifield–ghost bubble.** Shows one-loop source equality.

There is **no** CJS benchmark of A^P_{2,H} = 0 itself. That is the open premise O2.

## 5. Item 3: the joint consequence

1. From §4: r₉Â^M = s₉𝓑_⊥ + r₉sL_amb. For any row f with f(r₉O) = 1 and f∘r₉∘s = 0 on ambient ghost-zero cochains (antifield and source columns included, as for the A12 row and the bounded-support row of G3b): f(r₉Â^M) = (f s₉)(𝓑_⊥). No reflection or stabilizer condition enters here.
2. **Necessity.** Suppose cancellation holds in an admissible scheme X with Γ̂^X₁ = Γ̂^M₁ (G1) and Γ̂^X₂ − Γ̂^M₂ local. Then Â^X − Â^M = sD₂, and Â^X = −b³O − sB, so (f s₉)(𝓑_⊥) = −b³. The QAP of M is not used. M can be replaced by A directly if X − A is shown local by B's locality lemma (equality of subtracted source-dependent distributions off the total diagonal).
3. **The B9.3 form.** By G3b, (f s₉R)D₀ = f s₉∘avg_g on arbitrary cochains, and = f s₉ on cochains invariant under the stabilizer of H₉ and the tangent–normal reflection g, if R maps into that space. 𝓑_⊥ is invariant under all of S(O(9)×O(2)) ⊂ SO(11), g included, for three reasons:
   - the strict CJS vertices, including the C∧G∧G and ε₁₁ terms, are SO(11)-covariant;
   - the graph sum and the strict subtraction are covariant;
   - the normal operation (O(W) average, then 2∂_ν𝒲_ν) depends on W only through h_W, which the stabilizer preserves.

   Hence (f s₉R)D₀𝓑_⊥ = (f s₉)(𝓑_⊥), provided:
   - (a) R is chosen g-equivariant, or replaced by avg_g∘R;
   - (b) D₀ acts on the covariant family 𝓑_{⊥,H(t)}, continued as in §4.2(8);
   - (c) the implementation keeps one fixed plane for every graph and the full O(W) average. A graph-dependent normal choice, or a one-normal variant, breaks g-invariance, and then D₀ misses the odd transverse spins.

   The per-histogram mixing of A13 also needs g-invariance of 𝓑_⊥ itself, and it holds.
4. **Which premise carries what.** D's on-shell P_int is neither needed nor sufficient for step 1. What is used is B's source-dependent plane identity, which rests on the same master equation. D's Lemma P and its calibrations are independent corroboration of the mechanism.

## 6. Item 4: open premises (status c, none shown false)

| # | Premise | Status | Who could close it |
|---|---|---|---|
| O1 | Strict classical master equation of the **specific** A5 gauge-fixed BV action: the Michishita action with A5's frame canonical change, sharp gauge fermion, nonminimal pairs, the antifield-quadratic E, D, V terms and higher terms, and the reducible form tower. It must hold through the valences used (cubic vertices to degree 11 for eight slots, 14 for eleven). | Literature input (arXiv:1606.08171) plus a single-agent transcription. Not machine-checked; D3.2 is scoping. The projected (S_D,S_D) ≠ 0 of B3 is irrelevant here: P uses the strict action. | Exact symbolic (S,S) check on random plane-wave data, valence by valence (D3.2). |
| O2 | A two-loop CJS test of the plane identity, with an overall pole, at N = 2, including scaleless subloops (step 4). | Not done. D-0003 (in progress) tests a pole-free subsector at N = 10. | A two-loop four-wave or theta-sector Ward test at N = 2. |
| O3 | Regularity of M at ε = 0, with ambient O(ε) terms (A5 U1.2; G1 H2). | Single agent; one sector corroborated (CS). | Needed only if Â is defined in M; avoidable via O4 against A. |
| O4 | For the scheme X in which cancellation is posed: equal nonlocal Γ̂₁ (G1) and a local two-loop difference to A or M. | Hypothesis on X. B gives a sufficient criterion (causal/off-diagonal equality). | Standard for local renormalisations. Must be stated in the paper. |
| O5 | IR separation: off-shell nonexceptional data, or one common auxiliary-mass rearrangement in A and P, taking the mass-independent coefficient. | Standard; implementation requirement. | Measurement code review. |
| O6 | Subtraction and evanescent lifts: common strict pole, or common ambient lift, in A and P; M's lifts ambient (G1 H3). | Convention; must be fixed in the definition of 𝓑_⊥. | Text. |
| O7 | Common finite one-loop counterterms s-closed (M₁ = 0). | Holds by G1/H4 via the released classification. | Text. |
| O8 | Flat-measure convention (δ(0) and polynomial tadpoles set to zero) used consistently in P and in the scheme where Â is defined. | Convention. | Text. |
| O9 | Continuation of the plane identity to complex, Witt and null planes. | Argued in §4.2(8); I regard it as sound. | — |
| — | Classical side of the detector: the A12 row and its annihilation of restricted ambient boundaries; B9.3 descent and scope (G3b). | Audited elsewhere (G3b, verified with corrections); not re-audited. | — |

Not required by the joint consequence: χ₉ = 0, the QAP of the projected scheme, any string, torus or M-theory premise.

## 7. Corrections, as text changes

- C1 (THEORY-D1 §§2–3, REPORT-D-0001 item 1, THEORY-D2 step 2). Replace "a genuine weighted integral … converges for ε in an open region" by: "defined by Schwinger parametrisation, exact Gaussian integration over H, the O(W) average of the normal numerator and two-vector Wishart moments continued polynomially to ν = N − 2ε (equivalently, the weighted integral with independent analytic propagator powers, continued meromorphically); tadpoles without propagators are zero (flat measure)."
- C2 (THEORY-D1 §4). Replace the Mlin₂ coefficients by α′ = −2/(N(N−1)(N+2)) and β′ = 1/((N−1)(N+2)), or better replace Lemma 3 by B20's formula 𝓑_⊥ = Res Σ_G 𝒥_G[2∂_ν𝒲_ν|_N].
- C3 (REPORT-D-0002 D2.1, Lemma P step 5). Add: "This yields the on-shell identities. The source-dependent plane Slavnov–Taylor identity used by S3 is B20-source-ward, from the same input (i)."
- C3′ (THEORY-D2, end of Part 1). "D-0001's QED_3 test exercised steps 2–4 at two loops" should read "steps 2–3". The fermions are massive, so no scaleless subloop occurs.
- C4 (REPORT-B-0020, headline). State the inputs in the verdict line, and qualify "a common nonzero finite lower counterterm" by "satisfying the one-loop Slavnov identity (e.g. M₁ = 0)". Define 𝓑_⊥ with the common strict subtraction, and at complex planes by continuation.
- C5 (paper 3, §7.1 "Unmarked normal-Wick prescription"). The status can become "audited (premises), conditional on the strict master equation of the A5 action (O1) and the inputs O2–O8". Add the subtraction convention and the fixed-plane, full-average requirement. "Requires an ordinary CJS source audit" can be replaced by "requires a check of the classical master equation of the A5 action".

## 8. Replay and hashes

Run `bash work/audit-premises/replay_all.sh <path-to-I8-workspace> [--heavy]`. It:
- verifies the 183 input hashes;
- copies the inputs into a scratch tree and writes nothing into the workspace;
- runs IP1–IP5, all D replays (`--heavy` adds the two CJS runs, about 30 min), the fourteen B20 recomputations, the manifest check, `consistency()` and the theorist's `verify_normal_wick.py`.

A complete run without `--heavy` took 6 min on 2 cores (log `out/replay_all.log`, all checks pass).

| Independent check | Script sha256 | Printed result sha256 | Time |
|---|---|---|---|
| IP1 projector coefficients; degree-4 open-index model vs average-then-Wishart (N = 2, 3, 4) | 9a19738a84fe66ae… | 87cfbdc12573771c7743e38ee595a684915ebddbdf80690881ab9d247ca7e39f | 2 s |
| IP2 Wishart moments and multiplier, all GL₂ types h ≤ 6; marked value 6 det K | d6d2fee888f0d59e… | fb5ab8224414ab183c6f9c348be4a7e6ec7b478e30df59094ab7535ee4eaec85 | 6 s |
| IP3 exact edge collapse, plane vs ambient, two-loop theta with open normal indices | a0330701484896820… | a4d2fe93025ae2707f3d464add993ba518172aae2a67295143e44ab1bc3a3630 | 55 s |
| IP4 convergence windows; angular closed form; Bartlett and Gram factorisation | edeaef3466d96cbe… | 9a99d1bef1e38cf8115ce6e9eea7dd9c78dab0a11dac887723408c86059c06c1 | 1 s |
| IP5 arithmetic of quoted B20, D-0001, D-0002 numbers | f17ef66675e7bcef… | fd3bb1c2169e8f0e03a49c99b7785bdc843ec366af7f96cc3244fe5812ec8bcc | 1 s |

Full hashes of every file in this folder are in `OUTPUTS-sha256.txt`. Input hashes are in `INPUTS-sha256.txt`. Key inputs:

| Input | sha256 |
|---|---|
| REPORT-D-0001.md | 933f95ce6b3b543248572195f81018c443b36c7adfc73877a51cdb63c056ff5f |
| REPORT-D-0002.md | 3265477fd05abde4be6f5a2dbd4bd4500942a6371e581dffa564fffb602fb00f |
| THEORY-D1.md | 61b337f77addb9b7d92bc3e0724d0ca608a355c7c7ca214b4c8c7c056709454e |
| D2/THEORY-D2.md | 6600a8c2545c7104039506cf806b73c20ccfbf0b4d60b2e76e875243ab16039e |
| REPORT-B-0020.md | 03728111e9465d8debc85d96df83b21a3965ba1dd4886a33dbe897a8593cc673 |
| B20-comparison.md | 37ca867236b22c176f9d453ae0b57c28ae01f5cf9dccacc0c506e2e84b01ed4a |
| B20-source-ward.md | 443b0bfa65fbf80811cede7410d4a366efba88ca60101277b6fc889d0e10fd25 |
| B20-amplitude-lemma.md | 0413ecb22c71d1cc7517f03d876a0b66262c8c9e95876bca5d782076dbc20c5d |
| B20-manifest.json / B20-verification.json | b7b81d69…c507 / 5adece25…bc4a |
| TWO-LOOP-PROOFS.md | 2c391439af2d3dbf538657d4b4d916542035e412bd54de8e266a4d4df3ca7e7b |
| AUDIT-paper3-g1.md / -g3b.md | b9d7b543…63ff / 8d8c0aa6…402f |
| paper-3 sec-tests.tex / main.pdf | 2239ac50…b37 / ba8873c1…bf |

## 9. What I did not do
- I did not check the classical master equation of the A5 action (O1). That is a separate computation of several hours.
- I did not run a two-loop CJS Ward test (O2). REPORT-D-0003 did not exist at audit time; I read only its plan note. D's heartbeat of 11:45Z reports D3.1 done at N = 10 and 9 (plane zero in 6/6 gauge cases, ambient O(ε), mutation controls nonzero) and an exact cubic-vertex identity for D3.2, with the report being written. If confirmed, this narrows O1 at cubic order. It does not close O2, because it uses no overall pole and not N = 2.
- I did not re-derive A5's projected sewing (O3), the A12 row, B9.2 or B9.3's descent, or the B19 predecessor closure.
- No loop integral was evaluated beyond the exact Schwinger and Wishart identities of IP3. No third-party PDF was read.
