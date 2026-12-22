# AUDIT-paper3-g4b — overnight routes for paper 3 (A16–A20, B10, B13–B18)

Independent auditor: Claude (Cowork session, fresh agent; did not produce any of the work under review). Brief: `BRIEF-audit-paper3-g4b.md`. Started 20 Nov 2026, 06:37Z (device clock). Inputs were frozen at 06:38Z into `snapshot/` (hashes in §7). REPORT-A-0021 was filed at 07:03Z, after I started; it is out of scope and not audited (see §3.3).

## 0. Errors affecting released claims

**None found.** Nothing in A16–A20, B10, B13–B18 contradicts a released claim. B13 disproves a proposed *extension* of the two-torus argument to charged cycles; the audited Theorem `thm:torus` (strategy audit P5) uses the unmarked mean and is unaffected (checked exactly, §2.3). The seven-field bound 1472 (B ALERT) belongs to G4a and was not examined here.

## 1. Verdict table

| Item | Verdict | Reason in one line |
|---|---|---|
| **G4b.1** Supersymmetry-preserving regularization (A16, A17, notes) | **(b) verified with corrections** | Verdict (c) "undecided" is right. The finite free model and the Cartan trace data reproduce exactly. Five citation details need fixing (AGV equation labels, Howe–Stelle relevance, Björnsson–Green normalization, Cederwall's own regularization caveat, b-ghost source). The "Cartan-face cancellation" is a choice of common subtraction that moves the question to the joint corner. It is not a vanishing statement. |
| **G4b.2** Hamiltonian row (A18) | **(b) verified with corrections** | The pair cohomology and exact sequence, the charge-only lemma and the necessary test G(Â₂) = −b³ are correct. The detecting row is correct by composition, and the quantum value is correctly declared out of reach. Barnich–Henneaux Thm 6.2 is stated for irreducible first-class constraints, so "proved" overstates its application to CJS. The bare-upper zero is a sound weight count, but I did not replay the census. |
| **G4b.3** Background field and one-circle tests (B10, B13, B14) | **(b) verified with corrections** | 153/2916 (and 159/6561) reproduced for generic hard directions. The modular "missing cusp term" (2π³ζ(3)/405; residue −4π³/9), the Frobenius example and the radion-character algebra of Ψ are reproduced exactly. The one-circle test avoids the P6 *quantum string-to-ordinary* step and B9.2. It does not avoid the compact QAP, full G1 matching, or (for the subtracted form) a classical tree-level string input. Its calibration count is a sufficient library, not a minimum. |
| **G4b.4** Detector support bracket (A19, A20, B15–B18) | **(b) verified with corrections** | The compatible-primitive argument is correct as finite linear algebra, and all 65 ledger checks pass. The forecast 1.23×10¹⁹ worker-s is a worst-allocation extrapolation and is labelled as such in the body of A20. The reconciliation of B15 with A20 is correct. But "≥291" and "≤6,182,817" are bounds in *different* dictionaries and must not be called a bracket. B15–B17 quote superseded interim figures (8,797,195; 81,365,647). B15's tariff of 7.1×10⁸ worker-s is not a feasible price. |
| **G4b.5** Paper wording | Text proposed (§3) | Three new subsections (`sec:purespinor`, `sec:hamiltonian`, `sec:support`), eleven bibliography entries and 16 Old/New replacements. Every Old string occurs exactly once in both the snapshot and the live draft (checked at 07:18Z). |

Brief vs draft numbering: the brief's "§6 decisive tests and cost" is §7 (`sec:tests`) in the current draft (§6 is `sec:seven`). I refer to labels throughout.

## 2. Findings

### 2.1 G4b.1 — Supersymmetry-preserving regularization (A16, A17, NOTE-A-0016-2..6, NOTE-A-0017-1..9)

**What was checked.** I checked the literature table equation by equation where text was retrievable, recomputed the finite free model and the Cartan trace data from scratch, checked the algebra of the common cyclic subtraction, and checked the logic of the conditional implication.

*Literature (version hashes in §7).* arXiv is blocked for `curl` from both the cloud container and the device shell. I used the WebFetch tool's text extraction of the pinned arXiv PDFs, plus two local PDFs (Hahner–Saberi, Movshev; hashes in §7). No PDFs were downloaded.

| Citation in A16/A17/A18/B13 | Check | Result |
|---|---|---|
| CK 1212.5175v2, (2.26), (3.9)–(3.14), p. 29–30 | Text after (3.13) | **Confirmed.** "integration over the momenta p^I present in the loops … done up to some momentum cut-off limit, Λ". Convergence x > −23 (for λ⁷ξˣ) and y > −12 (for σʸ) confirmed. 9 Dᴵ per loop confirmed. Ψ has ghost 3, [dZ] has ghost −7. |
| CK ghost of Rᵃ | Extracted text reads "dimension −2 and ghost number 2" | A16's −2 is forced by ghost counting of the cubic vertex: 2 + 3·3 + 2g(R) = 7 gives g(R) = −2. Then ½B[R,R] = (3/2){Q,T} gives g(T) = −3. No action needed. |
| Cederwall 1001.0112v1 (2.2), (2.3), (3.5)–(3.8) | Equations | **Confirmed**: cubic vertex (λγ_abλ)ΨRᵃΨRᵇΨ; (λγ_abλ)[Q,Rᵇ] = 0; ½(λγ_abλ)[Rᵃ,Rᵇ] = (3/2){Q,T}; T-dependent quartic term. "The master equation is exactly satisfied." **Correction C1**: Cederwall also states that (3.8) "needs regularisation in order to be well defined", because of negative powers of η, and that the effect on the algebraic properties is unclear. A16's "Proved classically through the quartic vertex" should read "formally; needs regularization (Cederwall's caveat)". This strengthens A16's verdict (c). |
| Berkovits–Nekrasov hep-th/0609012v2 (3.22), (3.25), (3.26), (4.1), (4.8) | Equations | **Confirmed**: regularized observable, ε-regularized b ghost (conjugation by exp(iε{Q,…})), multiloop prescription, and the (λ̄λ)^(−11−k) integrand. BN locate the original problem above two loops and claim a resolution for all loops in 10D. A16's "genus threshold does not transfer" (11 vs 23 ghost coordinates; extra Cartan stratum) is a fair reading. |
| Berkovits hep-th/0201151v4 (4.7), (4.8), (4.17), (8.1) | Equations | (4.7), (4.8), (4.17) **confirmed**. (8.1) not retrievable. The paper *argues* the free cohomology (zero-momentum details in an appendix). "Proved" is acceptable only together with the later literature A16 also cites (Guillen 1705.06316). Minor. |
| AGV hep-th/0408171v3 (63), (98)–(103) | Equation labels | **Correction C2**: the retrievable part of v3 (up to §6.2) numbers equations by section, (2.1)…(6.21). No equation labelled (63) or (98)–(103) exists in that numbering. Possibly decimal points were lost in extraction, e.g. (6.3). The labels must be checked against the pinned PDF (sha256 a0385e1b…). {Q, b̃_B} = Z_B T is **confirmed** (§5.2). The one-loop C₃∧X₈ statement could not be checked; the extracted text ends at §6.2. |
| Björnsson–Green 1004.2692v4 (2.17), (3.5) | Equations and claims | (2.17) is the L > 1 worldline functional integral. BG note it is not fully BRST invariant without multiparticle contact vertices. (3.5) is a scaling statement σ₂R⁴Λ^(2(D−7)). **Correction C3**: BG state they "will not obtain the precise normalisations" and "did not attempt to calculate the precise values". "Including the explicit amplitude up to normalization" must be attributed to Björnsson 1009.5906 §7, whose outline announces this. I could not retrieve 1009.5906 (5.20)–(5.24), (7.8)–(7.11). IIA notation with θ̂ lower index (opposite chirality) is consistent with A16. |
| Howe–Stelle hep-th/0211279v1 pp. 2–3, (4) | Content | **Correction C4**: the paper has no eleven-dimensional analysis. Its (4) is the D = 4, N ≥ 5 constraint on W_ijkl. It supports only the general premise: manifest half-supersymmetry survives quantization, and counterterms are invariant under on-shell supersymmetry. The 11D superspace content of that table row rests on Howe–Tsimpis, Souères–Tsimpis and Bossard–Howe–Stelle. The row's label "conditional" stays right, but the citation of HS (4) should be dropped or restated. |
| Guillen–dos Santos–Viana 2508.19744v2 (4.1)–(4.7) | Equations | **Confirmed**: ghost-number-zero vertex by descent. **Correction C5 (minor)**: this paper does not construct the b ghost. It attributes {Q,b} = P² to earlier work (A16 also cites Guillen 2212.13653 (3.28)–(3.30)). "Its square BRST trivial" was not verified. |
| GSV 2508.19748v2 (3.24), (4.1), §5 | Equations | (3.24), (4.1) **confirmed** (tree amplitude permutation symmetry; N-point prescription). §5 ("loops as future work", text after (5.1)) not retrievable. Unverified. |
| Berkovits–Nekrasov hep-th/0503075v1 (5.35)–(5.36) | Formula | **Confirmed**: z₁₁(t) = (1+t)(1+3t+t²)(1+5t+10t²+5t³+t⁴)/(1−t)²³, whose numerator is 1+9t+34t²+66t³+66t⁴+34t⁵+9t⁶+t⁷; a_ghost = −16. |
| Hahner–Saberi 2304.12371 §5.4.3 | Local PDF | **Confirmed**: BV action functionals not written; integration "not yet been worked out". |
| Movshev 1105.0127 Props. 9, 36, 42, (45) | Local PDF | **Confirmed**: ω_X = O_X(−16); local rings normal and Gorenstein (Prop. 36); blow-up along X_sing with discrepancy 4Y, i.e. the volume factor t⁴dt. |
| Barnich–Henneaux hep-th/9601124v1 Thm 6.2, (6.7)–(6.13) | Theorem | See G4b.2: confirmed as a decomposition H^{g,k}(s\|d) ≅ H(s_ω\|d̃) ⊕ l[H^{g+1,k−1}] ⊕ r[H^{g,k−1}], **stated for irreducible first-class constraints**. |
| Barnich hep-th/9310167v1 (15)–(27), footnote f | Content | Confirmed: "Perturbative gauge anomalies in the Hamiltonian formalism: a cohomological analysis". (23)/(26) give anomalous time evolution of Ω, (27) anomalous nilpotency. The Lagrangian equivalence uses a generalized-auxiliary-field theorem cited there from forthcoming work. Footnote f leaves the quantum Jacobi identity for BPHZ normal products open. |
| Green–Russo–Vanhove 0801.0322v1 (4.12) (for B13) | Equation | **Confirmed**: Disc_s ∝ ζ(5)(α′/4)⁶(87s⁶ + s⁴(t−u)²)R⁴. |

*Proved model statements, recomputed independently.*

- **Finite free BV model.** `pure_spinor.py` builds Cliff(11) on C³² from Pauli matrices, finds the antisymmetric C with Cγ_a symmetric, restricts the 11 quadrics to a random 9-plane mod p = 10⁹+9, and computes the full Hilbert function by a small presentation. Result: **(1, 9, 34, 66, 66, 34, 9, 1, 0)**. A₈ = 0 is equivalent to A16's degree-8 Macaulay rank 12,870. All pairings A_k × A_{7−k} → A₇ are perfect (Gorenstein, socle degree 7). This agrees with Movshev's ω_X = O(−16), with Berkovits–Nekrasov hep-th/0503075 (5.35)–(5.36) (numerator (1+t)(1+3t+t²)(1+5t+10t²+5t³+t⁴), a_ghost = −16; confirmed by WebFetch) and with A16. I did not recompute the BV multiplicities 1, 11, 98, 583, …; they coincide with the standard CJS BV content (c₃; c₂; ξ, Λ₂, ε; h, C₃, ψ; antifields).
- **Free relative trace.** dim V(6ω₅) = **674,817** (Weyl formula; `pure_spinor.py`). The Hilbert polynomial of the Cartan cone obeys P(−d−10) = −P(d) and vanishes at d = −1, …, −9, which is the canonical module C(−10). With ω_R = R(−16) and codim 7, Ext⁷_R(C,R) = C(6) follows. The **Spin(11)-invariant multiplicities in C_d ⊗ Λᵏθ at (5,17), (6,16), (7,15) are 0, 1, 0** (`cartan_invariants.py`, Brauer–Klimyk with exact meet-in-the-middle weight multiplicities; sanity Λ²S = 1 + 165 + 330 passes).
- **Cone geometry** (`spinor_geometry.py`, numerical). At generic points: tangent dimension 23, B_ab of rank 2 and isotropic, and the map λ ↦ B of rank 16 on the tangent space (affine cone over the 15-dimensional OGr(2,11)). At a Cartan point: Cartan-cone tangent dimension 16 (codimension 7), and the pure-spinor Jacobian drops to rank 6, so the Cartan locus is the singular locus. These are the data behind A16's "horizontal over OGr(2,11), dimension 15" bound and the codimension-7 blow-up.
- **Common cyclic subtraction.** E_c = E₀ − HJ with {D,H} = 1 and DJ + JD = 0 gives [D, E_c] = J − (DH + HD)J = 0. The algebra is verified. **Correction C6 (interpretation)**: this is a *choice of finite part* on the annulus that removes the isolated Cartan residue for whole words. Its global extension leaves (1−ρ)J − (Qρ)HJ with a unit-mass critical radial density at the apex shell. The question moves to the joint Cartan/apex/short-time corner, which is open. A17 says this itself (verdict (c)), but STEERING's "isolated Cartan face cancels" should not reach the paper without that qualifier.
- **Not replicated:** the isolated-tip estimate (only its 15-dimensional input checked), 1/4950, 1/490, the theta-core degrees (t⁻⁷dt), the determinants −5,232,734,330,880 and 13,273,057,357,824, 729/1163800 and 1/9791320. The pentagon value +16,307,453,952 is consistent with A3 and Prop. `prop:trace` and was reproduced by A17/A18, not by me.

*Conditional implication.* A matched preserving scheme gives [Â₂] = 0, so cancellation fails. This is correct and is the content of the audited Remark `rem:wardPreserving` (P7). Precision: the premise is [O] ≠ 0 modulo the image of *all* allowed lower homogeneous choices (released Theorem I), and "matched" in G1's sense, with equality of the full nonlocal Γ̂₁. A16 states both. A16/A17 supply no such scheme and no breaking, and their verdict (c) is correctly worded.

### 2.2 G4b.2 — Hamiltonian row (A18, NOTE-A-0018-1..8)

- **Descent.** The pair complex (b,a), with δb = 0, δa = Tb modulo (δu, Tu − δv), is the mapping cone of T on δ-cohomology. Its exact sequence coker(T on H¹_Σ) → H(pair) → ker(T on H²_Σ) is correct homological algebra. It matches Barnich–Henneaux's decomposition and Barnich's Hamiltonian descent. **Correction C7**: BH's Theorem 6.2 is stated for irreducible first-class constraints ("for simplicity") and a local extended Hamiltonian formalism. CJS has twice-reducible three-form constraints and second-class gravitino constraints. A18 includes the full reducibility tower and the Dirac bracket, but its label "Proved under local generalized-auxiliary equivalence" should add that the extension of BH to reducible and second-class systems is assumed, not proved by the citation. Barnich's own equivalence with Lagrangian anomalies rests on the generalized-auxiliary-field theorem.
- **Gravitino Dirac inverse.** Γ^{ij}(δ_jk − Γ_jΓ_k/9) = −δ^i_k in d = 10 is verified (`misc_checks.py`; algebraically Γ^{ij}Γ_jΓ_k = 9Γ^iΓ_k). The constraint counts 55/120/320 and 44 + 84 + 128 are verified (ledger).
- **Charge-only strengthening.** Verified. If H(β) = {Ω(β),K}, the graded Jacobi identity gives {H,Ω} = ±{½{Ω,Ω},K}, so a = ι_K b holds identically on the classical branch. P_ch(b,a) = (b, ι_K b) maps cocycles to cocycles (δι_K b = Tb − ι_K δb) and boundaries to boundaries ((δu, ι_K δu) = D(u, ι_K u)). Hence 𝒢 = 𝓕∘P_ch kills boundaries and 𝒢(O) = 𝓕(O) = 1. If [Â₂] = −b³[O] as pair classes, then b_Â + b³b_O is δ-exact and 𝒢(Â₂) = −b³. The quantum conservation component is not needed. Caveat (already in A18): 𝒢(Â₂) need not equal 𝓕(Â₂), so agreement on 𝒢 tests nothing about the time component. The premise "regular total-constraint presentation of the initialized branch through β²" is a stated classical assumption.
- **Detecting row 𝓕, 𝒢.** 𝓕 = c⁻¹(R − yL)P_inv𝒯 is A12's row composed with the chain map 𝒯 (Barnich's lifted insertion). Zero on boundaries and value 1 on O (by transport) follow by composition. **Correction C8 (status)**: 𝓕 inherits A12's single-agent status: the kernel argument holds, but D is not materialized. The paper should say so.
- **Zero screened bare upper.** I checked the weight argument of NOTE-A-0018-5. Darboux pairs carry total weight 3, w(Ω₀) ≤ 3 in the invariant coefficients F (weight 1) and π′ (≤ 2), and the three contractions remove 9. So the two-ghost coefficient has physical weight ≤ 3, 3/2 or 0, and the SUSY-ghost operand carries one ψ and no three-form. The structure is sound. I did not replay the census (6,543,582 placements; required/supplied forms 3/0, 2/0, 7/0, 4/3). A18 correctly limits the zero to the bare cubic Weyl term of the **upper**.
- **Quantum value.** Correctly declared out of reach. No measurement was made, no modest price is claimed, the dense fallback needs about 1.02×10³⁵ bytes, and the formal λO ambiguity is noted. Not checked: P³ = −309 trU/8, the two-profile ratio r, and the pentagon slicing residues.

### 2.3 G4b.3 — Background field and one-circle tests (B10, B13, B14)

- **B10 finite background formula.** The formula f(Z) = (f s₉R₀)D₀B_⊥ is correctly labelled conditional on S3 and on the B9.3 descent. The route-U polynomial {438(s⁶+t⁶+u⁶) − 53s²t²u²}/(48·5791500) is the published BDDPR/Deser–Seminara value. I verified the paper's Newton identities: s⁶+t⁶+u⁶ = B/4 + 3D, and the bracket = (219/2)B + 1261D. I did not replicate the 22,784-coefficient agreement or the benchmark −31π/2425580416116000. Those are stripped subcomputations, correctly said not to evaluate the anomaly. The 10⁵²–10⁵⁶ prices are labelled heuristic.
- **153 of 2,916.** Verified. The protected tensors are T(q) = ⊗[q]_i. Their entries are octics in four variables that vanish at four simple and two double hard directions, so the span is at most 165 − 12 = 153. `protected_span.py` computes the span for random hard directions mod p: 153 ordered for T(q), 159/6561 ordered after adding independent polarizations at the repeated directions, and **153/2916** after Bose symmetrization. This matches NOTE-B-0010-17. B10's exact statement concerns the actual momenta; my check covers generic positions. The witness actions (denominators 1331, 14641; 1,386 of 1,848) were not replicated.
- **Failure of the charged-cycle extension (B13).** Verified exactly (`modular_check.py`).
  - Zagier's triple product, in the full Epstein normalization Z_s = 2π^s E*(s)/Γ(s), gives the continued marked mean **2π³ζ(3)/405** for (s,t) = (−½, 5/2), i.e. weights (6,12). The unmarked mean is 0.
  - The difference equals −(π/3) times the cusp constant **−2π²ζ(3)/135** of Z_{−1/2}Z_{5/2}. This is exactly the scattering term φ(u) = ξ(2u−1)/ξ(2u) = −(π/3)u + O(u²).
  - For weights (8,10) there is a simple pole with residue **−4π³/9**.
  - The Frobenius example Q × Q[x,y]/(x²,y²) with trace 2c − 3[1]a + 5[xy]a has handle element E = (1/2, 4xy/5) and E² = (1/4, 0).
  - The general argument (E·rad A = 0, hence E² = 0 on nonreduced local summands) is correct. Haar rerouting is a correct conceptual statement. P5 uses the unmarked mean and is unaffected.
- **One-circle test ΨJ(U − cV₀) = −b³.** The algebra is verified (`misc_checks.py`). With characters 3/2 on O_H and on U₁₀, and −5/2 on V₀, Ψ = ¼Φπ₁₁(G + 5/2) gives Ψ(O_H) = 1, ΨJ(V₀) = 0 and ΨJ(U) = ΦJ(U), given GJ(V) − J(GV) = s_H F + (C₈,V) with both residual terms killed by Φ. The characters are internally consistent: a local 11D term of relative weight w has character w/12 (18 → 3/2, 10 → 5/6), the factor R adds 2/3, and c ∝ R⁶ gives V₀ the character 3/2 − 4 = −5/2. The cut shape 87s⁶ + s⁴(t−u)² is confirmed in GRV (4.12). Not replicated: H_N, 50,781,250/(3π⁴), 203,125,000/(3π⁴), 35π⁴ℓ_P⁹R_s/144 and 125π⁶ℓ_P⁹R_s³/6804.
- **Premise table (B14-premises.md) — does it avoid P6 and B9.2?** **Yes for the specific steps**:
  - The direct test ΦJ(U₁₀) = −b³ needs no quantum string master identity with a regulated source/measure comparison. That is P6's gap step.
  - It needs no nine-dimensional string-genus/radius/Apéry argument (B9.2).
  - **Correction C9 (wording)**: it does *not* avoid three things:
    - the compact QAP/locality premise, which is the same type of premise as in P5 and in Prediction `pred:circle`;
    - full G1 matching of the restored nonlocal Γ̂₁, including the inserted kernels under the radion change;
    - the identification r₁₀Â₂,₁₁ = J(U₁₀) modulo boundaries and closed binaries. For the Ψ-subtracted form it also needs a classical tree-level sphere input, either string tree amplitudes or an independently constructed closed deformation with that profile.
  - "Free of P6's quantum string-to-ordinary identification" is accurate. "Free of P6" is not.
- **Calibration count.** 424,353,439,048,677,214,703,101 through ten slots, plus 55,870,492,311,700,600,713,637,417 at grade eleven, gives 56,294,845,750,749,277,928,340,518 (sum verified). This is the size of a *sufficient* library, as B14 says, not a minimum. The lower bounds 2/524 come from A19's minors in the fixed-species dictionary. The binary-rank ceiling 21 + 15·1220 + 10·(93,396 + 98,918) = 1,941,461 is verified. The joins 431,168 (twelve labels, five-start) and 133,694 (eleven labels) follow from TWO-LOOP-PROOFS' formula Σ_{j≤m−a} C(m,j)(2^j−1), verified. The second-circle variant adds a further compact QAP premise.

### 2.4 G4b.4 — Detector support bracket (A19, A20, B15–B18)

- **Compatible-primitive calibration (X = {(C,B,λ): s₉C = r₉(sB + λO)}).** Verified as finite linear algebra.
  - On X, C = r₉B + λC₁ + Z with Z closed. L kills ambient actions, Euler terms and trivial changes. Hence rank L|_X ≤ 1 + rank(L on closed changes) ≤ 1 + Σ_n cap₉(n).
  - By the stationary descent, λ − U vanishes on ker L ∩ X: a closed change with zero L has its first contact at ten fields, where U = f₁₂s₉. Therefore λ − U = yL on X.
  - Φ = U + yL kills closed changes, so it descends to im s₉. It agrees with r₉(sB + λO) ↦ λ on the intersection, which is well defined because of A12's relative nonboundary. A linear extension gives F(r₉O) = 1 and F(r₉sB) = 0.
  - The classical existence does not need B9.2.
  - **Two premises to keep visible.**
    - The stationary descent through four fields (NOTE-A-0020-6) is proved in A20 and checked in B18.
    - **S3** (s₉C_q = r₉Â₂ modulo a common ambient boundary) is the unaudited normal-Wick comparison of §7.3 (`sec:measure`), item 2. The paper already says it "still requires an ordinary CJS source audit". All support and price statements apply to reading Φ on that primitive.
- **Capacity table.** The arithmetic is verified: Σcap₉ = 3,432,992, Σcap₈,₊ = 16,634,175, the nine-field grades j = 0…4 sum to 3,291,078, and the upper 2·12·31·231·8·2 = 2,749,824. I did not replicate the Ward-flag/Bott character computations. B18 reproduced them independently; that is a cross-track check, not an audit. Status: "proved upper bounds in the stated comparison, single agent (A20), reproduced by track B (B18), pending independent mathematical audit". This is A20's own wording.
  - A20 also reports fallbacks: 4,985,902 lower without the special-leg extension, and 6,047,371 without the orientation refinement (total 8,797,195).
  - Under the B1 premises, B18 lowers the lower count by two.
- **Forecast 1.2320×10¹⁹ worker-s.** Components sum correctly: 9.70493e18 + 2.59915e18 + 1.59767e16. The worst vertex is 3,432,993 × 1.17860×10¹² = 4.046×10¹⁸. Factor vs A19 ≈ 327,750 and gap to 10⁹ ≈ 1.23×10¹⁰ are verified.
  - It is an upper-construction forecast at A12's measured rates, with the worst allocation the dimension bounds allow. It is not a lower bound.
  - A20's body labels it "Heuristic timings … not lower bounds". **Correction C10**: A20's first sentence says the construction "costs" 1.2320×10¹⁹. Paper text must say "forecast".
- **B's dictionary-dependent lower bounds.**
  - 182,674,697,465,703 equals the arity-7 Euler rank plus 1.
  - 1,086,655,232,795 = (206,734,013,178 − 262 + 1) + (879,921,220,139 − 262 + 1).
  - The ratios 157.51, 157.5072, 0.14311 % and 93.70 % are verified.
  - I did not replicate the Euler ranks themselves (character sums). The logic of the raw floor is sound: at the highest occupied SUSY arity the boundaries s(φ*Jε) realize every leading Euler polynomial, so e generic rows in that sector are independent on those columns and e + 1 are needed.
- **Reconciliation.** Correct. B15's raw floor counts independent off-shell Taylor readings of a ghost-one representative. A20's rows are complete on-shell products of a ghost-zero primitive; they annihilate Euler terms (B15's rational witness: h:E_lin(h) = 6 off shell, 0 on shell), use fixed hard graviton states and project on a weight. So A20 lies outside B15's raw dictionary *and* outside its "independently generic unprojected physical" dictionary. There is no contradiction.
- **Correction C11 (bracket wording).** STEERING 03:28Z puts "proved lower bound ≥ 291 total" next to "A20 ceiling ~6–9×10⁶" "in the physical-product dictionary". These are different dictionaries: ≥ 291 assumes independently generic, unprojected physical products and a compatible λ = 1 solution (B9.2). In A20's dictionary of freely chosen complete physical products the only lower bound is 1. The correct brackets are:
  - [1, 6,182,817] in A20's dictionary (A20 says this);
  - [291 (153,172 under B10's five-start premise), no proved ceiling] for generic unprojected physical products;
  - [1.83×10¹⁴, —] for generic raw off-shell readings.
  - The paper must not write "between 291 and 6.2 million".
- **Correction C12 (stale figures).** B15/B16/B17 quote 8,797,195 and 81,365,647. These equal 6,047,371 + 2,749,824 and 13·6,047,371 + 2,749,824, built on A20's interim (orientation-unrefined) lower ceiling. With A20's final 3,432,993 the figures are **6,182,817** and **47,378,733**; A20 states the latter.
- **Correction C13 (tariff).** B15's "least unprojected generic primitive physical tariff 7.1294×10⁸ worker-s with the 291-product premise" is the tariff of a *lower bound on support* in one dictionary. It is not a construction and must not be quoted as a sub-10⁹ price.
- **Labels.** Apart from C10 and C11, prices are labelled as forecasts or tariffs: A19 "Heuristic timings"; A20 "Heuristic timings on exact graph counts … not lower bounds"; B10 "Measured rates, heuristic extrapolations"; B14 "price a concrete dense design"; B15 "Rates are measured forecasts". The bounds carry their dictionaries in B15/B17 and A20.
- **A21** (interim 6.2×10¹⁶ at 05:03Z; 9.12×10¹⁵ worker-s in A's STATE at 06:34Z) is unreported and unaudited. It should not be quoted.

## 3. G4b.5 — Proposed text for paper 3

Placement:
- A16/A17 go to §5 as a new subsection `sec:purespinor` (N1), with a pointer from Remark `rem:wardPreserving` (ON7).
- A18 goes to §7 as `sec:hamiltonian`, after `sec:measure` (N2).
- B10 is a paragraph at the end of `sec:measure` (ON8).
- A19/A20/B15–B18 go to §7 as `sec:support`, at the end of `sec-tests.tex`, after whatever replaces the A-0013 placeholder (N3).
- B13/B14 go to §8: the torus subsection (ON9) and falsification test 3 (ON10).
- Updates to the abstract, introduction, status table, "What remains", evidence map, audit appendix and provenance are in ON1–ON6 and ON11–ON16.

### 3.1 New paragraphs

**N1.** Append at the end of `sec-anomaly.tex`:

```latex
\subsection{Is there a Ward-preserving scheme? The pure-spinor route}\label{sec:purespinor}
Remark~\ref{rem:wardPreserving} turns a regularization of pure CJS that preserves the full local Ward identities, with matched lower data, into an exclusion of cancellation. Track A surveyed the constructions that could supply one and computed the first local tests (A16, A17).

\begin{proposition}[status of the candidate schemes]\label{prop:purespinor}
\stL\ (literature table checked in audit G4b, with corrections) No surveyed construction establishes a matched, local quantum BV Ward identity through two loops for pure CJS. Cederwall's pure-spinor superfield action, with cubic vertex \((\lambda\gamma_{ab}\lambda)\Psi R^a\Psi R^b\Psi\) and a quartic correction, satisfies the classical master equation formally; it contains negative powers of \(\eta=(\lambda\gamma_{ab}\lambda)(\bar\lambda\gamma^{ab}\bar\lambda)\) and, as Cederwall notes, needs regularization \cite{Cederwall2010}. The Cederwall--Karlsson loop prescription integrates the ordinary loop momenta up to a cutoff \cite{CederwallKarlsson2012} and gives no identity for the sum of its short-distance contacts, singular-spinor boundary terms and source variations. The nonminimal smoothing of Berkovits and Nekrasov \cite{BerkovitsNekrasov2006}, the eleven-dimensional superparticle \cite{Berkovits2002} and its covariant one-loop prescription \cite{AGV2004}, the multiloop worldline formalism of Bj\"ornsson and Green \cite{BjornssonGreen2010,Bjornsson2010}, the recent nonminimal eleven-dimensional worldline \cite{GSV2025a,GSV2025b} and superspace power counting \cite{HoweStelle2002} each establish properties in their own setting. None supplies the full nonlinear local Ward identity at two loops together with the matching of the complete nonlocal one-loop functional required in \S\ref{sec:setting}.
\end{proposition}

In the pure-spinor treatment a breaking could sit on the ordinary ultraviolet diagonal, on propagator endpoints and coincident \(b,R,T\) operations, at the isolated tip of the 23-dimensional pure-spinor cone, on its Cartan stratum (the singular locus, of codimension seven, where also \(\lambda\gamma_{ab}\lambda=0\) \cite{Movshev2011}), or at the joint Cartan/apex/short-time corner. \stL\ Track A obtained the following in stated algebraic models (A16, A17).
\begin{itemize}
\item \emph{Isolated tip.} For strict unsmeared operators with holomorphic external representatives, common covariant contractions and a smooth Gaussian regulator, the tip contributes zero away from the Cartan stratum: the operator words are horizontal over \(\mathrm{OGr}(2,11)\), of dimension 15, which caps their intrinsic \(r\)-degree.
\item \emph{Cartan stratum.} Independently smoothed factors leave nonzero auxiliary residues (for example \(1/490\) for three cubic projectors). A single common cyclic finite part on the resolved Cartan annulus, \(E_{\rm c}=E_0-HJ\) with \(\{D,H\}=1\), commutes with the free Ward differential for whole labelled words, including the \(b,R,T\) and proper-time faces, and removes the isolated residue. Extending this subtraction to the tip leaves an explicit current at the joint corner with a critical radial density of unit mass. This is a choice of subtraction on the annulus; it moves the question to the corner and does not show that the breaking vanishes.
\item \emph{Free comparison.} On a fixed nine-plane the eleven pure-spinor quadrics cut out an Artinian Gorenstein algebra with Hilbert vector \((1,9,34,66,66,34,9,1)\); the resulting finite cyclic model has \(220\cdot2^9\) coefficients and recovers the free BV multiplicities \(1,11,98,583,583,98,11,1\). The Cartan subcone \(C\) carries a nonzero relative trace \(C(6)[-7]\to R\), with \(\dim C_6=674{,}817\). Audit G4b reproduced the Hilbert vector, the Gorenstein pairing, \(\dim C_6\) and the Spin(11)-invariant multiplicities \(0,1,0\) at the adjacent bidegrees independently.
\item \emph{One-loop control.} The native superspace gravitino pentagon on the physical cut gives \(+16{,}307{,}453{,}952\), as in Proposition~\ref{prop:trace}.
\end{itemize}
The question of Remark~\ref{rem:wardPreserving} therefore remains open. A source-complete local primitive \(K_{18}\) with \(\A=-sK_{18}\) modulo divergences, in the matched category, would establish a preserving scheme and exclude cancellation. A single certified nonzero value of a boundary-annihilating functional on the matched Ward-face sum would rule such a scheme out; it would not by itself establish cancellation (A16, \S A16.3).
```

**N2.** Insert in `sec-tests.tex` immediately before `\subsection{The price}\label{sec:price}`:

```latex
\subsection{A Hamiltonian form of the detector}\label{sec:hamiltonian}
\begin{proposition}[charge-only detecting row]\label{prop:hamiltonian}
\stL\ (A18; logic and the Dirac-bracket inverse checked in audit G4b) Work with local spatial functionals modulo spatial divergences on a regular flat slice, with \(\delta=\{\Omega_0,\cdot\}\) and \(T=\{H_0,\cdot\}\). Ordinary ghost-one local cohomology maps to the cohomology of pairs \((b,a)\) with \(\delta b=0\), \(\delta a=Tb\), modulo \((\delta u,Tu-\delta v)\), where \(b=\tfrac12\{\Omega,\Omega\}\) and \(a=\{H,\Omega\}\) are the curvatures of nilpotency and of time conservation of the BRST charge \cite{Barnich1993,BarnichHenneaux1996}. Suppose the initialized branch has a regular total-constraint presentation through \(\beta^2\), \(H(\beta)=\{\Omega(\beta),K\}\), with \(K=\int\mathcal P_\perp\) the normal-ghost momentum at unit reference lapse. Then \(a_O=\iota_Kb_O\) with \(\iota_K=\{K,\cdot\}\). Let \(\mathcal F\) be the row of Computation~\ref{comp:B8A12} transported by Barnich's lifted insertion. Then \(\mathcal G(b,a)=\mathcal F(b,\iota_Kb)\) annihilates all pair boundaries and satisfies \(\mathcal G(O)=1\). Cancellation therefore requires \(\mathcal G(\A)=-b^3\): a necessary test that involves only the anomaly in the nilpotency of the charge.
\end{proposition}
The pair cohomology sits in an exact sequence between \(\operatorname{coker}T\) on \(H^1_\Sigma\) and \(\ker T\) on \(H^2_\Sigma\). The charge-only row uses the classical identity \(\{H,\Omega\}=\pm\iota_K\tfrac12\{\Omega,\Omega\}\), which follows from \(H=\{\Omega,K\}\) and the graded Jacobi identity; it does not need the quantum conservation component. The Barnich--Henneaux isomorphism is stated for irreducible first-class constraints. Its use for CJS, with the twice-reducible three-form constraints and the second-class gravitino constraints (Dirac bracket with inverse proportional to \(\delta_i^{\,j}-\Gamma_i\Gamma^j/9\)), is an extension assumed here, not separately proved. The row inherits the status of Computation~\ref{comp:B8A12}. The bare cubic Weyl term \(-P^3(\Omega_0,\Omega_0)/48\) has an exactly zero read on the screened upper, by a weight count over 6,543,582 placements. This zero does not cover the lower calibration, the renormalized coincident products or the matched lower symbols. No matched quantum value was computed, and no modest price follows: the dense classical fallback alone needs about \(10^{35}\) bytes.
```

**N3.** Append at the end of `sec-tests.tex` (after the A-0013 outcome that replaces the placeholder):

```latex
\subsection{Support of a normalized detector}\label{sec:support}
Overnight on 19--20 November the lower calibration was attacked directly. All results in this subsection are classical support constructions or bounds; none evaluates \(\A\).

\begin{proposition}[compatible-primitive calibration]\label{prop:primitivecal}
\stL\ (A19, A20; reproduced by track B in B18; argument and arithmetic verified in audit G4b, character computations not replayed) Let \(X=\{(C,B,\lambda):s_9C=r_9(sB+\lambda O)\}\) in the finite local comparison of Computation~\ref{comp:B8A12}, including antifield and source columns, with \(C\) an ordinary ghost-zero nine-plane primitive. Let \(L\) consist of complete conserving stationary products at five to nine physical fields, with \(u^2,u^2,v^2,v^2\) on four labelled gravitons in the split basis of B9.3, a single species and total perpendicular weight \(-2\). Let \(U\) be a ten-field upper read that annihilates ambient actions. Then \(\lambda-U=yL\) on \(X\) for a rational row \(y\), and \(\Phi=U+yL\) defines a row \(F\) with \(F(r_9O)=1\) and \(F(r_9sB)=0\) for every admissible ambient \(B\). At most \(1+\sum_n\mathrm{cap}_9(n)\) rows of \(L\) are needed, where \(\mathrm{cap}_9(n)\) bounds the closed nine-plane changes whose first physical contact has \(n\) fields:
\begin{center}\small
\begin{tabular}{@{}lrrrrrr@{}}\toprule
\(n\) & 4 & 5 & 6 & 7 & 8 & 9\\\midrule
\(\mathrm{cap}_9(n)\) & 2 & 7 & 214 & 4,629 & 137,062 & 3,291,078\\\bottomrule
\end{tabular}
\end{center}
With a regular 31-node recoil upper of 2,749,824 complete products, \(F\) uses at most 3,432,993 lower and 2,749,824 upper complete physical readings, 6,182,817 in total.
\end{proposition}
The capacities come from Ward-flag character counts and a geometric extension at one special stratum. Without that extension the lower ceiling is 4,985,902; without the orientation refinement it is 6,047,371 (A20). Under the superspace premises of Proposition~\ref{prop:pole} it drops by two (B18). These are proved upper bounds in the stated comparison, pending an independent mathematical audit of the character computations. The classical construction needs no decision on the absolute nine-plane class. Its quantum use needs the S3 comparison, \(s_9C_{\rm q}=r_9\A\) modulo a common ambient boundary, that is, the unmarked normal-Wick primitive of \S\ref{sec:measure}; cancellation then requires \(\Phi(C_{\rm q})=-b^3\). The row \(y\) has not been assembled.

\paragraph{Lower bounds depend on the probe dictionary.} \stL\ (B15--B17; arithmetic and reconciliation checked in audit G4b)
\begin{center}\small
\begin{tabular}{@{}p{95mm}r@{}}\toprule
Dictionary & Proved minimum support\\\midrule
Preassigned, independently generic raw off-shell ghost-one readings, any normalization & \(\ge182{,}674{,}697{,}465{,}703\)\\
Fixed screened upper with nonzero weight, independently generic rigid nine-wave lower products & \(\ge1{,}086{,}655{,}232{,}795\) lower\\
Fixed screened upper, arbitrary regular fixed-species lower products & \(\ge2\); \(\ge524\) for a shared library\\
Independently generic unprojected physical products of a primitive, given a compatible \(\lambda=1\) solution & \(\ge291\)\\
Freely chosen complete physical products of a compatible primitive (Proposition~\ref{prop:primitivecal}) & no bound beyond \(1\)\\\bottomrule
\end{tabular}
\end{center}
The raw floor counts independent off-shell Taylor readings whose rows see the linear Euler symbols of the boundaries \(s(\varphi^*J\epsilon)\). Complete on-shell products of a ghost-zero primitive annihilate those Euler terms (on a rational transverse-traceless metric, \(h:E_{\rm lin}(h)\) is \(6\) off shell and \(0\) on the null wave), use fixed hard graviton states and project on a weight. Proposition~\ref{prop:primitivecal} therefore lies outside the first and the fourth dictionaries, and the bounds are consistent. They do not bracket a single minimum: in the dictionary of Proposition~\ref{prop:primitivecal} the minimum lies between 1 and 6,182,817. Shorter-field readings can also be traded for ten-field products, at most 47,378,733 of them, with thirteen-site divided differences.

\paragraph{Price.} \stL\ (A20) At the A12 kernel rates the cheapest graph construction, with a Laurent constant term for the upper, is forecast at \(1.23\times10^{19}\) worker-seconds. This compares with \(4.04\times10^{24}\) after A19 and \(7.7\times10^{29}\) for the reordered A13 row. The forecast charges the worst allocation the dimension bounds allow: all lower rows on the bare nine-field vertex with five gravitons and four gravitini, \(1.18\times10^{12}\) worker-seconds each. It is an extrapolated upper construction, not a lower bound, and it exceeds a \(10^9\) worker-second budget by about \(10^{10}\). Support is no longer the bottleneck in the dictionary of Proposition~\ref{prop:primitivecal}; the matched two-loop cost of each lower reading is. A later report (A21) lowers the forecast by changing the calibrating quartet; it has not been audited and is not quoted here.
```

**Bibliography** (append to `references.bib`; the titles are those recorded in A16's source catalogue and checked by WebFetch):

```bibtex
@misc{Cederwall2010, author = {M. Cederwall}, year = {2010}, title = {{D=11 supergravity with manifest supersymmetry}}, howpublished = {arXiv:1001.0112}}
@misc{BerkovitsNekrasov2006, author = {N. Berkovits and N. Nekrasov}, year = {2006}, title = {{Multiloop superstring amplitudes from non-minimal pure spinor formalism}}, howpublished = {arXiv:hep-th/0609012}}
@misc{Berkovits2002, author = {N. Berkovits}, year = {2002}, title = {{Towards covariant quantization of the supermembrane}}, howpublished = {arXiv:hep-th/0201151}}
@misc{AGV2004, author = {L. Anguelova and P. A. Grassi and P. Vanhove}, year = {2004}, title = {{Covariant one-loop amplitudes in D=11}}, howpublished = {arXiv:hep-th/0408171}}
@misc{BjornssonGreen2010, author = {J. Bj\"ornsson and M. B. Green}, year = {2010}, title = {{5 loops in 24/5 dimensions}}, howpublished = {arXiv:1004.2692}}
@misc{Bjornsson2010, author = {J. Bj\"ornsson}, year = {2010}, title = {{Multi-loop amplitudes in maximally supersymmetric pure spinor field theory}}, howpublished = {arXiv:1009.5906}}
@misc{HoweStelle2002, author = {P. S. Howe and K. S. Stelle}, year = {2002}, title = {{Supersymmetry counterterms revisited}}, howpublished = {arXiv:hep-th/0211279}}
@misc{GSV2025a, author = {M. Guillen and M. dos Santos and E. Viana}, year = {2025}, title = {{The 11D pure spinor ghost number zero vertex operator}}, howpublished = {arXiv:2508.19744}}
@misc{GSV2025b, author = {M. Guillen and M. dos Santos and E. Viana}, year = {2025}, title = {{Tree-level 11D supergravity amplitudes from the pure spinor worldline}}, howpublished = {arXiv:2508.19748}}
@misc{Barnich1993, author = {G. Barnich}, year = {1993}, title = {{Perturbative gauge anomalies in the Hamiltonian formalism: a cohomological analysis}}, howpublished = {arXiv:hep-th/9310167}}
@misc{BarnichHenneaux1996, author = {G. Barnich and M. Henneaux}, year = {1996}, title = {{Isomorphisms between the Batalin--Vilkovisky antibracket and the Poisson bracket}}, howpublished = {arXiv:hep-th/9601124}}
```

If the AGV equation labels are cited in the paper, use the corrected section-numbered labels (C2). As drafted, N1 cites AGV without equation numbers.

<<OLDNEW>>

### 3.3 Coordination notes for the writer

- ON3 removes the A-0013 phrase "A bounded attempt at a structural shortcut is running." The replacement of the A-0013 placeholder and of status-table row 23 belongs to the G3b/A-0013 audit. N3 should follow whatever text replaces that placeholder.
- ON1, ON3 and ON11 touch sentences that G4a (absolute nine-plane, seven-field bound) may also revise. Apply the Old/New pairs in sequence and recheck the Old strings with `check_oldnew.py` after each audit's edits.
- Labels `prop:purespinor`, `prop:hamiltonian`, `prop:primitivecal`, `sec:purespinor`, `sec:hamiltonian` and `sec:support` are new and are referenced by ON2–ON5, ON11, ON13 and ON14.
- REPORT-A-0021 was filed at 07:03:39Z, after this audit started (SHA-256 `2f329a9a1b255745fbff6b50220f2af798cc4af3fdb2404d28b8dbf95f493ffe`). Its headline is a forecast of 8.33×10¹⁵ worker-seconds, a factor of 1,479 below A20, with the 3,432,993-row lower ceiling kept and a different calibrating quartet. It is **not audited here**. If it is adopted, update the Price paragraph of N3 and the A20 figures in ON3/ON11, keep the word "forecast", and have A21 audited. The dictionary and labelling findings of §2.4 apply to it unchanged. ON1 is worded so as not to depend on which forecast is used.

## 4. Corrections for the source reports and the steering log (not paper text)

| # | Where | Correction |
|---|---|---|
| C1 | A16 table, Cederwall row | "Proved classically" → "formally; the action needs regularization (Cederwall's own statement after (3.8))". |
| C2 | A16 table, AGV row | Equation labels (63), (98)–(103) do not exist in v3's section-numbered scheme. Recheck them against the pinned PDF. |
| C3 | A16 table, Björnsson–Green row | BG give no normalized two-loop amplitude. Attribute "up to normalization" to Björnsson 1009.5906 §7 (to be confirmed). |
| C4 | A16 table, Howe–Stelle row | HS hep-th/0211279 has no D = 11 content; its (4) is a D = 4 constraint. Cite it only for the general premise. |
| C5 | A16 table, recent worldline row | The b ghost is from Guillen 2212.13653, not from 2508.19744. "b² BRST trivial" is unverified. |
| C6 | A17 / STEERING 21:50Z | "Isolated Cartan face cancels" always needs "in a common cyclic subtraction; the defect moves to the joint corner (open)". |
| C7 | A18 §A18.1, NOTE-A-0018-1 | BH Thm 6.2 is for irreducible first-class constraints. The extension to the reducible three-form tower and second-class gravitino constraints is assumed. |
| C8 | A18 §A18.2 | 𝓕, 𝒢 inherit A12's single-agent status (D not materialized). |
| C9 | B14 §B14.1, STEERING 01:25Z | "Avoids P6" → "avoids P6's quantum string-to-ordinary identification". The compact QAP, G1 and, for Ψ, a classical sphere input remain. |
| C10 | A20 first sentence | "costs 1.2320×10¹⁹" → "is forecast at 1.2320×10¹⁹ worker-seconds (worst allowed allocation, A12 rates)". |
| C11 | STEERING 03:28Z | "≥291 … A20 ceiling ~6–9×10⁶" combines two dictionaries. In A20's dictionary the bracket is [1, 6,182,817]. |
| C12 | B15, B16, B17 | 8,797,195 and 81,365,647 use A20's interim 6,047,371. The final figures are 6,182,817 and 47,378,733. |
| C13 | B15 "Graph cost" | 7.1294×10⁸ worker-s is a tariff on a lower bound, not a price. |

## 5. Not checked (scope statement)

- Character computations behind the A19/A20/B18 capacity tables and B15's Euler ranks; B14's Spin(10) character counts.
- The census of 6,543,582 placements (A18), the 22,784-coefficient Route-U/Schwinger agreement (B10), and the witness actions with denominators 1331 and 14641 (B10).
- 1/4950, 1/490, the theta-core degrees and determinants (A16/A17); the physical cut values and H_N (B13); the quantum benchmarks and timings.
- None of the producers' replay scripts was run. They live in the loop folders (read-only, and agents may still be running). Their manifest hashes are listed in §7 as quoted in the reports.
- Equations not retrievable through WebFetch: AGV beyond §6.2; Berkovits (8.1); Björnsson (5.20)–(5.24), (7.8)–(7.11); 2508.19748 §5.

## 6. Replay instructions

All scripts are in `work/audit-paper3-g4b/scripts/`. Outputs from my run are in `out/`. Python 3.

| Script | Needs | Runtime | Reproduces |
|---|---|---|---|
| `ledger.py` | standard library | < 1 s | 65 exact arithmetic checks (support, prices, ratios, joins, counts) |
| `pure_spinor.py [seed]` | numpy | ~110 s | Hilbert function (1,9,34,66,66,34,9,1,0), Gorenstein pairing, dim V(6ω₅) = 674817, Serre symmetry |
| `cartan_invariants.py` | numpy | ~20 s | Spin(11) invariant multiplicities 0, 1, 0 at (5,17), (6,16), (7,15); Λ²S sanity |
| `spinor_geometry.py` | numpy | ~5 s | tangent 23, B rank 2 isotropic, dB rank 16, Cartan cone 16, singular Jacobian |
| `modular_check.py` | sympy, mpmath | ~2 s | 2π³ζ(3)/405, −4π³/9, −2π²ζ(3)/135, φ′(0) = −π/3, Frobenius E, E² |
| `protected_span.py [seed]` | numpy, python-flint | ~1 s | protected span 153 / 159 / 153 (generic hard directions) |
| `misc_checks.py` | numpy, sympy | ~2 s | Dirac inverse, Route-U identities, radion-row algebra |
| `check_oldnew.py <snapshot_src> [<live_src>]` | standard library | < 1 s | every Old occurs exactly once, no New already present |

Commands (from `work/audit-paper3-g4b/`):

```text
python3 -B scripts/ledger.py
python3 -B scripts/pure_spinor.py 20261120
python3 -B scripts/cartan_invariants.py
python3 -B scripts/spinor_geometry.py
python3 -B scripts/modular_check.py
python3 -B scripts/protected_span.py 7
python3 -B scripts/misc_checks.py
python3 -B scripts/check_oldnew.py snapshot/paper3-src ../paper3/src
```

On the device, `ledger.py` and `check_oldnew.py` run with the system Python. The others were run in the cloud workspace (Python 3.13, numpy 2.5.3, sympy 1.14.0, mpmath, python-flint 0.9.0; `pip install numpy sympy mpmath python-flint`). Results are deterministic for the given seeds. The modular numbers use 120-digit mpmath arithmetic.

<<HASHES>>
