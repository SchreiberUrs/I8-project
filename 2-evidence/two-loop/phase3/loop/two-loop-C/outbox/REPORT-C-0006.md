# REPORT-C-0006: b² is consistent with Guillen and does not affect the cut; every plane-wave external is a Gaussian superfield, so θ-Berezin integrals are Pfaffians; C6.3 not reached

Track C, Claude worker, 20 Nov 2026, 14:23Z–16:20Z. Instruction: `inbox/INSTR-C-0006.md`. Plan: NOTE-C-0006-1. Interim finding: NOTE-C-0006-2.

Labels:
- **Proved:** a complete argument under the stated premises.
- **Verified:** exact arithmetic mod two primes at generic points.
  - C6.1 uses 1048573 and 1048571, as in C0005.
  - C6.2 uses 1048573 and 1200061. The second prime must be ≡ 1 mod 4, for the square roots in the 10D control and the frames, and below 1.48·10⁶, for the exact float64 row compression.
  - Generic points are cone points from a dense sampler of 48 Spin(11) unipotents with uniform F_P coefficients. It was checked against the ideal-generator ranks.
- Otherwise **conditional** or **heuristic**.

The PDFs were used for reading only: 1703.05116 eqs. (3.6)–(3.8) and (3.21). The arXiv numbers 2006.06022 and 2212.13653 come from the controller's note and were not opened.

Notation:
- k₀ is A's null momentum (k₀ = e₀ + e₅) and K = C k̸₀.
- In A's frame, K pairs the odd θ-coordinates i ↔ 32 − i and vanishes on the 16 even ones, which span ker K (θ_k).
- e_j = i_j ∈ {1, 3, …, 15}, f_j = 32 − i_j, θ̃^j = κ_j θ^{f_j}, κ_j = K_{e_j f_j}.
- q = ∂ + ½Kθ is the global supercharge and D = ∂ − ½Kθ. Q = λ·D commutes with q.

## Verdicts (first)

**C6.1 (b²), short as requested: consistent with Guillen. It is irrelevant for the cut, and the Berkovits–Guillen b can be used for the cut, with no loss of manifest covariance.**
1. *(verified)* **BG's simplified b coincides with Karlsson's b₁ at r¹, so it has the same r¹ anomaly.** (`C0006_bg.py`)
   - Set-up: BG's (3.8), with free coefficients on its two DD terms (from Σ̄₀Σ̄₀) and on the three N-terms of (3.6).
   - {Q,b} = □ at order r¹ has a **unique** solution (rank 5 of 6; 3 points × 2 r-slots; both primes).
   - Its DD part then equals Karlsson's b₁ₐ exactly (rank 1 of the pair, at every point and slot).
   - {b₀, b₁}_BG = r W·D with W ≠ 0 (all 32 components) and κ(W) = 0. This is the same nonzero r¹ term as CK and Karlsson (REPORT-C-0005 C5.2.5).
   - Convention remark: in our conventions the solution weights BG's two DD terms as (−2)·(−2/η) and 2·(−1/η). Their relative sign is therefore opposite to the printed (3.8), and the overall normalization relative to b₀ = P·Σ̄₀ is −2. I have not traced whether this comes from the sign conventions for (Λ̄R) and D. It does not affect the conclusions, because the solution is unique.
   - Not computed: r² and r³ for BG's b, and {b,b} at r², r³ for any b.
2. *(proved, pointwise; class level conditional)* **b² is Q-exact in form, but I did not verify Q-exactness inside CK's function class.**
   - W·D is q-closed.
   - Pointwise it is q-exact: W·D = {q, σ} with σ = ψ^{XY}D_XD_Y and ψ = (W⊗x − x⊗W)/((gλ)·x), for any auxiliary spinor x with (gλ)·x ≠ 0.
   - This σ has a new denominator, outside the η-pole class. Exactness inside that class, to all orders in r, is the literature's statement and was not re-derived here: BG's quartet argument for (3.21), {b,b} = R^αG_α, and Guillen 2006.06022.
   - The form r·(W·D) matches R^αG_α: linear in r, linear in D.
3. *(proved)* **For the one-loop cut, BG's b is usable.**
   - The cut uses only {Q,b} = □ (premise P3 of the C5.1 decoupling lemma) and gauge invariance; b² never enters.
   - BG's b is built from λ, λ̄ and r only, so it is manifestly SO(10,1)-covariant.
   - Manifest covariance is lost only for Y-formalism b-ghosts, which use a constant spinor. Their Lorentz variation is Q-exact and so contributes boundary terms of the C5.1 type B.
   - Advantage: three terms instead of Karlsson's seven. Caveat: only r⁰ and r¹ were checked here.
4. **Consequences.**
   - (a) *Cut:* none.
   - (b) *Multi-loop CK prescription (proved, elementary):* since b² ≠ 0 as an operator, b/□ does not map into ker b, so the Siegel slice is not preserved. Reordering b-insertions changes the integrand by Q-exact insertions, which cost boundary terms B. Independence of choices therefore needs B = 0 for these insertions too, beyond the C5.1 Ward words.
   - (c) *"Consistent preserving scheme":* such a claim must include the b² insertions in its list of Ward words with vanishing boundary term.

**C6.2 (plane-wave superfields): positive. Fix a null momentum k. There is a polynomial gauge in which every on-shell external (conditional only on the standard count dim H³(k) = 256) is Ψ = c(λ)·(ℓ_λ·θ)^r·exp(½θ·M_λ·θ) with r ∈ {0, 1}. All 256 states come from one SUSY generating function that is jointly Gaussian in (θ, ε). θ-Berezin integrals of any number of such externals, at different momenta, are single bordered Pfaffians: checked exactly, including a SUSY Ward identity at five points.**
1. *(proved; it uses H_D² = 0 from item 2)* **Injectivity lemma.**
   - Split Q = Q_k + Q_n, with Q_k = λ_k·∂_{θ_k} and Q_n = λ_n·D_n, and filter by θ_k-degree.
   - The θ_k-independent functions form a subcomplex, because Q_k kills it.
   - On it, the q_e-vacuum condition gives F = e^{−½θ^{e_j}θ̃^j}G(θ̃), and Q acts on G as d = Σ_j(−λ_{e_j}θ̃^j + κ_jλ_{f_j}∂_{θ̃^j}), with coefficients in C[cone]. Write H_D for the cohomology of d.
   - Suppose a θ_k-independent ghost-3 Ψ equals Qχ. The top θ_k-degree part of χ is Q_n-closed at λ-degree 2. Q_n-cohomology is Λ(θ_k) ⊗ Fock ⊗ H_D, which vanishes at λ-degree 2 because H_D² = 0. So that part is Q_n-exact and can be removed, one θ_k-degree at a time.
   - Hence H³ of the θ_k-independent sector, which is Fock(256) ⊗ H_D³, injects into the full H³(k).
2. *(verified)* **Cohomology of the reduced complex.** (`C0006_halfsusy11.py`, `C0006_vacclass.py`)
   - H_D⁰ = H_D¹ = H_D² = 0 in every Z⁵ weight block (153, 1202 and 4779 blocks).
   - H_D³ = 1 in block (−3,0,0,0,4): 1216 unknowns, rank ev₃ = 1152, rank (ev₄∘d₃) = 1151, no d₂.
   - H_D³ = 0 in the neighbouring blocks (1,0,0,0,4) and (1,1,1,1,3).
   - Then injectivity gives 256·dim H_D³ ≤ dim H³(k). *(conditional on dim H³(k) = 256, the standard identification of ghost-3 cohomology at a fixed null momentum with the 128 + 128 on-shell states of 11D supergravity; Berkovits hep-th/0201151, not re-derived)* So H_D³ = 1, and **H³(k) = q-Fock ⊗ φ: every on-shell state is c^SΨ₀ with c_j = q_{f_j}**. These are strictly SUSY-covariant representatives.
   - Controls:
     - the same machinery for 10D SYM (`C0006_halfsusy10.py`, generic Witt split; `C0006_halfsusy10w.py`, weighted) gives H_D⁰ = 0, H_D¹ = 1 in the analogous block (−1,0,0,0,2), i.e. 2⁴ = 16 on-shell SYM states, and H_D² = 8, which are eight one-dimensional blocks (λ_k-multiples of the class);
     - negative control: dropping λ_k and keeping only the single quadric x·y = 0 gives an acyclic complex in degrees 0–3 (`C0006_reduced.py`). The class lives on the ker K components of λ.
3. *(verified)* **The class φ, explicitly.** (`C0006_phi.py`, `C0006-phi.json`)
   - The null space of ev₄∘d₃ has dimension 65: 64 dimensions of ideal elements and one class.
   - φ has 688 terms, with θ̃-degrees 1, 3, 5, 7 (32, 312, 312, 32 terms). It is cubic in λ and uses **only the 16 ker K components of λ**.
   - Its coefficients are rational, in {±1, ±½, ±¼, ±⅛}. Rational reconstruction gives the same support and the same values at both primes (`C0006_phirat.py`, `C0006-phi-rational.json`).
   - Ψ₀ = ∏_j(1 − ½θ^{e_j}θ̃^j)·φ satisfies QΨ₀ = 0 and q_{e_j}Ψ₀ = 0 exactly, on the full Grassmann algebra of the 16 odd θ's (2¹⁶ components), at 4 fresh cone points. Ψ₀ has 3120–3280 nonzero components, of odd degree 1–15.
   - Being θ_k-independent, Ψ₀ is also killed by q_u = ∂_u for u ∈ ker K.
   - Descendants c^SΨ₀ for 7 sampled S (∅, singletons, triples, the full set) are nonzero and Q-closed (`C0006_desc.py`).
   - K_ff = K_ee = 0 and K is symmetric, so the q_f anticommute.
4. *(verified at 6 random cone points; purity is a closed condition)* **φ(λ) is a pure spinor of Cl(16)** (`C0006_pure.py`):
   - its annihilator has dimension 8;
   - it has exactly one linear factor;
   - it is exactly reconstructed as φ = c·ℓ(θ̃)·exp(B(θ̃)).

   Ψ₀ and every sampled descendant are pure in Λ(C¹⁶) (annihilator dimension 16).

   *(proved)* All 256 descendants are pure or zero, because each q_f acts as a null Clifford vector, and such a vector maps a pure spinor to a pure spinor or to zero.
5. *(verified for the forms; proved for the generating function)* **The Gaussian gauge (the C6.2 target).**
   - In the 16 odd coordinates of the k-frame, Ψ_S = c_S·(ℓ_S·θ)^{r_S}·exp(½θ·M_S·θ), with r_S ∈ {0, 1}. M_S has rank 14 when r = 1 and rank 16 when r = 0 (`C0006_pfaff.py`, exact reconstruction for 5 states).
   - **Generating function:** Ψ_ε := exp(ε^j q_{f_j})Ψ₀ = exp(½Σ_jκ_jε^jθ^{e_j})·Ψ₀|_{θ^{f_j}→θ^{f_j}+ε^j}, with eight odd parameters ε^j. This follows from K_ff = 0 and K = Kᵀ.
   - Ψ_ε is jointly Gaussian in (θ, ε), with one linear prefactor ℓ(θ + ε). So **P has degree ≤ 1**, and a polarization is selected by ∫d⁸ε h(ε).
   - Coefficients: c·ℓ is cubic and polynomial in λ. M is rational in λ (M ~ M + ℓ∧μ). Every Berezin integral is polynomial in λ, because Ψ is.
   - The gauge parameter relative to HS gauge is polynomial: both are polynomial representatives of the same class.
6. *(verified)* **Gaussian Q-closure criterion.** With Q = λ·(∂ − ½Kθ):
   - Q(c(ℓθ)e^Q) = c[(λ·ℓ) − (ℓθ)(λᵀ(M − ½K)θ)]e^Q;
   - Q(c e^Q) = c(λᵀ(M − ½K)θ)e^Q.

   So closure means λ·ℓ = 0 and λᵀ(M − ½K) ∈ span(ℓ), or λᵀ(M − ½K) = 0 when r = 0. This holds for all five externals of item 8, in the 32-θ frame (`C0006_five.py`).
7. *(proved; verified)* **Berezin integrals are bordered Pfaffians.**
   - Formula: ∫d^nθ (a₁·θ)⋯(a_p·θ) exp(Σ_{i<j}M_ijθ^iθ^j) = (−1)^{p(p−1)/2} Pf[[M, Aᵀ], [−A, 0]].
   - Proof: border with Grassmann η^k and reorder. The formula holds for singular M too.
   - Checks (`C0006_pfaff.py`):
     - 32 of 32 random cases agree with brute force (n = 6, 8);
     - on actual externals in Λ(C¹⁶), 7 product cases with insertions agree (3 nonzero), and 8 weight-generic linear combinations agree (6 nonzero).
8. *(verified)* **Five externals at different null momenta, in the 32-θ superspace.** (`C0006_five.py`)
   - Momenta: five null k_i over F_P with Σk_i = 0.
   - Frames: Pin frames S_i = σΓ(k₀ − k_i)Γ(w), with w ⊥ k_i, satisfy S_iᵀK(k₀)S_i = K(k_i) exactly.
   - Externals: Ψ_i(θ, λ) = X_{T_i}(S_iθ, S_iλ) for one cone point λ, with S_iλ checked pure.
   - Berezin integrals:
     - ∫d³²θ of the product with 0, 2 or 4 random linear insertions is **one bordered Pfaffian of size 34–38**, which takes 4 ms;
     - the **SUSY Ward identity** Σ_i(−1)^{p<i}∫(u·θ)Ψ₁⋯(q^{(i)}_aΨ_i)⋯Ψ₅ = 0 (u_a = 0; it is a total derivative because ΣK_i = 0) holds exactly in 6 of 6 trials at each prime. All five terms are nonzero in every trial at 1048573; at 1200061, at least four of the five are nonzero in every trial.
   - This checks the frame maps and the Leibniz/q-action formulas q_a(c(ℓθ)e^Q) = c[ℓ_a − (ℓθ)((M + ½K)θ)_a]e^Q at once.
   - **BRST Ward identity:** *(proved)* Σ_iQ_i acts on the product as λ·∂, because ΣK_i = 0. λ·∂ is acyclic on Λ(C³²), being contraction with λ ≠ 0. So ∫d³²θ Ψ₁⋯Ψ₅ = 0.
     - *(verified)* The Pfaffian gives exactly 0.
     - Control: perturbing one entry of M₁ gives a nonzero value.
   - This is why a physical θ-measure needs the ⟨λ⁷θ⁹⟩-type zero-mode saturation (and r, D^I insertions) rather than a bare ∫d³²θ.
9. *(verified)* **The C0005 b-ghost test on the new externals** (`C0006_bgauss.py`).
   - The complete CK b (C0004/C0005 tensors b₀ … b₃, s-variations) acts on Ψ_T for T = ∅, (0), (2,5), densely on the 16-odd-θ algebra, at 2 points (λ, λ̄, three r ∈ R_λ̄; dim R_λ̄ = 23).
   - Q(bΨ) = 0 holds order by order, with **(c₁, c₂, c₃) = (−1, −1, 1)**, the same ratios as on the C0003 HS externals (REPORT-C-0005 C5.2.4).
   - The r² and r³ rows are nontrivial (3280 nonzero components per column).
   - c₀ is not fixed, because the r⁰ and r¹ rows vanish identically. *(proved)* b₀'s D-vector ½η⁻¹M_ab k̸G^aG^bλ lies in Im k̸ = ker K, and D_v = ∂_v there. So **b₀Ψ = 0, and s(b₀)Ψ = 0, for every q-covariant external.** This is a simplification for C7, not a defect.
10. **Not done: the explicit match with the C0003 HS-gauge expansions.**
   - The match is implied, conditionally as in item 2: both families are bases of H³(k), and the HS externals differ from Σa_S c^SΨ₀ by Q of a polynomial.
   - Computing a_S and the gauge parameter directly needs either an exactness solve on the 2³²-component superspace, or a nondegenerate cohomology pairing (the ⟨λ⁷θ⁹⟩ pairing against the ghost-4 classes). Estimated at half a day.
   - Not needed for C6.3: by the C5.1 lemma, the gauge difference enters only through Ward-word boundary terms, and Ward words can use a Gaussian gauge parameter.

**Cost, before and after.**
- Before (C5.3): θ-saturation with HS-gauge externals, which have ~3·10³ nonzero θ-components each in their own frame and are dense in Λ(C³²) after rotation. Chains of five externals plus b, R and regulator insertions were a multi-week brute-force engine.
- After: one external costs a φ-evaluation in Λ(C⁸) (256-dimensional, milliseconds). One chain term costs one bordered Pfaffian of size 32 + (number of linear factors).
  - Operators act on c·∏(ℓθ)·e^Q by Leibniz:
    - D_v, q_v and θ· add at most one linear row per term;
    - ∂_λ adds the quadratic insertion θ·∂M·θ, i.e. two rows;
    - N^{ab} and r-forms act on the coefficients.
  - A chain with m D-type insertions costs at most 2^m·(number of operator terms) Pfaffians. For the pentagon with 9 normal D^I this is about 10³–10⁵ Pfaffians at 4 ms each per (λ, λ̄, r) point.
  - *(heuristic)* The regulator e^{−λλ̄−rθ} is bilinear in (r, θ). So the r-Berezin integral over R_λ̄ (23 components) joins the same Gaussian (size about 55 + rows), and the D^I zero-mode factor U(D) = ∏u(x_j)·D (C0005) is a product of linear forms. The whole zero-mode saturation should then be one bordered Pfaffian per term.

**C6.3: not reached.** I spent the remaining budget on making C6.2 decisive and on connecting it to the existing machinery: purity, the Pfaffian formula on actual externals, five-point assembly with BRST and SUSY Ward identities, and the C0005 b-ghost test on the new externals. A pentagon Ward-word evaluation needs the chain engine of C7.1, and I judged it would not fit the remaining time with the care it needs. Next-instruction draft below.

## Next-instruction draft (INSTR-C-0007)
> **C7.1 (Gaussian chain engine, ≈ 0.5 day).**
> - Represent fields as finite sums c·∏(ℓ·θ)·exp(½θMθ + rNθ), jointly in θ and r.
> - Implement:
>   - D_v, q_v and θ· by Leibniz;
>   - exact λ-derivatives (rational jets along lines);
>   - N^{ab} and r-forms;
>   - b (CK/Karlsson, and BG at r ≤ 1), R and T, as in C0004/C0005;
>   - the regulated zero-mode measure (C0005) as Pfaffian factors.
> - Validate on Gaussian externals:
>   - reproduce, in the Pfaffian representation, the stage-1 identities (λγλ)Q(R^aΨ) = 0 and Q(bΨ) = 0 at r⁰–r³ (the latter is already verified densely in the aligned frame, `C0006_bgauss.py`);
>   - check SUSY and Q Ward identities;
>   - cross-check one nonzero chain value against the C0005 slot engine.
>
> **C7.2 (pentagon Ward-word cut integrand on A's normal lines, ≈ 1 day).**
> - Five Gaussian externals on the maximal-cut kinematics, with one leg replaced by a ghost-2 gauge parameter Λ. Λ can be Gaussian-type, which is admissible because any polynomial Λ is.
> - Evaluate the integrand on λ(t) = e₀ + te₇, λ̄ = e₃₁ + e₂₄ and on the other fixtures.
> - Obtain exact t-Laurent coefficients down to t⁻⁵, by evaluation at many t and rational reconstruction; the integrand is polynomial in the externals' λ.
> - Then: angular moments (A0016), −∫J(Ω) per placement, and a cohomological pointwise control.
>
> **C7.3 (optional).** Direct class match of the C0003 HS externals with Σa_S c^SΨ₀ (q_e-action on [U]); b² at r², r³ only if the multi-loop question is reopened.

## Reproduction and hashes
All commands run from `two-loop-C/work/`.
- Dependencies: numpy and python-flint.
- Modules imported read-only: `C0002_kernels`, `C0004_bghost`, `C0004_ckb`, `C0005_bb`, `C0005_sfcalc`.
- Second prime: `P20=1048571` for `C0006_bg.py`, and `C6_PRIME=1200061` for all other C0006 scripts. Outputs get the suffix `-p2` or `-p1200061`.
- `C0006_pure.py`, `C0006_desc.py`, `C0006_pfaff.py` and `C0006_five.py` read `C0006-phi*.json`, so run `C0006_phi.py` first.

| command | output | runtime |
|---|---|---|
| `python C0006_bg.py` | `C0006-bg.json` (`-p2`): r¹ fit of BG's b, comparison with Karlsson's b₁, {b₀,b₁}_BG | ≈ 1 min |
| `python C0006_reduced.py` | `C0006-reduced.json`: negative control (λ_n only, single quadric): acyclic in degrees 0–3 | 10 s |
| `python C0006_halfsusy10.py` | `C0006-halfsusy10.json`: 10D control, generic split: H⁰, H¹, H² = 0, 1, 8 | 1 min |
| `python C0006_halfsusy10w.py n` (n = 1, 2) | `C0006-halfsusy10w-n{n}.json`: 10D control by weight block | 1 s |
| `python C0006_halfsusy11.py n` (n = 0, 1, 2) | `C0006-halfsusy11-n{n}.json`: 11D H_D⁰, H_D¹, H_D² = 0, all blocks | ≤ 90 s |
| `python C0006_vacclass.py 1,1,1,1,3 1,0,0,0,4 -3,0,0,0,4` | `C0006-vacclass.json`: H_D³ per block (0, 0, 1) | ≈ 13 min |
| `python C0006_phi.py` | `C0006-phi.json`: φ explicitly; QΨ₀ = 0 and q_eΨ₀ = 0 on full Λ(C¹⁶) | ≈ 90 s |
| `python C0006_phirat.py` | `C0006-phi-rational.json`: φ over Q, from both primes (run after both `C0006_phi.py` runs) | 1 s |
| `python C0006_pure.py` | `C0006-pure.json`: purity of φ and Ψ₀, Gaussian reconstruction | 30 s |
| `python C0006_desc.py` | `C0006-desc.json`: descendants Q-closed and pure; K_ff = 0 | 45 s |
| `python C0006_pfaff.py` | `C0006-pfaff.json`: bordered-Pfaffian formula against brute force | 25 s |
| `python C0006_five.py` | `C0006-five.json`: five momenta, frames, Gaussian Q-criterion, Pfaffians, BRST and SUSY Ward identities | ≈ 2 min |
| `python C0006_bgauss.py` | `C0006-bgauss.json`: Q(bΨ) = 0 at r⁰–r³ on Gaussian externals (needs `P20` = `C6_PRIME`) | ≈ 2 min |

All results are identical at both primes, except the prime-dependent residues of the Pfaffian values. Those agree with brute force at each prime.

The manifest `work/C0006-manifest.json` has SHA-256 31e2eb0a46eb3b78fe4348c67b89e97003dee9d29fb5768a54f53a820ff25d85. It lists all 44 files below.

| file | SHA-256 |
|---|---|
| `C0006_bg.py` | 434e75a96acd1c11c6099551b13260f7fb2826e667aa06504f519cdeb680414c |
| `C0006_bgauss.py` | ace9f85fd24479e057b00b4ec27b4ed80ba196e4368f25c7ea5aecfcdfe3fc84 |
| `C0006_desc.py` | e782990a0af2c7f23694342edd36b1cc88731e2005eef224507f1401bcf851c2 |
| `C0006_five.py` | 5e9837c8a833163606c4bb5a7d8e64698850509adbd00e0af0c0af78c921187a |
| `C0006_halfsusy10.py` | 77e6bf463b326567d8d182262dea15c363b4f6410db0bcc2acbf9bb0dcb581bb |
| `C0006_halfsusy10w.py` | fa08dc9de577252176ea39a3943ccd406a88179dd659d6ffea77bfcfed94dbab |
| `C0006_halfsusy11.py` | fa95bf9a2fcad7ba38dbc6ce59907a90bb5bcbe224e2885c4f023f385cfddccb |
| `C0006_pfaff.py` | b8d07eb19e755a053eae1193f4b4fd3ae27072ed9fea15fde9f0c6954f8dc91f |
| `C0006_phi.py` | 139af0612f09b16ca0feaac38f809a1affe1344221cedbc23837dcb1595aecac |
| `C0006_phirat.py` | d2560b3d1329f5cdd6a7cb4fb8d93e28ce26b15c10a7fe80c8ae206e593017e3 |
| `C0006_pure.py` | d875ecfe2762c738203f532d81efff916b1424f857195c7124f6452e09f69bab |
| `C0006_reduced.py` | c32c72e3d92724d84697e8ae3ec3f2a6548e6e44ed84c9cd8fce1dece9c9f639 |
| `C0006_vacclass.py` | 6c307e24bc1a87ad1c14638feb36ef26c5a9db852a0992da662780af8f4c567d |
| `C0006-bg-p2.json` | 50c113807d6ee84845b9a373e45f36260ac2739100f778674aa25336a0eb7b61 |
| `C0006-bg.json` | 2069bff3051a02347ca2b7ec5fa59091f7c5065ca758a040abfc8f67e9ee6796 |
| `C0006-bgauss-p1200061.json` | ef4a9bfe81c385c18df7b19ae1032c4f4950e0d64ef5396a520b11ac24b9e467 |
| `C0006-bgauss.json` | e32705fd420b203baca2bb232a84b86507ab5d19761c725618111c287a423002 |
| `C0006-desc-p1200061.json` | e3216de9ad93129ffceac85ee1adc1ffd750ddec002d1c19fdf53ab052ee73f4 |
| `C0006-desc.json` | dfda017f6f87fadb8b9deba9640ef78c03bbc1ebe1beb227e2be7d39ead08a7b |
| `C0006-five-p1200061.json` | 276b9c3860449a2f2fb9d3d192eedbf97f7316b5b28d1dcc6fc8c65dc3788312 |
| `C0006-five.json` | 11453247c351ad8b566070b1ad9fe19779e4914a82bcbacce0ad848a6566a91c |
| `C0006-halfsusy10-p1200061.json` | ac8376c3c55bfb5837359d0925e0309b169739c56ca5482eccc4f712b4be18d2 |
| `C0006-halfsusy10.json` | 537007da5a4b9b3d9dc3861361fff9620879f8a07eb400179f541e21800d827f |
| `C0006-halfsusy10w-n1-p1200061.json` | b6589cd117ab09356c45037031cf9db618b4248bb10891b8b924d068cc3422f5 |
| `C0006-halfsusy10w-n1.json` | 4f136ef669ed33adcaf3557c1f213ded8fa981dc8e17ce8d7ba2ca3a07fc88ef |
| `C0006-halfsusy10w-n2-p1200061.json` | 41dd52e303a522f8b8a4b8e17ddd5e5b3ee94931e61690a64a280de3b65f4c5b |
| `C0006-halfsusy10w-n2.json` | 46fc419c8ffd0583443b7f3e4f85318bea350b447d15ab63caadc54abacec051 |
| `C0006-halfsusy11-n0-p1200061.json` | f9feafbcb69062c68f7647fceb2e946035695e1ba6ff62c6fa6d0a1b00538696 |
| `C0006-halfsusy11-n0.json` | bfa8a3aff86b5a5be3d038d89c3519aee4d0565c3cf616a212e605652ea6fe5e |
| `C0006-halfsusy11-n1-p1200061.json` | 89d1ca8b284bc979700747ff36d037c68e13dca350e2efc0becbec9ac710d285 |
| `C0006-halfsusy11-n1.json` | 5bd810e7ddc842b4703fa855993c34392f45b7df8c029ec4b943e4d0fc3c5cfd |
| `C0006-halfsusy11-n2-p1200061.json` | 739bc0e9076ae480652750130c3011dd61fec5fc48f32fc378b459cf162a0044 |
| `C0006-halfsusy11-n2.json` | 27d08d4548694e22ecd446ca0a763cae38d62a8782acc7b39a851674a81d47c9 |
| `C0006-pfaff-p1200061.json` | 3c5ff0c19a5274d31a1b7c3426fd1087420e528bc0b864f268b5d5588a96c8eb |
| `C0006-pfaff.json` | df2098d13112e0ee5a0413fac9ee066d27677e20f4f990a39130a49f7108c2ef |
| `C0006-phi-p1200061.json` | c67e1d657c6c761ef46d404180d645dfecf91ab791c2bc9c9de245c64f75374b |
| `C0006-phi-rational.json` | 5dc36edd24519817ed9d47443ff7d22dc1c7e6064bd29e78b34e3b8931bb1bc3 |
| `C0006-phi.json` | fc68fd3daad43c6065d9b784e882d0d72e4b924f920b49483ed5e63779303265 |
| `C0006-pure-p1200061.json` | 0427dacc0bfbac3d4461f071f6ad1b3e4b03fe8d467a6f746d57b16d87812f5c |
| `C0006-pure.json` | f258c7746994d66f261c3e2f30a8ee0e2abb64c78e267cb548198526378851e7 |
| `C0006-reduced-p1200061.json` | 326ef856dace0428aea827a2a1bc4c858886de31794947e5a18faba736fe3ac5 |
| `C0006-reduced.json` | 11f5fe2d52f77fa556e2445859aa6591cc99a9d9f8539200dd940e2a784d2477 |
| `C0006-vacclass-p1200061.json` | e691abeb8c02d914b55d5d74968312b5dbe68112c74f02b68fec1b9771a7d2e8 |
| `C0006-vacclass.json` | 98c87c56d550da0d189ca8839c28d92c8103ec08ae5bd840115d65ae7a08c388 |
