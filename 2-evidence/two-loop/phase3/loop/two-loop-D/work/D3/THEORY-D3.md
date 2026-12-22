# THEORY-D3: two-loop step-4 check, input (i), and the Route-2 class

Track D, INSTR-D-0003, 20 Nov 2026. This is the working note behind REPORT-D-0003. Status labels are as in THEORY-D2:
- **proved**: argument written out here;
- **checked**: exact computation, with script and hash;
- **literature**: read in the source; metadata only;
- **heuristic**;
- **open**.

## 1. Coupled-weight moments at two loops (proved, checked)

**Setting.**
- H = span(k), with N = dim W = 10 (or N = 9 when dim H = 2).
- The weight is w = [det Gram(P_W l₁, P_W l₂)]^(−ε) = (|l₁W|² |l₂W|² sin²θ)^(−ε), where θ is the angle between l₁W and l₂W in W ≅ R^N.

**Lemma M (proved; checked in `d3_moments_check.py`).**
1. The relative-angle density is sin^{N−3}θ · sin^{−2ε}θ = sin^{r−3}θ with r = N − 2ε. Hence E[cos²θ] = 1/r: the angle is distributed like that of two independent isotropic vectors in r dimensions.
2. The radial factors |l_iW|^{−2ε} give each loop the D-dimensional radial measure, D = 11 − 2ε. Parallel components are integrated exactly and independently.
3. Together with exact O(N) invariance of the weight, the transverse moments of a two-loop "glasses" integrand (no common propagator) are

   E[u₁W^a u₁W^b u₂W^c u₂W^d] = A δ_ab δ_cd + B(δ_ac δ_bd + δ_ad δ_bc),

   with
   - A = R(rN + r − 2)/(rN(N−1)(N+2)),
   - B = R(N − r)/(rN(N−1)(N+2)),
   - R = E[|u₁W|²|u₂W|²] = (r/D)².
4. B/A equals the ratio of THEORY-D1's K⊗Q random-projector rule at ν = r.
5. The coupling between the two loops is the O(ε) cross term B. A product of one-loop plane weights ("factorized") has B = 0 and A = R/N².
6. The mutation "plane-B0" keeps the plane A but sets B = 0. It violates the pointwise identity δ_ab δ_cd ↦ |u₁W|²|u₂W|², since N²A − R ≠ 0, so it is not the moment set of any weight.

## 2. The D3.1 subsector and why it is representative

**Subsector.** The O(λ) part of the gravitino-sector graviton two-point function from the CJS torsion-squared contact term λ e S_{a,μν} S^{a,μν}, where S_{a,μν} = ψ̄_μ Γ_a ψ_ν − ψ̄_ν Γ_a ψ_μ.
- The gravitino is Dirac, with the flavour-diagonal contraction.
- Covariance holds for every λ, so this part is separately background-diffeomorphism invariant (**proved**). The Ward identity is transversality in H₁ at fixed H₂.
- Graphs (**proved**):
  - the "glasses": two bubbles, each carrying one background graviton, joined at the contact vertex;
  - every other graph has a fermion tadpole ∫ tr(Γ_c S(l)) or a tadpole with insertions at zero momentum. These vanish exactly, because the integrand is odd under l → −l and the coupled weight is even.

**What it exercises (proved).**
- After the gauge contraction, loop 1 reduces by pinching to one-propagator subloops in l₁ at fixed l₂, weighted by the **anisotropic** factor |P_{l₂W⊥} l₁W|^{−2ε}.
- These must vanish by scalelessness and H-shift invariance: Lemma P steps 3 and 4 at two loops.
- In dimensional regularization the glasses factorize. Under the coupled weight they do not, as the non-gauge control shows: plane ≠ factorized at O(ε).

**What it does not exercise.**
- No overall pole appears: the scalar masters are products of finite one-loop bubbles (THEORY-D1, Lemma 2). The ambient violation therefore stays O(ε) rather than becoming a finite local term.
- Relabelling across overlapping chains (sunset, kite) is not tested.
- δ(0) insertions with no propagator are not computed explicitly. They vanish by homogeneity of the weight in the free loop momentum (Lemma P step 4, **proved**).
- The pole-carrying instances are the sunset/kite topologies of the gravitino–three-form Pauli sector or of internal graviton exchange. They need background insertions on two different chains, hence kite integrals with rank ≈ 8 numerators in the 352-dimensional space. That requires a two-loop IBP reduction on top of the plane rules: est. 1–2 days.

**Rejected bilinears (checked; not discriminating).** Two other bilinears were tried first and give no test:
- The CJS G-current J = ψ̄Γ^(6)ψ + 12ψ̄Γ^(2)ψ. Its bubble trace contains an odd number of Γ's, so its even-degree integrand needs an 11-index ε-trace. With gauge polarizations too few directions are available, and it vanishes identically.
- The rank-5 contorsion bilinear B_{mab} = ψ̄_ν Γ^{νρmab} ψ_ρ. Its covariant one-point function vanishes identically, so the gauge cases were zero in every scheme, ambient included.

## 3. Input (i), the strict classical master equation

**Literature.**
- Michishita, arXiv:1606.08171, constructs the full BV master action of 11D supergravity with its open-algebra structure functions (E, D, V, F_Jac, Y). Track A's A5 rules cite it. That (S, S) = 0 holds in strict eleven dimensions is the content of that construction; it is not re-derived here.

**Checked here.**
- The pointwise identity for the cubic gravitino–graviton vertex used in D2/D3, including the Γ·ψ gauge-fixing term:

  V(q, k, H_ζ) = K₀(q+k) T + T̄ K₀(q), with H_ζ = k⊗ζ + ζ⊗k.

- Universal rational coefficients:
  - T = −32[(ζ·q)·1 + k_μ ζ_ν + ⅛(k_a ζ_b − k_b ζ_a)Γ^{ab}];
  - T̄ = +32[(ζ·(q+k))·1 − ζ_μ k_ν + ⅛(k_a ζ_b − k_b ζ_a)Γ^{ab}].

  These are the momentum-space Lie derivative plus the compensating local-Lorentz rotation of ψ and ψ̄. The factor 32 is the script's vertex normalization.
- The identity is exact in integers on fresh random configurations.
- With the spin-connection sign flipped, no coefficients in the ansatz fit (least-squares residual about 10³).
- This is {S₂, S₃} = 0 in the ψψ-(diffeomorphism ghost) sector, i.e. Lemma P step 1 for the vertices that were actually used.

**What is missing for a full check (open).** Track A's `work/` has no implementation of the action functional or of the antibracket.
- A5 gives the action in prose, by reference to Michishita's equations (2.2)–(2.6), (3.16)–(3.21), (4.6)–(4.32), (B.7), (B.8), (C.4), (C.9).
- Only polarization scripts exist, for E, D and V (`A0005_open_vertices.py`, `A0005_source_sewing.py`).

A symbolic check of (S, S) = 0 at cubic and quartic order, with the antifield-quadratic terms, needs four things:
- every cubic and quartic term of the gauge-fixed BV action in all sectors: vielbein with Lorentz ghosts; gravitino with SUSY ghost w; the three-form tower c₂, c₁, c₀; the non-minimal pairs;
- the antifield-quadratic terms K_ψK_ψE, K_λK_ψD, K_λK_λV;
- an antibracket with Euler derivatives;
- 11D Fierz identities, which exact 32×32 Clifford numerics can provide.

This is essentially the CJS closure computation: days, not hours.

**Flag (literature, project-internal).** A5 states the matched-scheme action as S_D = S₂ + ΠU in the B-0003 continuation:
- field indices live in an 11-dimensional formal space Q;
- derivatives live in a d-dimensional space H;
- interacting spinor legs are projected.

REPORT-B-0003 found ½(S_D, S_D) ≠ 0:
- at valence 3, the free gravitino kinetic commutator, +i/6;
- at valence 4;
- in a valence-5 constant-ghost test, −ε/4 + ε²/2.

So input (i) **fails for S_D**. Lemma P concerns the strict action with the scalar plane weight, where no index continuation exists. It therefore says nothing about P_int for computations done with S_D.

Interpretation (heuristic): in a DR-type matched scheme, a non-zero Δ_D is the expected source of the anomaly A₂, not a defect of P_int. It does mean that every use of "P_int" must say which action was used: strict + plane weight is covered by Lemma P; S_D is not.

## 4. Route 2: sharpened, still undecided

Sources: Costello, arXiv:1610.04144 (sha256 55a5c719…); Hahner–Paquette–Raghavendran, arXiv:2506.02246v3, SIGMA 21 (2025) 100 (ea1d0b7a…); Elliott–Williams, arXiv:2008.02302v1 (a78e9754…); RSW, arXiv:2111.03049v1 (4c134b7b…). PDFs were supplied by Urs; metadata and hashes only.

1. **Costello's 5D theory (literature, §9, Thms 9.0.2–9.0.3, pp. 39–41).**
   - On R × C² there are no anomalies.
   - At each order in δ exactly two deformations exist. Both are absorbed by e ↦ e(1 + λ₁δⁿe^{−n}) and δ ↦ δ(1 + λ₂δⁿe^{−n}).
   - The mechanism (§9.1): the local-operator cohomology of gl_N[[z₁,z₂]] (cyclic homology) is generated in ghost degrees 3, 5, 7, …, and descent couples it to H^*(X).
   - In §7 (p. 33) the 7D coupling is identified with the 11D Planck length, which is then ignored. The reduction is the supergravity limit and does not track higher-derivative terms.
   - **Inferred:** the Ω-background image of S₁ can only be a reparametrization of (e, δ). Route 2 through the 5D theory needs an independent normalization of the couplings, such as M2/M5 data (§§10–11).
2. **Hahner–Paquette–Raghavendran (literature, §2.2.4, §2.3).**
   - The physical↔twisted correspondence is given by "stairs" (quasi-isomorphism representatives). They are worked out explicitly for the maximal twist.
   - For the minimal twist they give the free complex (2.3), the interaction ∫Ω∧(∂γ∨μ²)/(1−ν) + ∫γ∂γ∂γ, and a "theory of field strengths" (2.4) reached via γ ↦ ∂γ. That theory's flat-space minimal model is E(5|10) with no central extension.
   - The twisted image of a physical functional is its pullback along the stair embedding. At non-linear order this includes the higher L∞ components. So tw(S₁) can contain components beyond the leading γ∧c₄(∂∂μ).
3. **Grading (derived by counting; heuristic as to its consequence).**
   - With base degrees β: −5, γ: −4, μ: −1, ν: 0 (fixed by the BF pairing and RSW's γ-degree rule), a local functional with n_β, n_γ, n_μ fields and total antiholomorphic-plus-dt form degree 6 has BF degree −5n_β − 4n_γ − n_μ + 6.
   - J has degree −6, S_BF has degree 0, and the leading candidate γ∧c₄(∂∂μ) (n_γ = 1, n_μ = 4) has degree −2.
   - RSW's theory becomes Z-graded once g is given degree 6. Its perturbative corrections (propagator contraction has degree 0) therefore stay in degrees ≡ 0 (mod 6) for action-type terms and ≡ 1 (mod 6) for anomaly-type terms.
   - **Consequence (derived):** the twisted theory's own loops can neither generate nor require the degree −2 component. If tw(S₁) is non-trivial only through that component, its coefficient is invisible to bulk twisted consistency and could be fixed only from outside, e.g. by twisted M5 anomaly inflow.
   - Caveat: higher stair components with two γ's and four μ's have degree −6 ≡ 0 (mod 6) and could couple to RSW's lattice.
   - Remark (heuristic, not evidence): three copies of the degree −2 component have degree −6 = deg J, so the first relation the grading allows between b and RSW's own data is cubic in b.
4. **Elliott–Williams (literature, §1, §3).** For holomorphic Poisson BF theory on C^{2n} × R^m, the only potential anomaly is a class in Gelfand–Fuks cohomology of formal Hamiltonian vector fields, and it vanishes for m ≤ 6. This is the technology needed for item 5, applied to divergence-free formal vector fields on C⁵ with the β, γ, ν modules.
5. **Open, the decisive computation.** Decide whether the class of (b/24)∫γ∧c₄(∂∂μ), together with its stair and L∞ completion, vanishes in the even local cohomology of S_BF + gJ. Equivalently: degree-11 Gelfand–Fuks cohomology of the jet L∞ algebra in the γ-linear, μ-quartic, eight-derivative sector, plus the components of degree ≡ 0 (mod 6).

---

## Erratum (20 Nov 2026, track D, after AUDIT-premises.md; INSTR-D-0004 D4.2). Original text above is kept unchanged.

- **E1 (§1, Lemma M, and §2 "proved by homogeneity").**
  - The derivation of Lemma M treats [det Gram]^(−ε) as a weight on a convergent integral.
  - For the glasses graphs (no overall pole) the angular statement E[cos²θ] = 1/r is the honest Beta-function average for Re ε < (N−1)/2.
  - The (2,2) moments A, B coincide with the Schwinger–Wishart definition: O(W) average, then two-vector Wishart moments at ν = r. So the D3.1 results stand.
  - In general, read Lemma M as a statement of that definition.
  - "δ(0) insertions vanish by homogeneity (proved)" should read: zero by the flat-measure convention, which is consistent with the weighted picture at fixed outer momentum.
- **§3 flag (unchanged in substance).** Lemma P and all D checks use the strict action S. A5's matched action is S_D, for which ½(S_D, S_D) ≠ 0 (REPORT-B-0003). See ACTIONS-D.md.
