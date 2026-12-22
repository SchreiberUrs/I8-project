# REPORT-C-0005: Siegel gauge reduces to the Ward-word boundary term; engine stage 1 verified on actual externals; loop zero modes regular at the Cartan locus; b² ≠ 0 at order r¹; residue not reached

Track C, Claude worker, 20 Nov 2026, 13:10Z–14:20Z. Instruction: `inbox/INSTR-C-0005.md`. Plan: NOTE-C-0005-1.

Labels:
- **Proved:** a complete argument under the stated premises.
- **Verified:** exact arithmetic mod two 20-bit primes (1048573, 1048571) at generic points from the Spin(11) sampler, or on A's line λ = e₀ + te₇, λ̄ = e₃₁ + e₂₄, on A's actual flux externals.
- Otherwise **conditional** or **heuristic**.

PDFs were used for reading only: 1212.5175 §3.3–3.4, eqs. (2.29)–(2.33), (3.9)–(3.14), App. C.

## Verdicts (first)

**C5.1 (Siegel gauge): (b), reduced to C5.3 by a proved lemma. A separate Siegel-gauge construction is neither needed nor meaningful without a function class.**
1. *(proved, under P1–P4)* **Decoupling lemma on the maximal cut.** Let A_cut be the five-fold residue of CK's regulated trace STr_reg(G V(Ψ₁) ⋯ G V(Ψ₅)), with G = bδ/□ and V(Ψ)φ = (λγ_abλ)(R^aΨ)(R^bφ). Premises:
   - P1: QΨ_j = 0 for the other legs (exact for the C0003 representatives);
   - P2: [Q, V(Ψ)] = V(QΨ), equivalent to (λγ_abλ)[Q,R^a] = 0;
   - P3: {Q,b} = □;
   - P4: STr_reg([Q,Y]) equals the boundary functional B[Y] of the regulated λ-integration (CK's regulators are Q-exact).

   Then, for any admissible Λ,

   A_cut(…, U_i + QΛ, …) − A_cut(…, U_i, …) = Res_cut B[G V(Ψ₁) ⋯ G V(Λ) ⋯ G V(Ψ₅)].

   Proof: write V(QΛ) = [Q, V(Λ)] and move Q through the chain. [Q, V(Ψ_j)] = 0, and [Q, G] = 1 is a contact term that removes one cut pole, so it drops out of the five-fold residue. What remains is STr_reg([Q,·]) = B.

   At the Cartan locus, B is C1's E₀ defect −∫J(Ω). So **the Q-exact difference drops out of the maximal cut iff the Cartan boundary term of that Ward word vanishes.** This is exactly the C5.3 quantity.
   - P2 and P3 are verified exactly at the operator level (C0003, C0004) and now also at the superfield level on actual externals (C5.2 items 3 and 4).
   - P4 is CK's construction; it is the premise C5.3 tests.
2. *(proved, elementary)* **Siegel gauge needs a function class.**
   - Put ξ = (λ̄θ)/(λ̄λ). Then Qξ = 1 + ρ with ρ nilpotent (it contains (rθ)), and H = ξ(1+ρ)^{-1} satisfies QH = 1 exactly. H has (λ̄λ)-poles up to order 24.
   - So every closed Ψ equals Q(HΨ), and Ψ′ = Ψ − Q(HΨ) = 0 is a trivially "Siegel" (bΨ′ = 0) representative.
   - A Siegel-gauge representative is therefore meaningful only in CK's admissible class (their 2.26). b carries η-poles, so the HS → Siegel gauge parameter is itself singular, and its effect is governed by the same boundary functional B.
   - **Conclusion.** Use the exact HS-gauge externals with the polynomial gauge parameter Λ_s, and compute B (C5.3). Per-placement numbers depend on the other legs' representatives only through Ward words with two exact legs.

**C5.2 (⋆-engine): stage 1 built and verified on actual externals; the chain composition (ω of each operator acting on all later coefficient functions and externals, normal-ordered, then D^I/θ/r saturated) is not built. Cost analysis below.**
1. *(verified)* **The loop zero-mode measure is regular at the Cartan locus** (`C0005_zeromodes.py`).
   - Set-up (CK 3.10–3.13, made precise):
     - the S-Berezin of the regulator (3.11) gives U(D) = ∏_j u(x_j)·D, with u(x) = (λ̄x)λ + Σ(λ̄γ^{ab}x)w_ab(λ);
     - the N-Gaussian gives det B, with B_ij = ⟨ω_i, u(x_j)⟩ (the same map u);
     - the regulated zero-mode 23-form is U/det B.
   - On A's line, U vanishes to order **exactly 7** at t = 0 (seven Smith valuations equal to 1), and so does det B (any generic ω-slice). This holds for every tested regulator coefficient ratio.
   - Hence the regulated measure is regular and nonzero at the Cartan locus (net t⁰). The loop zero modes neither add nor remove Cartan poles.
   - Underlying geometry: at t = 0, rank{λ, γ^{ab}λ} drops from 23 to 16, and rank{γ^aλ} from 9 to 6 (Smith valuations 0⁶1³).
2. *(verified)* **Which operators can supply the 9 normal D^I** (`C0005_dsat.py`, `C0005_zeromodes.py ops`). A D^I along T_λ is killed by the regulator's 23-form, so the integrand must supply D-vectors spanning C³²/T_λ.
   - At generic points, each of b₀, b₁'s (DγD), b₂'s (ωγD) and R₁ reaches all 9 normal directions. On A's line (generic t), (λγ^aD)-type vectors reach only 2 (span{T_λ, γ^aλ} has dimension 25).
   - On A's line with λ̄ = e₃₁ + e₂₄, **b₀'s D-vector lies in T_λ for every momentum**, so b₀ supplies no D^I there.
3. *(verified)* **Superfield calculus, R on externals** (`C0005_sfcalc.py`).
   - Ingredients:
     - θ as slot forms via the C0003 recursion engine;
     - D_v by unit-vector slots plus momentum terms;
     - exact λ-derivatives by cubic interpolation (legitimate because the N-operators are gauge invariant);
     - r/s forms.
   - On A's flux external 0, the identity (λγ_abλ)Q(R^aU) = 0 at r¹ and r², with the four R-coefficients free, has a **unique** solution (R₀, R₁, K₁, K₂) = (1, −1, −4/3, 8/9). Its magnitudes equal C0003's operator-level (1, −1, 4/3, −8/9); the common sign of K₁, K₂ is the Koszul convention for q passing r. Rank 3 of 4, two points, both primes.
4. *(verified)* **The complete CK b on an actual external** (`C0005_bcheck.py`). Q(bU) = 0 order by order, r⁰ to r³, with b₀…b₃ in the C0004 normalization and four free order coefficients, has a **unique** solution (c₀, c₁, c₂, c₃) = (1, −1, −1, 1). Rank 3, two points, both primes, 5 test θ-slots.

   This uses every propagator operation:
   - b₀: D-action;
   - b₁: DD and N∂;
   - b₂: ωD, by an exact rank decomposition;
   - b₃: ωω, by an exact LDLᵀ decomposition and second λ-derivatives.

   Also verified: b₃'s symbol satisfies the full second-order gauge condition. Both slots are tangent, and the trace condition S^{YZ}(CG^a)_{YZ} = 0 holds, so ambient extensions are legitimate for it too.
5. *(verified; new)* **b² ≠ 0 at order r¹ for the printed b-ghosts** (`C0005_bb.py`). This is the first composition in which an ω differentiates a coefficient function. With b₀ = V·D and b₁ = r(A^{XY}D_XD_Y + u·∂_λ):

   {b₀, b₁} = r W·D,  W = 2A g V + (u·∂)V,  g = {D,D}.

   - W ≠ 0 for **both CK's (2.30) and Karlsson's (4.4a) b₁**, on and off shell.
   - W lies outside T_λ.
   - κ(W) = 0, so W·D is q-closed, as {Q,b²} = [□,b] = 0 requires (a consistency check).
   - Superfield cross-check on the actual flux external: the commutator [b₁, D_V]U computed by nested slot actions equals D_W U, and is **nonzero** on all 7 tested θ-slot sets.
   - b₀² = 0 exactly.
   - CK state that they did not complete the check b² = 0 (1212.5175 p. 18).
   - The decoupling lemma (C5.1) uses only {Q,b} = □, so it is unaffected. Whether a q-closed modification of b₁ restores b² = 0 is open.
6. *(proved, given items 1–2 and CK's operator structure)* **Calibration (i): bubbles and triangles vanish.**
   - The 9 D^I must span C³²/T_λ.
   - With R placed on the external at each vertex, a vertex supplies at most 1 D^I (R₁).
   - b₁'s (DγD) part is f·(DγD) with f odd and r-linear, so (f·DγD)² = 0 and at most one propagator supplies 2.
   - b₀ and b₂ supply at most 1; b₃, R₀ and R₂ supply none.
   - A triangle therefore has at most 2 + 1 + 1 + 3 = 7 < 9, and a bubble at most 2 + 1 + 2 = 5 < 9. This is CK §3.4.1, now with the exact measure of item 1.
7. **Calibration (ii) (403701760) cannot be done pointwise.** It compares a λ-integrated loop value with five λ-integrated tree corners. Each needs the full cone integral or the minimal measure ⟨λ⁷θ⁹⟩. Pointwise integrands are not comparable, because non-singlet parts do not vanish pointwise. A pointwise control must be cohomological. Proposal below.
8. **Not built: the chain engine.** Measured costs and the bottleneck:
   - **Coefficient tensors** at a point: b₃ c_term ≈ 3 s; its s-derivative on 4 slots ≈ 80 s.
   - **Superfield actions:** b on U through r³ ≈ 80 s per point with 4 test slots.
   - **λ-jets.** In the pentagon each ω (b₁ N-part, b₂, b₃, R₂) acts on everything to its right. Exact nested derivatives along tangent fields work by line interpolation (item 5), but the number of nested ω's per term reaches ~15.
   - **θ-saturation (decisive bottleneck).** The r^m sector needs θ^{9+m} components of a product of five externals and operators on 9 + m saturation slots, i.e. exterior-algebra states 2^{9+m}, up to 2^{32} for high m. Here 4 ≤ m ≤ 23, and every contributing sector needs θ-degree ≥ 13 beyond the lowest components (C5.3 item 4).

   A brute-force engine is therefore a compiled, multi-week project, not the ≈ 2 days estimated in REPORT-C-0004. A structural shortcut is needed; see the next instruction.

**C5.3 (residue): not reached. Established on the way:**
1. *(proved; C5.1)* The residue is the boundary functional B of the Ward word.
2. *(verified; item 1 above)* The loop zero modes contribute t⁰. The pole bound 25 stands.
3. *(verified)* On A's line, b₀ cannot carry D^I.
4. *(proved)* **Selection rules for the Ward-word cut integrand.**
   - The 9 normal D^I cost r-degree. The b₀'s give 5 at r⁰; every further D^I costs at least one r (R₁, or b₁'s DγD with 2 per r, at most once). So the integrand's r-degree satisfies m ≥ 4.
   - The sector m = 4 consists exactly of the derivative-free patterns:
     - 5 b₀ + 4 loop-side R₁ + 1 R₀, or 1 b₁(DγD) + 4 b₀ + 3 R₁ + 2 R₀;
     - R₀ on every external;
     - no D_act and no ω.
   - **This sector vanishes identically.** It needs θ^{9+m} = θ¹³ from the product of the five externals' components. The lowest components of the four flux U's and of QΛ_s are all θ³: for QΛ_s the θ¹ part is ι_λΛ_s ∝ (λγ^bλ) = 0. So the degree is ≥ 15 > 13.
   - More generally, products of lowest components and of their ι-descendants lie in the exterior algebra of the 9-dimensional span of the forms (λγ^aθ). Such products vanish above degree 9, while saturation needs degree 9 + m ≥ 13. Every contributing term therefore contains higher θ-components (θ⁵ and up, built from (λγ^{ab}θ)-type forms) or momentum insertions along non-Y directions.
   - This is why the θ-saturation bottleneck of item 8 cannot be avoided by staying in low sectors.

No number per gauge-parameter placement.

## What remains, and an updated estimate
- The chain engine as above. Brute force: several researcher-weeks with compiled exterior-algebra kernels.
- With a structural reduction (next instruction): ≈ 3–5 researcher-days, of which ≈ 1 day is to establish the reduction. This replaces REPORT-C-0004's 3–3.5 days; the earlier estimate missed the θ-saturation cost.

## Next instruction I would give myself (INSTR-C-0006 draft)
> **C6.1 (structure of plane-wave superfields; decides feasibility, ≈ 1 day).** Find a gauge (Q-exact shift with polynomial parameter) in which each on-shell plane-wave external has the form Ψ = P(θ)·exp(θ·L_k·θ + ℓ_k·θ), with P of bounded degree and L_k, ℓ_k determined by k (supersymmetric plane waves). Then the θ- and D^I-Berezin integrals of a cut chain become Pfaffian-type formulas: polynomial instead of 2^{9+m} cost. Check it against the C0003 HS-gauge expansions and the Q-closure, exactly. If no such form exists, report the θ-saturation cost and stop C6.3.
> **C6.2 (b² and the propagator side condition, ≈ 0.5 day).** Compute {b,b} at r², r³ with the stage-1 tools. Decide whether a q-closed change of b₁ (and of b₂, b₃) restores b² = 0. State whether this matters for the cut, which uses {Q,b} = □ only.
> **C6.3 (residue, if C6.1 succeeds).** Evaluate the pentagon Ward-word cut integrand on A's normal lines with the Pfaffian formulas and the stage-1 operator actions. Extract the t-Laurent coefficients down to t⁻⁵ and the angular moments (A0016). Then compute −∫J(Ω) per gauge-parameter placement.
> Control: a cohomological pointwise substitute for (ii). The physical-projection value then needs only the integrated singlet ⟨λ⁷θ⁹⟩ of a single corner.

## Reproduction and hashes
All commands run from `two-loop-C/work/`. They use the C0003/C0004 modules and A's modules read-only. Use `P20=1048571` for the second prime.

| command | output | runtime |
|---|---|---|
| `python C0005_zeromodes.py` | `C0005-zeromodes.json` (`-p2`): zero-mode t-orders on A's line, normal spans | 2 s |
| `python C0005_zeromodes.py ops` | `C0005-saturation-ops.json` (`-p2`): operator D-vectors on A's line (b₀ in T_λ) | 15 s |
| `python C0005_dsat.py` | `C0005-dsat.json` (`-p2`): normal D^I directions reached, generic points | 7 s |
| `python C0005_sfcalc.py` | `C0005-sfcalc.json` (`-p2`): (λγ_abλ)Q(R^aU) = 0, R-coefficients | 30 s |
| `python C0005_bcheck.py 5` | `C0005-bcheck-nb5.json` (`-p2-nb5`): Q(bU) = 0, r⁰–r³ | ≈ 4 min |
| `python C0005_bb.py` | `C0005-bb.json` (`-p2`): b₀² = 0, {b₀,b₁} = rW·D ≠ 0 (CK and Karlsson), superfield cross-check | ≈ 3 min |

`C0005_sfcalc.py` is also the superfield-calculus module that `C0005_bcheck.py` and `C0005_bb.py` import. The scripts import `C0003_superfields`, `C0002_kernels`, `C0004_bghost`, `C0004_ckb`, `C0004_Tcheck` and `C0004_poles` (all in `work/`) and A's fixture modules (read-only).

The manifest `work/C0005-manifest.json` has SHA-256 a1aec703dd0224be91eff52559d971adf40b41b5975854f3159a1a4da5f385d0.

| file | SHA-256 |
|---|---|
| `C0005_zeromodes.py` | 84d710bdeeb0f893b3fef41a3b9a688bea9a47dc95d08fc2d0413b3350fd9d5f |
| `C0005-zeromodes.json` | 774b72751793663bdfb1b476d2abef3100cfefc2426f9e5cffe5c0aff3524143 |
| `C0005-zeromodes-p2.json` | 3617ea05167725bc2540ea51e2613ca1fadb9d0a6244b934dba6220398328e6d |
| `C0005-saturation-ops.json` | 0456edf5214b20c033e9c3bd45b21a412ab7736e85f70929a1adc000cef333cc |
| `C0005-saturation-ops-p2.json` | d90da63b384e24e8b4ec8590586cf3484ddbd9e33524b1e774b0b906ed9b7465 |
| `C0005_dsat.py` | 92b109b43885b11b4a988b92eb88388eaabb2cb9ae8d6b626d40003b0accb0bc |
| `C0005-dsat.json` | c5e448f1ac82a2bd2bc5f7a2f3f0fa86a3c1a1faf8039434429c8200bf40f952 |
| `C0005-dsat-p2.json` | 823656aaa0d714f5d9ea7f56f7c8b0b50de7401112c400abb7edc944d26ac6db |
| `C0005_sfcalc.py` | cc668338b51b84d36fbe048aa507b08d2759f77d6d251c23af243f26d6946eb7 |
| `C0005-sfcalc.json` | a1028d8ca211e3d41cc14f5955ecd95786ed3a07e8d675a2be4a96dd81461a87 |
| `C0005-sfcalc-p2.json` | fff4fef42cedd94d369061043bc65d5febfc8357ae9ebbfbd2ad25f79ffa3f59 |
| `C0005_bcheck.py` | bb4569fff203c3056ac04c73bdac26662e7f1f9557d6e3322232b3fbb1f17c07 |
| `C0005-bcheck-nb5.json` | f92730d89d4dc4acb8c2451ffb0137f929f3dc6c77006db44f61d4292147131a |
| `C0005-bcheck-p2-nb5.json` | 1bfe36e5a465568913cd4b2c8da6e53a0d3dee1133f874eee7bd4c6be15b83c3 |
| `C0005_bb.py` | 48143354e6b19cd303280540a4fca791de875993f09311f8fb32987635f95809 |
| `C0005-bb.json` | 5a434a551a687a5b52015a5b1d1667c8a80af6656e18bc3e34f4a9aa8a4809a7 |
| `C0005-bb-p2.json` | 8458768ec68a4c649c19725f1bd5aeadc72a29faa4d6bd982e5e5abc540f1fa3 |

