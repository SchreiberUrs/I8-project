# Unit audit: where the factor 2¹² between S3's c and the conditional target sits

Independent auditor (Opus), 25 November 2026, 13:38Z to 14:10Z. Written only in `work/audit-units/`. Paths are relative to `I8-workspace/work/` unless they begin with `I8/`.

**Labels.** *proved*: an argument written here that I followed. *checked*: a computation was run (here: `audit_units.py`, exact rationals) that could have failed. *reported*: taken from a file, not rechecked by me. *derived (reading)*: a conclusion I drew from the definitions in two or more files without recomputing those definitions. *conditional*: rests on a stated premise. *heuristic*: plausibility only. M-theory/string values (the CPY value of α) are conditional inputs, never evidence.

---

## Summary

**Where the factor sits.** The factor 2¹² belongs to the **target**, more precisely to the **unit conversion**. It does not belong to the package. It is **v⁻²**, where v = −1/64 is the ordered six-charge restoration factor of the spectator volume. That factor comes from π0 stage 6 and Gate A2 (12): the six negative charges have translation speeds ±1/2, and (1/2)⁶ = 1/64.

**Why.**
1. c is invariant under field rescalings. It scales as the **square of the overall normalisation of the action** at fixed ħ, c ∝ H² (proved and checked).
2. The conversion divides every coupling (W, G, U, K₅) exactly once by v, giving the "stripped" units. That is an overall rescaling of the action by 1/v (checked from stage 6, stage 7 and CONVENTIONS).
3. The conversion then uses the stripped couplings together with the unchanged loop parameter ħ_str = 2κ²ħ and the two-loop trace (2πi)⁻¹⁰/243 (reported: CONVENTIONS-units.md, RESPONSE-013, A's RESPONSE-025).
4. That trace was derived in the unit-speed Dolbeault/real frame (derived, reading). In that frame ∂̄P = K_ε − K_L, ∫K∧dz = 1, and the free differential is ∂̄ + d_ℝ. This is the frame of stage 6's "per unit spectator volume", not of the stripped units.
5. The two-loop/tree ratio therefore comes out too small by v⁻² = 4096, and the target too large by the same factor.

**Corrected conditional target** (checked arithmetic, conditional): c = 72·v² = **+9/512**, b³_package = −9/512. Modulo p = 67108859 these are 40501245 and 26607614. **This is S3's residue, with its sign** (the sign is untouched because v² > 0). The 12 is 6 spectator directions × 2 loops, not 12 vertices.

**Package side** (checked or reported, no defect found):
- The package sums σ·(−1)^{n_B}·D·I per labelled graph, with polarised kernels that absorb the 2! and the 3!.
- There is no symmetry factor, which is correct for ten distinct external labels.
- The factor 1/4 is the mass of α_Γ, and D = 243·D_Z.
- The blind tests agree with π0's formula (1) with constant 1.
- The endpoint factors s_μ and s_γ cancel out of c identically, so a factor 2 there cannot be the cause (proved).

**Conditions and limits.**
- The identification rests on one premise, λ = 1: the frame in which the trace was normalised is the frame of stage 6's spectator generators. Both files define their frame as the unit-speed frame of the free twisted differential, but I did not recompute this.
- **The one computation that decides it:** compute the speeds of the six stripping charges of Gate A2 (12) in the trace's own frame. Equivalently, compute the physical kinetic coefficient per unit volume of that frame. If the speeds are ±1/2 (W = −1/128), the target is 9/512. If they are ±1 (W = +1/2), the target stays 72 and the 2¹² lies elsewhere. Then the candidates are the inputs that enter c at the 12th power: the ratio of the kinetic read to the Einstein read, i.e. G·w.
- The corrected target was found **after** the S3 value was known. It is not a pre-registered pass.
- It keeps every other condition of Addendum 04: the CPY α (external, not evidence), π0 to π3, the link term, hypothesis 7, and the identification of the physical measure and orientation.

---

## 1. What the package computes (factor ledger)

From `strategy/agent-B/stages/package/` (v1.0, read only): README, `i8theta.py`, `theta_kernel.c`. Also `two-loop-strategy/TWO-LOOP-PROOFS.md` ("Exact two-loop Schwinger moments") and the π0 files cited.

| Factor | In the package | Where it comes from | Label |
|---|---|---|---|
| weight of a labelled graph | σ·(−1)^{n_B}·D(T)·I[N_T], no symmetry factor | `i8theta.py` docstring and `s3_placement` | reported (code read) |
| Wick sign σ | parity of the 13 μ-edge slots sorted into edge order | `sigma()`; SIGNS-theta.md | reported |
| chart sign | (−1)^{n_B} | `w0 = (-1)**(shape[1]-1)*jacobian` | reported |
| D(T) | det of the 10×10 matrix with rows V_a⊗h_j, V = (−2,1),(1,−2),(1,1) = 3·v_a(⅓,⅓,⅓) | `jacobian()`; TWO-LOOP-PROOFS | **checked**: D/D_Z = 243 = 3⁵ on random integer momenta (the 2×2 map Z→V has determinant 3, once per complex axis) |
| 1/4 | `x_table`: X = ¼·E_{Dir(½,½,½)}[…] | mass of α_Γ = dx₁dx₂/(8π√(x₁x₂x₃)): (1/8π)·Γ(½)³/Γ(3/2) = (1/8π)·2π = ¼; π cancels | **checked** (arithmetic; scalar periods below) |
| simplex volumes 1/m_a! | `path_moments` (factor κ!/(m+|κ|)!) | ordered path fractions | **checked**: scalar periods 1/633600, 1/1140480, 1/1330560, 1/3193344, 1/3991680 reproduced for the five shapes |
| BF kernel | B: M[i][j] = h_i a_j − a_i h_j; BF hub δ_{jn}p_i − δ_{in}p_j; Sp/Sm the same kernel with external μ | polarisation of μμ∂γ/2: the 2! for the two μ slots is absorbed | reported (π0 REPORT-pi0-integral, SIGNS-theta: "polarized vertices already absorb the 2! … and the 3!") |
| J kernel | −ε_{ijklm} h_j a_k (y+A)_l; J hub ε p_j p_l | polarisation of γ∂γ∂γ/6: the 3! is absorbed | reported (same) |
| symmetry factor | none | ten distinct external labels, so the stabiliser of a labelled theta graph is trivial | proved (SIGNS-theta table, "fully labelled term 1"; I agree) |
| canonical presentation | one of the 2 or 4 presentations of the same labelled graph | the presentations are the same graph, not distinct terms | reported; checked by B's self-test part 3 |
| readout functional | sum over the 4 values of q, then (second − first)/8, **identically for A and P** | cancels in c | reported (README; readout) |
| package ↔ π0 formula (1) | blind tests on five shapes: exact agreement, **constant 1** | `twisted/shared/theta-tests/COMPARISON.md` | reported (controller), verified by the first auditor |

**Conclusion on the package** (checked or reported): the package computes Σ_T σχD·I[N_T] with unit couplings and unit pairing. By π0's formula (1) this is (2πi)¹⁰·243 times the order-ħ² anomaly per unit G⁷J⁵W⁻¹³. I find no unexplained factor of 2, 3 or π. The "one factor 2 per vertex" lead of RESPONSE-055 does not hold. The vertex kernels are the polarised cubics on which G and U are defined (stage 7: "G = −1/8 on (p_iδ_jn − p_jδ_in)"; CONVENTIONS: U on the polarised J kernel). The BF magnitude is the same in loop and sewing (B-BF.json, 400 of 400, reported).

## 2. The classical side

- P = released rows = (second − first)/8 of B's third-order source, built from B's c₅, c₇ and unit sewing (reported: B RESPONSE-017; 8 rows rebuilt by the first auditor).
- **Scaling law** (proved here again). Write S = W·kin + G·BF + U·J + K₅·c₅ with inverse pairing w = 1/W. Rescale μ = aμ′, γ = cγ′, S = H·S′, so that W′ = G′ = U′ = 1. This gives a = W/G, c² = W²/(GU), H = Wac.
  - The ten-leg obstruction (one μ, nine γ) is H·b_tw³·a⁻¹c⁻⁹·P = K₅³U⁴w/G⁵·P.
  - The two-loop term is H·(ħ/H)²·𝒯·a⁻¹c⁻⁹·A = ħ²𝒯G⁷U⁵w¹³·A.
  - This is the form in TWISTED-STATUS §3.3. With G_loop = −G (Addendum 04):

    c = K₅³ / (ħ² 𝒯 G¹² U w¹²) = b_tw³/(𝒯 ħ_eff²),  b_tw = K₅W²/G³,  ħ_eff² = ħ²G³U/W⁶.
- The release's classical number is μα³ = −2α³ (GATE-A2 (14)–(16)) in stripped units (reported). B and π0 reproduce it from g₀ = −1/8, k = κ/4, ξ = 2. I reproduce the arithmetic.

## 3. The conversion, step by step

Couplings as the files obtain them: a physical read, times endpoint factors, divided once by v. Sources: stage 6 (`free_top_bridge.py`), stage 7, CONVENTIONS-units.md.

| Quantity | Formula | Stripped value (files) | Per unit spectator volume | Powers of 2, 3, π, sign | Label |
|---|---|---|---|---|---|
| s_μ, s_γ | unit reduced inputs → physical ghost amplitudes | −1/4, −1/8 | same | −2⁻², −2⁻³ | reported (stage 6 §1, 40 checks) |
| v | ι_{C₀}…ι_{C₅}(db₁…db₅dt), C₀ = +∂_t/2, C_i = −∂_{b_i}/2 | −1/64 | — | −2⁻⁶ | reported (stage 6 §2) |
| W | κ_W s_μ s_γ / v, κ_W = −1/4 | +1/2 | **−1/128** | | reported; arithmetic checked |
| G | E s_μ² s_γ /(geo·v), E = −1/2 (Gate A2 §7), geo = 2 | −1/8 (loop: G_θ = +1/8) | **+1/512** | | reported (stage 7 Einstein control); checked |
| U | J s_γ³/v, J = +1 | +1/8 | **−1/512** | | reported (stage 9, CONVENTIONS); checked |
| K₅ | K_read s_μ⁴ s_γ / v, K_read = −8βκ | −βκ/4 | **+βκ/256** | | reported (stages 7–8); checked |
| G⁷U⁵/W¹³ | | −2⁻²³ | +2⁻¹⁷ | ratio v⁻¹ = −2⁶ | checked |
| b_tw | K₅W²/G³ | +32βκ | +32βκ (invariant) | 2⁵ | checked |
| ħ_eff²/ħ² | G³U/W⁶ | −1/64 | −64 | ratio v⁻² = 2¹² | checked |
| ħ_str | 2κ²ħ_phys (weight exp(S_str/(2κ²ħ))) | ħ² → 4 | same | 2² | reported (CONVENTIONS) |
| 𝒯 | (2πi)⁻¹⁰/243 | −1/(2¹⁰·3⁵·π¹⁰) | same | 2⁻¹⁰, i⁻¹⁰ = −1, π⁻¹⁰, 3⁻⁵ | reported (REPORT-pi0-integral, -T); arithmetic checked |
| α | βκ/2 (Gate A2 §7); α = ℓ₁₁⁶/384 (CPY, **external**); ℓ₁₁⁶ = 4π²ℓ_P⁶; ℓ_P⁹ = 2ħκ²/(2π)⁸ | α³ = ħ²κ⁴/(2²⁹·27·π¹⁰) | same | | reported; **conditional input**; arithmetic checked |
| classical multiplier | wK₅³U⁴/G⁵·(βκ)³ | ±1/(2²⁸·27) | ∓1/(2³⁴·27) | ratio v | checked (A has −1/(2²⁸·27) in its own sign convention) |
| loop multiplier | ħ_str²·𝒯·G_θ⁷U⁵w¹³ | ∓1/(2³¹·243) | ±1/(2²⁵·243) | ratio v⁻¹ | checked |
| **c = −classical/loop** | | **+72** | **+9/512** | ratio **v² = 2⁻¹²** | checked |

The column "stripped value" reproduces the files' 72 exactly: A's RESPONSE-025, π0's RESPONSE-013 with the BF correction, and Addendum 04 (checked).

## 4. Which inputs can produce exactly 2¹² (checked: `audit_units.py`, §5)

Doubling one input of the files' chain at a time multiplies c by:

| Input doubled | c multiplied by |
|---|---|
| s_μ or s_γ | **1** (they cancel identically, proved: G³U/W⁶ and K₅W²/G³ contain no s_μ, s_γ) |
| v (in the stripped couplings) | 1/4, i.e. c ∝ v⁻² |
| kinetic read κ_W, or geometric cubic read | 4096 |
| Einstein read E | 1/4096 |
| CS read J | 1/2 |
| quintic read K₅ | 8 |
| ħ² | 1/2 |
| 𝒯 | 1/2 |

So exactly 2¹² can come from three places:
- **(a)** the spectator volume v, if the units of the trace do not match the units of the couplings (factor 64 per loop);
- **(b)** a factor 2 in the ratio of the kinetic read to the Einstein cubic read, i.e. in G·w;
- **(c)** compound errors (2⁴ in K₅, 2⁶ in ħ, 2¹² in 𝒯).

For (a) I found a specific inconsistency in the files (§5). For (b) and (c) I found none. These reads come from Gate A2 and π0 stages 6–8, which carry their own controls: the Einstein row, the t₀ pole, and B's independent rederivation from the release numbers. I did not re-derive those reads.

## 5. The location: stripped couplings combined with the unit-speed trace and ħ_str

1. **The trace frame** (derived, reading). REPORT-pi0-integral derives formula (1) from Q = ∂̄ + d_ℝ + Q_hol and Q_GF = ∂̄* + d_ℝ*. It uses Gaussian edge forms in u = Δz̄/(2T) and w = Δs/(2√T), normalised by du/(2πi) and dw/√π "to give the identity on a tree edge". REPORT-pi0-T writes K_ε = e^{−r²/2ε}dz̄/(4πiε) with ∂̄P = K_ε − K_L and ∫K∧dz = 1 ("the normalized flat Dolbeault trace"). In this frame the free differential has unit speed. Formula (1) holds for couplings G, J, W defined per unit volume of this frame.
2. **The stage-6 frame** (derived, reading). Stage 6 defines the spectator generators by D(k) = Σ k_j E_j. That is the unit-speed frame of the same free twisted differential. In it the six stripping charges q₀…q₅ of Gate A2 (12) have speeds ±1/2, so v = −1/64. Stage 6 calls the coefficient in this frame "per unit spectator volume": W = −1/128 (`free_top_bridge.py` prints "unit-volume pairing −1/128, stripped pairing 1/2"). It also says that these speeds "convert the local free trace".
3. **The conversion** (reported). CONVENTIONS-units.md takes S_str = H·S_R with H = 16 and ħ_R = ħ_str/H, using the stripped values W = 1/2, G = −1/8, U = 1/8. RESPONSE-013 and A's RESPONSE-025 multiply the package sum by ħ_str²·(2πi)⁻¹⁰/243·G⁷U⁵W⁻¹³ with the stripped values. B's BTW-CHECK-B obtains |ħ_eff| = ħ/8 from the stripped release numbers. **No v appears in any loop parameter.**
4. **Consequence** (proved, given 1–3). The physical action restricted to twisted fields, as a form integral in the trace's frame, has couplings v × (stripped). The stripped functional S_str/v is not the action that multiplies 1/ħ_str. Using it with ħ_str amounts to a per-loop rescaling η = 1/v = −64 of the loop parameter. That is the case "a real nonzero per-loop rescaling η would multiply the magnitude by η²" that π0 itself named as open in REPORT-pi0-T. At two loops η² = v⁻² = 4096. The correct target is c = 72·v² = 9/512. Two equivalent ways to fix the chain: use the couplings per unit spectator volume, or keep the stripped couplings with ħ_s = ħ_str/v.
5. **Check** (checked, heuristic as to ℚ): 9/512 ≡ 40501245 (mod 67108859), which is S3's c. Since v² > 0, the sign of Addendum 04 (+) is unchanged and agrees with S3.

**Premise (λ = 1).** Steps 1 and 2 identify the two frames because both are defined as the unit-speed frame of the free twisted differential. Gate A2 §5 uses e_i·f_j = δ_ij. The trace's Gaussian exp(−|Δz|²/2T − Δs²/4T) is the heat kernel of the corresponding flat Laplacian, consistent with e_i = ∂_{z̄_i}. But I did not recompute the identification. In general, if the trace frame has volume λ in stage-6 units, c_target = 72·(v/λ)².

**The deciding computation.** In the frame in which the free differential of formula (1) is exactly ∂̄ + d_ℝ (the frame of K_ε above), compute the anticommutators of the twisting charge with the six stripping charges of Gate A2 (12), i.e. their translation speeds. Equivalently, evaluate the physical CJS kinetic pairing on unit reduced inputs per unit volume of that frame. Speeds ±1/2 (pairing −1/128) mean λ = 1 and target 9/512. Speeds ±1 (pairing +1/2) mean the target stays 72 and the factor must be sought in (b) or (c) of §4. This is a free (tree-level, quadratic) computation in the existing π0 code (`free_top_bridge.py` together with the frame of `endpoint/trace_calibration.py`). It needs no loop integral.

## 6. The corrected conditional target, and what it does and does not mean

- **c_target = +9/512, b³_package = −9/512** (conditional on λ = 1 and on every condition of Addendum 04).
- With this target, S3 is the row "pass with c = target" of the pre-registration. **But** the corrected target was derived **after** S3 was read, by an auditor who knew S3's value. It cannot count as the pre-registered outcome. It should be confirmed by a derivation that does not use S3's value (agent A's parallel trace, and the computation of §5).
- Even then, the comparison uses the CPY value of α (external M-theory input). Under the project's rules it is a conditional prediction, not evidence. The evidence remains the 31 proportionality conditions.
- Not affected: the form result (proportionality), the sign analysis of Addenda 03 and 04, the open premises π0–π3, the link term N·r(K₂,link), hypothesis 7, and the identification of the physical CJS two-loop measure with the geometric trace (REPORT-pi0-T: open).

## 7. Not checked by me

- The physical reads κ_W = −1/4, E = −1/2, J = +1 and K_read = −8βκ (Gate A2 §§6–8, π0 stages 6–9). These enter c at high powers (§4).
- A possible convention in the ten real holomorphic directions (dz∧dz̄ = −2i dx∧dy against Lebesgue stripping of the physical action). If present, it would be another per-loop factor (2i)^{±5}, changing c by −2^{±10}. I found no explicit treatment in the files. The stripping convention "a holomorphic momentum delta of unit mass" appears to be applied on both sides, but I did not verify this. It is listed so that the decisive computation of §5 also fixes it: that computation measures the full trace frame.
- S3's residue itself (reported from RESPONSE-055; I did not rerun the readout).
- ħ_str = 2κ²ħ and the CPY chain beyond the arithmetic (reported or external).

## 8. Independence

I did not open agent A's `outbox/RESPONSE-054.md`, any file in `strategy/agent-A/pi3/` dated 25 Nov 13:27Z or later, or any controller comparison of the two. As an extra precaution I also did not open π0's `outbox/RESPONSE-048.md` to `RESPONSE-050.md` (13:37Z to 13:39Z, after S3 was read).

Files read: RESPONSE-055 (B); TWISTED-STATUS.md and its Addendum 01; PREREGISTRATION-S3.md and Addenda 01–04; package README, VERSION, VALIDATION, `i8theta.py`, `theta_kernel.c`; TWO-LOOP-PROOFS.md (theta section); π0's CONVENTIONS-units.md, RESPONSE-013, -016, REPORT-pi0-stage6, -stage7, REPORT-pi0-integral, REPORT-pi0-T, SIGNS-theta.md, `free_top_bridge.py` (lines 60–156); A's RESPONSE-025; B's BTW-CHECK-B.md; theta-tests README and COMPARISON; `I8/2-evidence/two-loop/gateA/GATE-A2.md` (§§ preamble, 5, 8, 9). Also read: STATEMENT-pi0.md (its first 40 lines); RESPONSE-015 (the target paragraph, lines 36–52); and searched π0 stages 8 and 9 for the loop units. Stage 8 gives K₅ = s_μ⁴s_γ/v·(…) = −βκ/4. Stage 9 gives U = s_γ³/v₋ = +1/8 and H = 16. Stage 9 also says: "a frozen S3 value … must also be matched in loop and coupling units". STATEMENT-pi0 lists "the absolute loop units" as open. No file I read inserts v into the loop parameter. Not read in full: π0 stages 8 and 9. `make_detector.py` is not in the package folder; it is in `stages/` and was not needed.

## Replay

`python3 -I audit_units.py` in this folder: exact rationals, under one second, one core. Output: `audit_units_out.json`. It checks the modular identities, the stripped chain (72), the per-unit-volume chain (9/512), c ∝ H², invariance under field rescalings, the sensitivity table, the five scalar periods, D/D_Z = 243, the mass of α_Γ, the heat-kernel normalisation and the CPY arithmetic.

---

## 9. FOLLOWUP-001 (25 Nov, 14:44Z to 14:58Z): the deciding computation, and where agent A's argument and mine part

### 9.1 Result

**λ = 1.** In the frame in which the two-loop trace (2πi)⁻¹⁰/243 is normalised, the six stripping charges of Gate A2 (12) have speeds **+1/2** (along t, charge q_Ω) and **−1/2** (along b_i, charges q_{ι_iΩ}). Their volume is |v| = **1/64**. Equivalently, the physical kinetic pairing per unit volume of that frame is W = v·(1/2) = **−1/128**, not +1/2. The target of the files is therefore off by v⁻² = 2¹², and **the corrected conditional target is c = +9/512** (≡ 40501245 mod p), which is S3's value. Label: checked by computation, and derived for the identification of the frame (9.2). Conditional on everything listed in §6.

### 9.2 The computation

**Which frame the trace uses** (derived, reading).
- π0's trace (REPORT-pi0-integral, REPORT-pi0-T) inverts the free differential Q = ∂̄ + d_ℝ + Q_hol of π0's twisted potential complex. Its frame has unit Fourier speed: ∂̄P = K_ε − K_L and ∫K∧dz = 1. Stage 2 says: "I kept the oriented holomorphic volume and unit Fourier derivative; no q or spinor rescaling was imported into τ."
- That complex is built with the SUSY ghost background r·1 (`twisted/pi0/README-insertion-map.md`: "background r·1 and r² = −2"). Its free spectator differential is therefore the code charge q₁ = r·Q₁ of the pure spinor 1, with unit Fourier speed: D(k) = Σ_j k_j E_j (stage 6).
- So the trace frame is the frame of the pure code charge with unit Fourier derivative. The stripping charges are the other six code charges q = rQ of N_vol (Gate A2 (12)).

**The measurement** (checked). `speeds_trace_frame.py` (new, mine) loads the release's own Clifford and charge primitives from `I8/2-evidence/two-loop/gateA/A2-clifford-lab.py`, read only, writing nothing there. It does not use π0's code (π0's driver needs python-flint, which is not installed here). For each of the six charges it computes r²·{Q_pure, Q_n} on a physical transverse three-form wave and reads off the coefficient of the wave:
- at the holomorphic momenta e_a, giving 0 for all six;
- at the antiholomorphic momenta f_a (derivative along b_a);
- at the real direction, through the null momentum t + e₁ − f₁/2 minus its e₁ and f₁ parts.

The result, exact:

| charge | b₁ | b₂ | b₃ | b₄ | b₅ | t |
|---|---|---|---|---|---|---|
| q_Ω | 0 | 0 | 0 | 0 | 0 | **+1/2** |
| q_{ι_iΩ} (i = 1…5) | −1/2 on b_i, else 0 | | | | | 0 |

|det| = 1/64. The release's own `edge_bridge()` gives the control value −1/2 for the pure charge with q_{ι₁Ω} (GATE-A2 §8: "anticommutator −1/2 times b(h)"). These speeds agree with π0 stage 6 (C₀ = +∂_t/2, C_i = −∂_{b_i}/2). The two computations do not share driver code.

**Consequence** (checked, `followup1_checks.py`).
- The couplings per unit volume of the trace frame are W = −1/128, G = +1/512, U = −1/512 and K₅ = +βκ/256. They give c = **+9/512**. The stripped couplings give 72.
- **Control of the convention.** Rescale only the six stripping charges by σ. A physical c cannot depend on σ.
  - The files' c changes by σ⁻¹²: for σ = 2 it becomes 9/512, and for σ = 1/3 it is multiplied by 3¹².
  - The c of the trace frame does not change.
- Hence the stripped chain is consistent only when the stripping charges have unit speed, i.e. λ = |v| = 1. They have speed 1/2.

### 9.3 Where A's argument (RESPONSE-054) and mine part

I read RESPONSE-054 only after FOLLOWUP-001 lifted the restriction. By then its first paragraph had a "Superseded" header added at 14:35Z. That header states A's new value (+9/512) and points to RESPONSE-056, which I did **not** open. The computation above is the one named in my first seal (bb6ca0e5…, 14:08Z). It does not use A's new answer.

**Common ground** (checked): the vertex units, the tensors, the Jacobian factor 3⁵, the factor 1/4, the five scalar periods, the stripped couplings G = U = −1/8 (four-creator units), G_θ = +1/8, w = 2, K₅ = βκ/4, and T = G⁴U⁴w⁷ = 2⁻¹⁷. A is also right that the conversion to released external fields multiplies **both** multipliers by 2⁻¹⁷ and keeps the ratio. That step is not where we differ.

**The step at which we part.** It is A's §2, the sentence "the effective loop parameter satisfies ħ_eff² = H²ħ_str² = ħ_str²/64". There A takes H² = G³Uw⁶ from the **stripped** couplings (Gate A2's four-creator units, which are N_vol-stripped). It thereby treats the stripped action as the action in the weight exp(S/ħ_str), and then applies the trace (2πi)⁻¹⁰/243, which belongs to the **unit-speed** frame. (A's §3 already notes that "a change to a physical pairing … requires a separate calibration". A's closing paragraph fixes the pairing "by the tree identity". The released tree edge ξ = 2 is itself computed with the five-charge complementary volume N′_h of Gate A2 §8, i.e. in stripped units. A tree identity is linear in the action normalisation, so it cannot detect this choice.)

**My step.** The action that multiplies 1/ħ_str, written in the frame of the trace, has couplings v × (stripped). This is stage 6 ("−1/128 per unit spectator volume, +1/2 per stripped unit"), and the computation above confirms the speeds. Then H² = G³Uw⁶ evaluated on those couplings is v⁻²·(1/64) = **64**, not 1/64 (checked). A's row 1 loop coefficient becomes 4·(−1)⁷·64·[−1/(2¹⁰·243)] = +1/(2²·243) instead of +1/(2¹⁴·243). With A's classical −1/(2¹¹·27) unchanged, c = 9/512 instead of 72 (checked).

In one line: **A normalises ħ against the stripped action (unit volume of the q-frame). I normalise it against the action per unit volume of the frame in which the trace was computed. The two frames differ by the six speeds 1/2, i.e. by v = −1/64, and the loop/tree ratio carries v⁻².**

### 9.4 What this still does not settle

- REPORT-pi0-T leaves open whether T_phys = T_geom, i.e. the identification of the geometric trace with the independently normalised physical CJS two-loop measure. If T_phys = η²·T_geom, both 72 and 9/512 move by η². My result settles the consistency of the conversion **given** T_phys = T_geom, which is the files' own premise.
- I have not checked that the absolute loop normalisation of the twisted model is independent of the background value of the SUSY ghost (r·1 here). All inputs above refer to the same background, so this does not affect the attribution. It is part of the open measure identification above.
- The corrected target was found after S3 was read. Every condition of §6 still applies: CPY α (external, not evidence), π0–π3, the link term, hypothesis 7, and the orientation.

Replay: `python3 -B speeds_trace_frame.py` (seconds; output `speeds_trace_frame_out.json`), then `python3 -I followup1_checks.py` (output `followup1_checks_out.json`).
