# REPORT-C-0010: the complete (5,1) sector of Ω∘Q¹⁷ has a nonzero t⁻⁵ coefficient (one prime). A counting rule explains every measured order and says the (6,0) sector can carry t⁻⁶. It does: the sub-sector E2(1,3) has a t⁻⁶ pole (one prime).

Track C, Claude worker, 21 Nov 2026, 00:38Z–04:15Z. Instruction: `inbox/INSTR-C-0010.md`. Notes: NOTE-C-0009-2a (supersedes NOTE-C-0009-2), NOTE-C-0010-1 (plan), NOTE-C-0010-2 (the t⁻⁶ pole; complete (5,1) nonzero, 02:57Z).

Labels:
- **Proved:** a complete argument.
- **Verified:** exact arithmetic mod 1048573 and 1200061.
- **One prime:** mod 1048573 only.
- Otherwise **conditional** or **heuristic**.

Fixture as in C9: generic λ̄ (seed 424242), A's cut, λ(t) = e₀ + t e₇, even Λ at V₀, slots A₆ = {1, …, 6}, 17 ε-insertions, det B from C0005's ω-slice (order 7). **All results are pointwise: one fixture, one λ̄, one normal direction.** No third-party PDF was used.

## Verdicts (first)

**C10.1 status: the complete Ω∘Q¹⁷ t⁻⁵ coefficient is not reached this session.**
- (4,2) contributes nothing to t⁻⁵ (C9).
- (5,1) is now complete at the first prime, and its t⁻⁵ coefficient is **nonzero: 176050**.
- (6,0) is classified and its order count done. One E2 vertex pair was computed exactly. The rest of (6,0) (1325 + 710 N/ω patterns) is open, so **no major-news claim**.

**C10.1(b): the (5,1) sector is complete at the first prime.**
- *(proved by enumeration)* **Scope correction.** The m = 5 sector has **no** N-type patterns: all 401 patterns use only b₀, b₁ₐ, loop R₀/R₁ and external R₀/R₁, since b₁N or R₂ would drop the normal-D capacity below 9. So the "N-type (5,1) patterns" of REPORT-C-0009 do not exist. (5,1) = E1Θ (275 patterns) + three surplus-D families, each with 10 loop D-rows:
  - S1: 5 b₀ + 5 R₁ (1 pattern);
  - S2: b₁ₐ + 4 b₀ + 4 R₁ + R₀ (25 patterns);
  - S3: 2 b₁ₐ + 3 b₀ + 3 R₁ + 2 R₀ (100 patterns).
- *(verified against the engine; one prime)* **One-defect factorization.**
  - With 33 D-rows for 32 π's, exactly one D-row (the defect) acts as the θ-derivation v·∂ on everything to its right and adds its own θ-row −½vᵀKθ.
  - The sum over defects is a single 33×33 determinant: STr = (−1)^INV det[(v_d ; w_d·v_d)], where w is the defect functional and INV counts D-rows before odd fields and Θ.
  - Checks:
    - the sign convention is unique (up to an identity) against the Wick–Pfaffian engine;
    - 12/12 random chains agree, all nonzero;
    - the b₁ₐ pair contractions (2-form for one pair, 4-form for two) agree with explicit expansion, 6/6 nonzero;
    - the fast defect functionals agree with the direct ones at all positions.
- **Results (one prime):**
  - surplus families S1 + S2 + S3: 90,720 terms per t-point. Ω_surplus is a polynomial of degree 15 with lowest power t², Ω₂ = 946953, **t⁻⁵ coefficient 59355**;
  - E1Θ (all five vertices, C9): t⁻⁵ coefficient 931878.
    - The C9 production code left Θ out of the inversion count. Its values carry a global factor −1 relative to the engine convention, which is used here.
  - **Complete (5,1): t⁻⁵ coefficient = 59355 − 931878 = 176050 mod 1048573 ≠ 0.** With the opposite relative sign it would be 991233, also nonzero.
  - No pole beyond t⁻⁵ in (5,1).
- **Controls:**
  - E1Θ at j = 1, strong control exact4: t⁻⁵ coefficient 0 (C9).
  - **Surplus families S1 + S2 + S3, exact4** (one prime): Ω_surplus is a polynomial of degree 14 with **lowest power t³** (Ω₃ = 816305). So **its t⁻⁵ coefficient is 0**, while t⁻⁴ is nonzero.
    - This is the same pattern as E1Θ(j = 1). Both computed parts of (5,1) pass the Q-exact test at t⁻⁵, and fail it at t⁻⁴.
    - So the t⁻⁵ coefficient is consistent with depending only on the class of Λ, sub-sector by sub-sector. Only one Q-exact Λ was tested.
  - Not done: exact4 for E1Θ at j = 0, 2, 3, 4 (≈ 28 min each), so the control of the complete (5,1) is incomplete.
- **Second prime:** not run this session. The surplus families take 33 min per prime, the five-vertex E1Θ sum 110 min.

**C10.1(c): the (6,0) sector. Classification, order count, and one exact sub-sector.**
- *(enumeration)* 2045 patterns:
  - 1335 N/ω-free:
    - E2 (two external R₁, no defect): 550;
    - one defect + one external R₁: 630;
    - two defects: 155.
  - 710 carry b₁N/R₂/ω. These need the N-action machinery and the ω-propagators from the regulator's N N̄ Gaussian, which are not built.
- *(one prime)* **Order count of E2** (vertex pair (1,3); 39,600 terms per t-point):
  - the full S-side sum is **t⁻³**, and every sampled nonzero term is t⁻³ (165 of 330; the other 165 vanish identically);
  - normalized −10, so with the legs at t⁴, **a t⁻⁶ pole is allowed in (6,0)**;
  - the bilinear θ-factor of E2 has rank 8.
- *(one prime)* **E2(1,3) exactly:** Ω_E2(1,3)(t) is a polynomial of degree 15 (verified) with **lowest power t¹**. So **Ω_E2/det B = 683799·t⁻⁶ + 36477·t⁻⁵ + 173374·t⁻⁴ + …**
  - The t⁻⁶ pole predicted by the order count is really there in this sub-sector, and the sub-sector also contributes to t⁻⁵.
  - Cost: 8 rank-one S-side evaluations per t-point, ≈ 3.5 min per t-point, 21 points.
- **Forecast for the rest of (6,0) at one prime, with the present code:**
  - all 10 E2 pairs: ≈ 75 min each, ≈ 12.5 h;
  - one-defect + E1 (630 patterns × 720 assignments, θ-factor linear in two vectors): ≈ 6–8 h;
  - two defects (155 patterns; needs a two-row extension of the defect determinant): ≈ 3 h plus about 1 h to build;
  - the N/ω part: about 3–4 h to build, then a cost comparable to the above.
  - **Total ≈ 1–1.5 CPU-days, above the gate,** so not started.
  - **Proposed reduction:** reuse the cofactors across the slot assignments. The determinant is linear in the one column that depends on the external vertex or the Θ slot, which gives about 5–6× fewer determinants and brings the N/ω-free part under 1 CPU-day.

**C10.3 (structural): the order counting comes from a rank 9 → 6 degeneracy.**
- *(verified)* The normal measurement v ↦ (λγ^a v)_a has rank 9 at a generic point of the line and **rank 6 at the Cartan point**. This corrects the "9 → 5" of the C9 draft.
- *(verified)* Measured in an O(1) basis of the normal space, it degenerates to order d = 3.
- *(verified)* Orders of the measured blocks: λγ^a·b₀ = O(t⁰) and λγ^a·(R₁ column) = O(t⁻¹).
- *(heuristic Fierz argument)* All λγ^{[0,1,3,4]}λ vanish (antisymmetry or purity), so only L = λγ^{[2]}λ ~ t survives, and it cancels one η⁻¹.
- **Counting rule:** normalized order = −d + Σ(measured columns) + Σ(coefficients) + Σ(raw field/defect D-vectors), with
  - measured columns: b₀ 0, R₁ −1, b₁ₐ pair 0;
  - coefficients: loop R₀ −1, external R₀ 0;
  - raw field or defect D-vectors: external R₁ −1, b₀ defect −1, R₁ defect −2.
- It reproduces every measured order:
  - m = 4 class (i): −3 + 0 − 4 − 1 = −8;
  - class (ii): −3 + 0 + 0 − 3 − 2 = −8;
  - E1: −9;
  - S1: −9;
  - E2: −10.
- *(heuristic, consistent with all data)* **Every integrand r costs exactly one power of t.** So the sector (m, n_Θ) of Ω∘Q^{23−K} gives Ω/det B ≥ t^{−m}. t⁻⁵ first appears at m = 5 (Q¹⁷), and higher sectors allow stronger poles: t⁻⁶ in (6,0), up to t^{−m} in Q^{15}, …, unless sums cancel.
- **Consequence for C10.2:** if a pole stronger than t⁻⁵ survives, the meaning of "the t⁻⁵ coefficient" as the defect input needs checking. A residue ∮dt picks one Laurent order exactly, but the radial and fibre integrals of −∫J(Ω) must be re-derived for stronger poles. This is part of the draft below.

**C10.2 (meaning).**
- (i) Class dependence: Q-exact Λ (exact4) gives t⁻⁵ = 0 in E1Θ(j = 1) and in the complete surplus family, but not at t⁻⁴. This is consistent with a class-dependent t⁻⁵ coefficient; one Q-exact Λ, one prime.
- (ii) λ̄: E1Θ(j = 1) is nonzero for a second λ̄ (C9). The normal-direction dependence of the t⁻⁵ coefficient was not run.
- (iii) Why exact Λ kills t⁻⁵: not proved.

**C10.4 (det B normalization):** not done.

## Next-instruction draft (INSTR-C-0011)
> **C11.1 (priority, meaning before more numbers): which Laurent data does admissibility need?**
> - Re-derive, from A0016's residue formula and the CK measure, how −∫J(Ω) uses the pointwise Laurent expansion when the integrand has poles of order > 5 along the normal line. This must cover the holomorphic fixed-λ̄ setting used here and the λ̄ = λ* setting, the radial and fibre measure, and whether t^{−m} with m > 5 contributes or integrates to zero.
> - Decide whether the target is the t⁻⁵ coefficient, the full principal part, or an integrated combination.
> - If the residue only ever picks t⁻⁵ (e.g. ∮dt after a t⁴ measure), say so with a proof; then the t⁻⁶ pole is harmless and C11.2 proceeds.
>
> **C11.2 (complete Ω∘Q¹⁷, after C11.1): first speed up the code, then compute.**
> - Implement cofactor reuse across slot assignments, since the determinant is linear in the one column that depends on the external vertex or Θ slot. Target ≥ 5× speed-up.
> - Then the N/ω-free part of (6,0): E2 all 10 pairs, one defect + E1 (630 patterns), two defects (155 patterns; two-row extension of the defect determinant).
> - Then the N/ω part (710 patterns): N-actions and ω-propagators from the regulator's N N̄ Gaussian. Build and validate against the engine first.
> - Gate: ≤ 1 CPU-day after the speed-up, otherwise report the forecast.
> - Deliverable: the complete t⁻⁵ coefficient, and the t⁻⁶ coefficient, of Ω∘Q¹⁷ at one prime.
>
> **C11.3 (controls, verification).** exact4 for E1Θ at j = 0, 2, 3, 4 and for E2. The second prime for the surplus families and for the E1Θ sum.
>
> **C11.4 (structural).** Prove the counting rule: normalized order −(m + 4) for the S-side of sector m. Use the rank 9 → 6 degeneracy of λγ^a· (d = 3) and the Fierz reduction to L = λγ^{[2]}λ. Decide whether any cancellation mechanism can bound the pole order of the full sector sums.

## Reproduction and hashes
Run from `two-loop-C/work/` (prime via `P20` and `C6_PRIME` as before). Modules: C0002–C0009 in `work/`.

| command | output | runtime |
|---|---|---|
| `python C0010_defect.py` | `C0010-defect-fit.json`: sign convention of the one-defect formula fitted against the engine (6 cases) | 15 s |
| `python C0010_defect_check.py` | `C0010-defect-check.json`: single-determinant form = defect sum = engine (6 new cases, all nonzero) | 1 min |
| `python C0010_surplus.py P checkpairs` | `C0010-pairs-check.json`: 2-form and 4-form pair contractions = explicit expansion | 10 s |
| `python C0010_fastcheck.py` | `C0010-fastcheck.json`: fast = direct defect functionals | 1 min |
| `NS_PTS=18 python C0010_surplus.py P` (env `MODE`, `FAMS`) | `C0010-surplus-S1-S2-S3[-exact4].json`: Ω_surplus polynomial, t⁻⁵ coefficient | 33 min (exact4 ≈ 100 min) |
| `python C0010_normal.py` | `C0010-normal.json`: rank 9 → 6, d = 3, block measurement orders | 1 min |
| `JPAIR=1,3 python C0010_e2orders.py` | `C0010-e2orders-j13.json`: E2 S-side orders (t⁻³) | 15 min |
| `python C0010_e2rank.py` | `C0010-e2rank.json`: rank of the bilinear θ-factor (8) | 1 min |
| `JPAIR=1,3 NS_PTS=18 python C0010_e2exact.py` | `C0010-e2exact-j13.json`: Ω_E2(1,3) polynomial; t⁻⁶ and t⁻⁵ coefficients | ≈ 75 min |

Hashes (SHA-256) are in `work/C0010-manifest.json` (18 files; the manifest's own SHA-256 is 5ab1de6a64f5185c1bc65ce2f9a1e4be7b67be3bc5929d1145b8e1802b3ca2d0). They were checked on the device.
