# REPORT-C-0004: complete b-ghost (CK 1212.5175 eq. 2.30) and T verified; Karlsson's b₃ (4.4a) fails; tree corners residue-free; the one-loop cut integrand is not built

Track C, Claude worker, 20 Nov 2026, 11:10Z–12:45Z. Instruction: `inbox/INSTR-C-0004.md`. Interim notes:
- NOTE-C-0004-1: plan.
- NOTE-C-0004-2: C4.1, interim.
- NOTE-C-0004-3: pole orders and the cut-integrand formulation.

Labels:
- **Proved:** an exact certificate, or a complete argument under the stated premises.
- **Verified:** exact arithmetic mod two 20-bit primes at generic points from the Spin(11) sampler, with random r ∈ R_λ̄ and random momenta.
- Otherwise **conditional** or **heuristic**.

**Sources.** The PDFs placed by Urs were used for reading only (pages, SHA-256):
- 1001.0112v1: 14 pp, da008f69…05826
- 1212.5175v2: 53 pp, a9b623d1…bc06 (eq. 2.30, footnote 12, App. C eq. C.13)
- 1412.5983v3: 28 pp, 3a0ead04…3343

Only equation numbers and short fragments appear in the deliverables.

## Verdicts (first)

**C4.1 (b and T): a complete b-ghost is verified, namely Cederwall–Karlsson's (1212.5175 eq. 2.30); Karlsson's b₃ as transcribed from 1412.5983 eq. 4.4a fails; T verified; the HS representatives are not in Siegel gauge.**
1. *(verified)* **The complete CK b-ghost, b = b₀ + b₁ + b₂ + b₃ (1212.5175 eq. 2.30), satisfies {Q, b} = □ at r¹, r², r³ and r⁴** (`C0004_ckb1.py`, `C0004_ckb.py`, `C0004_ckbW.py`).
   - Method: b₀ fixed; b₁ as printed; each of the five printed b₂ terms and the two printed b₃ terms carries a free scalar. The r² and r³ identities have a **unique** solution (rank 7 of 8 columns, two points).
   - b₁: the printed 2/7 is forced. The N-part relative to (DγD) is half the printed −24, the same factor 2 as in Karlsson's b₁ (consistent with N^{ij} = ½(λγ^{ij}ω) in CK's units).
   - b₂: the solution reproduces the printed relative weights 1, 2/7, 9/7, 1/3, −3 in magnitude. The two terms with a rank-2 (ωγ^{(2)}D) bilinear come out with the opposite sign, which is one bilinear sign convention.
   - b₃: U₂/U₁ = 9 in magnitude (printed −9; the same rank-2 convention sign).
   - Inter-order normalizations: with my L^{(p)} (antisymmetrization without the 1/(p+1)! weight), printed = mine × (p+1)!/2, so b₂ gives 1/6 × 3 = 1/2 and b₃ gives 1/18 × 12 = 2/3 (sign of b₃ conventional). Every printed number in (2.30) is accounted for.
   - r⁴: {s, b₃} = 0 holds term by term.
   - **Gauge invariance** (ω → ω + Λ_a(γ^aλ)): each printed b₂ term separately is not gauge invariant, but the printed combination is (all ω-slots tangent to the cone at generic points), and **gauge invariance alone forces the printed b₂ ratios** (one-dimensional solution space). b₃ is gauge invariant.
   - With CK's gauge-invariant derivative W = P^tω (App. C, P projecting onto T_λ along span{γ_aλ̄}), r² and r³ hold with the same coefficients. At r³ the s-derivative of P(λ̄) is included.
   - CK's b₁ differs from Karlsson's b₁ by a q-closed operator; both satisfy r¹ with the same b₀.
2. *(verified)* **Karlsson's b₀, b₁, b₂ (1412.5983 eq. 4.4a)** (`C0004_bghost.py`).
   - Method: each printed piece is implemented with a free scalar. The r¹ and r² parts of {Q,b} = □ (Q = λD + r∂_λ̄) then have a **unique** solution.
   - That solution reproduces the printed internal coefficients exactly: in b₁, 2 and ±2/3; in b₂, −12 and −2/3.
   - b₀ satisfies {q, b₀} = −½□ with BSG's D, i.e. ∓□ with {D,D} = −2γ∂.
   - The s-machinery reproduces Karlsson's (4.3) exactly for p = 1, 2.
   - This corrects C0003's "b₂ not in the N-span", which came from a bookkeeping error in `C0003_bghost_r2.py`, now superseded.
3. *(verified, negative; the span search mod one prime)* **Karlsson's b₃ as printed fails, and Karlsson's b₀–b₂ have no completion in a large covariant span.**
   - The r³ part, {q, b₃} + {s, b₂} = 0, has no solution for any coefficients of the two printed pieces. Both the D·N part and the first-order part fail; {s, b₃} = 0 at r⁴ fails as well.
   - Joint search (`C0004_bsearch.py`, 742 columns, two points):
     - Karlsson's b₁ pieces (r¹ ratios imposed) and b₂ pieces;
     - 99 covariant D·N classes as q-closed b₂ additions (η⁻³L^{(2)} × λ-bilinear × (λγ^{(k)}D), k ≤ 3, × N^{ij} or N);
     - 636 covariant b₃ classes (η⁻⁴L^{(3)} × λ⁴ × {N,N}, N^{ij} or N).

     Rank 295, null space 447, **no null vector with b₁ ≠ 0**. So there is no b₃ in this span compatible with Karlsson's b₀–b₂.
   - Not covered: k = 4, 5 additions and q-closed b₁ additions. The question is moot for C4.2, since item 1 supplies a complete b.
4. *(verified; r² and r⁴ re-run at both primes)* **T (eq. 4.4c)** (`C0004_Tcheck.py`).
   - With R in its C0003 normalization (R₀, R₁, K₁, K₂) = (1, −1, 4/3, −8/9), the identity (λγ_abλ)R^aR^b = −3{Q,T} holds at **r³ and r⁴ with the same constant**, on every spinor component and at every point. At r² both sides vanish.
   - Hence (λγ_abλ)[R^a,R^b] = −6{Q,T} in my units. CK's 3 and Cederwall's 3/2 differ by conventions.
5. *(verified)* **bψ_on-shell = 0 fails for the C0003 (Harnad–Shnider gauge) representatives.** b₀U ≠ 0 at θ³ and θ⁵. A cut-line comparison must therefore use Siegel-gauge representatives (now constructible with the verified b of item 1), or track the Q-exact difference.

**C4.2 (cut integrand): not built. (c) The formulation is reduced to one missing tool.** The one-loop CK amplitude is a superspace functional trace STr(G𝒱₁⋯G𝒱₅), with G = bδ/□. The δ-functions make it ultralocal, and the coincident-point kernel becomes the integral of a symbol over CK's loop variables (p^I, D^I, N^I, N̄^I, S^I), with the measures and regulator (3.9)–(3.13). In 1212.5175 §3.4's words, "loop operators act in all directions": the symbol is the ⋆-product of the operator symbols, with each loop operator's derivatives also acting on the coefficients to its right and on the external superfields.

What is in hand:
- exact external representatives (C0003);
- an exact, complete, gauge-invariant b (CK's b₀–b₃), plus R and T, as coefficient tensors with verified normalizations (C4.1);
- the D^I and θ/r saturation lemmas (C0003), which reduce the Berezin integrals to 9-forms on explicit vectors;
- exact pole orders (item C4.3).

What is missing is a ⋆-product engine for operators with (λ, λ̄, r, θ)-dependent coefficients. My previous estimate (0.7 day for this step) was too low. Its control also needs the tree-corner normalizations: the physical-projection trace must reproduce C0001's 403701760 up to normalization.

**C4.3 (Cartan residue): not reached. Exact partial results:**
1. *(verified)* **Exact Cartan-normal pole orders of the verified operators** (`C0004_poles.py`), on A's line λ = e₀ + te₇, λ̄ = e₃₁ + e₂₄, where η = 32t:

   | operator | pole order |
   |---|---|
   | b₀ | 1 |
   | b₁ₐ | 2 |
   | b₁b, b₁c, b₁c′ | 1 |
   | b₂ | 2 |
   | R₀ | 1 |
   | R₁ | 2 |
   | R₂ | 2 |
   | T | 3 |
   | B = (λγ_abλ) | simple zero |
   | CK b₁, b₂, b₃ (eq. 2.30, solved coefficients) | 2 each |

   This matches the C0002 table. The CK rows come from `python C0004_poles.py ck` (`C0004-poles-ck.json`).
2. *(proved, conditional on C1's residue formula: t⁻⁵ against t⁴dt after the angular fibre)* **Tree corners carry no Cartan residue.** A single vertex B R R has pole at most 3 < 5. So the E₀ Ward defect of every tree-level 3-point word vanishes, and the 3-point Ward identity holds under E₀.
3. A one-loop residue needs several singular operators at the same point. On the pentagon cut the pole is at most 25 (five propagators with b of pole ≤ 2, five vertices of pole ≤ 3). The residue is therefore the t⁻⁵ coefficient of a series starting at t⁻²⁵ (20 Taylor orders), and counting cannot decide it. **No number per gauge-parameter placement yet.**

## What remains, and an updated estimate
- **Siegel-gauge external representatives** (bψ = 0 with CK's b on the five cut lines), or Q-exact tracking: ≈ 0.3 day.
- **⋆-engine and pointwise cut integrand**, with saturation lemmas and the physical-projection control: ≈ 2 researcher-days.
- **Laurent extraction on normal lines, angular moments (A0016), −∫J(Ω) and Tr_rel J(Ω)** for five placements: ≈ 1 day.
- **Total ≈ 3–3.5 researcher-days**, revised up from 2.5–3 because of the ⋆-engine.

## Next instruction I would give myself (INSTR-C-0005 draft)
> **C5.1 (Siegel gauge).** With CK's verified b (C4.1 item 1), construct exact Siegel-gauge representatives Ψ = U + QΛ with bΨ = 0 for the five external states on the rank-one cycle; or prove that the Q-exact difference drops out of the maximal cut. Verify by direct evaluation.
> **C5.2 (⋆-engine).**
> - Implement the symbol calculus for one-loop CK traces: operators Σ c(λ, λ̄, r, θ)·{D, ∂, N}-monomials, with ⋆-composition and loop shifts D → D + D^I, ∂ → ∂ + p^I, N → N + N^I.
> - Add the CK loop measure and regulator (1212.5175 (3.10)–(3.13)) and the reduction lemmas.
> - Calibrate on: (i) vanishing of bubbles and triangles (9 D^I per loop); (ii) the physical-projection control on the rank-one cycle (C0001: 403701760 up to normalization), using Siegel-gauge representatives or tracked Q-exact shifts.
> **C5.3 (residue).** Evaluate the Ward-word cut integrand on A's normal lines. Extract the t-Laurent coefficients exactly (pole ≤ 25). Then compute −∫J(Ω) and Tr_rel J(Ω) per gauge-parameter placement.

## Reproduction and hashes
All commands run from `two-loop-C/work/`. They use the C0003 modules and A's modules read-only. Environment: cloud sandbox, Python 3.13, numpy 2.5.3, python-flint 0.9.0. Use `P20=1048571` for the second prime.

| command | output | runtime |
|---|---|---|
| `python C0004_bghost.py` | `C0004-bghost.json` (`-p2` for the second prime) | 12 s |
| `python C0004_Tcheck.py` | `C0004-Tcheck.json` (`-p2`): r³ | 25 s |
| `python C0004_Tcheck.py r2r4` | `C0004-Tcheck-r2r4.json` (`-p2`): r² and r⁴ | about 10 min |
| `python C0004_poles.py` | `C0004-poles.json` (`-p2`) | 25 s |
| `python C0004_poles.py ck` | `C0004-poles-ck.json` (`-p2`): CK b₁, b₂, b₃ | 1–2 min |
| `python C0004_bsearch.py SEED`, then `python C0004_bsearch.py solve 1 2` | `C0004-bsearch-SEED.npz` (column caches), `C0004-bsearch.json` | about 40 min per seed (two in parallel), solve < 1 s |
| `python C0004_ckb1.py` | `C0004-ckb1.json` (`-p2`): CK b₁ at r¹ | 5 s |
| `python C0004_ckb.py 1 2`, then `python C0004_ckb.py r4` | `C0004-ckb.json` (`-p2`): CK b at r²–r³, then tangency and r⁴ | 15 s, then about 3 min |
| `python C0004_ckbW.py` | `C0004-ckbW.json` (`-p2`): gauge invariance; r², r³ with W = P^tω | 20 s |
| `C0004_b3search.py` | helper module for `C0004_bsearch.py` | — |

The manifest `work/C0004-manifest.json` has SHA-256 8dbba879b7164d7c0f667da710dbc7eedcd3198771a8bc4366760cd47d0cf771.

| file | SHA-256 |
|---|---|
| `C0004_bghost.py` | c51d38b42865cdfe4581fba9974bb0e171fd95d6f0e84ce786bcd5220e3f131f |
| `C0004-bghost.json` | 9a1c2e9f4f801488c90f4df6c79b0361a3ed4b5c5550233af85f8ac7eed8a470 |
| `C0004-bghost-p2.json` | 597ad92f8a698e514badb5e9e557814dd38d385a616df0f71e405c81071c05a5 |
| `C0004_Tcheck.py` | 00b37ebf8293d0f23b5c3503eb3b214970e4157dfc71f34d6f879c8e009dd8bc |
| `C0004-Tcheck.json` | c008b0af002274e26e5d7064da46a724100ebe8f815ddad538498bb5655b7e89 |
| `C0004-Tcheck-p2.json` | e5199b2eb3e281b0f9877b015f8eb66bb5bb742271460dfc4ba8e8bed0b9b167 |
| `C0004-Tcheck-r2r4.json` | 15f5b7e10206a0b469691769f9a66ce65a22615a71e7c6ada727b7afa33f92e7 |
| `C0004-Tcheck-r2r4-p2.json` | 96d7a708afc1def4df2c495bbdc79dc70067b729e277f82530569cda2f5405ff |
| `C0004_poles.py` | 03af338d4c36478e81f0106ab26a2019d85f166eeb3b2eb1b096e46d0ac524c2 |
| `C0004-poles.json` | f43b6a376de8a6f0b317164306806ab3eeec3445b4112137cc698220ef7c5c4b |
| `C0004-poles-p2.json` | 28c0d369b54b249111a1a2c689437ce4d3f17d1eccbad0d923589835c7aa11d7 |
| `C0004-poles-ck.json` | d6526580cf04d6239d17adf881704ef871142ff087b8c2d6fb6efbc72e0d9de5 |
| `C0004-poles-ck-p2.json` | c054eebe16bae8d62261fd57d0e171065ef295a2c704a8fb698acebd8d8d3ca0 |
| `C0004_b3search.py` | 1a9404788f3728792d03815ab7510afb04cedac817dc9489fbd1f311c20d28ce |
| `C0004_bsearch.py` | 49aa32a2ec414f248c192618fa6a6a3c92b34187740e8a98ca2e68176f2b1825 |
| `C0004-bsearch-1.npz` | dfcf7f74e3f7b695e5a69d34f03a5a9dae6ce881a958fa7a2c7b77f7b3bb2afc |
| `C0004-bsearch-2.npz` | 97d6b093692faf1909649d77ddac5e0b12cf2566a70ca392b6c6286637639dec |
| `C0004-bsearch.json` | 895ff33d5ead0d25d277809f18181eb188ce1b319a655f346345c05f06ade099 |
| `C0004_ckb1.py` | 370df5eb8ff59a3bbfb6e73579cbe3172b5f502c4fe5e3ba62d278897bd3a428 |
| `C0004-ckb1.json` | 0268f6847b3f7c26d4df61b1313f9cbef84f965534e7a724f2bcf955fe9048e1 |
| `C0004-ckb1-p2.json` | f597c760c5e5d102378e945c7d6315a3f90d3940ee4a0e904dd0960a12cb983e |
| `C0004_ckb.py` | de64b81f47b1f8f91a70a0902a957306b82110ac41dcbb8c8acee0adb80dd496 |
| `C0004-ckb.json` | 97b9d6800108d8b182206091d60af86d0d14b825230f96e60a628f52373ca206 |
| `C0004-ckb-p2.json` | 39e4ee049303d1971b48de7c29cb9ecb52aeccd4a88214014ef5d3196a03142f |
| `C0004_ckbW.py` | b6c53a24b2dac6267b59c30eec6c7e8bbb65203ad6e9332af726a8cd30b06c40 |
| `C0004-ckbW.json` | e4018fce90d339643ca3b750b4dcf6b0f189e21a03286490661e47e09bff421b |
| `C0004-ckbW-p2.json` | 0747946414649f8f042b13cf1e3a9057d3fcff1c67de9e2ec3bbfcfa5c428189 |

