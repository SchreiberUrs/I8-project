# REPORT-C-0013: CK's own smoothing (3.7) keeps b₀ and R₀ (and, at its bosonic level, R₁, b₁ and proxies of R₂, b₃) bounded and continuous at the Cartan locus and at the apex. This is sampled evidence for "CK-with-(3.7) is Ward-exact at ε > 0", not a proof. Still open: the exact b₂, b₃, R₂ (only proxies were tested), the fermionic-partner terms beyond first order and at r ≥ 1, and higher derivatives in words. The physical (7,1) order count: coordinate t̄-order 0 (a lower bound, one prime), so b = 0, and with it a nonzero E₀ datum at m = 7, is not excluded.

Track C, Claude worker, 21 Nov 2026, 11:17Z–14:45Z. Instruction: `inbox/INSTR-C-0013.md`. Notes:
- NOTE-C-0013-1 (plan and the C13.0 reading check);
- NOTE-C-0013-2 (the C13.1 verdict for b₀, R₀).

Labels:
- **Proved:** a complete argument.
- **Exact:** exact arithmetic mod 1048573.
- **Sampled:** floating point, Monte Carlo over the auxiliary variables.
- Otherwise **heuristic**.

PDFs read directly: 1212.5175v2, 1412.5983v3. Equation numbers and short fragments only.

## Verdicts (first)

**C13.0, the reading check. Confirmed, with two refinements and one ambiguity** (details in NOTE-C-0013-1).
- (a), (b), (c) are as Fable reads them.
- (d) (3.4), (3.6), (3.7) are as read. But CK write **iε** in (3.7). Whether the (λ, λ̄)-translation is real or complex depends on the normalization of ω, which the text does not fix. C13.1 treats both readings; the result does not depend on it.
- (e) Karlsson checked bb = 0 at r⁰ **and partly at r¹**, not at r⁰ only. Her footnote 17 says CK's statement on this ([30] = 1212.5175) is incorrect, i.e. she disowns CK's footnote 20. (4.11) rests on §3.1, which uses bb = 0.
- None of this changes Fable's verdict 1 or §4.3.

**C13.1: is b_ε bounded? For the r⁰ operators, and for R₁ and b₁ at the bosonic level: yes, sampled, at one fixture. Not decided for the full set.**
- **Bounded.** With the (3.7) smoothing (ε = 0.3), the coefficient functions stay bounded on the normal line λ(t) = e₀ + t e₇, λ̄ = −Cλ*, as t → 0:
  - **b₀ and R₀:** the bosonic average and the first fermionic-partner term (reading R);
  - **R₁ and the first term of b₁:** the bosonic average only;
  - **proxies of the most singular terms R₂ (η⁻³, two r) and b₃ (η⁻⁴, three r):** the bosonic average only. The proxies keep the singular structure and replace the ω-bilinears by fixed random tensors, so internal cancellations are not used: a conservative test.

  Unsmoothed, the same functions grow like t⁻¹ (b₀, R₀), |t|⁻³ (R₁, b₁), |t|⁻⁴ (R₂ proxy) and |t|⁻⁵ (b₃ proxy). Smoothed, they converge as t → 0 (0.24 ± 0.07 for b₀ at t ≤ 10⁻³, reading R, 600 samples). The table is below.
- **Continuous.** Along two normal lines through the same Cartan point, the limits agree to O(t). At the apex, smoothed b₀ and R₀ stay bounded where the unsmoothed ones grow like s⁻¹ and s⁻².
- **Differentiable** *(sampled)*. Around the Cartan point, (S(h e^{iφ}) − S(0))/h for the smoothed b₀ has only the e^{±iφ} harmonics. Their coefficients are h-independent (0.214 and 1.180 at h = 10⁻², 10⁻³, 10⁻⁴), and every other harmonic falls like h. So S = S(0) + a t + b t̄ + O(|t|²). The smoothed coefficient is differentiable at the Cartan point, with no t̄/t-type term. This answers the derivative worry for b₀ at first order.
- **Order in t and t̄:** for the smoothed b₀, R₀, R₁ and b₁, t⁰ t̄⁰. They are bounded and continuous, and b₀ is differentiable; no pole survives in either variable.
- **Exact and structural:**
  - *(exact)* (3.4) is the stated projector: idempotent, rank 23, the identity on T_λ, with 1 − P in span{γ_a f̄}.
  - *(exact)* The closed form (3.5) is not on the cone beyond first order. The translation is the flow of f·W.
  - *(proved)* The λ-translation of (3.7) is Q_aux-exact, f·W = {Q_aux, g·W} + g[Q_aux, W]. So (3.7) is not the bosonic average (3.2): its fermionic partners add a nilpotent drift −g ḡ ∂_f̄P of the same order.
  - *(proved)* That drift contributes at most 9 λ-derivatives, because (λγ^b) has rank 9.
- **Not covered:**
  1. the exact b₂, b₃, R₂ and the remaining terms of b₁ (only proxies, at the bosonic level);
  2. the fermionic partners at r¹ and higher (the ḡ-shift of r, the g-shift of θ);
  3. partner terms beyond the first;
  4. **derivatives of smoothed coefficients**, which the ω's of other operators produce in words. "Bounded operators" is not enough for B = 0 in words with ω's; one needs bounded derivatives too. For b₀ this is tested at first order (differentiable, above); higher derivatives and the other operators are untested.
  5. the exact auxiliary measure (the radial law is exact, the angular density a smooth stand-in).

  The strongest singularity is b₃ ~ η⁻⁴, about σ⁻⁴. With up to 9 partner derivatives that gives about σ⁻¹³, against real codimension 14 of the singular set in the auxiliary space: integrable by order count *(heuristic)*.
- **What it means (conditional on the uncovered items):** the "bounded" branch. CK-with-(3.7) would satisfy the Ward identities of this type at ε > 0 by construction (Fable §4.3). The E₀ data of tracks C and A then measure E₀ against CK's smoothing, and the CK question moves to the ε → 0 limit.

| sampled values (fixed random contractions) | t = 1 | t = 10⁻² | t = 10⁻⁴ | t = 10⁻⁶ |
|---|---|---|---|---|
| b₀ unsmoothed | 1.05 | 1.1·10² | 1.1·10⁴ | 1.1·10⁶ |
| b₀ bosonic, reading R (600) | 0.55 ± 0.04 | 0.24 ± 0.07 | 0.24 ± 0.07 | 0.24 ± 0.07 |
| b₀ bosonic, reading C (600) | 0.76 ± 0.44 | 0.57 ± 0.15 | 0.57 ± 0.16 | 0.57 ± 0.16 |
| b₀ first fermionic term, reading R (300) | 0.05 ± 0.03 | 0.18 ± 0.15 | 0.18 ± 0.16 | 0.18 ± 0.16 |
| R₁ unsmoothed (\|t\|⁻³) | 0.92 | 4.9·10⁵ | 4.9·10¹¹ | 4.9·10¹⁷ |
| R₁ bosonic, reading R (400) | 0.18 ± 0.03 | 1.37 ± 1.23 | 1.33 ± 1.13 | 1.33 ± 1.13 |
| b₁ first term, bosonic (400) | 0.05 ± 0.08 | 0.05 ± 1.9 | 0.35 ± 1.8 | 0.36 ± 1.8 |
| R₂ proxy unsmoothed (\|t\|⁻⁴) | 0.74 | 2.2·10⁷ | 2.2·10¹⁵ | 2.2·10²³ |
| R₂ proxy bosonic (600) | 0.10 ± 0.02 | 1.6 ± 0.7 | 1.6 ± 0.7 | 1.6 ± 0.7 |
| b₃ proxy unsmoothed (\|t\|⁻⁵) | 0.57 | 1.9·10⁹ | 1.9·10¹⁹ | 1.9·10²⁹ |
| b₃ proxy bosonic (600; heavy tail, maximum about 4·10³) | 0.03 ± 0.03 | 6.6 ± 7.4 | 6.9 ± 7.6 | 6.9 ± 7.6 |

The samples are the same at every t (common random numbers), so the stability in t is visible well below the sampling error.

**C13.2: the physical (7,1) order count.** **b = 0 is not excluded at m = 7. The parity-allowed (7,1) structure has coordinate t̄-order 0 (lower bound, one prime, t₀ = 5), the same as the parity-forbidden probe of C12.**
- **Construction.** E3Θ is the m = 4 skeleton with external R₁ at vertices 1, 2, 3, built with 14 ε, the pin and 7 operator slots, plus the regulator row Θ_c as an eighth slot summed over its position c. The r-sign is the permutation (assignment, B, c), as C0009_e1.omega with `theta_slot`. All 55 patterns are included.
  - The trilinear θ-integral is replaced by the shared generic stand-in (w·Θ_c) u₁⊗u₂⊗u₃. The physical θ-factor is a linear combination of such terms with the same structure for every pattern, so the measured order is a **lower bound** for the physical family.
- *(exact)* **The Θ-slot code is validated.** With six slots and the *actual* θ-vector ivec(t, j, [Θ_c]), the same chain code reproduces the physical E1Θ (C0009_e1theta.omega_theta) value for value: 4 of 4 checks at (s, t₀, vertex) = (3,5,1), (4,7,1), (5,5,2), (2,6,4).
- *(one prime)* **Denominator method, validated, to save points.** All chain values on the pinned contour share the slot basis K(s) and F(s).
  - *Validation on E1Θ:* the s-denominator of a single skeleton pattern equals that of the full family exactly. Using it, G·D is a polynomial, and 13 of the 22 points recover the known flat order −4 (degree 7, verified on 5 points).
  - *For E3Θ:* the single pattern has degree 9/9, flat order −6, and D(s) = s⁶(1 + …). D(s) is **identical at t₀ = 5 and 7**, which is the double-Laurent check for the denominator.
- *(one prime)* **Result.** Full E3Θ at t₀ = 5, s = 1…14: N(s) = G(s)·D(s) is a polynomial of degree 9, fitted on 10 points and verified on the other 4, with order 0 at s = 0. So the **flat order is −6 and the coordinate order 0**. This equals the C12 probe and the single pattern; the pattern m = 4…7 → coordinate 3, 2, 1, 0 continues into the physical channel.
- **Interpretation.**
  - Every specialization, in particular the physical θ-factor, has coordinate order ≥ 0. Since the generic one is exactly 0, **the count allows a nonzero E₀ datum [t⁻⁵ t̄⁰]G at m = 7**. It is not shown to be nonzero, because the physical combination could cancel.
  - Together with C13.1, a nonzero physical m = 7 datum would, in the bounded branch, measure E₀ against CK's smoothing, not a breaking of CK.
- **Cost.** About 20 min per s-point per process (55 patterns × 8 positions of Θ × 7! assignments), so ≈ 5 CPU-h for the 14 points at t₀ = 5.
- **Not done:**
  - the full fit at t₀ = 7 (only the single-pattern denominator was checked there);
  - the second prime;
  - the other vertex triples.


**Housekeeping.**
- Vertex placement: all C words use V(Ψ)φ = (λγ_abλ)(R^aΨ)(R^bφ). That is one placement of the symmetrized vertex (Fable O5), recorded.
- L7 (ρ- and k-independence) is added to the control list for the first extracted coefficient. None was extracted in C13.

**For tracks D and E.**
- Karlsson's footnote 17 disowns CK's footnote 20 (whether two b's on one line with loop momenta give zero). The UV counts of CK §3.4.2 and Karlsson (4.11) rest on bb = 0, which she checked only at r⁰ and partly at r¹ (E).
- C13.1 bears on the b-ghost choice O10 of Fable's list (D): CK's smoothing behaves as a bounded change of b at r⁰ in this test.

## Next-instruction draft (INSTR-C-0014)
> **C14.1 (closing C13.1, ≈ 3 h, priority).** The sampled verdict "bounded" for CK-with-(3.7), completed.
> - (a) The full fermionic-partner sum for b₀ and R₀. That is all orders (≤ 9), as the exact Berezin integral of the nilpotent drift over the constrained g, ḡ (23 + 23), sampled over f.
> - (b) The partner terms at r¹: the ḡ-shift of r and the g-shift of θ, for R₁ and b₁.
> - (c) The exact b₂, b₃, R₂ of CK (2.30) and Karlsson (C.1), not proxies, at the bosonic level.
> - (d) Second λ-derivatives of the smoothed coefficients at the Cartan point (the harmonic test at second order), since b₃ carries ωω.
> - (e) Fix the sign and normalization of the fermionic contraction and the exact auxiliary measure (the holomorphic volume of the f-cone), so that smoothed values can be compared quantitatively and not only bounded.
> - Post a NOTE with the verdict at once. If any item is unbounded or non-integrable, (3.7) does not define the amplitude; E₀ (or E_c) is then the definition, and C13.2/C14.3 become the test.
>
> **C14.2 (only if C14.1 confirms "bounded"; scoping, ≈ 1 h).** The ε → 0 question.
> - Write down the K-words that interpolate b → b_ε (Fable L1/L6) for the pentagon.
> - Price their E₀ boundary value at m ≤ 7 with the C12/C13 machinery, and state which ε-dependence a nonzero value would carry. No run above the gate.
>
> **C14.3 (C13.2 continuation, second process).** E3Θ at t₀ = 7 by the denominator method: 14 points at about 20 min each, two processes, ≈ 2.5 h. Then the other vertex triples by order count, if the controller wants the (7,1) count closed before any datum.
>
> **Not now:** the m = 7 datum. The Grassmann-determinant engine (C12 draft) stays priced: about 2000 CPU-h brute force; the gain is not measured.

## Reproduction and hashes
Run from `two-loop-C/work/`; the prime is set by the environment variable `P20`.

| command | output | runtime |
|---|---|---|
| `python C0013_ck37.py` | `C0013-ck37-transcription.json`: (3.4) and (3.5) checks, exact | 10 s |
| `NSAMP=600 READING=R python C0013_ck37_num.py` (and `READING=C`) | `C0013-ck37-num-R.json`, `-C.json`: bosonic b₀, R₀ | 2, 3 min |
| `NSAMP=300 python C0013_ck37_ferm.py` | `C0013-ck37-ferm.json`: first fermionic-partner term | 4 min |
| `NSAMP=500 python C0013_ck37_tests.py` | `C0013-ck37-tests.json`: winding test (reading C), two-line continuity, apex | 2 min |
| `python C0013_ck37_r1.py` | `C0013-ck37-r1.json`: bosonic R₁ and b₁ (first term) | 2 min |
| `NSAMP=600 python C0013_ck37_b3.py` | `C0013-ck37-b3.json`: bosonic R₂ and b₃ proxies | 1 min |
| `NSAMP=300 python C0013_ck37_smooth.py` | `C0013-ck37-smooth.json`: harmonics of the smoothed b₀ around the Cartan point | 6 min |
| `python C0013_e3theta.py 0 validate` | `C0013-e3theta-validate.json`: Θ-slot code = physical E1Θ, 4/4 values | 4 min |
| `PATSUB=0 SLIST=1..30 T0=5 OUTSUF=-pat0 python C0013_e3theta.py 0 run` (and `T0=7`) | `C0013-e3theta-t5-pat0.json`, `-t7-pat0.json`: single-pattern E3Θ, s-denominator | 8 min each |
| `python C0013_dencheck.py` | `C0013-dencheck.json`: the denominator method on physical E1Θ (single pattern = full; order from 13 points) | 3 min |
| `SLIST=1,3,…,13 T0=5 OUTSUF=-odd python C0013_e3theta.py 0 run` and `SLIST=2,4,…,14 OUTSUF=-even` (two processes) | `C0013-e3theta-t5-odd.json`, `-even.json`: full E3Θ (7,1), generic stand-in | ≈ 20 min per point per process |
| `python C0013_e3theta_fit.py C0013-e3theta-t5-pat0.json C0013-e3theta-t5-odd.json C0013-e3theta-t5-even.json` | `C0013-e3theta-fit.json`: order via the probe denominator | seconds |

Hashes (SHA-256) are in `work/C0013-manifest.json` (27 files: the 25 work files and NOTE-C-0013-1, -2; the manifest's own SHA-256 is 2cce06c737d0f0634e62500a000bdf6b4a07ba19ac4e6d6ee71ceae78507c76d). They were checked on the device.
