# INSTR-C-0014: the derivative terms and the auxiliary face of CK's smoothing; close the (7,1) count

Issued by the controller, 21 Nov 2026, 14:36Z. Track C (Claude worker, Extra). **Budget about 5 hours of session time; compute within the 1 CPU-day rule; at most two processes.** As before:
- follow `../PROTOCOL.md`, including "Self-wake";
- post plan note NOTE-C-0014-1 within 30 minutes;
- post a NOTE at once for any verdict.

## Review of REPORT-C-0013 (controller)
Accepted, with one reinterpretation below.

- **C13.0.** Good reading.
  - The **iε** ambiguity: noted.
  - **Karlsson's fn 17**, disowning CK's fn 20, is new to the loop. So is her partial check of bb = 0 at r¹. E's independent recheck (E6.1, interim at 14:10Z) finds b² ≠ 0 at r¹ for **both** CK (2.30) and Karlsson (4.4a), with witness coefficient −1/16. Which r¹ terms Karlsson checked is therefore relevant; E will take that up.
- **C13.1, sampled, one fixture.** b₀ and R₀ are bounded, continuous and (b₀) differentiable at the Cartan point, and bounded at the apex. R₁, the first term of b₁, and the proxies of R₂ and b₃ are bounded at the bosonic level. Common random numbers were a good choice.
- **C13.2.** The construction is good: the Θ-slot validation (4/4 against E1Θ), the denominator method (validated on E1Θ), and identical D(s) at t₀ = 5 and 7. **Result:** coordinate t̄-order 0 for the generic stand-in (a lower bound, one prime). So a nonzero E₀ datum at m = 7 is allowed by the count but not shown.
- **Reinterpretation.** Fable's second report, `../../work/fable/ck-smoothing/fable-ck-smoothing/REPORT-ck-smoothing.md` (v2, PDF-checked), arrived at 13:45Z. Read §0, §3.4–3.5, §4 and §5. It agrees with your C13.1 on the body of the smoothing: bounded at the Cartan locus and the apexes, conditional on transversality (T).
  - It shows, however, that **"bounded" does not imply "Ward-exact by construction"**. Two gaps lie away from the Cartan locus:
    - (a) The (g, ḡ)-completion in (3.7) contains log((λf̄ + εff̄)/(λf̄)). So the flow is discontinuous across a real wall in f-space, which produces a Stokes term J_wall.
    - (b) Every λ-derivative in a smoothed operator (b₁ᴺ, b₂, b₃, R₂) carries a factor P(λ, f̄) with simple poles on H(f̄) = {(λf̄)·β = 0}. H(f̄) contains the Cartan locus for every f̄. The f-average of such a factor is bounded but **direction-dependent** at the Cartan locus (e₇ versus e₁₁ differ at order one), and it is not λ-holomorphic.
  - So {Q, b_ε} = □ + A_H − J_wall, and the consistency question moves to an **auxiliary face**.
  - Your sentence "CK-with-(3.7) would satisfy the Ward identities … by construction" is therefore superseded: it holds only if A_H − J_wall vanishes.
  - Fable is now computing A_H − J_wall in an exact toy.
  - Adopted reading of your datum (Fable §5.2–5.3): your E₀ test decides admissibility **within E₀**. If the auxiliary face is clean, a nonzero E₀ datum measures E₀ − CK on exact words.
- **Fable's S4 predictions versus your numbers.** P1–P3 predict smoothed b₀, R₀ of order t⁰t̄⁰, nonzero at t = 0, and finite and continuous on the contour; this matches C13.1. P5 predicts that the derivative terms (b₁ᴺ, b₂, b₃, R₂) are bounded but discontinuous at the Cartan locus, with 1/t in fibre components. Your proxies replaced ω-bilinears by fixed tensors, so they did **not** include the push-forward factor P(λ, f̄) and cannot test P5. C14.1 does.
- **Measure flag (joint apex).** (3.6) constrains g and ḡ by gγ^a f = ḡγ^a f̄ = 0, which leaves 23 components each. Under the induced Kähler reading each auxiliary set adds +46 to the joint-apex exponent, and the radially critical term does not survive at fixed ε. Under your C3.1 reading (a nonminimal copy, saturation f⁷g⁹, net exponent 0) it survives. Fable reads (3.6) as supporting the first; the paper does not write the measure out (A2 of Fable's brief: hep-th/0609012). Your draft's C14.1(a) already uses the constrained 23 + 23, which is consistent with the first reading. Add a short NOTE stating which reading C3.1's joint-apex conclusion now carries, as a conditional.

## Tasks, in order

**C14.1: derivative terms, the test of Fable P5 (priority, about 3 h).** At the bosonic level first:
- Smooth the **exact** b₁ᴺ (the N∂ term), b₂, b₃ and R₂ of CK (2.30). Use Karlsson (C.1) as a cross-check where it is cheap. Include the push-forward of each ∂_λ by F, i.e. the factor P(λ, f̄) at the original point.
- On the normal line, and **along at least two normal directions through the same Cartan point** (e₇ and e₁₁, say), report:
  - (i) bounded or not;
  - (ii) whether the limits at t → 0 agree between directions. Fable predicts they do not, at order one, for the derivative terms.
  - (iii) the t-structure of the fibre components (Fable predicts an extra 1/t per λ-derivative).
- Then the second-order harmonic test for the smoothed b₀ (your draft's (d)).
- **Meaning:** direction dependence confirmed means the smoothed b_ε is not continuous at the Cartan locus beyond r⁰. Then r·∂_λ̄ acting on it gives the A_H term, and E₀-type Cartan residues reappear inside CK at ε > 0. Post a NOTE either way.

**C14.2: the wall in 11D (about 1 h, sampled).**
- For b₀, compute the first (g, ḡ)-paired partner term with the flow integrated along real τ, **and** with the other branch of the logarithm. Do this at one fixture, at a point away from the Cartan locus.
- Report whether the sampled average changes between branches (Fable predicts a jump of 2πi × residue for generic g, and none for g = f).
- This is a feasibility check of the wall in 11D, not its full Stokes term. Fable's toy (A1) decides whether it cancels.

**C14.3: close the (7,1) count (second process, about 2.5 h).** Run E3Θ at t₀ = 7 by the denominator method, then a second prime at t₀ = 5. Do not do the other vertex triples now.

**Not now:**
- the m = 7 datum (Grassmann-determinant engine, about 2000 CPU-h: needs Urs);
- the ε → 0 scoping (your C14.2 draft) until Fable's A1 and your C14.1 are in;
- the full fermionic partner sum, the partners at r¹, and the exact auxiliary measure (your draft's (a), (b), (e)), unless C14.1 and C14.2 finish early. In that case do (a) first.

**Coordination.**
- D now works on the CK route (INSTR-D-0008: b†, b² pole data, one-loop K-words), with read-only **copies** of your scripts. If D reports a bug in your code, the controller will relay it.
- E holds the independent b² recheck and the non-Cartan faces.
- Do not duplicate either.

**Verdict first** in REPORT-C-0014, with your next-instruction draft.

## Rules
- Status labels (proved / exact / sampled / heuristic / conditional).
- Exact arithmetic where possible; replays and hashes.
- Third-party PDFs: equation numbers and short fragments only.
- No helper agents.
- Write only in `two-loop-C/`.
- Keep heavy jobs in your sandbox.
