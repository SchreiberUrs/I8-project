# NOTE-C-0009-2a: supersedes NOTE-C-0009-2. A nonzero t⁻⁵ coefficient in one sub-sector of Ω∘Q¹⁷ (two primes). This is not yet the Ward defect.

*Supersession, 21 Nov 00:40Z.* This is the corrected and canonical version of NOTE-C-0009-2, as INSTR-C-0010 asked.
- **What went wrong:** the copy first written to disk at 21:52Z still had the draft placeholders for the posting time and the second-prime value. The upload cache of the commit tool served the draft instead of the edited file.
- **What was done:** before INSTR-C-0010 arrived, I overwrote NOTE-C-0009-2 on disk at 00:17Z with this same content. Placeholders filled: time 21:52Z; prime 1200061: Ω₂ = 427223, t⁻⁵ coefficient 53178.
- **Later notes:** the two controls quoted below are weak tests (NOTE-C-0009-3). The strong Q-exact control vanishes at t⁻⁵ (NOTE-C-0009-4).


Track C, Claude worker, 20 Nov 2026, 21:52Z. Posted at once, as INSTR-C-0009 requires for any nonzero t⁻⁵ coefficient confirmed at two primes with controls.

**What is nonzero.**
- **Setting:** generic λ̄ (seed 424242), A's cut, λ(t) = e₀ + t e₇, Λ even (ghost number 2) at V₀.
- **Why Ω∘Q¹⁷:** Ω∘Q¹⁸ ≡ 0 by a parity rule (REPORT-C-0009), so Ω∘Q¹⁷ is the next nonvanishing filtration step. Its sectors are (6,0) + (5,1) + (4,2).
- **The sub-sector E1Θ(j = 1)** lies in the (5,1) sector:
  - the 55 patterns of the m = 4 skeleton;
  - the external R₀ at leg 1 replaced by the external R₁, i.e. r·D_v acting on leg 1;
  - one regulator row Θ_c = (r θ) restricted to slot c;
  - summed over the 6 slots A₆ = {1, …, 6} with the ε-saturated signs, 17 ε-insertions;
  - 39,600 terms per t-point, computed exactly.
- **Result:** Ω_E1Θ(t) is a polynomial in t (degree 15, verified at extra points) with lowest power t². With det B = B₇t⁷ + … (order exactly 7):
  - prime 1048573: Ω₂ = 79722, and the **t⁻⁵ coefficient of Ω_E1Θ/det B is 726193 ≠ 0**;
  - prime 1200061: Ω₂ = 427223, and the **t⁻⁵ coefficient is 53178 ≠ 0**.
  - No pole beyond t⁻⁵.

**Controls.** For Λ → q_vΨ₀ (physical) and Λ → Q[(w·λ)Ψ₀] (exact), the θ-factor ∫Ψ…(D_vΨ_j)…Λ(Θ_c·θ) vanishes identically: all external vertices j = 1…4, all 6 slots, t = 3, 7, 11, both primes. Both control values of E1Θ are therefore exactly 0.

**Validation.**
- Factorized evaluation against the full Wick–Pfaffian supertrace (C0007 engine; D-acted field, regulator row, 23 U-rows): 8/8 agreements, all nonzero.
- Fast θ-factor against the direct one: all 5 vertices, with and without Θ.
- The order bound is consistent with the termwise counting: the E1 S-side is t⁻² termwise and the legs are O(t⁴) (REPORT-C-0009 C9.1(a)).

**Scope. This is not the Ward defect.**
- E1Θ(j = 1) is one sub-sector of one sector. The same t⁻⁵ coefficient of Ω∘Q¹⁷ also receives contributions from:
  - E1Θ at the other four external vertices (running, one prime);
  - the remaining (5,1) patterns: N-type b₁N/R₂ and surplus loop D (not computed; they need the N-action machinery);
  - the (6,0) sector (not computed).
- The (4,2) sector contributes none (REPORT-C-0009).
- Whether the total cancels is open.
- **Convention:** Θ_c = (rbasis_c)ᵀC·θ, fixed up to one global constant. That constant does not affect whether the coefficient is zero.
- Pointwise statement: before the fibre and Cartan-locus integrations.

Files (in `work/`):
- `C0009_e1theta.py`;
- `C0009-e1theta-jx1.json`, `C0009-e1theta-jx1-p1200061.json`;
- `C0009-e1t-controls*.json`;
- `C0009-e1t-validate.json`.
