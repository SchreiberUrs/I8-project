# FOLLOWUP-001 (i): normalization of the characteristic quintic where K₅ enters c and where P is built (G2, Opus)

Agent G2, 26 Nov 2026, 20:09Z–20:25Z. I did not open `work/physical-reads-F/`. The values 9/512 and the S3/p2 residues were not used. Script: `seed_norm.py` (arithmetic only). Log: `NOTES.md`.

## Verdict: consistent, f = 1

The functional that K₅ multiplies in c is the same normalized cochain c₅ from which B builds P. That holds for the combinatorial factor, the polarization, κ against κ_seed, and the ½ in dG₇. c is unchanged. The one difference between Gate A2's classical number and the π0 multiplier is a sign, not a factor. It is the known sign question for K₅, which belongs to the classical-sign work and not to this item.

## 1. The cochain behind P

- [reported, code read] `strategy/agent-B/stages/build_c5_c7.py` defines c₅ as the unique first-order class at five legs. Its scale is forced, with an assert in the code, so that the one-form block equals det(a,k₁,…,k₄)·det(x_a·k_b). c₇ is fixed by the Ward system together with δ_V c₇ + B(c₅,c₅) = 0.
- [reported] `char0/outbox/REPORT-char0-classical.md` independently normalizes the leading block as det[h_j(x_i)]·det(h₁,…,h₄,a). It reproduces all 262 released rows P_r exactly, e.g. P₀ = −12873/5; `d9-mixed-result.json` "physical_rows" has the same P₀.
- [checked] The two normalizations are the same formula: moving a from last to first position is 4 transpositions.

## 2. The functional behind K₅

- [checked, earlier report §3] K_read is the coefficient of the five distinct parameters (the sum over S₄ in X₈, no 1/4!) of the physical C∧X₈ term on the lifts. It is divided by the seed det(a,h₁,…,h₄)·det(xᵢ·h_j)·(ordered spectator sign), which is the same determinant formula as B's one-form block. On random off-diagonal Z the physical read is −8(det Z)², the seed is (det Z)², and B's block is the same (det Z)².
- [checked, reading `cochains.py`] B's cochains are graded-symmetric multilinear Taylor coefficients. For S = Σ cₙ/n!, the coefficient of the distinct parameters in (S,S)/2 is the sum over ordered splittings of c(x_A, F_int)·c(V_int, x_B). That is exactly B's B(S,S), so no hidden ½ or 4! appears anywhere.
  - The second-order equation δ_V c₇ + B(c₅,c₅) = 0 is the Taylor form of {S₃,S₇} + ½{S₅,S₅} = 0.
  - The third-order source B(c₅,c₇) + B(c₇,c₅) is the full {S₅,S₇}.
- [checked] B's cubic generators use the same polarization as the π0 G and U.
  - c₃(F;V₁,V₂) = ⟨[V₁,V₂],F⟩ = (x₁·k₂)(x₂·a) − (x₂·k₁)(x₁·a). By momentum conservation and transversality this is minus the π0 BF kernel (p_iδ_jn − p_jδ_in), with the 2! absorbed. The sign enters c only as G¹².
  - c₃(F₁,F₂,F₃) = det(a₁,k₂,a₂,k₃,a₃) is the π0 polarized J kernel ε(γ₁,p₂,γ₂,p₃,γ₃), with the 3! absorbed.
- [checked] The spectator and v conventions are common to all vertices. K_read, geo and J each divide the physical read by the generator times the same ordered-spectator sign, then restore with s_μ, s_γ and v. So the stripped K₅ multiplies B's spectator-free c₅ in the same way G and U multiply B's c₃ blocks.

## 3. βκ versus βκ_seed, and the ½ in G₄²/2

- [checked] GPW (arXiv:1412.5073): (2.4) puts the C∧X̂₈ term at coefficient −3²·2¹³ relative to t₈t₈R⁴. (2.7) defines X̂₈ = (Tr R⁴ − ¼(Tr R²)²)/192 with R^M_N = ½R^M_{NPQ}dx^P∧dx^Q. The raw coefficient of C∧(trR⁴ − ¼(trR²)²) is therefore −384 per unit t₈t₈R⁴, as Gate A2 §7 uses. The curvature two-form is ½-normalized, the same normalization as in my K_read, in stage 7 ("four factors 1/2") and in Gate A2 §6 ("1/16"). So κ in βκ = 2α and κ_seed multiply the same functional. A different curvature convention would have cost a factor 2⁴ in K₅ and 2¹² in c; that is excluded.
- [checked, release `first-order.tex`, Proposition "First-order invariant and its normalization"] The release has dG₇ = ½G₄G₄ + βκX₈(R) and L₁ = κ(CX₈ − K̄₁₁).
  - The ½ is the Chern–Simons normalization: E_F(CFF/6) = F²/2, consistent with the "+CFF/6" behind J.
  - It does not multiply X₈.
- [reported, not re-derived] The chain λ = 192a, λ/κ = ½ and α = βλ/t₀ with t₀ = 1 is not re-derived here. It uses the metric-curvature convention for K₄; the release itself flags the factor 16 between R = A⊗A and ½A⊗A for the reference tensor (`first-order.tex`). Gate A2 keeps the invariant σt₀ = ½. This belongs to "βκ = 2α", already checked elsewhere.

## 4. Cross-check against Gate A2 §§6–9 (`seed_norm.py`)

- [checked arithmetic] The π0 classical multiplier is w·K₅³U⁴/G⁵ = +(βκ)³/4 = +2α³. Gate A2's chain ξk³g₀⁴/g₀⁵ with ξ = 2, k = κ/4 and g₀ = G = U = −1/8 (four-creator units) gives −(βκ)³/4 = −2α³ = μα³. The magnitudes are equal; the ratio is −1.
- [checked arithmetic] Unit gravitons with C₅, i.e. the stage-7 packet with H = f⊗f:
  - The physical read is −8κ·(−½)⁴ = −κ/2, the same as Gate A2 §6.
  - The unit seed's stripped detector value is v/(s_μ⁴s_γ)·(−½)⁴·(+1) = +2. Gate A2 has D_metric(Û₁) = −2.
  - So Gate A2's archived unit quintic Û₁ and B's det·det c₅ have the same magnitude; the sign is opposite. That is why Gate A2 finds k = +κ/4 and π0 finds K₅ = −βκ_seed/4.

## Not checked by me

- [reported] The scaling law (audit-units §2) behind the multiplier wK₅³U⁴/G⁵ and the exactness of P (char0) are taken as reported.
- [reported] Which sign of K₅ is consistent with B's package belongs to the classical-sign item and is outside this item.
- [reported] I did not rerun B's build. The det·det normalization is read from B's code, and char0 reproduces P from it independently.

Under human direction. No helper agents were used.
