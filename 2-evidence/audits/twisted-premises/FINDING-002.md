# FINDING-002 — "degree ≡ −1 mod 6 in track D's grading": track D's file says ≡ +1 for the same objects

Written 2026-11-30T18:09Z (notebook clock). Auditor: twisted-premises auditor.

**Severity:** minor.

**Where.** Claim T2-twisted-one-loop-gradings (`CLAIMS.yaml` l.769): "in track D's Z-grading the order-b³ obstruction and every loop obstruction have degree ≡ −1 mod 6"; paper `sec-state.tex` l.67 item (v), same words.

**What is wrong.** Track D's own text puts "anomaly-type terms" in degree ≡ **1** (mod 6) (`phase3/loop/two-loop-D/work/D3/THEORY-D3.md`, l.117), while using the input-degree formula −5n_β−4n_γ−n_μ+6 (l.115). Agent B noticed this (RESPONSE-002, addendum 21:40Z: "+1" is the ghost number of the functional, "−1" the degree of its inputs). The released claim and §9.5 say "in track D's grading … ≡ −1" without saying which convention, so a reader who opens D3 finds the opposite sign.

**Evidence (checked by counting).** With D's degrees (β −5, γ −4, μ −1, ν 0, integration +6), every RSW term (γ∂̄μ, β∂̄ν, β∂_Ωμ, ν^kμ²∨∂γ, and gJ with deg g = 6) has input degree 0; propagator contractions keep the degree, one BV-kernel edge (Δ) lowers the input degree by 1, ħ has degree 0. So action-type terms are ≡ 0 and obstructions ≡ −1 (input degree) ≡ +1 (ghost number) mod 6, at every loop order. With deg b = 2, an obstruction with k deformation insertions has input degree ≡ −2k−1: −3, −5, −7≡−1 for k = 1, 2, 3. The statement is correct in the input-degree convention.

**Proposed fix.** Add "(degree of the inputs; ≡ +1 as ghost number, as written in THEORY-D3 §4 item 3)" after "≡ −1 mod 6" in the claim and in §9.5 (v).
