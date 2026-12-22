# FINDING-001 — "ratio 1 to track D's γ∧c₄" is a normalization convention, not a test

Written 2026-11-30T18:09Z (notebook clock). Auditor: twisted-premises auditor (Claude Opus session; AI agents under human direction).

**Severity:** minor.

**Where.**
- `I8/2-evidence/CLAIMS.yaml`, claim T2-twisted-premise-checks (l.759): "its one-form block equals track D's γ∧c₄(∂∂μ) with ratio 1".
- Paper `I8/1-papers/src/two-loop/sec-state.tex`, l.67, item (ii): "Its one-form block equals track D's twisted image of C∧I₈ (D3) with ratio 1".

**What is wrong.** The number 1 is fixed by agent B's choice of normalization of the polarized c₄ (coefficient of t₁t₂t₃t₄ in c₄(Σ t_a ∂∂μ_a), no 1/24, no power of 2πi; RESPONSE-003 §3, which says so). Track D's own text writes the term as (b/24)∫γ∧c₄(∂∂μ) (`phase3/loop/two-loop-D/work/D3/THEORY-D3.md`, §4 item 5) and does not give the polarization; B: "track D's files give the name, not the formula". No number of track D's was compared. The content of the check is the tensor structure (proportionality), which is a genuine test (the controls p₁², p₂, p₁²−3p₂ fail).

**Evidence (checked).**
- The release's quintic, evaluated with the release's own code copied verbatim (`open_at` from `work/second-night/mixed_checks.py` and `four_vector` from `step8_checks.py`, both in `certificates/20261116T141606Z-seven-current.zip`), equals det(a,k₁,…,k₄)·det(k_a·x_b) exactly (ratio 1 at 40 exact rational points; `audit/quintic_ratio_c4.py`). With c₄ polarized as above, det(k_a·x_b) is c₄ by Cauchy–Binet. So "ratio 1" holds for that normalization and would be 24 (or 1/24, with sign and 2πi factors) in others.
- Independently, my own computation of the first-order class (12 cochains, rank 11, one kernel vector) gives a one-form block proportional to det(a,k₁..k₄)·det(k_a·x_b) and not to the c₂², p₁², p₂, p₁²−3p₂ controls (two primes). So the proportionality statement is confirmed.

**Proposed fix.** Replace "equals … with ratio 1" by "is proportional to track D's γ∧c₄(∂∂μ) (ratio 1 with c₄ polarized as the coefficient of t₁t₂t₃t₄, no 1/24; track D's prefactor b/24 was not compared)", in the claim and in §9.5 (ii).
