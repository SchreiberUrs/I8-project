# FINDING-006 — exact versus probabilistic: one deficiency can be certified, others are worded more strongly than the evidence

Written 2026-11-30T18:45Z (notebook clock). Auditor: twisted-premises auditor.

**Severity:** minor.

**Where.** Claim T2-twisted-premise-checks, note (`CLAIMS.yaml` l.764): "ranks modulo primes at random points (full rank exact, deficiency probabilistic), the quintic comparison exact"; RESPONSE-004 §2.1 ("no gauge parameters"); STRATEGY-REPORT §2.2.

**Classification (my analysis; replays and own code).**
- *Exact (full rank / lower bounds):* dims ≥ 6/5/1, 9/83/70/5, 67/585/497/31; rank δ ≥ 11 (5 legs); stacked rank ≥ 163; Ward rank ≥ 1179; δ_V injective on the 67 positive one-form cochains; the controls O₂[c₂²,c₂²] and the mixed term not in the image (full rank 68, 69); the four-X non-matches (distinct ratios); c₄-identity of the released one-form block (Cauchy–Binet).
- *Certified here by a counting proof (new):* "no gauge parameters" at the weight of R⁴. Four-leg, (1 form, 3 vectors, m=7): the single determinant needs five distinct covectors from {a₀,h₀,…,h₃}, and det(a₀,h₀,h₁,h₂,h₃) = 0 since Σh = 0. (3 forms, 1 vector, m=8): each of the two determinants contains at most three momenta, the pairing at most one, so the h-degree is ≤ 7 < 8. So both spaces are 0 exactly.
- *Exact given a dimension count:* H = 0 at six legs. Since δ² = 0 holds identically, coboundaries ≤ cocycles ≤ 167 − 163 = 4 ≤ coboundaries if dim C₆ = 167. Likewise "at most one first-order class" given dim C₅ = 12.
- *Probabilistic (deficiencies):* the dimension upper bounds (12, 167, 1180, …), the existence of the first-order cocycle (rank ≤ 11), the 1-dimensional Ward kernel, O₂[c₄,c₄] in the image, the Moyal ratio as an identity. At 5 and 6 legs (a ≤ 4) the spanning sets are now exhaustive (first fundamental theorem plus Koszul exactness for the gauge-invariant form legs), so only the evaluation at random points is probabilistic. At six legs a = 6 and at seven legs the spanning sets are sampled (B's method and mine); the seven-leg dimensions agree with the release's character counts.
- *"The quintic comparison exact":* the L∞ check (48/48) is exact rational arithmetic at 48 random points, a randomized identity test, not a proof. (It is corroborated independently: the released quintic is proportional, in all blocks, to my unique kernel vector.)
- *Control "γ∧c₂² has none":* shown without positivity in B's night run (770-dim space, two primes); in RESPONSE-005 and in my run only within the 67-dim positive space. The released claim does not say which.

**Proposed fix.** Note of T2-twisted-premise-checks: replace "the quintic comparison exact" by "the quintic comparison in exact arithmetic at random points"; add "'no gauge parameters' is exact (counting argument, auditor)"; for the control say "(no solution in the full 770-dimensional space, two primes)". No change of status is implied by this finding.

**Addendum (2026-11-30T19:03Z).** The control is now also confirmed without positivity by my own code: in the 770-dimensional space (one form, six vectors, m = 15) δ_V has rank 741, O₂[c₄,c₄] lies in the image, O₂[c₂²,c₂²] and the mixed term do not (rank 743 with both; full rank, exact), and H(δ_V) = 0 (29 cocycles, 29 coboundaries). So the proposed fix for the control should read "(no solution in the full 770-dimensional space; B two primes, auditor one prime)".
