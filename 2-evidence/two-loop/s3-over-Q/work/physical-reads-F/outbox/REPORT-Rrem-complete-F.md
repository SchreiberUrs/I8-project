# REPORT — FOLLOWUP-002: the remaining steps of the completion R_rem = 0 (stage 8 §§2, 4, 5)

Physical-reads auditor (Fable), I8, 26 Nov 2026, from 21:05Z. Written only in `work/physical-reads-F/`; other agents' folders unopened.
No residue and no target value used. Labels: **re-derived** (own code or own argument from stated inputs), **replayed** (the files' script run
unchanged), **reported** (taken from the files, not recomputed).

## Verdict

| Step | Status | Result |
|---|---|---|
| 1. Spin (KP) and P rows of the mixed I₂(H,Y) = x⊗x | **not re-derived** (reported) | — (my earlier KH and KC rows agree, REPORT-Rrem-F §3) |
| 2a. Shifted valence four of the ambient representative | reported | — |
| 2b. Weight count: seven admissible rows, none admits an SL(5) scalar | **re-derived** (arithmetic from the stated weights) | confirmed: exactly 7 rows at r = 0, all excluded; all positive-r rows have d > g |
| 2c. Module/regularity inputs and the equivariant polynomial primitive | reported | — |
| 3a. Quartic-primitive values on the two-metric merged terms; rank 3 → 5 | **re-derived** (own implementation of the stated list) | confirmed: rank 3; rank 5 with T₍₂₂₎, T₍₄₎; physical read not in the span |
| 3b. Projected rows (3,0), (18,−54), determinant −162 | replayed only (coordinate choice not reproduced) | my rank 5 is the coordinate-free content: T₍₂₂₎, T₍₄₎ are independent modulo the span |
| 3c. CE minor 5669268480 excluding the repeated-target orbits | replayed only | — |

Everything I re-derived agrees with stage 8. **R_rem = 0 is supported**: its finite combinatorial core (§4 weight table, §5 rank) is now
re-derived, and its source and attachment parts were re-derived in the previous report. It is still not a fully independent proof,
because of steps 1, 2a, 2c and 3c. K₅ = −βκ/4 (file orientation) and c are unchanged.

## 2b. Weight count (re-derived)

Inputs (reported, stage 8 §4): bottom (engineering, diagonal) weights μ (−½,−7/2), γ (−1,−4), b (−3/2,−15/2); a b-spectator adds (½,3/2), t adds
(½,5/2), a holomorphic derivative (1,1), a conservation Koszul variable (½,7/2); the quartic sits at weights (8, 0).

Own derivation (`code/s4_weights.py`). Imposing both weights on a four-slot term with u vectors, g one-forms, s scalars, spectator degrees (l, t),
Koszul degree r and d derivatives gives d = 8 + u/2 + g + 3s/2 − (l+t+r)/2 and −4 − 3s + l + 2t + 3r = 0. The latter is stage 8's l + 2t = 4 + 3s at r = 0.
There are 28 admissible integral rows in total. Every row with r > 0 has d > g, which excludes the positive-Tor contributions under the stated
regularity bound. Exactly **seven** rows have r = 0:

| (u,g,s,l,t,d) | R₀ = 3 − s | j = (d+g−u−l)/5 | needed j(5−R₀)+max(0,l−R₀) | g |
|---|---|---|---|---|
| (0,4,0,4,0,10) | 3 | 2 | 5 | 4 |
| (1,2,1,5,1,9) | 2 | 1 | 6 | 2 |
| (1,3,0,2,1,10) | 3 | 2 | 4 | 3 |
| (2,2,0,4,0,9) | 3 | 1 | 3 | 2 |
| (3,0,1,5,1,8) | 2 | 0 | 3 | 0 |
| (3,1,0,2,1,9) | 3 | 1 | 2 | 1 |
| (4,0,0,4,0,8) | 3 | 0 | 1 | 0 |

In each row the needed number of one-form polarizations exceeds g. So no SL(5)-invariant scalar exists in any admissible multidegree. This
includes the scalar-support row (3,0,1) with three active vectors. **Reported, not re-derived:** the weights themselves, the module descriptions
M_μ = R⁵/Rh, M_γ = ker(h·), M_b = R/(h), the regularity and filter-regularity results (Caviglia), the counting rule for volumes and spectator
pairings, and the passage from "no invariant" to an equivariant polynomial primitive by reductivity.

## 3a. Rank of the quartic-primitive values (re-derived)

Own implementation (`code/s5_rank.py`), built only from the text of stage 8 §5. Put Z_ab = x_a·h_b (diagonal zero). For a merged pair (i, j) the merged
vector is y = Z_ij x_j − Z_ji x_i with spectators x_i∧x_j. The other packets are k, m. The covectors are U = h_i + h_j, V = h_k, W = h_m, and Y's b₅
pairs with a = e₅. For each assignment of {U,V,W} to the seven positions (y; the two merged spectators, antisymmetrized; x_k twice; x_m twice), I sum
over the 6 merged pairs and the 2 orders of (k, m), and keep the coefficient of t₁²t₂²t₃²t₄² after h_i ↦ t_i h_i.

Result: 28 of the 3⁷ = 2187 assignments are nonzero, with 6 distinct values. Their exact rational span has **rank 3**. Adjoining
T₍₂₂₎ = det Z·P₍₂₂₎ and T₍₄₎ = det Z·P₍₄₎ gives **rank 5**. The physical read −8(det Z)² = −8T₍₂₂₎ + 8T₍₄₎ is not in the primitive span (rank 4).
Hence any change of representative by a quartic primitive leaves the two coefficients (−8, +8) unchanged. This is the coordinate-free content of
stage 8's projected rows and nonzero determinant −162. I did not reproduce their particular coordinates (orbit grouping and row reduction).
**Reported:** that this list contains the values of *every* allowed quartic primitive on these terms (the covariance and volume-reduction argument
in the text).

## Not re-derived in this round

- Step 1 (spin/P rows of the mixed inclusion): it needs the quadratic gravitino transformation in the symmetric frame with Lorentz compensation;
  I did not implement it. The KH and KC rows agree (previous report).
- The CE cocycle exclusion of the four repeated-target orbits: replayed only (`check_characteristic_stage8.py`, minor 5669268480).
- §4's ambient normalization to shifted valence four and its antighost induction: reported.

## Replay

`code/s4_weights.py` (< 1 s), `code/s5_rank.py` (about 2 s); exact arithmetic, one core, nice 19.
