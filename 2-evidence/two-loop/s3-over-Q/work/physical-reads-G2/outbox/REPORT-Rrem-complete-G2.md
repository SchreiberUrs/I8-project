# FOLLOWUP-002: the remaining steps of the completion R_rem = 0 (stage 8 §§2, 4, 5) (G2, Opus)

Agent G2, 26 Nov 2026, 21:02Z–21:10Z. I did not open `work/physical-reads-F/`, and I did not use 9/512 or any residue. Per the note, I seal what I have now, because usage is the binding constraint. Labels: **re-derived** means computed with my own code; **replayed** means a project script was rerun; **reported** means taken from stage 8 without my own check. Nothing here was replayed.

## Item 2 — stage 8 §4: the local invariant quartic class at weight eight

- **Re-derived** [checked, `rrem_weights.py`]: the weight count.
  - From the slot weights given in stage 8 §4, my own enumeration reproduces the formula d = 8 + u/2 + g + 3s/2 − (l+t+r)/2 for engineering weight 8. The relation l + 2t = 4 + 3s at r = 0 then corresponds to diagonal weight 0, consistently for every (u,g,s) with u+g+s = 4.
  - Positive Koszul degree r: no multidegree with d ≤ g exists. This is the condition used to exclude positive-Tor and extra origin terms.
  - r = 0: exactly **seven admissible rows** (u,g,s,l,t,d): (0,4,0,4,0,10), (1,2,1,5,1,9), (1,3,0,2,1,10), (2,2,0,4,0,9), (3,0,1,5,1,8), (3,1,0,2,1,9), (4,0,0,4,0,8). Each has an integral j = (d+g−u−l)/5 ≥ 0, and in each j(5−R₀) + max(0, l−R₀) > g with R₀ = 3−s. So all seven are excluded, matching "the replay checks all seven admissible rows".
  - Quintic at five transverse slots, r = 0: l + 2t = 7 [checked arithmetic], hence (l,t) = (5,1), the full ordered spectator volume.
- **Reported, not re-derived:**
  - The slot weights themselves.
  - The module identifications M_μ = R⁵/Rh, M_γ = ker(h·), M_b = R/(h) and their regularity.
  - The filter-regularity of the conservation forms (Caviglia, Cor. 4.7) and the bound end H_r ≤ g + r.
  - The SL(5) volume-counting inequality as the obstruction criterion. I checked its arithmetic, not its derivation.
  - Shifted valence four (removal of lower antighost terms via H_j(δ|d)).
  - Existence of an equivariant polynomial primitive by reductivity.

## Item 1 — mixed quadratic inclusion I₂(H,Y) = x⊗x (stage 8 §2)

- **Not re-derived in this session; reported.** This includes the spin (KP) and P rows and the Maxwell row 2ι_{h+p}F′.
- Already re-derived earlier (`REPORT-Rrem-partial-G2.md`, sealed de8aa584…): the source cancellation I₁Y = (C = e₅f₅t, u = 1/4), and the metric–metric entry I₂ = 0. For the latter, the KH rows (own −G⁽²⁾) and P rows (own quadratic spin current) match I₁ of the vector bracket exactly on three packets.

## Item 3 — stage 8 §5: quartic-primitive values, rank 3 → 5, determinant −162, CE minor 5669268480

- **Not re-derived; reported.**
- Re-derived earlier and relevant here (`REPORT-physical-reads-G2.md` §3): on the completed packets the physical read is −8(det Z)² and the seed (det Z)². The (12)(34) read comes entirely from the trace pair and the 4-cycle read entirely from tr R⁴. These are the two "independent reads" that the 3 → 5 rank argument separates.

## Status of R_rem = 0

- **Re-derived:** the twelve-source cancellation; the metric–metric I₂ = 0 on KH and P rows (three packets); the (2,2,2,2) projection logic; the weight count of §4 (seven rows).
- **Reported:** the mixed I₂ entry; the homological inputs of §4; all of §5.
- No re-derived step contradicts R_rem = 0. K_read = −8βκ_seed, and hence c, stands with this mixed label.

Under human direction. No helper agents were used.
