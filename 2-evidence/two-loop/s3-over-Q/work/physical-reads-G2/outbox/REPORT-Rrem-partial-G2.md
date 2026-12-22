# FOLLOWUP-001 (ii), partial: completion R_rem = 0 of the characteristic seed (stage 8 §§1–5) (G2, Opus)

Agent G2, 26 Nov 2026, 20:25Z–20:35Z. I did not open `work/physical-reads-F/`, and I did not use 9/512 or any residue. Scripts: `rrem_I2.py`, `rrem_I2_spin.py`, `read_J.py` (part 6), `combine.py`. They use my own Einstein and spin-connection expansions (`read_E.ML`); the lifts and `matter_prime` are imported from `insertion_map.py`. This is a partial re-derivation. The parts not re-derived are listed at the end.

## Re-derived

1. **Twelve source components (stage 8 §1).** [checked] At p₅ = −(e₁+e₂+e₃+e₄), the γ(e₅, mask 48) lift has 12 KP entries with values ±4. The combination Y(p) of stage 8 (1), summed from the primitive lifts by my code, gives exactly I₁Y = (C = e₅f₅t, u = 1/4) with no source entries. The same holds at p = −e₁−e₂. The source-law contraction therefore cancels for every value of the twelve coefficients L_{a,m}.
2. **Extra μ summands of Y.** [checked as reasoning] Each has three spectators. With one spectator on each of the four metric legs that makes seven spectators in total, so its value on a normalized quintic, which factors through the ordered six-spectator wedge, vanishes identically.
3. **I₂ table, two metric packets (stage 8 §2, row 1: I₂ = 0).** [checked on 3 packets]
   - Packets: (x,h; y,k) = (f₁,e₂; f₂,e₁+e₃), (f₃,e₁+e₂; f₄,e₃−e₁) and (f₁,e₃+e₄; f₃,e₁+2e₂).
   - The quadratic classical vector field Q₂ on the two lifted metrics has two kinds of rows:
     - KH rows: the polarized −G⁽²⁾ (my own second-order Einstein tensor), in the insertion map's KH convention (1+[c≠d]).
     - P rows: the quadratic spin current ¼ω_m{}^a{}_bΓ_aΓ^b·1 with ω_m{}^a{}_b = e^a_r(∂_mE_b^r + Γ^r_{ms}E_b^s) in the symmetric coframe e = 1 + H/2, and P^c = η^{cm}ψ_m/r.
   - Both equal, entry by entry, I₁ of the vector bracket [x,y] = (x·k)y − (y·h)x with spectator θ(x)∧θ(y). The ratio is exactly +1, including the KH off-diagonal entries and P entries ±½. Those lifts have only KH and P blocks.
   - On two pure metrics with no gravitino or ghost, Q₂ has no other rows [checked as reasoning]. So D I₂ = 0, i.e. I₂ = 0, solves (2) on these packets.
   - The stated replay uses 21 polynomial evaluations; my three packets are a spot check, not a polynomial identity.
4. **Projection argument (stage 8 §3).** [checked as reasoning] The contact C∧X₈ has degree exactly (2,2,2,2) in t₁…t₄ under hᵢ ↦ tᵢhᵢ. This is my K_read computation: each curvature is quadratic in its momentum, and C carries no derivative. An attachment whose merged metric and merged momentum −Σ_{j≠i}h_j do not depend on hᵢ has degree 0 in tᵢ and is projected out. Given the I₂ table, this kills the four mixed attachments. The six metric–metric ones vanish because I₂ = 0 (item 3).
5. **Physical read on the completed packet.** [checked, earlier report §3] The physical read is −8(det Z)² and the seed (det Z)². The (12)(34) packet's −8 comes entirely from the trace pair, the 4-cycle's entirely from tr R⁴.

## Not re-derived (reported, stage 8)

- The mixed-pair entry I₂(H, Y) = x⊗x. This needs the Maxwell source 2ι_{h+p}F′ and the flux and spin rows on F′. It is not checked by me. The killing of the four mixed attachments rests on it.
- §4: shifted valence four after removing lower antighost terms; vanishing of the local invariant quartic class by the regularity/weight count (seven admissible rows); existence of an equivariant polynomial primitive.
- §5: the detector list built from the quartic primitives, its rank 3 rising to 5 when T₍₂₂₎ and T₍₄₎ are adjoined, the row-reduced matrix with determinant −162, and the CE minor 5669268480 that excludes the four repeated-target orbits.

## Status

R_rem = 0 is **partly re-derived**:
- The source cancellation is [checked].
- The metric–metric I₂ = 0 entry is [checked on 3 packets].
- The projection logic is [checked as reasoning].
- The remainder (mixed I₂ entry, quartic normal form, rank and CE arguments) is **reported**.

Nothing found contradicts R_rem = 0, so K_read = −8βκ_seed and c are unaffected by this part.

Under human direction. No helper agents were used.
