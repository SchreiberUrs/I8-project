# REPORT — FOLLOWUP-001 (ii): the completion R_rem = 0 of the characteristic seed (stage 8 §§1–5), partial re-derivation

Physical-reads auditor (Fable), I8, 26 Nov 2026, 20:19Z–20:23Z. Written only in `work/physical-reads-F/`; other agents' folders unopened.
Labels: proved / checked / reported / open.

## Verdict

**Supported, not fully re-derived.** Every piece I recomputed with my own code agrees with stage 8. That covers the source cancellation,
the Einstein rows of the I₂ table, the Einstein and Maxwell rows of the mixed I₂ entry, the attachment projection, and the contact in general
position. The step that makes the result a statement about the *normalized* quintic is the vanishing of the local quartic class (§4) together
with the completeness argument (§5). I only replayed the scripts for those steps. So **R_rem = 0 is reported, with its finite ingredients checked.**
The value K₅ = −βκ/4 (file orientation) is unchanged.

## What I re-derived

1. **Source cancellation (checked + proved).** The raw γ(e₅, b₅t) lift at h₅ = −Σeᵢ has exactly twelve KP entries: KP(e_j,e^{ij}) = +4 and
   KP(e_i,e^{ij}) = −4 for i < j. The added summands 4(−1)^{j+1}p_jμ(f₅,15⊕2ʲ) − ν(1,0)/2 of Y carry exactly the opposite KP
   (`code/rrem_checks.py`). The completed functional is linear in the source, so the γ summand contributes 4Σ_{i<j}(L_{j,ij} − L_{i,ij}) and the
   added summands contribute its negative, **for every value** of the twelve shifted-action coefficients L (proved). I₁Y = (C = e₅f₅t, u = 1/4) is
   source-free at every momentum I tried (three random-Z families and three general-position frames).
2. **Added summands (proved).** Y's μ terms carry three spectators. Together with the four single-spectator μ legs that makes seven, so they vanish
   in any quintic whose superfield trace needs six. The ν term is free exact at p ≠ 0; it drops out of a free-closed (normalized) quintic.
   This uses §4, which I did not re-derive.
3. **I₂ table, Einstein rows (checked).** For two metric packets, my quadratic Einstein current, read from the √(−g)R cubic with an off-shell random
   test metric, equals the KH row of I₁ of the unit-normalized vector bracket [x_i,x_j] with spectator θ(x_i)θ(x_j), ratio exactly 1 on two packets.
   This is consistent with I₂ = 0 in that row. For the mixed pair (metric x = f₁ at e₂ with b₁; Y at p = −e₁−e₂−e₃), with I₂ = x⊗x and the stage-8
   target ((x·p)e₅ with θ(x)b₅t; −4(x·p)²f₅ with mask 15), I find KH: I₁ℓ₂ = D(I₂), and KC: my own HCC current from −(1/48)√g F² equals the KC
   row of I₁ℓ₂, both with ratio exactly 1 (`code/rrem_mixed.py`). **Not checked:** the spin (KP) rows and the P row of (2).
4. **Attachment projection (proved).** In a mixed attachment the merged momentum is hᵢ + p = −Σ_{j≠i}h_j and the merged metric xᵢ⊗xᵢ does not depend on
   hᵢ. So the attachment has no t₁²t₂²t₃²t₄² coefficient. The contact is homogeneous of that degree, so it equals its projection on every packet.
5. **Contact in general position (checked, from report (i)).** It equals 8·det(a,h)·det(x·h)·det X exactly (my orientation; −8 in the files'), on
   random non-aligned frames. This confirms the stage-8 identity read = ∓8(det Z)² beyond the permutation fixtures, and its normalization.

## What I did not re-derive (reported; replayed where marked)

- §4: vanishing of the invariant local quartic class at weight eight (regularity/depth bounds, the seven admissible rows, the polynomial primitive).
  Reported; the row check is in `check_characteristic_stage8.py` ("All 7 four-slot multidegrees fail the alternating-index count", replay).
- §5: the list of all allowed quartic-primitive values on the two-metric merged terms, its rank 3, rank 5 after adjoining T₍₂₂₎ and T₍₄₎, and the
  projected rows (3, 0), (18, −54) with determinant −162. Replayed only ("rank 3 … rank 5", rows and reads −24, −576).
- The CE cocycle test with minor 5669268480 (replayed only), and the completeness of the one-form/four-vector sector.
- The release's statement that tensorial bosonic one-C terms linear in F vanish at this weight (reported; I read the argument in `first-order.tex`).
- The spin rows of the quadratic inclusion and the off-shell gravitino law. Using Y removes the latter for any coefficients (item 1).

## Replay

`code/rrem_checks.py`, `code/rrem_mixed.py` (exact, under 2 minutes each, one core, nice 19); `code/seed_general.py` for item 5.
