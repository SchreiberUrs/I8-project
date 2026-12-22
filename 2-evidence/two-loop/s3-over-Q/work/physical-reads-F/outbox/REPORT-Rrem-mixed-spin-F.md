# REPORT — FOLLOWUP-003: spin (KP) and P rows of the mixed quadratic inclusion I₂(H,Y) = x⊗x (stage 8 §2, eq. (2))

Physical-reads auditor (Fable), I8, 26 Nov 2026, 21:31Z–21:35Z. Written only in `work/physical-reads-F/`; other agents' folders unopened.
No residue or target value used. Labels: **re-derived** (own code or own derivation), **reported**.

## Verdict

**Re-derived and confirmed on three packets.** With my own quadratic gravitino transformation, eq. (2),
Q₂(I₁u, I₁Y) + D I₂ = I₁ℓ₂(u,Y) with I₂ = x⊗x and the stage-8 target [(x·p)e₅ with θ(x)∧b₅∧t; −4(x·p)²f₅ with mask 15], holds **exactly**
in the P rows. The KP rows vanish on both sides. The Maxwell row is the Witt lowering of 2ι_{h+p}F′. Together with my earlier KH and KC rows, every
row of the mixed entry of the I₂ table is now re-derived. K₅ and c are unchanged.

## 1. The quadratic gravitino law (re-derived)

Start from the covariant transformation with curved index M,
δψ_M = ∂_Mε + ¼ω_{Mab}Γ^{ab}ε + (1/12)Γ_M F̸ε − ¼(ι_MF)̸ε,
with g = η + H, symmetric vielbein e_M^a = δ + ½H_M^a, inverse e_a^M = δ − ½H_a^M, and flat-index F in both flux terms. The part bilinear in (H, C) at the
background ε = 1 is

    (1/24) H_M^b Γ_b F̸ − (1/24) Γ_M (D_H F)̸ + (1/8) [ι_M(D_H F) − H_M^N ι_N F]̸ ,

where D_H F = Σ_slots H·F. The first term comes from Γ_M = e_M^aΓ_a. The second comes from F_flat = F − ½D_HF. The third comes from the three flat slots
of ι_MF; the M slot is excluded, hence the subtraction. For H = κ x⊗x with x null, D_HF = κF′ with F′ = x∧ι_xF. The bilinear then becomes
−(κ/2)[Flux_M(F′) − x_M·(x·Flux(F))], where Flux_M(F) = (1/12)Γ_MF̸ − ¼(ι_MF)̸ is the linear flux action. For the actual packet metric
H = −2x⊗x this is **Flux(F′) − x·(x·Flux(F))**. That is exactly stage 8's "flux action on F′ and the correction −x times the contraction of x with
the flux action on F".

The bilinear (H, u) term is ¼ω_{Mab}(H)Γ^{ab}u. For H = x⊗x at momentum h with h·x = 0 and u ∝ 1 it is proportional to (x∧h)̸·1 = x̸h̸·1 − (x·h)·1 = 0,
since h̸ = 2ι_h kills 1 (re-derived; also zero in the code). There is no Lorentz compensation at this order: the compensator is ∝ ε̄Γψ and both inputs
have ψ = 0. The KP row of Q₂ vanishes on antifield-free inputs: δS/δψ needs a ψ, and the antifield terms need an antifield.

Implementation (`code/mixed_spin.py`): Clifford primitives (gamma, slash, form contraction and wedge) from the Gate A2 lab, as `insertion_map` imports
them. The quadratic law, D_H and the assembly are mine. The linear flux convention is the lab's `q_even`. I extend it nonlinearly only through the frame
factors above, so nothing was fitted.

## 2. Results (checked, exact rationals)

| Packet (metric x @ h; Y @ p) | P row: Q₂ + D(x⊗x) = I₁ℓ₂ | (H,u) term | KP rows | KC = lowering of 2ι_{h+p}F′ | KH: I₁ℓ₂ = D(I₂) |
|---|---|---|---|---|---|
| x = f₁ @ e₂; p = −e₁−e₂−e₃ | exact (6 entries) | 0 | 0 = 0 | yes | yes |
| x = f₂ @ e₁; p = −e₂−e₃−e₄ | exact (6 entries) | 0 | 0 = 0 | yes | yes |
| x = f₁+2f₃ @ e₂ (spectator b₁+2b₃); p = −e₁−e₃−e₄ | exact (12 entries) | 0 | 0 = 0 | yes | yes |

Controls (`code/mixed_spin_ctrl.py`): without the flux bilinear (D(I₂) alone) the P row fails; with the flux bilinear's sign reversed it also fails.
So the identity tests both the magnitude and the sign of the quadratic law. In the previous report the KC row was also matched against my own HCC
current from −(1/48)√g F² (ratio 1).

## 3. What remains reported in R_rem = 0 after this round

- §4: shifted valence four of the ambient representative, the module and regularity facts, and the equivariant polynomial primitive. The seven-row
  weight count itself is re-derived (REPORT-Rrem-complete-F).
- §5: that the listed values exhaust all allowed quartic primitives. The rank 3 → 5 and the CE exclusion are re-derived (REPORT-Rrem-complete-F and its
  addendum).
- The two-metric spin rows of I₂ = 0 (only the KH row was re-derived for that entry).

## Replay

`code/mixed_spin.py`, `code/mixed_spin_ctrl.py` (exact, about 1 minute each, one core, nice 19).
