# FOLLOWUP-003: Maxwell and gravitino rows of the mixed quadratic inclusion I₂(H,Y) = x⊗x (stage 8 §2, eq. (2)) (G2, Opus)

Agent G2, 26 Nov 2026, 21:25Z–21:45Z. I did not open `work/physical-reads-F/`, and I did not use 9/512 or any residue. Scripts: `rrem_mixed_rhs.py`, `rrem_mixed_q2.py`, `rrem_I2_spin.py`. Imported primitives: `include`, `physical`, `differential`, `kinetic`, `matter_prime` from `insertion_map.py`; the last two only to calibrate linear parts. Everything quadratic is my own code.

## Result: re-derived on three packets

Equation (2) is Q₂(I₁u, I₁Y) + D I₂(u,Y) = I₁ℓ₂(u,Y), with I₂ = x⊗x and the stated target ℓ₂: γ = (x·p)e₅ with spectator θ(x)∧b₅∧t, and μ = −4(x·p)²f₅ with mask 15. **It holds on all rows** for the packets (x,h; p):
- (f₁, e₂; −e₁−e₂−e₃)
- (f₂, e₁+e₃; −e₂−e₄)
- (f₃, e₁+e₂; −e₁+2e₃−e₄)

1. [checked] I₁u is the pure metric H = −2x⊗x. I₁Y = (C = e₅f₅t, u = 1/4), with no source entries.
2. [checked] R := I₁ℓ₂ − D(h+p)(x⊗x) has nonzero entries only in one KC (Maxwell) entry and six P (gravitino) entries. The KH rows cancel between the two terms, and R has **no KP rows**. The only Q₂ rows that the two inputs (H; C, u) can feed are therefore the KC and P rows, so my Q₂ must reproduce exactly these.
3. **Maxwell row** [checked, own code]: I expanded S = −(1/48)√g F·F with g^{ab} = η − H, √g = 1 + ½tr H and F = dC (d → p). The polarized cubic gives KC_key = S₃^pol(H, C, C_key at −(h+p)). The linear Hessian agrees with the primitive `kinetic` on 26 nonzero calibration entries, with ratio 1. The result **equals R's KC entry**: −2, −2, −8 on the three packets, at the single mask e₅f₅t.
4. **Gravitino row** [checked, own code]: I used Michishita (2.4) and (2.6), δψ_m = D_mξ + (1/288)(Γ_m{}^{abcd} − 8δ_m^aΓ^{bcd})F_{abcd}ξ, rewritten as (1/12)Γ_m slash(F) − (1/4) slash(ι_mF).
   - The world gammas use the symmetric vielbein at first order in H: Γ^a = E^a_αΓ^α and Γ_m = e^α_mΓ_α, with e = 1 + H/2.
   - Antisymmetrized products are taken explicitly; ξ = r·1 and P = ψ/r.
   - The H-independent part agrees with the primitive `matter_prime` flux map, with ratio 1.
   - The H × C cross terms **equal R's six P entries** on all three packets.
   - The cross term ¼ω(H)Γ_aΓ^b·w with w = r·u, u = 1/4 is zero on these packets [checked: the linear symmetric-frame spin connection annihilates 1 when h·x = 0]. That agrees with "vanishes by h·x = 0".
   - Lorentz compensation in the symmetric frame acts only through gravitino inputs, of which there are none here [checked as reasoning].
   - Raising ψ with η, in the frame (−½H·ψ⁽⁰⁾) or with g (−H·ψ⁽⁰⁾) gives the same P rows, because H·ψ⁽⁰⁾ = 0 on these packets [checked]. So these tests do not fix that coordinate convention, and nothing here depends on it.
5. ⇒ The mixed I₂ entry H = x⊗x, together with ℓ₂ as stated, solves (2) on the KC, P and KH rows. No other rows occur. [checked on three packets]

## Scope

- [checked] These are three exact rational packets, not the polynomial identity in all momenta. The replay's 28 evaluations with the quadratic-homogeneity argument extend it to all momenta [reported].
- [reported] Signs follow from calibrating the linear parts against the primitive D. That is a consistency check within the insertion-map conventions, not a re-derivation of those conventions.
- Status of R_rem = 0, combined with my earlier sealed reports:
  - [checked] The twelve-source cancellation.
  - [checked on three packets each] The metric–metric I₂ = 0 (KH and P rows) and now the mixed I₂ = x⊗x (KC and P rows, no KP).
  - [checked as reasoning] The (2,2,2,2) projection logic.
  - [checked] The §4 weight count (seven rows).
  - [reported] The §4 homological inputs, and all of §5 (quartic-primitive list, rank 3 → 5, determinant −162, CE minor 5669268480).

Under human direction. No helper agents were used.
