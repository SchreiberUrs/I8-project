# Physical reads κ_W, E (with geo), J, K_read: independent recomputation (G2, Opus)

Agent G2, activated 26 Nov 2026 19:10Z by the controller's ACTIVATE.md. Work folder `work/physical-reads-G2/`. Scripts: `g2common.py`, `read_J.py`, `read_K.py`, `read_E.py`, `read_geo.py`, `read_geo_exact.py`, `read_W.py`, `read_W_signs2.py`, `combine.py`. Log: `NOTES.md`. I did not open `work/physical-reads-F/`. I did not use the S3 or p2 residue, or the value 9/512, for any choice. The work used one core under `nice -n 19`, every call took under 3 s, and the total was well under 0.05 CPU-hours.

## Verdict

| Read | File value | G2 value | Verdict |
|---|---|---|---|
| κ_W | −1/4 (stage 5 §4, stage 6 §3) | −1/4; magnitude 1/4 on all 64 splits | **confirmed** |
| E, geo | E = −1/2, geo = 2, E/geo = −1/4 (stage 7, Gate A2 §7) | E = −1/2; geo = 2 with an exact rational certificate | **confirmed** |
| J | +1 (stage 9 §3) | +1 | **confirmed** |
| K_read | −8βκ_seed (stages 7–8) | −8βκ_seed for the bosonic contact | **confirmed for the bosonic contact.** Completion R_rem = 0 is reported (stage 8), not re-derived. |

Consequently W = +1/2, G = −1/8, U = +1/8 and K₅ = −βκ_seed/4 are reproduced from the four reads together with the already twice-checked s_μ = −1/4, s_γ = −1/8, v = −1/64 [checked, `combine.py`]. Then K₅³W¹²/(G¹²U) = −2²¹(βκ_seed)³ [checked arithmetic]. Since nothing differs, c is unchanged from the file's value; I did not recompute ħ or 𝒯 [not in scope].

Sensitivity of c [checked algebra]: c ∝ K_read³ κ_W¹² (E/geo)⁻¹² J⁻¹. The signs of κ_W and E/geo drop out. A common reversal of the 11d orientation, or of the sign of C, flips K_read and J together and leaves c invariant (`combine.py`).

**Order used.** For all four reads I had read the stated values in the source reports before writing code; the task's source list required those files. So these are **non-blind recomputations**. In each case the code computes the number from scratch, and I compared only after running it. Imported primitives: the lifts `include`/`physical` and the component symbol `differential`/`kinetic` from `pi0/insertion_map.py`. Everything else is my own code: exterior algebra, Witt metric, Clifford module, CS and C∧X₈ polarizations, Einstein expansion, RS bilinear, spectator signs and linear algebra. It does not use the read-out routines of `A2-clifford-lab.py` (`eh_vertex`, `cubic_cs_bridge`, `characteristic_read`, …).

## 1. Orientation and action conventions

- [checked, arXiv html of Michishita 1606.08171v2] (2.1): S₀ = ∫e[R − (i/2)ψ̄Γ^{μνλ}D_νψ_λ − F²/(2·4!) + … + σ/144² εAFF]. Since 3!·4!·4! = 3456 and 144² = 20736, the CS term is (σ/6)A∧F∧F, matching "+CFF/6". With ψ̄ = −iB (Gate A2 §5) and ψ = rP, r² = −2, S_RS = −½B(ψ,Γ∂ψ) = B(P,Γ∂P).
- [checked] Comparing raised multivectors with e₁∧…∧e₅∧f₁∧…∧f₅∧t (the "multivector orientation") reproduces the project's numbers. Lowering every index and evaluating on dx⁰…dx¹⁰ (the "form orientation") reverses every 11-form read by the global sign perm(dual) = −1. Both J and K_read below use the multivector orientation.
- [heuristic, documentation] CONVENTIONS-units.md and Gate A2 §6 ("coordinate volume e₁⋯e₅f₁⋯f₅e₀") do not say which of the two readings is meant. c does not care. Any comparison of the sign of K₅U with an external ε-convention must use the multivector reading.

## 2. J (CS coefficient in component-ghost units)

Packet: h = e₁, e₂, −e₁−e₂; γ = e₃, e₄, e₅; masks 10, 5, 48 (stage 9 §3).

1. [checked] The lifts are C = e₃f₂f₄, e₄f₁f₃, e₅f₅t (`im.physical`).
2. [checked] Polarized +C∧dC∧dC/6 = **+1** in the multivector orientation, the same for all six input orders (−1 in the form orientation).
3. [checked] The polarized J = ∫γ∂γ∂γ/6 kernel, ε₀₁₂₃₄ = +1, is **−1**. It equals the single term ε(γ₁,p₂,γ₂,p₃,γ₃). Control: replacing the first potential by its momentum gives 0.
4. [checked] Spectator wedge (b₂b₄)(b₁b₃)(b₅t) = **−1**.
5. ⇒ J = (+1)/((−1)(−1)) = **+1** [checked]; U = Jsγ³/v = +1/8.
6. [checked] The source-cancelling combination Y of stage 8 (1) gives exactly I₁Y = (C = e₅f₅t, u = 1/4) with no sources, at p = −e₁−e₂ and at p = −(e₁+e₂+e₃+e₄). The γ(e₅,48) lift alone has 6 and 12 KP entries respectively (±4 at the second momentum). The source-free CS read on Y therefore measures the C's.

## 3. K_read (characteristic C∧X₈ contact, per βκ_seed)

Conventions: X₈ = trR⁴ − (trR²)²/4, R^a_b = ½R^a_{bcd}dx^c∧dx^d, R_{abcd} = ½(p_bp_ch_ad + p_ap_dh_bc − p_ap_ch_bd − p_bp_dh_ac), g = η + H, ∂ → p. Polarized means the coefficient of the distinct parameters, with no 1/4!.

1. [checked] Stage 7 packet σ = (1234), hᵢ = eᵢ, xᵢ = f_{σ(i)}, spectators b_{σ(i)}, γ = e₅ at mask 48. The lifts are Hᵢ = −2xᵢxᵢ and C = e₅f₅t. The physical read is **−8**: trR⁴ gives −8, the trace pair 0. The seed det(a,h)·det Z·(spectator sign) = (+1)(−1)(−1) = **+1**.
2. [checked] Stage 8 packet σ = (12)(34): physical **−8** (trR⁴ 0, trace pair −8), seed +1.
3. [checked] Three random off-diagonal Z: physical = −8(det Z)² and seed = (det Z)², as stage 8 (3) states.
4. ⇒ bosonic contact K_read = **−8βκ_seed** [checked]; K₅ = K_read·sμ⁴sγ/v = K_read/32 = −βκ_seed/4.
5. [reported, stage 8 §§1–5; not re-derived] The completion R_rem = 0 covers the twelve source components, the ten quartic attachments and the normal form of the quartic. Of that argument I checked: the Y identity (item 2.6) [checked]; that seven spectators on a balanced quintic vanish [checked as reasoning]; and that attachments independent of hᵢ die under the (2,2,2,2) projection [checked as reasoning]. The I₂ table values (x⊗x and 0), the quartic-primitive and rank arguments, and the CE minor 5669268480 are [reported].

## 4. E and geo (Einstein control)

1. [checked] The lifts μ(−½f₂, b₂) at e₁ and μ(−½f₃, b₃) at −e₁−e₂ are the pure metrics f₂f₂ and f₃f₃.
2. [checked] My own multilinear expansion of √g R (full inverse and √det to cubic order) gives the coefficient of ε₁ε₂ε₃ on (f₂f₂ @ e₁, e₃e₃ @ e₂, f₃f₃ @ −e₁−e₂) as **E = −1/2**. Controls: the quadratic form vanishes on opposite null waves. On e₃e₃/f₃f₃ at p = e₁+f₁ it gives +1 = p²h·h′/2, the standard TT sign, which agrees with the insertion map's TT symbol.
3. [checked as reasoning] Choosing the symmetric vielbein instead of g as the coordinate changes the cubic only by terms in which S₂ acts on a free cycle; those are zero here.
4. [checked over Q] At h = e₂, k = 0, the lift I(γ = e₃, mask 57) is the single source KP(7,6) = −1/2, and D I = 0. With Y = P(2,27) = −1/8, **D Y = I − (e₃⊗e₃)/8 exactly**: rank D(e₂) = 437, verified by direct multiplication. Hence e₃⊗e₃ ≡ 8·I(γ,57).
5. [checked] BF unit (p_iδ_jn − p_jδ_in)μ_a^iμ_b^jγ_n on (f₂, f₃; e₃, p = e₂) = +1. Spectator order (b₂)(b₃)(b₁b₄b₅t) has sign +1.
6. ⇒ geo = (−½)²·8·1·1 = **2**, E/geo = −1/4, G = −1/8 [checked]. The cubic on cycles is invariant under exact shifts of one leg, and with the pure-metric representative only the physical Einstein cubic enters [checked as reasoning].

## 5. κ_W (μ–γ pairing on unit component ghosts)

1. [checked] Full Darboux pairing ω(I_J(μ = f₅), I_{Jᶜ}(γ = e₅)) at h = 0, k = 0: magnitude exactly **1/4 on all 64 splits**. With the graded-antisymmetric pairing (field·source − source·field) and the Berezin sign sign(Jᶜ,J) of README-insertion-map, all 64 give the single value **−1/4**. Some other natural-looking sign rules give +1/4 uniformly. The sign is a convention and enters c only through κ_W¹².
2. [checked] Stage 5 route. The lifts have P₁ = ½f₅⊗e⁴⁵ (equal to stage 5's g) and P₂ = ¼e₅⊗e¹²³. Stage 5's s = −¼e₅⊗e¹²³; the ordered descent and the antisymmetrized Chen recursion give opposite representatives. My own Clifford module and B give −B(P₁,Γ_{atb}P₂) = −1/8, so the read is r²·(−1/8) = +1/4 with this P₂, i.e. **−1/4 with stage 5's s**. My RS bilinear equals the insertion map's Hessian contraction (2B(P₁,Γ∂P₂) = 1/4).
3. [checked by hand from Michishita (2.4), (2.6)] Descent magnitudes. |P₁| = ½ from ¼ω_{μab}Γ^{ab}ξ, with ω = ½(∂_bh_{μa} − ∂_ah_{μb}), on h = −2f₅f₅, p = f₄. |P₂| = ¼ from −slash(ι^μF)/4 on F = f₃∧f₁∧f₂∧e₅; the Γ_μ slash(F)/12 term annihilates 1.
4. ⇒ κ_W = **−1/4** [checked: magnitude by two routes; sign under the stated graded rule].
5. [open, outside this task] κ_W scales with the normalization of the charge-conjugation bilinear (−iB). So do the translation speeds behind v and the endpoint factors. I used the Gate A2 §5 package as stated and did not re-derive its internal consistency.

## 6. Small observations (none changes a read)

- [checked] Stage 6 still prints K₅ = +βκ_seed/4 and b_tw = −32βκ_seed "conditionally". Stage 8 and CONVENTIONS supersede this with −βκ_seed/4 and +32βκ_seed. My bosonic contact agrees with stage 8. A reader of stage 6 alone could take the stale sign.
- [reported] Gate A2 (13) gives the ordinary restored five-wave read k = +κ/4. The twisted K₅ = −βκ_seed/4 differs in sign through the seed's det Z and spectator signs, both checked above. I did not reconcile (13) with the twisted read beyond that.
- [checked] The γ(e₅,48) lift has 12 KP entries at the stage-7/8 momentum but 6 at −e₁−e₂. The "twelve components" in stage 7 refer to that momentum.

Under human direction. No helper agents were used.
