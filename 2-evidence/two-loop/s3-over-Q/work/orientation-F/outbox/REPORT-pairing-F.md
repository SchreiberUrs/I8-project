# REPORT — orientation-F (Fable): the factor i between the physical pairing and the holomorphic one (FOLLOWUP-003)

Second orientation agent, I8 project, 26 November 2026, 10:48Z to 10:59Z. Under human direction. CPU: seconds.
Not opened: `work/orientation/`, `work/calibration-F/`, `work/classical-sign/`, agent A's RESPONSE-065, π0's RESPONSE-058/059.
Read for this part: `audit-units/AUDIT-units.md` (§§5–7 and the second seal), `I8/2-evidence/two-loop/gateA/GATE-A2.md` (§5, §8, §9), the first half of arXiv:2111.03049 through a fetch tool (machine-assisted; the second half was not read).
Labels: *proved* / *checked* / *reported* / *forecast* / *heuristic* / *conditional* / *open*.

## 1. Verdict

**There is a factor i.** In a Witt frame with `e_i·f_j = δ_ij`, `e₀² = 1` (the frame of Gate A2), the physical weight is

    exp(−S_E/ħ) = exp(i·S_M/ħ) = exp( (±i/ħ) · ∫ vol_hol · L ),        vol_hol = dt ∧ Π_a (dz̄^a ∧ dz^a),

where `L` is the Lagrangian density with the real (rational) coefficients of that frame. So the physical action is `±i` times the same expression written in the holomorphic normalization `∫(·)∧d⁵z`, with modulus exactly 1. *(proved, elementary; checked by a determinant in two real forms, §4)*

**Hence `𝒯_phys = −𝒯_geom`.** *(proved from the scaling of §3, given the conditions of §6)*

**Together with REPORT-sign-F** (`𝒯_geom = −(2πi)⁻¹⁰/243`):

    𝒯_phys = +(2πi)⁻¹⁰/243 = −1/(248832 π¹⁰).

This is numerically the value in use. The conditional target is then `c = +9/512`, as in Addendum 05; its magnitude is unchanged because the factor has modulus 1. *(conditional on the inputs named in REPORT-sign-F §2: `sign(K₅·U) = −1`, the magnitudes)*

**Two statements have to be kept apart.** The chain in use has `𝒯_geom = +(2πi)⁻¹⁰/243` and `𝒯_phys = 𝒯_geom`. I find `𝒯_geom = −(2πi)⁻¹⁰/243` and `𝒯_phys = −𝒯_geom`. The product is the same. I derived each sign without using the S3 value; the first was sealed before this question was put. That the two changes cancel, and that the result is the measured sign, is a fact I report and did not aim at.

## 2. What the question is

- The loop constant `𝒯_geom` is computed for an action `I = W∫vol_hol·γ(∂̄+d)μ + G∫… + U∫…` whose couplings are coefficients relative to the holomorphic top form, with weight `exp(I/ħ)`.
- The master equation is homogeneous in the BV pairing: under `ω ↦ cω` the bracket and `Δ` both scale by `c⁻¹`. So the normalization of the pairing by itself has no effect; what enters is `I/ħ`. *(proved)*
- The question is therefore: when the physical `I = −S_E = iS_M` is written as `∫ vol_hol · (…)`, are its coefficients real?

## 3. The scaling

*(proved; B's scaling law)* If all four couplings `W = 1/w`, `G`, `U`, `K₅` are multiplied by `ρ`:

    loop side      ħ² 𝒯 G_loop⁷ U⁵ w¹³        ↦ ρ^(7+5−13) = ρ⁻¹
    classical side K₅³ U⁴ w / G⁵              ↦ ρ^(3+4−1−5) = ρ⁺¹

The ratio scales as `ρ⁻²`. For `ρ = ±i` it changes sign and keeps its modulus. So if the couplings of the unit chain are real coefficients relative to Lebesgue measure, and the holomorphic coefficients are `±i` times these, then `𝒯_phys = −𝒯_geom`.

## 4. The measure

*(proved; checked exactly: `work/p_measure.py`, output `p_measure.out`)*

With `z = (x + iy)/√2`, so that `∂_z·∂_z̄ = 1`: `dz̄∧dz = i·dx∧dy`. Two real forms of the same complexified Witt frame:

| Real form | Frame | `vol_hol / d¹¹x` | Weight | `I` |
|---|---|---|---|---|
| Euclidean R¹¹ | `e_a = (∂_x − i∂_y)/√2`, `f_a = ē_a`, `a = 1..5`; `e₀ = ∂_τ` | `i⁵ = i` | `exp(−S_E/ħ)` | `(+i)·∫vol_hol·L` |
| Minkowski R^(1,10) | `e₁ = (∂_t + ∂_x)/√2`, `f₁ = (∂_x − ∂_t)/√2` real null; four complex planes; `e₀` spacelike | `−i⁴ = −1` | `exp(iS_M/ħ)` | `(−i)·∫vol_hol·L` |

In both the frame satisfies `e·f = 1`, `e·e = f·f = 0`, and `I² ∝ −1`. In the Euclidean form the `i` comes from the five complex planes; in the Minkowski form from the weight. The two are continuations of each other, as they must be.

The coefficients of `L` in such a frame are real: the metric components are 0 and 1, and the frame ε-tensor is `i⁵` (Euclidean) or `i⁴` (Minkowski) times the real one, which makes the Chern–Simons term real in frame components in both forms (in Euclidean real coordinates it carries the usual `i`). *(proved)*

## 5. How each source normalizes the pairing

| Source | What it fixes | Label |
|---|---|---|
| Raghavendran–Saberi–Williams | `∫^Ω α = ∫ α∧Ω`, `Ω = d⁵z`; action `S_BF,∞ + gJ` with the factors ½ and ⅙ only; no factor `i` or `2πi` anywhere; `g` can be absorbed, `ħ ↦ ħ/√g`; no statement on `exp(S/ħ)` against `exp(iS/ħ)`. So the model is in the holomorphic normalization and its relation to the physical `ħ` is left open, including the phase | reported (first half of the paper, machine-assisted) |
| `cochains.py`, the package | algebra only: pairing `⟨V,F⟩ = x·a`, propagator `δ` between a `μ` end and a `γ` end; no measure, no `ħ` | checked by reading |
| Gate A2 §5 | "Remove the common action prefactor 1/(2κ₁₁²)… Use formal Fourier exponentials, with derivatives represented by p. … Witt vectors e_i, f_i with e_i·f_j = δ_ij and e₀² = 1"; the cubic reads are coefficients of the densities of the standard action (Einstein ΓΓ, `+CFF/6`, `−F²/(2·4!)`); loop counting is restored through `ℓ_P⁹ = 2ħκ₁₁²/(2π)⁸` | reported |
| unit audit | the trace frame is the unit-speed frame of `∂̄ + d`; couplings "per unit trace volume" `W = −1/128`, `G = +1/512`, `U = −1/512`, all real; its §7 lists as not checked "a possible convention… `dz∧dz̄ = −2i dx∧dy` against Lebesgue stripping of the physical action… another per-loop factor `(2i)^{±5}`, changing c by `−2^{±10}`" | reported |

- The "trace volume" of the unit chain is the volume of the form generators (`b_a ↔ dz̄^a`, `b₀ ↔ dt`, at unit speed). It is not the spacetime measure. The spacetime measure enters nowhere in the classical chain: formal exponentials and stripped deltas suffice for trees.
- The physical action is an integral with Lebesgue measure. So the couplings of the unit chain are coefficients relative to `d¹¹x`, and by §4 the holomorphic coefficients are `±i` times them. *(proved, given that reading of the unit chain: condition (a) of §6)*
- The item of the unit audit is this factor. In the Witt normalization `e·f = 1` it is `i^{±5}` per loop without the powers of 2 (those belong to `z = x + iy`). So `c` changes by `−1` exactly, not by `−2^{±10}`. *(proved)*

## 6. Conditions

The verdict holds if:

- (a) the couplings of the unit chain are the real frame coefficients of the physical Lagrangian density, relative to Lebesgue measure. *(reported: Gate A2 §5, §8; I did not replay Gate A2 or π0's stage 6)*
- (b) the loop expansion is the standard one, `exp(−S_E/ħ)` or `exp(iS_M/ħ)` with real `ħ`. *(standard)*
- (c) the form generators of the twisted fields are `dz̄^a`, `dt` at unit speed with real coefficients, in coordinates dual to the same Witt frame. *(reported: unit audit, `λ = 1`, speeds ±1/2 measured there on formal real momenta)*
- (d) `𝒯_geom` is the constant for couplings relative to `vol_hol`. *(proved in REPORT-sign-F: the kernel is the identity for `∫(·)∧d⁵z`)*

What would change it: a phase in (c), for instance a Fourier convention `∂ = ip` used in one of the two frames and not in the other. With formal exponentials on both sides, as stated in Gate A2 and in the unit audit, there is none. *(reported)*

## 7. A consistency remark

*(heuristic; recalled, not looked up)* In two dimensions the physical `βγ` system has the weight `exp(−S_E)` with `S_E` a real multiple of `∫d²x β∂_z̄γ`, and the operator product `γ(z)β(0) ~ 1/z`. In the holomorphic normalization this is `exp((1/ħ_hol)∫dz∧β∂̄γ)` with `ħ_hol` proportional to `2πi`. The loop factor `(2πi)⁻¹` per complex dimension of the holomorphic trace is cancelled by the same factor in `ħ_hol`, and physical loop coefficients are real. In five complex dimensions and two loops this is the statement `i⁻¹⁰·(i⁵)² = +1`, i.e. `𝒯_phys/𝒯_geom = −1` relative to real couplings.

## 8. What this means for the reading of S3 (plain)

1. With REPORT-sign-F and this report, the constant that multiplies the package sum, for the couplings of the unit chain, is `(2πi)⁻¹⁰/243`, the number already used. The conditional target stays `c = +9/512`.
2. Under the conditions of §6 the premise "`𝒯_phys = 𝒯_geom`" of the files holds with a minus sign, and by REPORT-sign-F the sign of `𝒯_geom` in the files is reversed as well; used together they give the same product. A record that corrects only one of the two would get the opposite sign.
3. Nothing here bears on `sign(K₅·U)`, on the magnitudes, on π0–π3, or on the link term.

## 9. Limits

- §4 is elementary and exact. The step from it to the verdict is the reading (a) and (c) of files I did not replay.
- I did not check that the absolute loop normalization is independent of the background of the supersymmetry ghost (`r² = −2`); the unit audit lists this as open, and it could carry a sign.
- The second half of arXiv:2111.03049 was not read.
- No part of this was computed in the physical theory; it is a statement about how one action is written in two normalizations.

## 10. Files

`work/orientation-F/work/p_measure.py`, `p_measure.out`; notes in `NOTES.md`, section "FOLLOWUP-003".
