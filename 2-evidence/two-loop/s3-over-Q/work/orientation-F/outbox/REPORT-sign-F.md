# REPORT — orientation-F (Fable): the sign of the two-loop term relative to the classical term (FOLLOWUP-001)

Second orientation agent, I8 project, 26 November 2026, 09:47Z to 10:16Z. Under human direction. One core, about 3 CPU-minutes for this part.
Not opened: `work/orientation/`, `work/calibration-F/`, `work/classical-sign/`, agent A's RESPONSE-065, and π0's `RESPONSE-058-common-L.md` and `RESPONSE-059-sign.md`.
Read: `twisted/pi0/outbox/REPORT-pi0-integral.md`, `REPORT-pi0-T.md`, `CONVENTIONS-units.md`; `twisted/shared/sign-check/` (`pi0-sign.json`, `A-T.json`, `COMPARISON.md`); `audit-units/COMPARISON-units.md`; the verdict table of `audit-sign/AUDIT-sign.md`; B's `RESPONSE-020.md`, `cochains.py`; the package. Wang–Williams and Gwilliam–Williams were not opened; what I use from them is stated and re-derived here.
Labels: *proved* / *checked* / *reported* / *forecast* / *heuristic* / *conditional* / *open*.

## 1. Verdict

**In the normalization in which the classical term is B's sewing with a plus sign, the constant of the loop integral is**

    𝒯 = −(2πi)⁻¹⁰/243 = +1/(248832 π¹⁰).

**Its magnitude is the one in use. Its sign is opposite to the one in use** (`(2πi)⁻¹⁰/243 = −1/(248832 π¹⁰)`, from π0, repeated by A and by the audit). *(proved by the derivation of §§3–6; checked by three computations that could have failed, §7; in conflict with π0's sign, not adjudicated)*

- **Where the difference is.** One sign: the Koszul sign between the real direction and the five holomorphic directions, `(−1)^(C(6,2)·(C(13,2)+C(11,2))) = −1`. It is the same as writing the 13 edge kernels with `d⁵u` before `dw` instead of after it, `(−1)^(5·13)`. The product of the six single-direction two-forms, taken as commuting factors, agrees with π0's formula with sign +. *(checked, §7)*
- **Which order is right.** The kernel must be the identity on a tree edge for the trace used at the vertices. For the trace `∧ d⁵z` and the orientation (complex orientation of C⁵) × dt, this is `K = e^(−Δz·u − w²) (dw/√π) ∧ Π_i (du^i/(2πi))`, real differential first. The kernel written `d⁵u dw` with the same positive coefficient is minus the identity on every tree edge. π0's report writes "volume d⁵u dw". *(proved: one Gaussian integral; checked on trees with 1 to 5 edges)*
- **Consequence for the target** *(conditional on the factors that are not mine: `sign(K₅·U) = −1` for `βκ > 0`, the corrected magnitudes, `𝒯_phys = 𝒯_geom`)*: `sign(c) = sign(K₅·U)·sign(𝒯) = −1`. The conditional target becomes **c = −9/512**. S3 gave `c ≡ +9/512` at the first prime: the same size, the opposite sign. In that reading the two-loop term does not cancel the obstruction at positive `α`; it has the size that would cancel it at the opposite sign of `βκ`.
- **What I ask the controller to check before using this:** whether π0's (and A's) trace calibration multiplies the six directions as commuting factors, and with which order of `dw` and `d⁵u` their kernel is the identity on a tree edge. The scripts of §7 reproduce both signs and say which convention gives which.

## 2. The equation, and what is input

`C·N·P + L·N·A = 0`, with (B's scaling law, `RESPONSE-020` §2)

    C = K₅³ U⁴ w / G⁵          (classical side: the third-order source of B's sewing, unit tensors, inverse pairing w)
    L = ħ² · 𝒯 · G_loop⁷ · U⁵ · w¹³,   G_loop = −G          (loop side: the package's sum, unit tensors)
    c = −C/L = K₅³ / (ħ² 𝒯 G¹² U w¹²),          sign(c) = sign(K₅·U) · sign(𝒯).

- `𝒯` is defined by: (two-loop obstruction of the theory with unit couplings on the package's tensors and propagator = w × the kernel that is the identity on a tree edge) = `𝒯 ×` (package sum `Σ σ·(−1)^(n_B)·D·I[N]`), in the master equation whose classical term is `+(c₅,c₇)` in B's sewing.
- **Inputs, not re-derived here** *(reported)*: `sign(K₅·U) = −1` for `βκ > 0` and the relation `α ↦ βκ`, `+CFF/6` (audited separately, FOLLOWUP-002); the magnitudes (`|c| = 9/512`); `𝒯_phys = 𝒯_geom`.
- **Re-derived here**: `G_loop = −G` (two lines, as in `RESPONSE-020`: `T(x₁,x₂,a; q) = (q·x₁)(x₂·a) − (q·x₂)(x₁·a) = −c₃(F;V₁,V₂)` for `q = −k₁−k₂`, transverse vectors) *(proved)*; everything in §§3–7.

## 3. What cannot matter

*(all proved; elementary)*

1. **Scale and sign of the pairing.** Under `ω ↦ λω` (action and pairing together) the `L`-loop obstruction scales as `λ^(1−L)`. So (two-loop)/(classical) scales as `λ⁻²`: real rescalings and all orientation reversals (`λ = −1`: orientation of R, order of the trace, overall sign of the pairing) drop out. **A factor `i` in the pairing changes the sign.** The phase `i⁻¹⁰` of `(2πi)⁻¹⁰` is of this kind: it is the difference between the holomorphic pairing `∫(·)∧d⁵z` and the real measure, `(2i)⁵` per unit of pairing. Whether the physical pairing is real in the holomorphic normalization is the question `𝒯_phys = 𝒯_geom`; this report does not touch it.
2. **The convention of the master equation.** If `Δ = s·∂_K` and `Q P = s(K_ε − K_L)`, `s = ±1`, a graph with `E` edges carries `s^E` and the classical bracket `s`. The ratio is `s^(E−1) = s¹² = +1`. So the short-heat insertion enters with the same sign as the classical bracket in every convention; with `s = +1` it enters `Θ = QI + ½{I,I} + ħΔI` with `+K_ε` (from `[Q, ∂_P] = Δ_ε − Δ_L`).
3. **Orientation of the edges.** The extended kernel `Φ_e` is even under `Δx ↦ −Δx`.
4. **Order of the edges and of the vertices.** `Φ_e` is an even form; the vertex forms `d⁵z_v ∧ L_v` change sign together with the product orientation. The edge order enters only through the orientation of the time simplex, and the Wick sign compensates it.

## 4. The classical sewing and the Wick sign are one convention

*(proved, from the docstring of `cochains.py`, `sigma()` in `i8theta.py` and the kernel)*

- A cochain `f(F;V₁..V_m)` is the function `f̂ = (1/n!m!) f·γ(F₁)…γ(F_n) μ(V₁)…μ(V_m)` of even `γ` and odd `μ`. B's `sew` is `B(f,g) = (∂_γ f̂)(∂ᴸ_μ ĝ)`: internal form last in `f`, internal vector first in `g`, shuffle sign. With `Δ₀ = Σ ∂_γ ∂ᴸ_μ` the Leibniz rule gives `{f̂,ĝ} = (−1)^|f| B(f,g) + (−1)^((|f|+1)|g|) B(g,f)`: this is B's `(c₃,f) = B(c₃,f) + (−1)^(v_f) B(f,c₃)` and `(c₅,c₇) = B(c₅,c₇) + B(c₇,c₅)`.
- In the loop, with superfields (`μ` totally odd, `γ` totally even): a contraction replaces `μ(x)` in place by the propagator form (odd) and deletes `γ(y)`. Sorting the 13 propagator forms into edge order costs the sign of the permutation from the slot order of the `μ`'s (BF pairs in the order of the tensor `T(μ₁,μ₂,γ)`, the vertex with the external `μ` as `T(internal, external, γ)`, external `μ` last) to the edge order. This is `sigma()`. In operator form: `(p₁D₁)…(p_nD_n) = (−1)^(n(n−1)/2) (p₁…p_n)(D₁…D_n)` and the left derivatives give the same factor again.
- The kinds B, Sp, Sm and the hubs of the kernel are this tensor `T` with the slots in edge order.
- So `σ_pkg` is the Wick sign in the generating-function convention of the classical sewing, and "package BF tensor = −classical BF cochain on the same ordered inputs" means `G_loop = −G` with no further sign.

## 5. The heat insertion and the orientation of the time simplex

*(proved)*

- Extended kernel `Φ_e = K_{T_e} − dT_e ∧ p_e`, `p = Q^GF K`, `P = ∫p dT`, `dP = K_ε − K_L`. Checked by hand in one real and in one complex direction: `e^(−w²)dw/√π = K_T − dT∧p_T` with `p_T = d*K_T = (s/2T)k_T`; `e^(−zu)du/(2πi) = K_T − dT∧p_T` with `p_T = ∂̄*K_T = z̄ e^(−r²/2T)/(4πiT²)`.
- `ψ := ∫_positions Π_e Φ_e ∧ Π_v d⁵z_v` (dT-forms first) is a 12-form on the 13 edge times with `ι_E ψ = 0`: `ψ = φ·ι_E(dT₁∧…∧dT₁₃)` in edge order. Its component with the kernel at edge `e₀` is `f_{e₀} = φ T_{e₀} (−1)^(pos(e₀)−1)`.
- The insertion of `K_ε` at edge `e₀` into the edge-ordered product of the odd forms `p_e` carries `(−1)^(13−pos(e₀))` (from the operator order). The two alternating signs cancel: the obstruction coefficient of a labelled graph is

      σ · (tensor contraction) · ∫_P φ |dμ|,       P = projective space of the edge times, positive measure.

  This is "positive radial orientation in edge order", as in π0's report. The 13 faces cover `P` once.
- The cochain is the density relative to `d⁵z` at the vertex that is not integrated, for the loop term and for the classical bracket alike; in the bracket the one integrated vertex with its kernel gives `+1` (tree identity).

## 6. The kernel and the integral

*(proved; the sorting sign also checked by a determinant, §7)*

- **Tree identity.** With `u = Δz̄/(2T)`, `w = Δs/(2√T)`, orientation `o = Π_i (dz̄^i∧dz^i/(2i)) ∧ dt`: `dw∧d⁵u∧d⁵z = (2i)⁵ o / (2√T (2T)⁵)`, so `∫ c′ e^(−Δz·u−w²) dw∧d⁵u∧d⁵z = c′(2πi)⁵√π`. Hence `K = e^(−Δz·u−w²) (dw/√π)∧Π_i(du^i/(2πi))`. Since `d⁵u∧dw = −dw∧d⁵u`, the form `e^(…) Π(du^i/(2πi))∧(dw/√π)` is `−K`.
- **Sorting.** `Π_e [dw_e d⁵u_e]` (edge-major) = `Π_dir [∧_e du^dir_e]` (direction-major) with sign `(−1)^(C(13,2)·C(6,2)) = +1`. Each block is `β_dir ∧ [∧_v dζ^dir_v]` with a two-form `β_dir` in the `dT`. The eleven-forms sorted to vertex-major: `(−1)^(C(6,2)·C(11,2)) = −1`. Then `Π_v [dt_v d⁵z̄_v d⁵z_v] = (2i)⁵⁵ Π_v o_v` with no further sign. Total sorting sign `ε = −1`. Only the real direction against the five holomorphic ones contributes: `5·(C(13,2) + C(11,2)) = 5·133`, odd. For a tree (`E = V−1`) the two signs cancel.
- **Gaussian integrals.** Per holomorphic direction `π¹¹/det M · β(z̄* = M⁻¹k)`, `M = BᵀT⁻¹B/2` (no contraction between antiholomorphic factors); real direction `π^(11/2)/√det M′ · E[β₀]`, `M′ = BᵀT⁻¹B/4`. All positive. Phases: `(2πi)⁻⁶⁵ (2i)⁵⁵ π⁵⁵ = (2πi)⁻¹⁰`.
- **Result.** With `L = BᵀT⁻¹B`:

      ψ = ε · (2πi)⁻¹⁰ · 2⁶⁶/(π det(L)^(11/2)) · β₀ ∧ β₁* ∧ … ∧ β₅*,        ε = −1.

  The saddle `u* = B z̄*/(2T)` is the flow of momentum along the edges and equals the package's `y_r + S_{r,e}`, sign included *(checked, §7)*; this matters because the numerator has odd degree 17.

## 7. The three computations

*(checked; all in `work/orientation-F/work/`; exact or 40-digit arithmetic; each could have failed)*

| | Test | Result |
|---|---|---|
| S1 | `s_density.py`: `ψ` of §6 at random edge times and integer momenta, unit numerator, against π0's density `(2πi)⁻¹⁰ χ D_Z (1/8π) Π x_r^(5−n_r−1/2)` in the chart (x_A, x_B, cumulative fractions); `R` = mine / π0's | **R = −1.000000000000000** in 10 of 10 (five shapes, two seeds). In the same runs: `ψ` is basic (13 components, relative spread 10⁻³⁹); the sign of the chart Jacobian is `χ = (−1)^(n_B)` in 10 of 10; `u* = y + S` to 10⁻³⁹ |
| S2 | `s_sorting.py`: the 78 × 78 Jacobian determinant, which is the coefficient of `Π_{e≠e₀}dT_e ∧ Π_v[dt_v dz̄¹_v…dz̄⁵_v]` in `Π_e[dw_e du¹_e…du⁵_e]`, against the coefficient of the product of the six single-direction two-forms | ratio **−1** in 30 of 30 (five shapes, three `e₀`, two seeds): the sorting sign is confirmed with no sorting by hand |
| S3 | `s_tree.py`: the same bookkeeping, with all constants, on random trees with 1 to 5 edges | exactly **+1** with the kernel `dw∧d⁵u`; `(−1)^n` with the kernel written `d⁵u∧dw` with the same coefficient |

What S1 shows beyond the sign: π0's formula is reproduced in magnitude at every point, with its `1/(8π)`, its exponents, `D_Z`, the chart sign `χ`, and `|𝒯| = 1/(248832 π¹⁰)` with `D_pkg = +243·D_Z` (`V_r = Z_r·[[−2,1],[1,−2]]`, determinant 3 per axis). *(checked)* So the magnitude of the loop constant is confirmed independently of π0, B and A.

By hand, for the real direction alone (three parallel edges, one position): `dw₁dw₂dw₃ = (t²/32 (T₁T₂T₃)^(3/2)) · ι_E(dT₁dT₂dT₃) ∧ dt`, positive, mass `+1/4`, as in π0's report. So the real direction agrees with π0 with sign +, and by S1 and S2 the five holomorphic ones together do too. *(proved for the real direction; checked for the product)*

## 8. Comparison with the sign in use

- π0's formula is `(2πi)⁻¹⁰ G⁷J⁵W⁻¹³ σ χ D_Z I`. Mine is the same with `−(2πi)⁻¹⁰`.
- The product of the six single-direction results, taken as commuting factors, gives π0's sign. The same sign is obtained in the correct exterior calculus if the 13 kernels are written `d⁵u∧dw` with positive coefficient and the vertex traces are `∧d⁵z`: `(−1)^(5·13)`. That kernel is minus the identity on a tree edge (S3), so with it the classical bracket would be minus B's sewing, and the relative sign of the two sides of the cancellation equation would again be mine (§3, item 2).
- If instead the trace is interleaved so that `d⁵u∧dw` is the identity, each of the eleven integrated vertices carries the opposite sign as well, and the result is again mine (`(−1)^(13+11) = +1` relative to §6).
- So I find no consistent convention in which the loop constant, relative to `+`B-sewing, is `+(2πi)⁻¹⁰/243`. *(proved within my derivation)* I have not seen π0's code; I do not know at which step the sign is fixed there. *(open)*
- The entry "`𝒯 = (2πi)⁻¹⁰/243`: sign `i⁻¹⁰ = −1` derived; `+243` convention" of the sign audit is consistent with this: the phase and the 243 are as stated there; the additional Koszul sign is not among its items.

## 9. Consequence for the reading of S3 (plain)

1. With `sign(K₅·U) = −1` (input) and `G_loop = −G`: `sign(c) = −sign(𝒯)` was the rule in use, written for `𝒯 < 0`. With `𝒯 > 0` the conditional target is `c = −9/512`, `b³_package = +9/512`.
2. S3 at the first prime: `c ≡ 40501245 ≡ +9/512`. The registered proportionality (31 conditions) is not affected. The comparison of the sign is: target `−9/512`, measured `+9/512`.
3. The second-prime prediction of Addendum 05 (`+9/512`) is a prediction of the measured number and stands as such; what changes is which value means cancellation.
4. All of this is conditional on the inputs of §2 and on `𝒯_phys = 𝒯_geom`. By §3 item 1, a relative factor `i` between the physical pairing and the holomorphic one would reverse the sign once more; so that identification now decides the sign.

## 10. Limits

- The derivation of §§3–6 is mine alone and was done in one session; S1–S3 test its sorting, its constants and its normalization, not the statements of §4 and §5, which are proved on paper only. *(the Wick/sewing identification and the face orientation: proved, not machine-checked)*
- I did not derive `sign(K₅·U)`, the unit conversion, or the magnitudes; I did not open the literature PDFs.
- That `p_tot` defined by `Π_dir Φ_dir` is `Q^GF K` for the product metric is checked direction by direction and taken for the product. *(heuristic for the product; any `P` with `dP = K_ε − K_L` gives the same class)*
- The package's `I[N]` is taken to be π0's positive-measure integral (`(1/4)E_Dirichlet(½,½,½) = (1/8π)∫Πx^(−1/2)`; path moments `1/n!`); this was read from the code and is covered by the blind theta tests. *(checked by reading; reported for the tests)*

## 11. Files

`work/orientation-F/work/`: `s_density.py`, `s_density_seed1.out`, `s_density_seed8.out`; `s_sorting.py`, `s_sorting_seed3.out`, `s_sorting_seed14.out`; `s_tree.py`, `s_tree.out`. Notes: `NOTES.md`, section "FOLLOWUP-001".
