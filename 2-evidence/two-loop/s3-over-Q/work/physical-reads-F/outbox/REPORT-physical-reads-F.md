# REPORT — independent recomputation of the four physical reads (κ_W, E with geo, J, K_read)

Physical-reads auditor (Fable), I8 project, 26 Nov 2026, 19:03Z–19:37Z. Written only in `work/physical-reads-F/`.
I did not open `work/physical-reads-G2/` or `work/standby-G2/`. No S3 or p2 residue and no target value was used to choose anything.

Labels: *proved* (argument written here), *checked* (exact computation that could have failed, own code unless marked "replay"),
*reported* (taken from a file or the literature, not recomputed), *conditional*, *open*.

## Verdict

| Read | File value | My value | Verdict | Effect on c |
|---|---|---|---|---|
| κ_W (kinetic pairing, unit ghosts, per unit spectator volume) | −1/4 | \|κ_W\| = **1/4** on all 64 complementary spectator splits and at nonzero momentum; −1/4 in the natural graded convention, +1/4 in another consistent one | **confirmed** (magnitude; sign is a convention and enters only through even powers) | none |
| E (Einstein cubic on the Gate A2 / App. B test) | −1/2 | **−1/2** from √(−g)R and again from the ΓΓ density | **confirmed** | none |
| geo (BF kernel on the twisted representatives) | 2 | **2**; the γ representative (amplitude 8 ↔ e₃e₃) verified by an exact boundary solve | **confirmed** | none |
| G_unit = E/geo | −1/4 | **−1/4** on the stage-7 control and on two new packets | **confirmed** | none |
| J (CS coefficient, unit ghosts) | +1 | **−1** with differential forms in the coordinate orientation e₁…e₅f₁…f₅t; this is exactly −(file) because π0/Gate A2 wedge raised masks (det η = −1). \|J\| = 1 on two packets | **confirmed** (magnitude; sign is the common orientation convention, see §4) | none |
| K_read (CX₈ read per βκ_seed, unit seed) | −8βκ | **+8βκ** in my orientation = −8βκ in theirs; read = +8(det Z)² on three random Z | **confirmed** (magnitude; same common convention as J) | none |

**c is unchanged** (checked, `code/invariants.py`): c ∝ K_read³ κ_W¹² (geo/E)¹² / J · v⁻² = −2²¹(βκ)³ per the remaining common factors, identical
for the file values and for mine. Only the ratio K_read/J carries a sign into c, and K_read/J = −8βκ in both conventions.

**Convention-dependent intermediate signs** (checked): in my orientation b_tw = K₅W²/G³ = **−32βκ** and G³U/W⁶ = **+1/64**,
against +32βκ and −1/64 in the files. Both flip together, so c = b_tw³/(𝒯ħ_eff²) does not change. Statements in stage 8 that
"the sign of b_tw is fixed against P" hold only inside one fixed orientation convention for both the seed P and the CS term.

**Order.** For every read I derived first and then compared, but the file values were already known to me from the sources
the brief required as starting inputs (CONVENTIONS-units.md, AUDIT-units §3, Gate A2 §§5–9, π0 stages 6–9). None of the four reads
is a blind derivation. The independence lies in the read-out code: every action density, polarization, curvature, wedge,
orientation and Berezin sign was written by me (`code/`). The linear CJS→potential inclusion and the free symbol D(p) were imported
from `insertion_map.py`, as the brief permits.

## 1. What was imported and how it was tied to the action

- `insertion_map.include / differential / basis` (lifts of unit component-ghost inputs and the free shifted CJS symbol). *reported*;
  `check_free_symbol.py` replayed: D(p)² = 0 on 1386 columns and the twelve bottom equations (*checked, replay*).
- The Einstein Hessian block KH equals my second variation of √(−g)R, g = η + H (3 dense random trials; −175, −189, −203 on both sides)
  (*checked*, `code/check_eh.py`).
- The Maxwell block KC equals my second variation of −F²/48, F = dC (4 random trials) (*checked*, `code/check_maxwell.py`).
- Hence the lifts are normalized against the action (1/(2κ₁₁²) stripped) √(−g)R − (1/48)F² with unit Darboux pairing, and the overall
  action scale is λ = 1 relative to √(−g)R (*checked*).
- CS coefficient +CFF/6 in this normalization: *reported* (standard CJS normalization S = (1/2κ²)∫√−g(R − ½|F|²) − (1/12κ²)∫C∧F∧F, magnitude
  fixed by supersymmetry; the sign is a convention for C). X₈ = tr R⁴ − ¼(tr R²)² with the vector trace and L₁ = κ(CX₈ − K̄₁₁), dG₇ = ½G₄² + βκX₈:
  *reported* from `I8/1-papers/src/order-two/appendices/first-order.tex` (Proposition "First-order invariant and its normalization").

## 2. How c depends on the reads (proved; checked with sympy)

With W = κ_W s_μ s_γ/v, G = E s_μ² s_γ/(geo·v), U = J s_γ³/v, K₅ = K_read s_μ⁴ s_γ/v:

    K₅³W¹²/(G¹²U) = K_read³ κ_W¹² (geo/E)¹² / (J v²),   b_tw = K_read κ_W² (geo/E)³,   G³U/W⁶ = v² (E/geo)³ J / κ_W⁶.

s_μ and s_γ cancel identically. A factor 2 in κ_W or geo/E moves c by 2¹², in K_read by 2³, in J by 2. The signs of κ_W and of geo/E
enter c only through 12th powers. In unit-ghost coordinates the files have G_unit = W_unit = −1/4; I find |G_unit/W_unit| = 1 on three packets.
This is what the cyclic L∞ structure requires when the transferred μ-bracket is the Lie bracket in unit-ghost coordinates
(the polarized BF kernel μ₁ⁱμ₂ʲ(p_iγ_j − p_jγ_i) equals −γ·[μ₁,μ₂] on divergence-free μ, so |G| = |W|) (*proved* for the magnitude, given
stage 8's statement that the unit-ghost bracket is [x,y] = (x·k)y − (y·h)x, *reported*).

## 3. Read by read

### 3.1 E (Einstein cubic)

1. *checked* (`code/eh_cubic.py`): multilinear expansion of √(−g)R with g = η + Σε_k H_k e^{p_k·x}, ∂ → p, Witt metric η(e_i,f_i) = η(t,t) = 1,
   R^a_{bcd} = ∂_cΓ^a_{db} − ∂_dΓ^a_{cb} + ΓΓ − ΓΓ, R_{bd} = R^a_{bad}. Coefficient of ε₁ε₂ε₃ on momenta e₁, e₂, −e₁−e₂ and raised metrics
   f₂f₂, e₃e₃, f₃f₃: **E = −1/2**.
2. *checked* (`code/eh_gg.py`): the same from the ΓΓ density √(−g)g^{ik}(Γ^m_{il}Γ^l_{km} − Γ^l_{ik}Γ^m_{lm}), a code path without second derivatives: −1/2.
3. *checked*: a pure-gauge leg (p⊙ξ, unhalved) gives 0 on on-shell transverse legs. Reading the Gate A2 polarizations as *lowered* tensors gives 0,
   so "metrics f₂², e₃², f₃²" means raised tensors (a documentation ambiguity in Gate A2 §7 and stage 7, harmless).

Factor ledger: polarization 3! is inside the ε-coefficient; H enters as g = η + H (no factor 2 of g = η + 2h); |det η| = 1 so √(−g) has no extra
factor; no 3, no π. Sign: the R convention, shared with KH (step 1 of §1).

### 3.2 geo and G_unit

1. *checked* (`code/geo_einstein.py`): legs 1, 3 of the stage-7 control are pure raised metrics: μ = f₂ at h = e₁, mask 2 (b₂), amplitude −1/2 → f₂f₂;
   μ = f₃ at −e₁−e₂, mask 4 → f₃f₃. The unhalved product in H = −n⊙μ gives the factor 2 per μ leg, hence amplitude −1/2.
2. *checked*: the γ lift (amplitude 8, polarization e₃, mask 57 = b₁b₄b₅t) at h = e₂ is a single KP component, D(e₂)-closed; Iγ − e₃e₃ lies in the
   image of D(e₂) (own exact Gauss–Jordan, rank 437). Controls: e₃e₃ alone is not a boundary; Iγ − 2e₃e₃ is not a boundary. So the amplitude 8 is exact.
3. *checked*: kernel μ₁ⁱμ₃ʲ(p_iγ_j − p_jγ_i) = (−½)(−½)(1·8) = 2 (no ½: this is the polarization of ½μ²⌟∂γ for odd μ); spectator order
   (b₂,b₃,b₁,b₄,b₅,t) is even → **geo = +2**, G_unit = E/geo = **−1/4**.
4. *checked* (`code/g_unit_packets.py`): solving [D(p) | 66 metric columns]·z = Iγ for the pure-metric representative, I get G_unit = −1/4 on the control at unit
   amplitude (representative e₃e₃/8) and on two new packets: (μ=f₂@e₁,b₂; μ=f₁@e₂,b₁; γ=e₁@−e₁−e₂, rep e₁e₁/8) and (μ=f₄@e₃,b₄; μ=f₃@e₄,b₃;
   γ=e₃@−e₃−e₄, rep e₃e₃/8).
5. Logic (*proved*, given cyclic transfer at cubic order, *reported* from stage 9 §2): with all legs closed, S₃(H₁, Iγ, H₃) = S₃(H₁, H₂ + Dz, H₃) =
   S₃(H₁, H₂, H₃) = E, by the cubic master equation.

### 3.3 κ_W

1. *checked* (`code/kappa_w.py`, `kappa_w_signs.py`): Σ field·source of the CJS Darboux form between the full lifts Iμ(f₅) and Iγ(e₅) at h = 0, for all
   64 complementary splits J_μ ⊔ J_γ = {b₁,…,b₅,t}. Every split gives |pairing| = **1/4** exactly. The contributing blocks vary with the split:
   x/Kx (1 split), H/KH (6), u/Ku (5), P/KP (43 + 48), KC/C (15), Kc2/c2 (6), Kc1/c1 (1). In particular the H/KH and KC/C splits express κ_W
   directly in units of √(−g)R and −F²/48 (§1).
2. *checked*: with ω = F·K − K·F, Koszul factor (−1)^{|J_μ|} and the shuffle sign, the value is split-independent, **−1/4**. Another consistent
   assignment ((−1)^{n(n−1)/2} on both legs) gives +1/4. The sign is a convention; it enters c, b_tw and ħ_eff only through even powers.
3. *checked* (`code/kappa_w_h.py`): at three nonzero holomorphic momenta and eight splits each, −1/4 in the same convention.
4. The stage-6 midpoint (5 splits, ordered 1/8 times r² = −2) is *reported*; `component_midpoint.py` needs the Windows python-flint runtime and could not be
   replayed here. My 64-split read supersedes it for the magnitude.

Factor ledger: Darboux coefficient 1 per independent coordinate (KH carries the off-diagonal doubling, checked); the 1/4 is a product of chain
coefficients of D(p) (e.g. u = slash(x∧p)/4, r² = −2) that I did not re-derive; it is identical on every route. No 3, no π.

### 3.4 J

1. *checked* (`code/j_read.py`): lifts of the stage-9 packet: γ=e₃@e₁ mask 10 → single raised three-form e₃f₂f₄; γ=e₄@e₂ mask 5 → e₄f₁f₃;
   γ=e₅@−e₁−e₂ mask 48 → C = e₅f₅t plus KP. My own Y combination (stage 8 eq. (1) at p = −e₁−e₂) has lift (C = e₅f₅t, u = 1/4), source-free.
   The KP entries could not contribute anyway (the P-row has no C·C term); the μ terms in Y carry three spectators (seven in total) and vanish by
   spectator count; the ν term is free exact (*proved*, simple).
2. *checked*: polarized +C∧F∧F/6 (sum over the 6 orderings, 1/6 each), with C lowered and d → p, top coefficient in dx⁰∧…∧dx¹⁰
   (coordinate orientation e₁…e₅f₁…f₅t): **−1**. J kernel ε^{ijklm}γ₁_i(p₂)_jγ₂_k(p₃)_lγ₃_m, ε₀₁₂₃₄ = +1: −1 (all six orderings equal).
   Spectator wedge of masks (10, 5, 48): −1. Hence **J = −1** in my convention.
3. *checked* (`code/robust_jk.py`): second packet (γ=e₂@e₁ mask 12, γ=e₄@e₃ mask 3, Y@−e₁−e₃): CFF/6 = −1, kernel +1, spectator +1 → J = −1.
4. *checked (replay + code reading)*: `check_higher_stage9.py` gives +1 because `polarized_cs` wedges raised masks with raised momenta (§4).

Factor ledger: 1/6 (*reported*, CJS/SUSY), 3! orderings, unit coefficients in the descents c₁→c₂→C; u = 1/4 drops (antifield-free packet). No 3 left over, no π.
Sign: orientation convention (§4).

### 3.5 K_read

1. *checked* (`code/k_read.py`): the four μ lifts (x_i = f_{σ(i)}, spectator b_{σ(i)}, h_i = e_i) are pure H_i = −2x_i x_i; I₁Y at h₅ = −Σe_i is (C = e₅f₅t, u = 1/4).
2. *checked*: own linearized curvature two-forms R^a_b = ½R^a_{bcd}dx^c∧dx^d = p∧Γ^a_{·b}; polarized X₈ = Σ over the 24 orderings of tr R⁴ − ¼(tr R²)²; wedge with
   the lowered C. On σ = (1234) and on σ = (12)(34) the read is **+8 per βκ_seed**; the unit seed det(a,h₁…h₄)·det(x_i·h_j)·(spectator sign) is +1 on both.
   Hence **K_read = +8βκ** in my convention.
3. *checked* (`code/robust_jk.py`): stage-8 family x_j = f_j, h_j = Σ_i Z_ij e_i with random off-diagonal Z (det Z = −19, −8, −48): read = +8(det Z)² exactly,
   seed = (det Z)². So K_read = +8βκ for every Z tested, including the trace-pair-dominated case.
4. *proved*: the quartic attachments are independent of h_i (merged momentum h_i + p = −Σ_{j≠i}h_j, merged metric x_i x_i), so they do not contribute
   to the degree-(2,2,2,2) projection that defines K₅; the contact term is homogeneous of that degree, so its value on any packet is its projection.
5. *reported* (stage 8 §§2, 4, release): two-metric I₂ = 0, vanishing of the local quartic class, absence of tensorial F-linear one-C terms at this weight.
6. *checked (replay)*: `characteristic_projection.py` (8, 0, −1, −8) and `check_characteristic_stage8.py` (K₅/(βκ) = −1/4, b_tw/(βκ) = +32).

Factor ledger: (½)⁴ from the curvature two-forms; (−2)⁴ = 16 from the lifts; 24 orderings; fourth trace 8; ¼ on the trace pair; no 1/4! in the
seed (by its definition). No 3, no π. Sign: orientation convention (§4).

## 4. The orientation convention (proved; checked)

For any 11-form, the raised-index top coefficient is det(η⁻¹) = −1 times the lowered (differential-form) coefficient, since η is the Witt
involution with five transpositions. Gate A2 (`cubic_cs_bridge`, `characteristic_read`) and π0 (`check_higher_stage9.polarized_cs`) wedge raised
masks. Their reads of both topological terms are therefore −(mine): (J, K_read) = (+1, −8βκ) versus (−1, +8βκ). Both terms carry the same
convention, and the release fixes their relative sign intrinsically (dG₇ = ½G₄² + βκX₈ comes from +CFF/6 and +βκCX₈ with the same ∫). So
K_read/J = −8βκ in both conventions, and c is unchanged. The absolute CS sign (the C-sign convention) also cancels from c for the same reason.

Small finding (shortcoming, not an error): CONVENTIONS-units.md and stage 9 call "+1" the *physical* CFF/6 read without saying that it is the raised
(contravariant) top coefficient. With differential forms in the stated coordinate orientation it is −1. Any consumer that evaluates the seed P with
lowered forms but takes U from the files (or the reverse) would flip the sign of c.

## 5. Not checked by me / conditions

- The fermionic and pure-ghost rows of D(p) (RS block, SUSY rows, q = r·1 with r² = −2) were imported. κ_W and the γ→metric amplitude 1/8 run through
  them. Their normalization cancels from G/W and, as a γ-rescaling, from c; but the pure-ghost normalization is shared with the stage-6 speeds and v.
  Consistency between D(p)'s q and the charges used for v belongs to the frame question, outside these four reads (*open* here).
- CS coefficient 1/6 (*reported*, literature). Cyclic transfer at cubic order (stage 9 §2, *reported*).
- The seed normalization (polarized, no 1/4!) must be the one used for B's c₅ vertex; c depends on it as a cube (*not checked*).
- The conversion βκ → α (Gate A2 §7, λ/κ = 1/2), ħ_str, 𝒯, v, the trace frame: outside scope.

## 6. Replay

All in `work/physical-reads-F/code/`, exact rationals, Python 3 + numpy + sympy, one core under `nice -n 19`; each run 5–30 s, total well under 0.2 CPU-h.
`eh_cubic.py`, `eh_gg.py`, `check_eh.py`, `check_maxwell.py`, `geo_einstein.py`, `g_unit_packets.py 0|1|2`, `kappa_w.py`, `kappa_w_signs.py`,
`kappa_w_h.py`, `j_read.py`, `k_read.py`, `robust_jk.py`, `invariants.py`. Shared helpers: `fr_common.py`, `forms.py`, `dmatrix.py`.
The running log with every result as it was obtained is `NOTES.md`.
