# REPORT — FOLLOWUP-001 (i): normalization of the characteristic quintic where K₅ enters c and where P is built

Physical-reads auditor (Fable), I8, 26 Nov 2026 (from 20:09Z). Written only in `work/physical-reads-F/`. I did not open
`work/physical-reads-G2/` or `work/standby-G2/`. No S3/p2 residue and no target value was used to choose anything.
Labels as before: proved / checked / reported / conditional / open.

## Verdict

**Consistent: f = 1.** The quintic that defines K₅ (π0's unit seed) and the quintic from which the classical column P is built
(B's `c5`, char0's determinant-normalized block) are the same polynomial with the same normalization: polarized, no 4!, no 1/4!,
no ½, no 1/16. The coupling βκ_seed in K₅ is the release's βκ, and the factor ½ in dG₇ = ½G₄² + βκX₈ is accounted for by +CFF/6 with no
extra factor on the CX₈ term. **c is unchanged.**

The one thing I did not re-derive is the *sign* of the map from reduced cochains to superfield functionals (spectator wedge). I checked that
both sides use the same determinant orientation. A uniform change of the spectator convention multiplies W, G, U, K₅ by the same sign s,
and c by s² = 1. The remaining sign chain is that of `COMPARISON-sign.md` and `REPORT-classical-sign-C.md` (reported, already audited).

## 1. The two normalizations, side by side

| Item | Where K₅ enters c (π0 stages 7–8, my reads) | Where P is built (B `build_c5_c7.py`, char0 `classical_five.py`) | Label |
|---|---|---|---|
| leading block (one form, four vectors) | det(a,h₁,…,h₄)·det(x_i·h_j) × spectator factor | B: det5([a; k₁..k₄])·det4(x_a·k_b), asserted on a random frame; char0: det[h_j(x_i)]·⟨*(h₁∧…∧h₄),a⟩ = det(h₁..h₄,a) | checked (code reading) |
| 5×5 determinant orientation | a first | B: a first; char0: a last; det(h₁..h₄,a) = (+1)·det(a,h₁..h₄) (four transpositions) | proved |
| 4×4 determinant | det(x_i·h_j) | det(x_a·k_b) = det[h_j(x_i)] (same matrix) | proved |
| combinatorial factor | none: K₅ is the coefficient of ε₁⋯ε₅ (four distinct vector labels, "no 1/4!") | none: cochains evaluated on distinct legs; Ward and sewing equations without symmetry factors (§3) | checked |
| coupling | βκ_seed, κ_seed multiplying tr R⁴ − ¼(tr R²)² | release: L₁ = κ(CX₈ − K̄₁₁), X₈ = tr R⁴ − ¼(tr R²)² (vector trace), source βκX₈ | reported (release text), consistent with my reads |
| curvature normalization | R^a_b = ½R^a_{bcd}dx^c∧dx^d (my code; Gate A2's "four factors 1/2") | not used on the twisted side; it enters only through K_read | checked |
| ½ from G₄²/2 | action +CFF/6 and +βκ CX₈ ⇒ C-equation ½F∧F + βκX₈ (δ(CFF/6) = ½ δC∧F∧F) | release: dG₇ = ½G₄² + βκX₈ | proved |

## 2. The physical read equals 8× the very polynomial used for P, in general position

**Checked** (`code/seed_general.py`). Earlier reads used basis-aligned packets. Here h_i ∈ span(e₁..e₄) and x_i ∈ span(f₁..f₄) are random integer
vectors with x_i·h_i = 0, each μ leg carries the spectator θ(x_i) = Σ_k x_i^k b_k, and the γ leg is the source-free Y combination at p = −Σh_i.
The polarized contact (sum over the 24 orderings in X₈, curvature two-forms with the ½, lowered C, coordinate orientation) equals

    8 · det(a,h₁,…,h₄) · det(x_i·h_j) · det X        (X_{ik} = x_i^k)

exactly on three random configurations (2957312, 4917248, 20480000). The first two factors are B's/char0's c₅ polynomial; det X is the
spectator factor of the superfield trace (θ(x₁)θ(x₂)θ(x₃)θ(x₄)·b₅t = det X·b₁⋯b₅t). So the read is per *exactly* that polynomial; a hidden
4! or ½ in general position would have shown. (Sign: +8 is my lowered-form orientation; the files' raised convention gives −8, as in the first report.)

## 3. Both sides use CE-polarized conventions

**Checked (reading B's and char0's code and report):**
- δ_V merges each unordered pair of vector legs once, with the unit Lie bracket (x_i·h_j)x_j − (x_j·h_i)x_i, and each vector–form pair once with
  (x·h)a − (x·a)h. This is {S_BF, ·} for the polarized kernel μ₁ⁱμ₂ʲ(p_iγ_j − p_jγ_i) with G′ = W′ = 1.
- δ_F uses *(h_i∧a_i∧h_j∧a_j) once per pair. This is {S_J, ·} for the polarized kernel εγ₁p₂γ₂p₃γ₃ with U′ = W′ = 1 (all six orderings equal).
- The second-order equation δ_V c₇ + B(c₅,c₅) = 0 has 35 = C(7,3) sewings on (one form, seven vectors), each once. This is the polarized coefficient
  of ½{S₅,S₅}: the two copies are distinguished by which one carries the external form, so the ½ cancels the double count.
- The third-order source is B(C₅,C₇) + B(C₇,C₅) (126 + 84 subsets), each configuration once. This is the polarized coefficient of {S₅,S₇}.
- The readout (S₂ − S₁)/8 is common to A and P and cancels in c (reported, audit-units §1).

With these conventions a rescaling of c₅ by f rescales c₇ by f² and P by f³. P is built from the det-normalized c₅, so f = 1.

## 4. The multiplier K₅³U⁴/(G⁵W) re-derived (proved)

Write S = W·kin + G·BF + U·J + K₅·c₅ with every term CE-polarized and c₅ the det-normalized seed. Put μ = aμ′, γ = cγ′, S = HS′ with unit primed
W, G, U. Then a = W/G, c² = W²/(GU), H = Wac and the primed quintic coefficient is b = K₅a⁴c/H = K₅W²/G³ = b_tw. The BV bracket scales as 1/H. So
½{S,S} at order b³ is H·b³·P(μ′,γ′⁹) = H b³ a⁻¹c⁻⁹ P(μ,γ⁹) = K₅³U⁴/(G⁵W)·P, where P is exactly the polarized {S₅,S₇} of the primed theory with unit
seed, i.e. char0's column. This agrees with audit-units §2.

**Checked (arithmetic):** with stripped U = 1/8, G = −1/8, W = 1/2 and |K₅| = α/2 (βκ = 2α), |K₅³U⁴/(G⁵W)| = 2α³. This equals |μα³| from Gate A2's
μ = 2σ³/g₀ = 2(1/2)³/(−1/8). The two routes agree in magnitude. Their signs follow the sign of K₅ (+βκ/4 ordinary, Gate A2 (13); −βκ/4 twisted, stage 8)
together with the relative sign of the two unit quintics. That is the sign chain audited elsewhere; I did not redo it.

## 5. βκ versus βκ_seed and the conversion to α (reported, scope note)

π0's κ_seed and the release's κ are defined identically (coefficient per β of C∧X₈, same X₈, vector trace, standard curvature two-form). The further
conversion βκ = 2α uses Gate A2 (15), λ/κ = 1/2 with t₀ = 1 (the combination λ₀/t₀ = 1/2 is invariant under the alternative K₄ convention). This is
outside the quintic-normalization question. As a heuristic cross-check, the standard R⁴ superinvariant normalizations (t₈t₈R⁴ with coefficient
1/(3²·2¹³) and C∧X₈ with 1/192, in common units) give κ/a = 3²·2¹³/192 = 384, Gate A2's κ = 384a.

## 6. Not checked / conditions

- The sign of the reduced↔superfield (spectator) map for each vertex shape. I only showed that a uniform convention cancels (s²).
- char0's proof that the released column is {S₅,S₇} for the det-normalized c₅ (reported; I read the report and code structure, I did not rerun the
  338 CPU-s sewing). B's c₅ scale assertion is modular (mod P); char0's normalization is exact over Q (reported).
- Item (ii) (completion R_rem = 0): separate report.

## Replay

`code/seed_general.py` (exact, about 60 s on one core); the other numbers come from the first report's scripts.
