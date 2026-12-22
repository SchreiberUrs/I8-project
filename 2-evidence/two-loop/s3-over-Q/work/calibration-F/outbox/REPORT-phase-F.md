# REPORT — the phase of the couplings against the holomorphic trace (FOLLOWUP-001)

Calibration agent (Fable), I8 project, 26 November 2026, 11:04Z to 11:50Z, one core, a few CPU-minutes.
Labels: *proved* (written argument here), *checked* (a computation that could have failed), *reported* (taken from a file or paper), *heuristic*, *conditional*, *open*.
Independence: `work/orientation/`, `work/orientation-F/`, `work/classical-sign/`, `work/link-term/` were not opened.
This report continues `REPORT-calibration-F.md` (718e52b7…). It replaces the paragraph "Which reading is physical" of its §5 and settles the binary of its §6. Two corrections to that report are in §5 below.

## Verdict

**In the physical weight every coupling of the action — in particular the two Chern–Simons-type couplings U and K₅ — carries a common factor ±i relative to ∫(·)∧d⁵z.** Equivalently: the loop parameter of the holomorphic-trace frame is ħ/(±i); equivalently: **T_phys = −T_geom**.

- With the calibrated joint constant T_geom = +1/(248832 π¹⁰): T_phys = −1/(248832 π¹⁰), **L = +1/972, target c = +9/512**. S3 measured +9/512. **Reading: cancellation.** *(conditional: on the items of §4)*
- The rule is *proved* (§1) from two statements the chain itself makes — the weight is exp(S₊/ħ) with S₊ = −S_E, and the constant 𝒯 is normalized by ∫du∧dz e^(−zu) = 2πi — and it is *checked* on three solved physical cases (§2), among them the one asked for: a Chern–Simons coupling against the loop anomaly of a holomorphic theory.
- The chain as used takes the couplings of S₊ (real numbers, coefficients against the space-time measure) and combines them with a constant that belongs to the trace ∫(·)∧d⁵z. The two traces differ by the phase i⁵ per trace, i.e. by −1 at two loops. This is the item listed as unchecked in `audit-units/AUDIT-units.md` §7 and the "matching condition T_phys = T_geom" of `REPORT-pi0-T.md`.
- The value −1/(248832 π¹⁰) is numerically π0's original constant: the separated formula lacked the Koszul sign (−1) and was used with real couplings, which lacks the phase (−1).

## 1. The rule and its proof

Notation: Witt-unit coordinates z_j = (x_j + i y_j)/√2, b_j = z̄_j, real t; Tr_hol(f) = ∫ f (∧_j db_j∧dz_j) dt, the trace of 𝒯 (`REPORT-pi0-integral.md`); Tr_E(f) = ∫ f d¹¹x, the Euclidean Lebesgue measure; d = 5.

1. **Tr_hol = κ·Tr_E with κ = ±i^d.** *(proved; checked: 2×2 determinant = i)* db∧dz = i dx∧dy for each complex direction. |κ| = 1, so magnitudes are untouched, in agreement with the exact match of |c|.
2. **Tr_hol on the Euclidean slice is ± the analytic continuation of the real Lorentzian volume form.** *(proved; checked numerically: determinant i^(d+1), equal to −1 for d = 1 and d = 5, imaginary for even d)* With t = i·t_L: dt∧Π(db_j∧dz_j) = i^(d+1) dt_L∧Π(dx_j∧dy_j). The same determinant multiplies the components of an ε-tensor, so a Chern–Simons-type term with a real Lorentzian coefficient has a real coefficient on the Witt-component tensors.
3. **The physical weight.** *(proved, standard count)* Physical perturbation theory is exp(iS_L/ħ) with the Feynman contour. A graph with V vertices, E propagators and L loops carries i^V from the vertices, i^E from the propagators and i^L from rotating the L loop integrals; divided by the i of iΓ this is (−1)^E, the sign of the formal expansion of exp(S/ħ) with propagator −S″⁻¹. So the physical effective action is that of the formal weight exp(S_f/ħ), real ħ, with the same real couplings c_j as vertex factors and the **Euclidean Lebesgue** loop measure: S_f = Σ c_j Tr_E(tensor_j) = −S_E. This is the chain's own S₊ (`REPORT-pi0-stage11.md` §1).
4. **Conclusion.** S_f = Σ c_j Tr_E = Σ (c_j/κ) Tr_hol. Against ∫(·)∧d⁵z each coupling is c_j/κ = ∓i·c_j. In Lorentzian words, by statement 2: exp(iS_L/ħ) = exp(±(i/ħ) Σ c_j Tr_hol), the i is that of exp(iS). A common factor f on all couplings multiplies the classical side K₅³U⁴w/G⁵ by f and the loop side G⁷U⁵w¹³ by 1/f, so the target by f² = −1 *(checked arithmetic)*. Equivalently 𝒯 for the real couplings is κ²·T_geom = −T_geom.

Remarks.
- For the two Chern–Simons-type couplings this is the familiar factor i of a metric-independent term in a Euclidean weight: as form integrals, ∫γ∂γ∂γ and ∫γ c₄(∂∂μ) are Tr_hol of their Witt components, and exp(iS_L) is unchanged by the rotation of the contour. For the other couplings the factor comes from statement 1. Both are the same statement in the frame of 𝒯; only U and K₅ matter for the target (first report, §5).
- Field redefinitions cannot remove the factor: the target is the invariant K₅³W¹²/(G¹²U𝒯) and scales with the square of a common factor of the action.
- Literature in line with this *(reported)*: Gwilliam–Williams (arXiv:1810.06534) find the anomaly (2πi)^(−d) j(ch_{d+1}) in the holomorphic-trace frame and then adopt ħ = (2πi)^d (their §3.5), an imaginary value for odd d; Delduc–Lacroix–Magro–Vicedo (arXiv:1909.13824, eq. (1.2)) write the four-dimensional Chern–Simons action as (i/4π)∫ω∧CS(A).

## 2. Solved physical cases

Each case is evaluated with the rule of §1 and with the chain's rule (the same real couplings, real ħ, constant of the holomorphic or form trace). `code/phase_checks.py`, output `phase_checks.json`.

| Case | (a) physical action | (b) form against the trace | (c) known loop/tree relation | Rule of §1 | Chain's rule |
|---|---|---|---|---|---|
| **P3**, d = 1: U(1) Chern–Simons at level k with a chiral boundary fermion | S_L = (k/4π)∫A dA + boundary Weyl action, weight exp(iS_L) | bulk: Chern–Simons-type coupling k/4π against the form; boundary: a (1,0) theory, anomaly from the two-vertex wheel with tree-normalized kernel against ∫(·)dz̄∧dz | anomaly inflow: an **integer (real) level** cancels the one-loop chiral anomaly | wheel coefficient = ∓1/(4πi) *(checked, upper faces, L = 1 and 3; π0 has the same value)*; tree = i k/4π; ratio **real** ✔ | tree = k/4π, ratio **imaginary**: no real level could cancel ✘ |
| **P1**, d = 0, two loops, form-type term | S_L = ∫p dq, weight exp(iS_L/ħ) | ∫p dq is its own form integral | [q,p] = iħ; Moyal bracket (2/ħ)sin(ħΠ/2): the ħ³ term is **−** ħ²/4 times the ħ term on labelled contractions | (iħ)²/4 = −ħ²/4 ✔ *(checked: Weyl algebra with p = −iħ∂: c₁ = iħ, c₃ = −iħ³/4)* | +ħ²/4 (the sinh of the formal real weight) ✘ |
| **P0**, d = 0, two loops, metric-type term | H = p²/2 + ω²q²/2 + λq³ | Lebesgue measure dτ | second-order shift of the ground state, −11λ²ħ²/(8ω⁴) (Rayleigh–Schrödinger) | theta and dumbbell graphs with the rule: −11λ²ħ²/(8ω⁴) ✔ *(checked, exact)* | same (no holomorphic direction, no form-type term) |
| anchor B of the first report, d = 1 | βγ with a real coefficient against dx dy | coefficient/κ against ∫(·)dz̄∧dz | bilinear invariants (level, central charge) positive | two-loop/tree = +λ²/(2(2π)²) ✔ | −λ²/(2(2π)²) ✘ |
| **P4** *(reported, exact)*: Chern–Simons, SU(2), unknot | (k/4π)∫CS | — | ⟨W⟩ = 2cos(π/(k+2)) = 2 − π²/k² + …: the second-order term is negative; in x = 2πi/(k+2) it is 2cosh(x/2) = 2 + x²/4 | expansion parameter imaginary ✔ | — |

P3 is the case of the FOLLOWUP: a physical Chern–Simons coupling, the holomorphic form of the theory it must cancel against, and a nonzero loop/tree relation whose sign and reality are known. The one-loop constant of the holomorphic-trace frame is (2πi)^(−1)/2, an imaginary number; the tree term can cancel it for a real level only if the Chern–Simons coupling enters as i·k/4π against the same trace. Scope: I matched the phase, not the factor conventions between α dA and my test jet *(the ratio is 1.0 with my normalization; only its reality is used)*.

P1 is the two-loop instance for a form-type coupling, P0 the control that the count of statement 3 gives the right sign and value for an ordinary term at two loops.

Not done: a two-loop solved physical case with holomorphic and real directions together. I know of none (first report, §1). The rule does not depend on the loop order: it is a statement about the weight and the trace, and it is checked at one loop with a holomorphic direction (P3, anchor B) and at two loops without (P0, P1).

## 3. Application to S3

The chain's numbers *(reported: `AUDIT-units.md` §9.3, agent A's units)*: stripped G = U = −1/8, W = 1/2, per unit trace volume v = −1/64 times these, H² = G³U/W⁶ = 64, loop multiplier L = 4·(−1)⁷·H²·(𝒯π¹⁰), classical multiplier C = −1/55296.

| | 𝒯 π¹⁰ | L | target −C/L | S3 = +9/512 reads |
|---|---|---|---|---|
| chain as used: real couplings with T_geom (joint) | +1/248832 | −1/972 | −9/512 | doubling |
| **physical weight (§1)** | **−1/248832** | **+1/972** | **+9/512** | **cancellation** |

*(checked arithmetic, `phase_checks.json`)*

## 4. What the conclusion rests on

1. The mathematical chain of the first report (joint constant; package Wick, mark and chart signs; B's antibracket; BF sign; sign(K₅U)), with its labels. The transfer of the Koszul sign from D = 2 to D = 6 is reported, not recomputed.
2. **The chain's couplings are the coefficients of the real action** — of S_L against its measure, equivalently of S₊ = −S_E against d¹¹x — on the package's Witt-component tensors, per unit *odd* volume of the trace frame. *(reported: `GATE-A2.md` l. 206 "Remove the common action prefactor … formal Fourier exponentials"; `REPORT-pi0-stage6.md` "The physical three-form state pairing has coefficient one"; `REPORT-pi0-stage11.md` §1; `AUDIT-units.md` §9: only the six odd charges are converted, by real speeds ±1/2.)* No file multiplies a coupling by a phase, and no file multiplies ħ_str by one. If someone shows that the four numbers already are coefficients against ∫(·)∧d⁵z of the physical exponent — they would then be ∓i times the coefficients of S₊ — the conclusion reverses. I see no way for real rational numbers obtained by real algebra from the action to be that.
3. The overall normalization of the release's action against the physical one is real (it is fixed on the Einstein and kinetic terms). An overall sign is harmless at two loops.
4. Not examined: independence of the loop normalization from the ghost background r·1 with r² = −2 (`AUDIT-units.md` §9.4); the link term; π0 to π3; hypothesis 7; the CPY input. These are untouched.

Label of the S3 reading: **conditional** on items 1 to 4. Under the project's rules it remains a conditional statement about the twisted model on the 262 tests.

## 5. Corrections to `REPORT-calibration-F.md`

- §5, "The arithmetic of the two readings": I quoted the couplings as "W = −1/128, G = 1/512, U = −1/512" with "H² = G³U/W⁶ = 64" and labelled the line *checked arithmetic*. For that triple the product is −64. The triple is the auditor's listing, in which U refers to π0's tensor; H² = 64 belongs to agent A's units (G = U = +1/512). The values L = ∓1/972 and the targets are the chain's and are unaffected; the label should have been *reported*. Found when `phase_checks.py` computed the product.
- §5, "Which reading is physical" and the verdict item 3: superseded by §1 of this report. The two hand bookkeepings mentioned there are reconciled by statements 2 and 3: the i of exp(iS_L) against the continued Lorentzian volume, or the phase κ between the Euclidean measure and ∫(·)∧d⁵z; they are the same factor.

## 6. Files

`work/calibration-F/code/phase_checks.py` (run: `nice -n 19 python3 phase_checks.py`, about 20 s), output `work/calibration-F/phase_checks.json`. Notes: `NOTES.md`.
