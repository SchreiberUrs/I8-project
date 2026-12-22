# REPORT — absolute calibration of the loop/tree sign chain

Calibration agent (Fable), I8 project, 26 November 2026, 09:24Z to 10:40Z, one core, under 0.1 CPU-hour.
Labels: *proved* (written argument here), *checked* (a computation that could have failed), *reported* (taken from a file or paper), *heuristic*, *conditional*, *open*.
Independence: `work/orientation/` and `work/orientation-F/` were not opened. The numbers C = −1/55296 and L = −1/972 are used as the statement of the chain under test, as given in my prompt.

## Verdict

**The three mathematical links of the chain give the right sign. The fourth link, physical normalization, is not fixed by anything in the chain and I could not calibrate it absolutely; it is reduced to one phase.**

1. **Classical sewing ↔ joint loop integral ↔ QME defect sign: right.** *(checked on solved cases; proved for the steps listed in §3)* Tested end to end on the smallest mixed case, C × R with the single two-loop shape θ(1,2,2), by an evaluation from the definition that uses no Schwinger-face orientation. The same engine reproduces the two exactly known pure sectors (Moyal product; βγ operator product). Outcome: the two-loop constant in the holomorphic-trace frame is the **joint** one, T = −(2πi)⁻² = +1/(4π²) at d = 1. The package's Wick sign, mark sign (−1)^(m−1), chart sign and D_Z·I reproduce the definition exactly. Agent B's classical antibracket uses the same contraction operator as the loop *(reported: read in `stages/cochains.py`, not rerun)*.
2. **S3 reading in these conventions: doubling.** *(conditional on the chain's own premise in item 3)* With T_joint = +1/(248832 π¹⁰), L = −1/972, target −9/512, measured +9/512.
3. **Physical normalization: undecided, and it is the only place left for a compensating sign.** *(proved for the reduction; open for the value)* The target depends on the couplings only through K₅³/U and (W/G)¹² (§5). So its sign is the chain's sign times one factor: (phase of the two Chern–Simons-type couplings U and K₅ against the trace ∫(·)∧d⁵z in the physical weight)². The chain assumes this is +1 (real "+CFF/6" used with the holomorphic-trace constant; premise "T_phys = T_geom"). If the two couplings carry the factor i that a Chern–Simons term has in a Euclidean weight — equivalently, if they are real against the real measure — the factor is −1, L = +1/972, the target is +9/512 and S3 reads **cancellation**. No file derives this phase. The one solved case that tests such a step (βγ with a real Euclidean action) shows that a phase of this kind is physical and is invisible to a magnitude analysis such as the "speeds" audit.

So: **doubling in the chain as written; undecided as a statement about the physical theory**, with one identified binary to settle (§6).

## 1. Why an absolute calibration is needed, and what kind is possible

- **No consistency identity can fix this sign.** *(proved)* With exactly one real direction, the reflection t → −t maps each propagator form to minus itself and changes the orientation of the configuration space of n vertices by (−1)^(n−1); a graph integral is therefore (−1)^(loops) times itself. All odd-loop integrals vanish (Gaiotto–Kulp–Wu, arXiv:2403.13049, §3.8, for the real factor α_Γ). In C^d × R the operations are: tree (2 vertices), two loops (2d+2 vertices, 2d+3 edges), four loops, …. Every quadratic identity (L∞, Wess–Zumino, Stokes on Schwinger space) and every identity linear in the anomaly (Ward, skeleton) is invariant under "two-loop term → −two-loop term". Only a solved case can calibrate the sign.
- **What is intrinsic.** *(proved)* For weight exp(S/ħ), S = S_free + I, one kernel family K_T with K₀ the identity kernel of the pairing and P = ∫Q_GF K_T dT, the ratio (two-loop defect of a labelled graph) : (tree bracket) is unchanged by K → −K, P → −P, Δ → −Δ and S → −S: the loop graph carries one K and an even number 2d+2 of P, the tree one K. It is also unchanged if the contraction kernels are placed at the back instead of the front of the word, provided tree and loop have the same parity of external odd legs, as P and A do on the detector (one vector leg): loop and trees with an odd number of external odd legs change sign together (checked, `toy11_ctrl.json`). It does change under ħ → iħ and under a change of the phase of the couplings against the trace. Hence the test is: *one* contraction operator for tree and loop, and the right Koszul sign in the oriented two-cycle integral.
- **Literature.** *(reported)* I found no published two-loop computation in a mixed holomorphic–topological theory with an independently known sign against the tree term (table in `PLAN-calibration.md` §1: Wang–Williams 2407.08667; Gwilliam–Williams 1810.06534; Gwilliam–Rabinovich–Williams 2107.06734; Costello 1610.04144; Budzik–Gaiotto–Kulp–Wu–Yu 2207.14321; Gaiotto–Kulp–Wu 2403.13049; Raghavendran–Saberi–Williams 2111.03049). GKW give the form of the C × R "bitriangle" but do not evaluate it and give no sign rule for the factorization ω = α·Πρ. Two pure sectors are solved exactly and are members of the same family of graphs (n = 2, E = 3).

## 2. The calibration

The family: two-loop defect graphs in C^d × R have 2d+2 vertices, 2d+3 edges, and every cycle has at least d+2 edges. d = 5: the five package shapes. d = 1: only θ(1,2,2). d = 0: θ(1,1,1).

**The definition used.** The scale-L defect of a labelled graph is Σ over edges e of (K_L on e, P(0,L) = ∫₀^L p_T dT on every other edge), with the extended edge form Ω = K_T + dT ∧ p_T normalized to the identity on a tree edge. These are ordinary integrals over [0,L]; no face of Schwinger space is oriented, no chart sign and no Stokes sign enters. The tree bracket is the same contraction with K₀.

| Case | Known answer | Engine, upper faces | File |
|---|---|---|---|
| **A**, d = 0, r = 1: θ(1,1,1), topological quantum mechanics | (labelled triple contraction)/(single) = +1/4 per (edge factor)²: Moyal, 2 sinh(ħΠ/2) = ħΠ + ħ³Π³/24 (Grady–Li–Li 1507.01812; GKW (3.28)) | 3∫K_L P² = 0.25000…, for L = 1 and 7/3 *(checked)*; Weyl algebra with three labelled pairs: [q₁q₂q₃, p₁p₂p₃] = c₁·Weyl(Σ q_i q_j p_i p_j) + c₃ with c₁ = −ħ, c₃ = −ħ³/4, c₃/c₁³ = 1/4, residual 0 *(checked)* | `anchors.json` |
| **B**, d = 1, r = 0: θ(1,1,1), free βγ | triple/single λ-bracket = c²λ²/2 for propagator c/z (residue of e^{λz}/z³); with tree-normalized kernel c = −1/(2πi): (2πi)⁻²λ²/2 | 3·Tr(K_L P² e^{λz}) = (2πi)⁻²λ²/2 to 12 digits, L = 1 and 5/2 *(checked)* | `anchors.json` |
| **C**, d = 1, r = 1: θ(1,2,2), toy BV theory with an odd field M and an even field G (parities of μ, γ), vertices MMG and GGG, 3 MMG + 1 GGG, one external M and one external G, holomorphic waves k_B, k_C | none in the literature; fixed by A, B and the definition | see below | `toy11_form.json`, `toy11_A.json`, `toy11_BC.json`, `toy11_C.json` |
| control, d = 2, r = 0: θ(1,2,2) on C² | — | same Koszul sign as C *(checked, exact)* | `toy20.json` |

**Test C, results.**

- *(checked, symbolic in T₁…T₅)* Fibre integral over the three relative vertices (vertex-major blocks dz̄ dt, tree edge = +1) of the ordered product of the five extended edge forms, K on edge m, p on the others:
  f_m = (−1)^(m−1) (2πi)⁻² k_B k_C T_m / (8π U^(5/2)),  U = AB + BC + CA,  A = T₁, B = T₂+T₃, C = T₄+T₅.
  Changing the edge order changes f_m only by the Koszul sign of the four odd forms p (6 of 6 controls).
- *(checked, exact rationals, 12 points × 5 marks)* f_m = −S_m, where S = (2πi)⁻² (dy_A ∧ dy_B) ∧ α is the separated expression of `REPORT-pi0-integral.md` built by machine: y_A, y_B the saddle currents on a₁, b₁ (Kirchhoff conditions verified at each point), α = (A dB∧dC − B dA∧dC + C dA∧dB)/(8πU^(3/2)). The form α alone is exactly the tree-normalized d = 0 form (anchor A); (2πi)⁻² dy_A∧dy_B alone is the tree-normalized (1,0) form (anchor B). Their product enters with **−1**: joint.
- *(checked, exact)* On C² the fibre-integrated form equals −(2πi)⁻⁴ (dy_A¹∧dy_B¹)∧(dy_A²∧dy_B²). The sign is the Koszul sign of regrouping direction-major pairs (A₁B₁)(A₂B₂)… into cycle-major blocks (A₁A₂…)(B₁B₂…), (−1)^C(D,2) with D odd directions per vertex. D = 2: −1 in both instances. D = 6: (−1)¹⁵ = −1; against the order (A₁…A₅, B₁…B₅, A_s, B_s) of π0's equation (1) this is the "five transpositions". *(the count for D = 6: proved as a count; that the joint order is the true one at D = 6: reported, three agents; checked here at D = 2)*
- *(checked)* Wick: the honest rule (graded-commute each contracted pair to the front, replace by its kernel; the four p-contractions in any of the 24 orders, K last) gives s(m) = σ_perm · (−1)^(m−1) for six colourings and slot orders, all five marks, where σ_perm is the package rule of `SIGNS-theta.md` (odd slots in vertex order, internal slot → edge number, external → last). For trees the honest rule equals the same deletion rule (5 cases).
- *(checked, quadrature to 10⁻¹²)* Σ_m ∫_{T_m = 1, others in [0,1]} T_m/U^(5/2) = F₁ + 4F₂ = 2.09439510239 = 2π/3. Hence I[1] = 1/12, the Dirichlet value of π0's formula (1) at d = 1, n = (0,1,1). This also confirms numerically that the upper-face sum equals the total-collapse integral with no other faces. (A first Monte-Carlo estimate, 1.956 ± 0.028, was wrong: the integrand has infinite variance; it is kept in `toy11_BC.json` and superseded by `toy11_C.json`.)

**Assembled.** Two-loop defect of the labelled toy graph, unit couplings and pairing, holomorphic-trace frame:

  Θ₂ = σ_perm · (2πi)⁻² k_B k_C / 12 = [−(2πi)⁻²] · σ_perm · χ · D_Z · I,  χ = (−1)^(n_B) = −1, D_Z = k_B k_C, I = 1/12,

and the tree bracket is σ_perm,tree · 1. The package formula T·σχD_Z·I agrees with the definition **iff T = −(2πi)⁻² (joint)**; T_split gives the opposite sign.

## 3. Every sign step, with its status

| # | Step | Status |
|---|---|---|
| 1 | QME for weight exp(S/ħ): QI + ½{I,I} + ħΔI, the bracket being the cross term of Δ; lower kernel with coefficient +1 | proved (standard); the ratio tested does not depend on the sign of Δ, K, P |
| 2 | Edge kernel normalized to the identity on a tree edge, same tensor-product order for all traces | checked (engine: Tr K_T = 1; anchors) |
| 3 | Extended edge form Ω = K + dT∧p; moving the dT of the 2d+2 odd forms p to the front costs (−1)^C(2d+2,2) = +1 (d = 1: C(4,2) = 6; d = 5: C(12,2) = 66) | proved |
| 4 | Vertex-major fibre integration; the block of d+1 odd directions is even for d odd, blocks commute | proved; the transposition to direction-major costs (−1)^(C(n−1,2)C(d+1,2)), odd for d = 1 (3·1) and d = 5 (55·15) |
| 5 | Defect = sum over marks of (K on the mark, P elsewhere); the single-edge contraction faces vanish for holomorphic t-independent external waves (the contracted graph has a 2-cycle, its forms are parallel) | proved for d = 1; checked numerically (2π/3 to 10⁻¹²) |
| 6 | Radial orientation: the upper face T_m = L of the section {max T = L} is oriented by (−1)^(m−1) dT_{∖m}; this is the mark sign | proved; checked against the honest Wick rule |
| 7 | Wick sign by deletion of the odd endpoints in edge order; E(E−1)/2 even (10 at d = 1, 78 at d = 5) | checked (C); reported for d = 5 (π0, B, blind tests) |
| 8 | Real two-form α, positive on (A,B) | checked: it is the d = 0 form, anchored by Moyal |
| 9 | Holomorphic factor (2πi)⁻² dy_A∧dy_B per complex direction | checked: anchored by βγ |
| 10 | Koszul sign between the per-direction factors: (−1)^C(D,2), D = d+1 | checked at D = 2 (C × R and C²); reported at D = 6 |
| 11 | Chart sign χ = (−1)^(n_B); D_Z with rows (A components, then B components), columns in interior-vertex order; (−1)^C(5,2) = +1 against direction-major order | checked at d = 1 through the assembled comparison |
| 12 | I = (1/8π)∫Πx_r^(d−n_r−1/2)∫N with positive measures | checked at d = 1 (1/12) |
| 13 | Classical antibracket of agent B (`stages/cochains.py`: B(f,g) with dual bases x_i·a^j = δ, (S,S)/2 = B(S,S)) = deletion rule with +δ contraction; all blocks have an even number of vector legs, one external vector on the detector | reported (read in the code; not rerun) |
| 14 | BF tensor of the package = − classical BF cochain (G_loop = −G, factor (−1)⁷) | reported (three determinations, `sign-check/`) |
| 15 | sign(K₅·U) = −1 for βκ > 0 on the formal real couplings | reported (`sign-check/COMPARISON.md`) |
| 16 | Scaling law: classical side K₅³U⁴w/G⁵, loop side ħ²𝒯G_loop⁷U⁵w¹³ | reported (B, elementary); used in §5 |
| 17 | Phase of U and K₅ against the trace of 𝒯 in the physical weight | **open** (§5, §6) |

## 4. From d = 1 to d = 5

Every parity that enters steps 3 to 11 is the same at d = 1 and d = 5: the propagator form is odd, the heat form even, the vertex block even, C(2d+2,2) even, E(E−1)/2 even, Σn_r = 2d even, C(n−1,2)·C(d+1,2) odd, (−1)^E = −1, C(d+1,2) odd (1 and 15). The toy has the vertex pattern of the model (3 "BF" + 1 "J" with one external odd leg; 7 BF + 5 J with one external μ). *(proved for the parities; the transfer of step 10 to D = 6 rests on the reported determinants of the other agents)* The calibrated constant at d = 5, holomorphic-trace frame, for the package determinant D = 243·D_Z, is T = (−1)¹⁵ (2πi)⁻¹⁰/243 = **+1/(248832 π¹⁰)**. This confirms the step on which three agents agree. *(checked at d = 1; conditional on step 10 at D = 6)*

## 5. Physical normalization: what the calibration can say

- **Only one combination matters.** *(proved from step 16)* c_target = K₅³W¹²/(ħ²𝒯G¹²U), step 14 included (`TWISTED-STATUS.md` §3.3). (W/G)¹² is positive for any common phase of W and G; in particular the normalization and the phase of the holomorphic volume form drop out. The sign of the target is the sign of K₅³/(U𝒯) in the frame of 𝒯.
- **The frame of 𝒯.** *(proved)* π0's constant is computed with kernels normalized by ∫du∧dz e^(−zu) = 2πi, i.e. against the holomorphic trace ∫(·)∧d⁵z, in Witt-unit coordinates (heat kernel exp(−z z̄/2T)). There ∫(·) dz̄∧dz = i ∫(·) dx dy per complex direction, a pure phase. For a coupling with a real coefficient against the real measure, the coefficient against the holomorphic trace is that number divided by ±i^d.
- **A solved case of exactly this step.** *(checked, anchor B)* The βγ action with a real coefficient against dx dy has a real operator-product coefficient, so its two-loop/tree ratio is +λ²/(2(2π)²). Using the same real number with the holomorphic-frame constant (2πi)⁻² gives −λ²/(2(2π)²). A phase of the couplings against the trace is therefore physical, and an analysis of magnitudes cannot see it.
- **The arithmetic of the two readings for I8.** *(checked arithmetic on the reported couplings W = −1/128, G = 1/512, U = −1/512 per unit trace volume, H² = G³U/W⁶ = 64, classical C = −1/55296)*
  - U and K₅ real against ∫(·)∧d⁵z: L = 4·(−1)⁷·64·(+1/248832) = **−1/972**, target −9/512: doubling.
  - U and K₅ carrying a factor ±i against ∫(·)∧d⁵z (equivalently real against the real measure): C → ∓i·C, L → ±i·(−1/972), ratio reversed; in real-measure terms 𝒯 = −1/(248832 π¹⁰), L = **+1/972**, target +9/512: cancellation.
- **What the files assume.** *(reported)* The couplings are real numbers obtained with formal Fourier exponentials and "+CFF/6" (`I8/2-evidence/two-loop/gateA/GATE-A2.md`, l. 206; `CONVENTIONS-units.md`). The conversion to the trace frame treats the six odd spectator directions only (speeds ±1/2, `AUDIT-units.md` §9). The units auditor lists the bosonic convention as unchecked (`AUDIT-units.md` §7: "dz∧dz̄ = −2i dx∧dy against Lebesgue stripping … I found no explicit treatment in the files"; with Witt-unit coordinates his factor −2^(±10) is the pure sign −1, compatible with the exact match of |c|). `REPORT-pi0-T.md` states that T_phys = T_geom is a matching condition and that the phase of the published holomorphic anomaly "refers to the unabsorbed holomorphic trace". So the chain takes the phase to be +1 by premise, not by derivation.
- **Which reading is physical.** *(heuristic)* In an honest Euclidean weight exp(−S_E/ħ) the two terms that feed U and K₅ (C∧G∧G and C∧I₈) are metric-independent top forms and carry a factor i; against ∫(·)∧d⁵z they are then imaginary, which is the cancellation reading. Against this: the files report many exact supersymmetry checks in their Euclidean-signature Clifford algebra with real "+CFF/6"; if those checks fix the coefficient in that algebra, the i may already be absorbed in the spinor conventions (charge conjugation −iB, r² = −2), and then the physical contour (one factor i per loop) and the overall i of the weight have to be followed instead. I tried both bookkeepings by hand and they agree only if done completely; I do not regard either as a derivation. *(open)*

## 6. What would decide it

One computation, free of loop integrals: redo the two reads that give U (π0 stage 9, "Physical CFF/6 = +1") and K₅ (stage 8) for the physical weight on the real slice C⁵ × R, keeping every factor i — the i of the Chern–Simons-type terms in the Euclidean action, or equivalently the overall i of exp(iS) together with the rotated contour — and state the result as "U and K₅ are (real | imaginary) against ∫(·)∧d⁵z". The value of W and G is not needed. If imaginary: target +9/512, cancellation. If real: target −9/512, doubling. A known physical two-loop quantity of the twisted theory in common units would do the same; I know of none.

## 7. Limits

- Test C is at d = 1. The step from D = 2 to D = 6 odd directions (step 10) is the Koszul count plus the reported determinants; I did not recompute d = 5.
- The toy has non-derivative vertices (N = 1). Derivative vertex tensors enter through N and do not touch the steps tested.
- Steps 13 to 16 were read, not rerun. The link term, the premises π0 to π3, hypothesis 7 and the CPY input are untouched.
- Use of the S3 result: none in §§1 to 4. It enters only in the two arithmetic lines of §5 and in the verdict.

## 8. Files and replay

`work/calibration-F/code/`: `engine.py` (graded algebra, exact Gaussian integration, the two Wick rules), `toy11_form.py` (40 s), `toy11_A.py` (20 s), `toy11_BC.py`, `toy11_C.py`, `toy11_ctrl.py`, `toy20.py` (15 s), `anchors.py`; run each with `nice -n 19 python3 <file>` in that folder (Python 3.10, sympy 1.14, mpmath, numpy). Outputs: the `.json` files in `work/calibration-F/`. Running notes: `NOTES.md`. Plan: `outbox/PLAN-calibration.md`.
