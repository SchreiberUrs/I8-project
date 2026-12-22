> Editorial note (release of 22 Nov 2026): copy of the audit report `work/audit-paper3-g1/AUDIT-paper3-g1.md` from the project workspace; the same file is at `two-loop/phase3/work/audit-paper3-g1/AUDIT-paper3-g1.md`. Paths in the report are relative to the workspace, which `two-loop/phase3/` mirrors; paths beginning with `I8/` refer to the release. Absolute local paths and passages about private correspondence are replaced by relative paths or bracketed markers (see `two-loop/phase3/README.md`). The report text is otherwise unchanged. The auditor was a single AI agent; no human expert has reviewed the report.

# Audit of paper 3, group 1: foundations of the cancellation equation and the anomaly-side structure

Auditor: Claude (Cowork session, model Opus 5.5), acting as an independent auditor. I did not produce any of the work under review (tracks A/B, the theorist memo, the paper-3 writer).
Brief: `work/audit-paper3-g1/BRIEF-audit-paper3-g1.md`. Work period: 19 Nov 2026, from 16:12 UTC.
Draft audited: `work/paper3/src/*.tex` as snapshotted at 16:14 UTC (hashes in `inputs/SNAPSHOT-sha256.txt`). The writer's revision of 16:27 UTC was snapshotted as well (`inputs/paper3-r2-1627Z/`, hashes in `inputs/paper3-r2-1627Z-sha256.txt`). It leaves §§2–3 unchanged and touches §5 only in §5.5 (Schwinger), which is outside group 1. At about 17:20 UTC I checked that every passage quoted in §4 below occurs exactly once in the 16:27 sources.

## 0. Errors affecting a released claim

**None found.** The only released inputs used in group 1 are `I8/2-evidence/two-loop/TWO-LOOP-STAGE1.md` (byte-identical to the workspace copy, sha256 `72a77ed5…`), the released low-weight classification (order-three paper, appendix "Details of the low-weight classification"; `2-evidence/provenance/collab/classification/CLASSIFICATION.md`, sha256 `01d7c896…`) and the released stationary-to-BV lift in the order-two paper. I found no error in the parts of them that group 1 uses.

## 1. Verdict table

| Item | Verdict | Summary |
|---|---|---|
| **G1.1** Cancellation equation (§3; A1, A3; Stage 1) | **(b) verified with corrections** | The ħ-counting, the class equation (including the one-loop bracket), the exact-sequence statement and the lifting-step quotient are correct under the stated hypotheses. **Correction:** "matching" (§2.2, Prop. 3.3) must include equality of the *nonlocal* one-loop functional Γ̂₁ (equivalently, of all one-loop unitarity cuts). Without it the term (Γ̂₁, D₁) spoils scheme independence, and the literal prescription of §5.2 is not excluded by the stated definition. The exclusion of weight-nine couplings is not merely an assumption: it rests on the released low-weight classification, which should be cited. |
| **G1.2** ∂¹²R⁴ pole completes supersymmetrically (§5.1; B1) | **(b) verified with corrections** | The four-point statements are **independently recomputed exactly**: the Newton conversion, all six (B,D) entries of B1's table for X, Y, Z, the rank-two certificate and the explicit bottoms. The step from the on-shell full-superspace action principle to the BV class is sound in outline. It relies on (i) standard on-shell superspace facts that should be stated, and (ii) the released stationary-to-BV lift, which I checked is general enough to apply here. **Correction:** "the pole alone forces no anomaly" must refer to the *four-point* pole only. It should also not suggest that the poles are irrelevant to the anomaly: in Route U the finite breaking is evanescent numerators times the same simple poles. |
| **G1.3** Trace obstruction and prescriptions (§5.2; B3, A3) | **(b) verified with corrections** | Recomputed independently: tr V = ±32 versus 0; the projector facts; the valence-3 coefficient +i/6 (sign included, standard Majorana conventions); the structure and nonvanishing of the constant-ghost witness; the pentagon cut, exactly (= (4!)⁵ · 16,307,453,952 up to the orientation sign); and its angular mean −2³⁴/7 (to 7·10⁻¹²). The paper correctly states that none of this makes [Â] nonzero. **Corrections:** the scope of "every regular local finite correction"; the units of the pentagon integer; "inadmissible" should be read as "fails matching of Γ̂₁". |
| **G1.4** Route G no-go (§5.4; A4) | **(b) verified with corrections** | The degree argument is correct: there is no degree-13 monomial, even after adjoining G₇ or an auxiliary Euler class. **Overclaim:** "there is no index formula or one-loop-exact coefficient for a compensating class" should be "none follows from ordinary descent" (A4's own wording). The intro's "No characteristic-class formula exists" needs "ordinary descent". |
| **G1.5** Route U (§5.3; A4, A5) | **(b) verified with corrections** | **Independently verified:** the scalar stage, i.e. the R_D closed form (numerical quadrature and 4,720 IBP relations), the ten D=11 entries, 2,600 dimension-shift identities, and the published two-loop pole from the published integrand (BDDPR (C.12) and (4.3) exactly). The formula itself is the standard QAP structure and correct *under* its hypotheses. **Correction:** the hypotheses must be listed. In particular, a quantum action principle (QAP) for the projected prescription is *not established by an audited proof*: B3 says it is unproved, while A5 claims a fixed-order argument from a single agent. The A5 reconstruction of the pole from CJS-tree sewing was not re-done. |

No item received verdict (c) or (d). The corrections are wording, scope and definition changes; none alters a computed number.

## 2. Method

- I made a hash-recorded snapshot of every input (`inputs/`, 54 files). Literature: BDDPR (hep-th/9802162) was read from `work/audit-two-loop-strategy/literature/Bern-et-al.pdf` (sha256 `33ce05e6…`), without copying the PDF. Other references are cited by arXiv number only.
- I wrote my own code for every check marked "independent" (`scripts/`). From the agents' reports I took only the fixture data (momenta, blades, metric signs, vertex structure) and the claimed values, never their scripts. All arithmetic is exact (integers, rationals, multi-modular CRT, python-flint), except the angular-mean fit and two numerical quadratures, where precision is reported.
- Computation ran in an isolated cloud container, not on the shared project computer. `replay_all.sh` reproduces everything in about 8 minutes on 2 cores. Details are in §6.
- Separately, I reran the agents' own replay scripts (B1, B3, A3, A4) on copies of their inputs, to check that their receipts are reproducible (§3, "Replays of the tracks' own receipts").

## 3. Findings by item

### G1.1 The cancellation equation (§3; REPORT-A-0001, A-0003; Stage 1 Q1)

**Counting (Prop. 3.1).** With t = ħ^{1/3}, a loop costs t³ and an insertion of β = b(ħκ²)^{2/3} costs t². The nonnegative solutions of 3L+2j = 6 are exactly (0,3) and (2,0), and both have derivative weight 9L+6j = 18. A one-loop sector would need j = 3/2. All of this is exact (`g11_counting.py`). The 1PI grades through t⁶ are 2j (tree), 3+2j (one loop) and 6 (two loops). The grade-6 terms are therefore sS₃ and sΓ̂₂ (brackets with S₀), O = (S₁,S₂) (grades 2+4) and ½(Γ̂₁,Γ̂₁) (grades 3+3). The one-loop grade 5 (one β-insertion) has no grade-1 partner. The one-loop UV factor Γ(a−j−D/2) is never singular at D = 11. The A4 bubble constant π^{3/2}(p²)^{7/2}/6144 checks.

*Weight nine.* The sketch says "an insertion of weight nine, which the fixed branch does not contain". Local weight-nine densities **do exist**. Examples are the parity-odd gravitational Chern–Simons eleven-forms CS₁₁, CS₇∧tr R² and CS₃∧(tr R²)², each of total derivative dimension 11, hence relative weight 9. They start at six fields. What excludes them is the **released low-weight classification**: there is no nonzero first-order deformation through weight nine in either parity, and the six-leg weight-nine character vanishes. The released `CLASSIFICATION.md` §C1 says so. The same classification also makes any finite local weight-nine part of a restored Γ̂₁ a coboundary, removable by a transported redefinition, which is the M₁ = 0 representative used in Route U. The proposition already lists "no independent coupling of relative weight nine" as a hypothesis, so this is a missing citation, not an error.

**Class equation (Prop. 3.2).** The grade-six coefficient is s(b³S₃ + B_loc) + b³O + sΓ̂₂ + ½(Γ̂₁,Γ̂₁). The statement "Slavnov identity at weight 18 ⇔ ∃ local B₁₈ with sB₁₈ + Â + b³O = 0" is correct and essentially definitional once Â is local, which needs the QAP and lower restoration, as stated. The one-loop bracket is included exactly once. The paper's warning about double counting against the QAP insertion is correct (cf. A4 eq. (2)).

**Matched scheme independence (Prop. 3.3).** The exact identity is Â′ − Â = sD₂ + (Γ̂₁,D₁) + ½(D₁,D₁) with D_j = Γ̂′_j − Γ̂_j (A3; I checked it by hand: the antibracket is symmetric on even functionals). The conclusion Â′ − Â = sB needs D₁ = 0 in matched coordinates, including the **nonlocal** part of Γ̂₁. A3 says this ("A nonlocal mismatch in Γ₁ cannot be removed this way by a local counterterm"). Paper §2.2, however, defines matching only through "physical lower couplings, lower Slavnov identities, source redefinitions, evanescent remnants and local BV category". This is a genuine gap in the stated definition. It matters in the paper itself: the literal prescription of §5.2 is rejected precisely because its nonlocal Γ̂₁ is wrong (the pentagon cut), which none of the listed matching data detects. Correction C1 below fixes this.

**Valence descent (§3.3).** s does not lower total valence because S₀ starts at valence 2. So F^{m+1} is a subcomplex, C_m = C/F^{m+1} is a quotient complex, and 0 → G_m → C_m → C_{m−1} → 0 is exact, with G_m = F^m/F^{m+1}. The displayed four-term sequence is a segment of its long exact sequence. If X is exact in C_{m−1}, its class in H¹(C_m) lifts to H¹(G_m) and is well defined modulo im ∂_m. So the "lifting-step quotient" is correct. *Not audited here:* the identification H¹(G_m) = H¹_rigid(7) and im ∂_m = L₇ (that is §6 and B5/CHI9 material). Lemma 3.5 (stabilization) is the standard inverse-limit argument for finite-dimensional affine systems; P1 audited it, and I did not redo it.

### G1.2 The two-loop ∂¹²R⁴ pole (§5.1; REPORT-B-0001)

**Conversion.** With s+t+u = 0: s⁶+t⁶+u⁶ = σ₂³/4 + 3σ₃², and 438(s⁶+t⁶+u⁶) − 53s²t²u² = (219/2)σ₂³ + 1261σ₃² (`g12_pole_polynomial.py`). The published pole itself matches BDDPR eq. (4.3) as quoted (I read the PDF; see G1.5).

**Quartic full-superspace completion, recomputed independently** (`g12_superspace_rank.py`, `g12_superspace_exact.py`). For four null momenta in a Lorentzian 3-plane I built the 84 physical 3-form polarizations per leg (56 transverse triples and 28 of the form ñ∧(transverse pair), with weight 1/E²), the four-forms x = p∧ε, and the bilinears b_ij, T_ij,ab (with the 1/9 de Donder trace) and U_ij = x_i∧x_j. I formed X, Y and Z, and the four-form part of stu·M_tree split into metric exchange Σ (product of the other two Mandelstams)·S_ch and form exchange Σ (…)·(U,U)_ch. I paired them by the complete orthonormal state sum and fitted to aB + bD on two quartets, checking on two more. The result is exact (CRT over 5 primes, stable at 4):

| bottom | metric (a,b) | form (a,b) |
|---|---|---|
| X | (−21/4, −1470) | (0, −525) |
| Y | (−1113, 19446) | (0, 6930) |
| Z | (105, −1890) | (0, −2625) |

This is **identical to B1's table**, including normalization. Hence L = 66X+5Y and M = Z−5X have vanishing form columns, metric rows (−11823/2, 210) and (525/4, 5460), det = −64608705/2 ≠ 0. B1's explicit bottoms reproduce (1,0) and (0,1). The rank-two statement is therefore independent of the CFF exchange coefficient. Input taken on trust: B1's "Ward-line" lemma, that the four-point matrix element of the θ-top component equals ⟨P_bottom, crossed K₄⟩ times K₄ up to one common nonzero factor. It is the standard uniqueness of the four-point supersymmetric structure, and B1's argument for it (32 isotropic, injective total charges whose top product has rank one) is correct as stated.

**The on-shell full-superspace action principle → BV class (the flagged step).** The chain in B1 has three links:

1. *On-shell invariance of the body.* E·P(W) is a scalar density under superdiffeomorphisms. Berezin integration kills ∂_α-divergences and leaves ∂_μ∫d³²θ V^μ, so the component body varies into a horizontal current on the classical stationary jet algebra, for arbitrary local parameters. This uses two standard facts that the paper should state. (a) The 11D superspace constraints are equivalent to the CJS field equations (Cremmer–Ferrara; Brink–Howe; Howe, hep-th/9707184). (b) In Wess–Zumino gauge, superdiffeomorphisms with compensating Lorentz transformations reproduce the component local supersymmetry, diffeomorphisms and three-form gauge transformations on shell, up to field-dependent parameter redefinitions and trivial (equation-of-motion) symmetries. Link (b) is what connects "superspace invariance" with invariance under the gauge laws in Michishita's component BV action. With that stated, the link is sound. The θ-expansion to order θ³² exists by the normal-coordinate recursion; nobody needs to write it out.
2. *Lift from the stationary quotient to off-shell ideal membership.* This is the release's comparison (order-two paper, "The local Noether equation"). It is formulated for an arbitrary residual linear in local parameters, not only for S₁.
3. *Antifield completion.* The released "inhomogeneous antifield induction" (order-two paper, §"Return from the full stationary identity to ordinary local BV") uses only: δR_k = 0 mod d_H; Euler differentiation in each ghost, giving a *strict* δ-cycle; strict Koszul–Tate acyclicity in positive antighost; and weighted Euler reconstruction, which needs positive pure ghost number. With source O_f replaced by 0, every hypothesis holds for any on-shell-invariant body: the residuals have ghost number 1 and pure ghost number k+1 ≥ 1. Conserved-current obstructions (H_k(δ|d)) do not enter, for exactly the reason the release gives: ghosts are freely prolonged and present. I checked the logic of this induction, not every sign.

*Conclusion:* B1's claim "each seed extends to an s₀-closed local first-order deformation at all arities" is **correct**, given links 1(a), 1(b) and the released lift. The paper should name these inputs instead of asking for an audit (correction C5/C6).

**"The pole alone forces no anomaly."** As established, this holds for the **four-point** pole. The two-loop divergence at five or more fields is not known. Two remarks.

- *Auditor's consistency remark, conditional:* under the Route U hypotheses (H1–H3 below), finiteness of formula (1) requires Π s_D C_D = O(ε), because the projected insertion has no 1/ε pole once the defect numerator carries an explicit evanescent factor. So if the projection commutes with the bracket on the pole tensor at ε = 0, the whole projected pole counterterm is s₀-closed. B1 confirms this scheme-free at four points. I flag this as an argument, not a verified result.
- The phrase "the divergence by itself forces no anomaly" can be misread as "the poles are irrelevant". In Route U the finite breaking is *exactly* FP(ε × pole) of the same theta residues. Correction C7 proposes wording.

*Not re-audited:* B1's ten-point reads (0,0). I checked only the cut-census arithmetic: 501 unordered splits; 492 assignments miss by parity; 465 have a negative polynomial degree; 45 remain = C(10,2), the cubic times the nine-leg insertion daughter. This is consistent with the degree rule (9−3m)/2 + (27−3m′)/2 = 0. Also not re-audited: the 540 Gram checks.

### G1.3 Odd-dimensional trace obstruction and the prescriptions (§5.2; REPORT-B-0003, A-0003, NOTE-A-0003-2, NOTES-B-0003-1..5)

**tr V** (`g13_clifford.py`). In an explicit 32-dimensional irreducible representation Γ⁰…Γ¹⁰ is a scalar, so the normalized V = ±1 and tr V = ±32. The identity Σ_ρ γ_ρAγ^ρ = (−1)^k(n−2k)A for a k-blade holds; it was checked in n = 11 and n = 13. With cyclicity it gives (2n−22) tr Γ^{[11]} = 0, so the trace is 0 for n ≠ 11, and it is indeed 0 in the 64-dimensional n = 13 representation. B3's form, 2 tr(t) tr(V) = 0, is the same argument with the complementary gammas, which anticommute with V. The B3 construction (barred γ⊗τ₃, complementary 1⊗τ₁) gives tr V₆₄ = 0, tr P = 32 and tr(PV) = 32σ. The twelve-index antisymmetrizer coefficient −79,833,600 equals −2·11! (correct).

**Projected prescription, valence 3.** With C₆₄ = C₃₂⊗τ₃ (CΓ symmetric, C antisymmetric; this matches B3's charge form B₁₁⊗τ₃), F₂₃₄₅ = 1, ξ ∈ P, ψ₁ ∈ P− and a derivative along a complementary axis u, I computed Σ_m R̃_m [P, Γ^{m u 1}] P− = −(1/6)·P Γ^{12345u} P− exactly, for both σ. Here R̃_m is the Majorana adjoint of the F-part of R^{(1)}_m. Times the −i prefactor this is **+i/6**, as claimed. The 1/6 arises as −1/2 (the six barred m outside {1,…,5}) + 2/3 (m ∈ {2,…,5}). Indices m along complementary directions drop out because Γ^{mu1} then commutes with V.

**Constant-ghost witness.** The polynomial N(N−1)/8 at N = tr t = 2ε equals −ε/4 + ε²/2 (correct). Structure, checked with explicit gammas: the strict M2 Fierz identity (w̄Γ^bw)(w̄Γ_{ab}w) = 0 holds to 10⁻¹². For w = x + t y⊗ρ^uρ^v the t² coefficient vanishes for u = v, and for u ≠ v it equals −4Σ_b(x̄Γ^b y)(x̄Γ_{ab}y). That is generically nonzero, also with B(x,y) = 0. B3's specific value 8 at a = 4 uses their exterior-frame spinors; I did not reproduce that number, only its structure and nonvanishing. *Not re-derived:* NOTE-B-0003-5's nonremovability argument. I read it: it enumerates the intermediate ghosts Y on the constant jet, and its scope is "same fields and the prescribed invariant tensors". The paper's "every regular local finite correction" drops that scope (correction C8).

**Literal prescription, pentagon cut** (`g13_pentagon.py`, exact, python-flint). I used A3's fixture: signature signs (+⁵,−⁵,+), the five doubled momenta, the five blades, the initial cut momentum, the CJS Pauli vertex Γ^{μναβγδ}F_{αβγδ} + 12Γ^{αβ}F_{αβ}{}^{μν} and the state sum (T − HH/9)k̸. I built a real 32-dimensional irreducible representation of Cl(6,5). Results:
- The state-sum numerator has rank 128 on all five lines.
- The trace is **−129,850,124,217,090,048 = −(4!)⁵ · 16,307,453,952** in the representation with Γ⁰…Γ¹⁰ = +1, and the opposite sign in the other.
- Two independent sets of in-plane null references give identical values.

So A3's integer is confirmed up to the per-vertex normalization: A3's units contract F over sorted index sets, i.e. 1/4! of the all-orderings contraction. The overall sign is an orientation convention. 16,307,453,952 = 2²⁶·3⁵.

**Angular mean** (`g13_pentagon_angular.py`, float64). The integrand is even in each transverse coordinate (to 3·10⁻¹⁵). A least-squares fit of the 462-coefficient shell polynomial gives a relative residual of 7·10⁻¹⁴. The analytically continued sphere mean gives mean/value(base point) = −0.15049970605426, against the claimed (−2³⁴/7)/16,307,453,952 = −256/1701 = −0.15049970605526: relative deviation 6.5·10⁻¹². This confirms −2³⁴/7 in A3's units (not as an exact rational certificate).

**Logic.** A maximal (five-propagator) cut of a one-loop amplitude is fixed by tree data, and no local counterterm has such a cut. A prescription that assigns zero to every odd closed word therefore gets the nonlocal one-loop functional wrong. Under the paper's definitions this is a failure of *matching of Γ̂₁* (finding in G1.1), which is why correction C1 is needed for the word "inadmissible" to be justified by §2.

**The brief's question:** is it correctly stated that this does not by itself make the anomaly cohomologically nonzero? **Yes.** The paper says these "are not a quantum Slavnov class or a ten-wave read … no conclusion about [Â] follows". That is accurate: a nonvanishing O(ε) regulated defect produces finite breaking only through two-loop poles, and that breaking may still be s₀-exact. Not re-derived: the valence-4 flux-test values (+i/4 literal, +i/6 projected) and the Chern–Simons −2ε value (I checked only the arithmetic (d−11) = −2ε). The topology counts of the Remark check arithmetically: 15,120 / 19,958,400 / 259,459,200 and 30,240 / 39,916,800 / 518,918,400.

### G1.4 Route G no-go (§5.4; REPORT-A-0004)

A ghost-one anomaly of form degree 11 by ordinary descent needs a degree-13 invariant. With generators G₄ (degree 4) and p_k (degree 4k), every monomial has degree ≡ 0 mod 4, so there is none in degree 13. Adjoining the on-shell dual seven-form G₇ or an auxiliary Euler class e₁₂ does not help, since 4a + 7b = 13 has no nonnegative solution (`g14_degree13.py`). The degree-12 part is the seven listed monomials, so the familiar 12-form gives a bulk action and a 10D boundary anomaly. The conclusion "[O] is not of ordinary characteristic-descent type" follows from [O] ≠ 0 (released). **Scope:** A4 says "No index formula or one-loop-exact coefficient for the cubic class *follows*". The paper strengthens this to "there *is* no index formula …". That is not proved: superspace lifting problems, secondary operations and η-type or global constructions lie outside the argument, as the paper's next sentence itself says. The same overclaim appears in the intro ("No characteristic-class formula exists") and in CLAIMS-additions ("no index formula fixes a compensating class"). Which cocycles remain possible: any class not in the image of ordinary Chern–Weil descent from Pontryagin forms and G₄. That includes generalized superspace descents (12-superforms contracted with the supersymmetry ghost; see A4), secondary or Massey-type BV operations (the cubic obstruction O = (S₁,S₂) is itself of this kind), and non-descent classes of the local BV complex.

### G1.5 Route U (§5.3; REPORT-A-0004, A-0005)

**Closed-form residue** (`g15_vacuum_residues.py`). In Schwinger form the 1/ε coefficient of the theta integral is (1/2)·∫_simplex ∏ a_x^{x−1}/Γ(x) · U^{−D/2}, with U = ab+bc+ca and a+b+c = D. I verified ∫_simplex ∏a^{x−1}U^{−D/2} = ∏Γ(D/2−x)/Γ(D/2) numerically (relative error ≤ 2·10⁻¹⁶) on eight convergent cases (D = 9, 11, 13, 15, 19). The closed form satisfies all 4,720 exact IBP relations (the ∂_k·k and ∂_k·(k−l) rules with R = 0 on a cancelled line, for all ordered triples at odd D = 3…31). That includes indices ≥ D/2, where only the analytic continuation is defined. The ten unordered D = 11 entries of A4's table are reproduced exactly, and "ten" is the number of partitions of 11 into three positive parts. Bonus (§5.5): the dimension-shift identity holds on all 2,600 ordered triples, and the marked (4,4,4) read (2/11)R₁₁(3,4,4) = π/124740.

**Only overall poles in odd D.** Correct as argued. One-loop UV Taylor coefficients carry Γ(a−j−D/2) at half-integer argument. Figure-eight and reducible skeletons factor into one-loop moments without poles. Theta subloops are two-propagator bubbles with half-integral Γ. The required proviso, already in A4 but not in the proposition, is that defect numerators are combined into explicit evanescent factors *before* integration.

**Calibration, recomputed independently from the published integrand.** I enumerated the planar (3,3,1) and nonplanar (3,2,2) double boxes by spanning trees and 2-forests (my own graph code), integrated within chains by Dirichlet, and applied the closed form at D = 19. Results:
- The planar pole is (2100s⁴ − 880s³t + 215s²t² + 30st³ + 12t⁴)/196911000 (units π/(48ε(4π)¹¹)), **identical to BDDPR eq. (C.12)**.
- Summing as in BDDPR eq. (4.2) gives **exactly** (438(s⁶+t⁶+u⁶) − 53s²t²u²)/5791500, i.e. eq. (4.3) with factor 1/(48·5791500) = 1/277992000.

This is the same check P4 made, done with different code. I did **not** redo A5's first-principles reconstruction from CJS-tree sewing. Its quoted coefficients 73/46332000 and −53/277992000 are arithmetically equal to 438/277992000 and −53/277992000.

**Hypotheses the Route U result needs, stated precisely:**
- **H1 (QAP).** For the projected prescription of B3 §1 (true barred eleven-plane, P = (1+σV)/2 on every spinorial variable of each interacting vertex, free P− spectator, cyclic trace on the regular complementary module), the 1PI Slavnov identity equals insertion of the full regularized master variation Δ_D = ½(S_D,S_D), including measure and source terms, through two loops at the valences used. *Status:* B3 says "An all-orders gravitational quantum action principle for this prescription has not been proved here". A5 §A5.1 claims a fixed-order finite-diagram proof (Wick collapse plus a flavour-multiplicity continuation f → 1/N), from a single agent, unaudited. I reviewed its structure and found nothing wrong, but did not verify it.
- **H2 (regularity and strict limit).** Vertices, traces and projections are regular in ε at fixed valence. The strict projection of a convergent defect graph vanishes. The projected one-loop functional and source vertices coincide with strict CJS, i.e. the scheme passes matching of Γ̂₁. A5 U1.2 argues this, single agent.
- **H3 (subtraction).** UV and IR poles are separated (generic Euclidean momenta or auxiliary-mass rearrangement), poles are at most simple, and local pole lifts stay in the same tensor algebra.
- **H4 (matching).** Mass-independent matching with transported coordinate changes. M₁ = 0 is available because there is no weight-nine coupling (released classification) and no forced one-loop restoration (V₁[Δ_D] has no pole).

The paper's "In an admissible projected dimensional scheme" folds H1–H4 into "admissible" (§2.2) but never says whether the B3 projected scheme *has been shown* admissible. CLAIMS-additions notes that "The QAP hypotheses for the projected scheme are not audited", and the paper should say the same (correction C11). With H1–H4, formula (1) has the standard Breitenlohner–Maison/Stöckinger structure and is correct, including the warning not to add ½(Γ̂₁,Γ̂₁) again and the regular-lift ambiguity −s₀H.

### Replays of the tracks' own receipts

These replays are not independent; they only check that the agents' archived receipts are reproducible. I ran unmodified copies of the scripts on a copy of the inputs in the cloud container (`scripts/track_replays.sh`; logs in `out/track-replays/`):

| Receipt | Result |
|---|---|
| B3: `replay_B3.py` → `B3-certificate.json` (sha256 66594d89…, as quoted in B3) | **PASS** (valence-3 i/6, projected quartic i/6, literal quartic i/4, CS affine 1, ghost trace −ε/4+ε²/2, 47,185,920 strict ξψ³ zeros, complete Fierz swap) |
| B1: `replay_B1.py` → `B1-certificate.json` (sha256 2d24fcd4…, as quoted in B1) | **Mathematics reproduces; final assertion fails on provenance only.** Every computed field (four-point conversion, rank-two projection, 1620 Gram comparisons, ten-point census and annihilations) is identical. The two release-input hashes differ because `1-papers/src/order-two/main.tex` and `2-evidence/CLAIMS.yaml` were edited on 18 Nov at 21:17 and 21:22 UTC, after B1 recorded its receipt (08:20 UTC). See `replay_B1_diagnosis.txt`. B1's receipt should be re-recorded, or the drift noted. The lift section I reviewed is the current release text. |
| A4: `A0004_vacuum.py`, `A0004_tensor.py`, `A0004_double_box.py` | stdout identical to `A0004-vacuum.json`, `A0004-tensor.json`, `A0004-double-box.json` (including input hashes) |
| A3: `physical_gravitino_cut.py`, `A0003_controls.py`, `pentagon_gauge.py` | stdout identical to `A0003-pentagon.json`, `A0003-controls.json`, `A0003-gauge.json` |

## 4. Proposed corrections

The quotations are from the 16:14 snapshot and occur verbatim in the 16:27 revision; line breaks are not significant.

**C1 (sec-setting.tex, §2.2, definition of matching).**
Replace
> \emph{Matching} means that the physical lower couplings, lower Slavnov identities, source redefinitions, evanescent remnants and local BV category agree between two prescriptions, and that local changes of coordinates are transported to the next order.

with
> \emph{Matching} means that the lower data agree between two prescriptions in common coordinates: the one-loop functional \(\Gh_1\) including its nonlocal part (equivalently, all one-loop unitarity cuts), the physical lower couplings, lower Slavnov identities, source redefinitions, evanescent remnants and local BV category; and that local changes of coordinates are transported to the next order. A nonlocal mismatch in \(\Gh_1\) cannot be absorbed by a local counterterm (A3).

**C2 (sec-equation.tex, proof sketch of Prop. 3.1).**
Replace "A one-loop graph at weight eighteen would need an insertion of weight nine, which the fixed branch does not contain."
with
> A one-loop graph at weight eighteen would need an insertion of weight nine. Local weight-nine densities exist (for instance the parity-odd gravitational Chern--Simons eleven-forms), but the released low-weight classification leaves no nonzero first-order deformation of weight nine in either parity \cite[appendix ``Details of the low-weight classification'']{I8OrderThree}. Hence the fixed branch has no weight-nine coupling, and a finite local weight-nine term of a restored \(\Gh_1\) is a coboundary, removable by a transported field redefinition.

**C3 (sec-equation.tex, Prop. 3.3 and sketch).** In the statement, after "have matched lower data" insert "(in the sense of \S2.2, in particular the same nonlocal \(\Gh_1\))". In the sketch, after "The finite order-two difference of the two effective actions is local" insert: "once \(D_1=\Gh_1'-\Gh_1=0\) in matched coordinates; in general \(\A'-\A=sD_2+(\Gh_1,D_1)+\tfrac12(D_1,D_1)\)".

**C4 (sec-anomaly.tex, status line of Prop. 5.1).** Replace "\stL\ (replayed by the loop controller)" with "\stAud{group-1 audit, G1.2 (b): four-point projections recomputed independently; BV lift checked}".

**C5 (Prop. 5.1, second sentence).** Replace "Hence each seed, and the pole combination, extends to a supersymmetric first-order deformation at all arities."
with
> Hence each seed, and the pole combination, extends to an \(s_0\)-closed local first-order deformation at all arities. This uses the equivalence of the eleven-dimensional superspace constraints with the CJS field equations, the on-shell identification of Wess--Zumino-gauge superdiffeomorphisms (with compensating Lorentz transformations) with the component gauge transformations up to parameter redefinitions and trivial symmetries, and the released stationary-to-BV lift \cite{I8OrderTwo} with zero inhomogeneous source.

**C6 (text after Prop. 5.1).** Replace "The step from the on-shell full-superspace action principle to the BV class should be audited."
with
> The step from the on-shell full-superspace action principle to the BV class was checked in the group-1 audit: the released lift uses only invariance of the body modulo the generated Euler ideal and a divergence, strict Koszul--Tate acyclicity in positive antighost degree and positive pure ghost number, and so applies to any on-shell invariant of this category. The ten-point reads were not re-audited.

**C7 (Remark after Prop. 5.1).** Replace "Proposition~\ref{prop:pole} removes one candidate mechanism: the divergence by itself forces no anomaly. Any nonzero \([\A]\) must come from how the regularization treats supersymmetry, through finite and evanescent terms."
with
> Proposition~\ref{prop:pole} removes one candidate mechanism: the four-point two-loop divergence has an \(s_0\)-closed local completion, so its subtraction does not by itself force a nonzero class. Only the four-point part of the divergence is known. This does not make the poles irrelevant: in Route U (\S\ref{sec:routeU}) a nonzero \([\A]\) arises from evanescent numerators multiplying the same simple two-loop poles, together with finite terms.

**C8 (Prop. 5.3, item 1).** Replace "with a residual of order \(-2\epsilon\) at fixed coordinate orientation" with "with residual \(-2\epsilon\) at fixed coordinate orientation and fixed CJS transformation law". Replace "its linear coefficient survives every regular local finite correction in the matched massless BV prescription" with
> its linear coefficient survives every regular local finite correction built from the same fields and the prescribed invariant tensors (metrics, physical orientation, Clifford words, volume projector) in the matched massless BV prescription; new fields, new spinor operations or mass-like shifts are not covered (NOTE-B-0003-5)

**C9 (Prop. 5.3, item 2).** Replace "It is \emph{inadmissible}: it kills the physical gravitino trace on a one-loop pentagon cut whose physical value is \(16{,}307{,}453{,}952\), with angular mean \(-17179869184/7\)."
with
> It cannot be matched to the physical theory (matching of \(\Gh_1\), \S2.2), hence is not admissible: it kills the physical gravitino trace on a one-loop pentagon cut, a maximal cut that no local counterterm can change. In the stripped units of A3 (four-form indices of each Pauli vertex summed over sorted sets, i.e.\ \(1/4!\) of the all-orderings contraction) the physical value is \(16{,}307{,}453{,}952=2^{26}3^5\), up to the orientation sign, with angular mean \(-2^{34}/7\).

Status line of Prop. 5.3: "\stL" → "\stAud{group-1 audit, G1.3 (b): traces, valence-3 coefficient, pentagon cut and its angular mean recomputed independently}".

**C10 (Remark "no small exhaustive sector").** Replace "Candidate families have about \(10^8\) graphs at eleven slots" with "The two explicit candidate families have \(2.6\times10^8\) and \(5.2\times10^8\) labelled graphs at eleven slots".

**C11 (Prop. 5.5 statement).** Replace "\stL\ In an admissible projected dimensional scheme with matched lower data and a representative with vanishing one-loop counterterm,"
with
> \stL\ (scalar integration stage and calibration independently audited, group 1) Assume (H1) a quantum action principle for the projected prescription of B3, inserting the full regularized master variation including measure and source terms through two loops; (H2) regularity in \(\epsilon\) at fixed valence, with projected one-loop data equal to strict CJS; (H3) UV/IR separation with simple poles and local pole lifts in the same tensor algebra; (H4) mass-independent matching, so that a representative with vanishing one-loop counterterm exists. (H1) is stated as unproved in B3; A5 gives a fixed-order argument that has not been audited. Then

After "Only overall two-loop poles of the theta skeleton contribute." insert "(after the defect numerators are combined into explicit evanescent factors before integration)".

Computation 5.6: after "(A5)" add "(single agent; not re-audited)". After "(P4)" add "and in the group-1 audit, which reproduced BDDPR (C.12) and (4.3) exactly".

**C12 (Prop. 5.7).** Replace "Hence \([O]\) is not of ordinary characteristic-descent type, and there is no index formula or one-loop-exact coefficient for a compensating class."
with
> Hence \([O]\) is not of ordinary characteristic-descent type, and no index formula or one-loop-exact coefficient for a compensating class follows from ordinary descent. Adjoining the on-shell dual seven-form or an auxiliary Euler class does not produce a degree-13 invariant either.

**C13 (sec-intro.tex, item 4).**
- Replace "The two-loop pole counterterm completes in full superspace." with "The four-point two-loop pole completes in full superspace."
- Replace "The breaking reduces to overall two-loop poles with closed-form vacuum residues, calibrated on the known four-graviton divergence." with "Assuming a quantum action principle for the projected prescription, the breaking reduces to overall two-loop poles with closed-form vacuum residues, calibrated on the known four-graviton divergence."
- Replace "No characteristic-class formula exists." with "No ordinary characteristic-descent formula exists."

**C14 (abstract).** Replace "The two-loop \(\partial^{12}R^4\) pole completes supersymmetrically, so the pole alone forces no anomaly." with "The four-point two-loop \(\partial^{12}R^4\) pole completes supersymmetrically, so it does not by itself force an anomaly."

**C15 (status table, §1.3).**
- Row 2: "single agent …; unaudited" → "group-1 audit (b): verified, with the matching definition corrected".
- Row 12 → "group-1 audit (b); four-point data independently recomputed".
- Row 13 → "group-1 audit (b)".
- Row 14 → "single agent (A4, A5); scalar stage and pole calibration independently audited (group 1, strategy audit P4); QAP for the projected scheme unaudited".
- Row 15 → "group-1 audit (b), scope corrected".
- Row 15's parenthesis "(no Green--Schwarz descent formula)" can stay; insert "ordinary" before "Green--Schwarz".

**C16 (CLAIMS-additions.yaml).**
- T2-class-equation: add "matching includes the nonlocal Γ̂₁".
- T2-pole-completion: "The pole alone forces no anomaly." → "The four-point pole alone forces no anomaly."; status proved → audited (group 1, b).
- T2-trace-obstruction: state the units of 16,307,453,952; status → audited (group 1, b).
- T2-route-U: add H1–H4 to the statement; keep "QAP hypotheses for the projected scheme are not audited".
- T2-no-characteristic-descent: "and no index formula fixes a compensating class" → "and no index formula for a compensating class follows from ordinary descent"; status → audited (group 1, b).

All "audited" labels here mean "audited by one AI auditor agent, report not yet released", following the writer's convention.

## 5. What remains unaudited after this audit

- A5's QAP proof for the projected prescription (H1, H2) and its CJS-sewing reconstruction of the pole.
- B3's NOTE-5 nonremovability proof in full detail, and an independent recomputation of the valence-4 flux-test values (only B3's own replay reproduces them).
- B1's ten-point reads (0,0) beyond the cut-census arithmetic.
- The identification of the lifting-step quotient with H¹_rigid(7)/L₇ (§6).
- Lemma 3.5 (audited separately as P1).

## 6. Replay

Run from `work/audit-paper3-g1/` with Python ≥ 3.10 and numpy, sympy, mpmath, python-flint (`pip install numpy sympy mpmath python-flint`):

```
bash replay_all.sh        # ~8 min on 2 cores; logs in out/*.log, JSON receipts in out/*.json
```

| Script | Item | What it certifies | Runtime / memory |
|---|---|---|---|
| g11_counting.py | G1.1 | (L,j) solutions, bracket pairs at t⁶, one-loop Γ args, bubble 1/6144 | s |
| g12_pole_polynomial.py | G1.2 | Newton conversion; B1 linear algebra (L, M, det, bottoms) | s |
| g12_superspace_rank.py + _fit.py | G1.2 | float state sums and fit (fast cross-check) | ~1 min, 2.5 GB peak |
| g12_superspace_exact.py | G1.2 | exact CRT certificate of the X/Y/Z table (4 quartets) | ~6 min, 0.2 GB |
| g13_clifford.py | G1.3 | tr V, cyclic constraint, P facts, −79833600, M2 Fierz, witness structure, valence-3 +i/6 | ~1 min |
| g13_pentagon.py | G1.3 | exact pentagon trace, two reference sets, both irreps, ranks | ~2 min |
| g13_pentagon_angular.py | G1.3 | evenness, 462-term fit, angular mean ratio −256/1701 | ~1 min |
| g14_degree13.py | G1.4 | no degree-13 monomials | s |
| g15_vacuum_residues.py | G1.5 | R_D numerics, ten entries, 4720 IBP, 2600 dimension shifts, double boxes → (C.12), (4.3) | ~2 min |

On the shared project computer, run only the scripts marked in seconds, plus `g12_superspace_exact.py`. The float `g12_superspace_rank.py` needs about 2.5 GB.

Track receipts (not independent): `bash scripts/track_replays.sh ROOT OUTDIR` on a *copy* of the inputs laid out as described in the script header (never inside the live `loop/` folders); about 15 s in total.

Hashes: `inputs/SNAPSHOT-sha256.txt` (snapshot of all reviewed inputs), `INPUTS-consulted-sha256.txt` (released files and the BDDPR PDF read in place), `SHA256SUMS-audit.txt` (this report, the scripts and the outputs).
