# Gate A2 — arity descent and absolute normalization

**A′1: precise obstruction.** The proposed inference in step 2 is invalid: the nonempty positive nine-leg domain and its matched reference do not supply a local BV primitive through nine particles. The missing condition is the vanishing of the explicit truncated-BV class χ₉ defined below. I prove the conditional filtration/descent statement, give an exact filtered BV counterexample to the inference from reduced feasibility, and specify the finite local rank problem that distinguishes the two physical possibilities. **I have not proved χ₉ nonzero for CJS, and this is not a claim that the classical theorem has an earlier obstruction.** The audited data do not establish the proposed anomaly-only detector.

**A′2: proved in the explicit conventions below.** The previously unevaluated Clifford, cubic and edge conversions give

\[
 t_0=1,\qquad \lambda/\kappa=\tfrac12,\qquad
 \sigma=\tfrac12,\qquad g_0=-\tfrac18,\qquad \xi=2,
 \qquad \boxed{\mu=-2}.
\]

Writing A=Λ(P_unit), the calibrated classical number per unit cube of the Einstein-normalized R⁴ coefficient is Λ(P_amp)=−2A. **Conditional on the lower restoration required in A′1**, cancellation therefore requires

\[
 \boxed{q_2=\frac{\pi^6\ell_P^{18}}{442368}\,A
       =\frac{\ell_{11}^{18}}{28311552}\,A.}
\tag{1}
\]

Equation (1) is an explicit necessary equation on the restored anomaly class when that class is in the detector's domain. It is not an unconditional definition of q₂ for every local anomaly class. No loop integral or helper agent was used. No error in the audited classical theorem was found. Public I8 was read only.

## A′1. What the filtration actually proves

### 1. The correct local filtration

Let C be the weight-18 local BV complex, modulo horizontal divergences, in the formal neighborhood of the fixed CJS vacuum. Keep the gauge ghosts, reducibility tower, antifields and open-algebra terms. Work in the translation/Lorentz relative sector appropriate to an anomaly obtained from a translation/Lorentz invariant effective action. In particular a constant translation has zero anomaly. Fix the same free kinetic and asymptotic data as in the classical theorem.

Count every field fluctuation, ghost and antifield once; derivatives do not change this **total BV valence**. Let FⁿC contain terms of valence at least n. The classical master action has no linear term. Writing its homogeneous pieces as S₀,[r+2],

\[
 s_0=\sum_{r\ge0}d_r,\qquad
 d_r=(S_{0,[r+2]},-),\qquad
 d_rF^nC\subset F^{n+r}C.
\tag{2}
\]

Thus F is a differential filtration. The free differential d₀ preserves valence; it is not the entire free rigid supersymmetry Ward operator. The latter is contained in the appropriate ghost-linear part of d₁. Counting physical fields alone is insufficient: a field-independent gauge variation replaces one physical field by a ghost and lowers that count.

Nine physical fields and a rigid supersymmetry ghost have total BV valence ten. We use the conservative, fully resolved truncation

\[
 C_{\le10}=C/F^{11}C,\qquad
 \boxed{\chi_9:=\pi_{10}[(S_1,S_2)]\in H^1(C_{\le10},s_0).}
\tag{3}
\]

The arity convention in (3) includes the gauge/antifield equations, not just the nine-wave physical tensor. A ghost-zero primitive may contain valence-ten gauge-covariantizing terms; their ten-point physical contact does not contribute to the residue. Normalizing removable quadratic terms and transporting all induced terms retains the fixed free data. Filtered canonical changes with identity linear part carry (3) to the isomorphic obstruction problem.

The exact lower-restoration condition is

\[
 \chi_9=0
 \quad\Longleftrightarrow\quad
 \exists B_O\in C^0:\ (S_1,S_2)+s_0B_O\in F^{11}C.
\tag{4}
\]

This is an existence statement about **local polynomial jets**. Generic-momentum division by a kinetic operator cannot prove it.

### 2. Conditional proof of steps 3–5 and independence

Assume (4). Put O=(S₁,S₂), which is s₀-closed by the lower master equations and Jacobi. If cancellation holds, then for a local B,

\[
 \mathcal A_2+\beta^3O=s_0B.
\]

Consequently π₁₀[𝒜₂]=−β³χ₉=0. More explicitly, if O+s₀B_O=O_rest, then

\[
 \mathcal A_2-s_0(B+\beta^3B_O)=-\beta^3O_{\rm rest}.
\]

This constructs a local restored representative. There is no convergence or denominator issue at this finite valence: only finitely many coefficients of each local functional are used.

For two restorations of the same class, their difference is s₀B′ with s₀B′∈F¹¹C. The complete classical trees with one B′ insertion obey the lower physical Ward identities through nine legs. The ordinary comparison of the classical paper then applies to this **homogeneous** deformation: the ten-point residue only contains the classical cubic attached to its positive joint nine-leg tensor T_B′. Hence

\[
 \Lambda\mathfrak R(s_0B')=\Lambda D T_{B'}=0.
\tag{5}
\]

This includes counterterms, rather than only canonical generators. Lower contact/exchange terms must be included before imposing Ward identities. The 419 relative columns and eleven upper lifts annihilated in the public rational certificate are exactly what is needed in (5).

The obstruction to defining the residue on an arbitrary un-restored insertion also disappears in this situation. The first physical breaking is the local ten-point insertion. Its other ghost components have no lower-curvature attachment poles. At the isotropic base the pure charge vanishes on each external leg. The constant term of Wess–Zumino consistency with a negative charge therefore makes the pure-ghost component negative-charge closed. The constant-translation term is zero in the stated relative sector. This permits six-charge stripping; locality makes the resulting coefficient polynomial before the centered specialization. The problematic negative Laurent coefficients identified in the first report are absent.

A useful exact-sequence formulation is

\[
 H^0(C_{\le10})\xrightarrow{\partial}H^1(F^{11}C)
 \longrightarrow H^1(C)\xrightarrow{\pi_{10}}H^1(C_{\le10}).
\tag{6}
\]

Equation (5) kills both relative boundaries and the image of ∂. Thus the residue functional descends on ker π₁₀ in the stated physical sector. This is the precise independence-of-trivialization statement; it does not assert descent on all H¹(C).

For the calibration, choose B_O in (4) and apply the ordinary Ward comparison to S₀+βS₁+β²S₂+β³B_O through the lower arities. The remaining ten-point curvature read is the mixed five-by-seven source plus the cubic attachment of its nine-leg tree. The latter is killed by Λ. Therefore

\[
 \Lambda\mathfrak R(O_{\rm rest})
     =\xi\frac{k^3}{g_0}\,A.
\tag{7}
\]

This proves the proposed step 4 **if (4) is supplied**, and step 5 follows from π₁₀[𝒜₂]=−β³χ₉. There is no new loop assumption in this filtered algebraic argument beyond the local anomaly/ordinary-tree comparison category.

### 3. Why the published nine-leg reference does not prove (4)

The public statements have the opposite logical direction:

- `order-three/component.tex` obtains a positive joint tensor from an assumed compatible ordinary tree.
- `ordinary-transfer/D9.md`, §1, assumes the ordinary action exists. It explicitly distinguishes a completed solution from the tree-dressed curvature of an incompletely repaired action.
- `order3-paper/O4-positive-control.md` says that the reference was constructed to match the strict section and that no full ordinary nonzero control in this grading was identified.

The positive domain J is a vector space of necessary reduced tensors. Its nonemptiness, even with a nonzero matched reference, is not the nonemptiness of the affine space in (4). Neither the 430-dimensional bound nor the matching strict-flux and four-plane reads provides a right inverse from J to local BV solutions. The full ghost-one source is not among the coordinates of the 262-by-787 residue matrix.

Here is an exact counterexample to that inference, including the same relative grading. It is a filtered BV countermodel, **not an alternative CJS field content offered as a physical anomaly**. Take even x,y,c*, odd x*,y*,c, with canonical BV pairs, ghost numbers

\[
 (0,0,-2,-1,-1,1)
\]

and engineering weights

\[
 (2,1,-6,0,1,8)
\]

in that order. Every BV pair has total weight two. Set

\[
 S_0=\tfrac12y^2,\qquad S_1=x^4,\qquad S_2=x^*c x^3.
\]

They have weights 2,8,14. The lower master equations hold: s₀S₁=s₀S₂=(S₁,S₁)=0. But

\[
 O=(S_1,S_2)=4cx^6,
\]

of relative weight eighteen and total valence seven, is not exact even through valence ten. Every s₀-boundary is in the ideal (y), because s₀=y∂/∂y*. The exact dual “coefficient of cx⁶” annihilates every boundary and reads 4 on O.

This can be checked as a complete finite rank calculation. In the weight-twenty, ghost-zero, valence-at-most-ten basis

\[
 (x^3y^5y^*c,\ x^4y^3y^*c,\ x^4y^4x^*c,
   x^5yy^*c,\ x^5y^2x^*c,\ x^6x^*c,\ x^{10})
\]

and ghost-one basis

\[
 (x^3y^6c,\ x^4y^4c,\ x^5y^2c,\ x^6c),
\]

the differential is

\[
 M=\begin{pmatrix}
 1&0&0&0&0&0&0\\
 0&1&0&0&0&0&0\\
 0&0&0&1&0&0&0\\
 0&0&0&0&0&0&0
 \end{pmatrix},\qquad o=(0,0,0,4)^t.
\]

Thus rank M=3 and rank[M|o]=4. Projecting out this sector leaves a perfectly nonempty reduced domain and a matched reduced reference. It can also be adjoined to any given reduced model without changing its reduced certificates. Therefore reduced feasibility cannot imply (4) without a faithful lifting/comparison result. The replay checks the entire displayed weight/arity block.

### 4. The precise CJS calculation still required

For CJS itself, let o_n be the valence-n coefficient of O and b_n that of a candidate B_O. The actual equations are

\[
 d_0 b_n=-o_n-\sum_{r\ge1}d_r b_{n-r},\qquad n\le10.
\tag{8}
\]

At each stage the right side is d₀-closed once the earlier equations hold. Its class in local H¹(d₀|d_H), with the indeterminacy from previous closed choices, is the lifting obstruction. Equivalently, assemble the full finite weight/valence block M₉ of s₀:C⁰_{≤10}→C¹_{≤10}, with integration by parts and Lorentz invariance imposed, and the **full** coefficient column o₉. Then

\[
 \boxed{\chi_9=0\iff\operatorname{rank}M_9
                =\operatorname{rank}[M_9\mid o_9].}
\tag{9}
\]

A primitive solving (8), or an exact left-null vector of M₉ with nonzero value on o₉, would settle the physical alternative. The published matrix G and the nine-leg reference are neither M₉ nor o₉. In particular, solving Gx=P on unrestricted reduced coordinates is not a solution of (8).

The order-two stationary vanishing results cannot be substituted for this calculation: they concern stationary weight three. The present source has stationary weight nine. In the paper's factor notation the degree-twelve orbit diagonal changes from m=18−2N+p to m=30−2N+p. At N=6,7,8,9 the three p=0,1,2 positions are respectively (18,19,20), (16,17,18), (14,15,16), (12,13,14). They lie outside the comparison windows used in the order-two induction. Also, tensor-factor count N is not ordinary wave arity or total BV valence. This gives a concrete reason why that induction supplies no hidden proof of (4).

No value of χ₉ for actual CJS is asserted here. Thus this result blocks the proposed proof; it does not refute the classical theorem or certify failure of the physical detector. This is the precise obstruction outcome for A′1.

Without assuming χ₉=0, the unconditional necessary lower test is instead

\[
 \pi_{10}[\mathcal A_2]=-\beta^3\chi_9.
\tag{10}
\]

If (10) holds, the **sum** 𝒜₂+β³O can be restored through nine and its scalar residue tested for zero. This defines a relative test on the affine fiber (10). It does not split into an anomaly-only q₂ and a separately restored classical number unless (4), or an additional reference trivialization, is available.

## A′2. Evaluation of the physical conversion

### 5. Fixed conventions

Remove the common action prefactor 1/(2κ₁₁²), as in the geometric-field tree normalization. Use formal Fourier exponentials, with derivatives represented by p. The physical CPY coefficient is the ratio α=βλ/t₀; external kinetic factors are common to that ratio. A canonically normalized ten-particle amplitude must be transported with its external field factors before using the present geometric-field detector.

Use Witt vectors e_i,f_i with e_i·f_j=δ_ij and e_0²=1, volume Ω=e¹∧⋯∧e⁵ on L, and spinors Λ•L*. Put

\[
 \gamma(e_i)=2\iota_i,\quad \gamma(f_i)=e^i\wedge,
 \quad\gamma(e_0)=(-1)^{\deg},\qquad
 B(s,t)=[(-1)^{k(k+1)/2}s\wedge t]_\Omega\quad(s\text{ of degree }k).
\]

Take the component charge-conjugation bilinear to be −iB, so the displayed linearized CJS maps are rational. This is a complex spin-frame convention. Normalize the reduced charges by q=rQ, r²=−2, and the odd top state by ψ_top=2r v. The top even state is the actual three-form ω. Then the two maps are exactly

\[
 q_bv=b\wedge v,\qquad q_b\alpha=\iota_\alpha b,
 \quad \alpha=\Omega(h,\omega,-),\quad\epsilon_b=\iota_b\Omega.
\tag{11}
\]

All eighty basis actions at h=e₁ are checked. Covariance gives the other nonzero momenta. Fix the negative volume, in this order,

\[
 N_{\rm vol}=q_\Omega q_{\iota_{e_1}\Omega}\cdots q_{\iota_{e_5}\Omega}.
\tag{12}
\]

The pure ghost uses the same normalized charge convention. This fixes the absolute orientation previously left symbolic in D3. Reversing (12) changes both the detector and its calibrated number; (1) is for (12).

The transformations used in the replay are the linear terms of [Michishita, eqs. (2.3)–(2.6)](https://arxiv.org/html/1606.08171v2). In exterior notation, the flux part is γ^a slash(F)/12−slash(ι^aF)/4. The spin-connection term uses its full antisymmetric Clifford blade, retaining intermediate gauge representatives. No gauge quotient or floating-point solve is used in the calculation.

### 6. The missing quintic read

Take h_i=e_i for i=1,…,4 and h₅=−Σ₁⁴e_i. Choose the five even vacua by h_i∧ω_i=e₁∧e₂∧e₃∧e₄. The unit quintic is the ordered four-creator construction with b_j=e₅∧e_j. Its four-odd determinant read agrees with the archived `mixed_checks.py` evaluator.

Restore (12), and test gravitons f₂²,f₃²,f₄²,f₁² and C₅=e₅∧f₅∧e₀. The metric and three-form kinetic state pairings are respectively 1/2 and 1. In the charge order (Ω,N₁,…,N₅,Z₁,…,Z₄), the five nonzero two-charge contributions have masks and coefficients

\[
 (132,\tfrac12),\ (264,\tfrac12),\ (528,\tfrac12),
 (66,\tfrac12),\ (33,1).
\]

Their exterior product, multiplied by r¹⁰=−32, gives

\[
 D_{\rm metric,coordinate}(\widehat U_1)=-2.
\]

The characteristic matrix trace is 8, the trace-pair term is zero, and the exterior orientation of these four curvature factors and C₅ is −1 in the coordinate volume e₁⋯e₅f₁⋯f₅e₀. Four metric curvature factors contribute 1/16. Thus the action read is −κ/2 and

\[
 \boxed{k=\kappa/4.}
\tag{13}
\]

In D3's positively oriented four-cycle functional, both reads reverse sign: D_metric=+2 and the physical read is +κ/2. In its stripped curvature convention D(Û₁)=32, so its formula 8κ/D(Û₁) gives exactly (13). This explicitly evaluates the coefficient that D3 left unevaluated.

### 7. Classical cubic and ordinary amplitude units

The archived cubic four-creator formula has all-form determinant coefficient −1. It is the negative of the six-creator determinant generator. Restoring (12) gives the following exact comparisons:

| component | restored archived unit cubic | classical action |
|---|---:|---:|
| Einstein test in the public Appendix B | 4 | −1/2 |
| three-form Chern–Simons test | −8 | +1 |
| one metric and two three-forms | 8 | −1 |

The action reads come respectively from the Einstein ΓΓ density, +CFF/6, and the metric variation of −F²/(2·4!). Both independent creator constructions give the same cubic reads. Hence

\[
 \boxed{g_0=-1/8.}
\tag{14}
\]

For completeness t₀ is fixed by a pole, not equated to g₀. The same Einstein calculation gives the cubic −Y²/8. On the ++−− test with v₊·v₋=2, the t-channel currents are −(p₁−p₃)²_tensor/2 and −(p₂−p₄)²_tensor/2. The inverse transverse metric kinetic pairing is 2. At t=0 their contraction is 2s²; the tree-elimination sign gives residue −2s². The reference K₄ has read 2s⁴ in the metric-curvature convention, so K₄/(stu) has exactly this residue. Therefore t₀=1. The replay independently evaluates the conserved null quartet (e₁, f₁−f₂, e₂, −e₁−e₂−f₁+f₂), with polarizations (e₃, e₃, 2f₃, 2f₃). It obtains s=2, t=0, t₈=64, K₄=32, and both pole residues −8; the transverse cubic current test is −2.

The physical first-order action fixes the remaining ratio. In [Grimm–Pugh–Weissenbacher, eqs. (2.1)–(2.7)](https://arxiv.org/pdf/1412.5073), let a denote the coefficient of t₈t₈R⁴ after removing 1/(2κ₁₁²). Their raw characteristic coefficient is −384a and their classical CFF sign is negative. Appendix A.3 uses the same three-trace coefficient 8 and trace-pair coefficient −2 as the public first-order appendix. Transport C to the project's positive magnetic convention. Then κ=+384a, while the defined metric K₄ gives λ=192a. Consequently

\[
 \boxed{\lambda_0=\lambda/\kappa=1/2,\qquad\sigma=k/\lambda=1/2.}
\tag{15}
\]

This transport is also checked by the Chern–Simons row above. The first-order uniqueness and absence of an independent five-point contact in the public first-order section identify this physical normalization with the characteristic branch used here. In the alternative stripped K₄ convention, t₀=1/16, λ₀=1/32 and σ=8; the invariant combination σt₀ remains 1/2.

### 8. Internal edge and slope sign

Orient an edge by h=e₁. Its kernel generator is u_h=ι_{e₁}Ω. The complementary volume determined by u_h∧N′_h=N_vol is

\[
 N'_h=-q_\Omega q_{N_2}q_{N_3}q_{N_4}q_{N_5}.
\]

Apply its five charges to the opposite-momentum normalized odd top state 2r e₅ and pair with ω=e₂∧e₃∧e₄. The physical kinetic contraction is −8. The replay also checks the reversed block. The five unnormalized charges send the opposite-momentum even top state −e₂∧e₃∧e₄ to the vector-spinor f₅⊗e²³⁴⁵. A slash(e₁) lift is Ω/2, and the transverse Rarita–Schwinger kinetic form gives −B(1,Ω/2)=−1/2. The charge and state factor is again +16, giving −8 before the external kernel charge is placed. That placement supplies the opposite graded sign in the reversed block, as required by the public open-leg sewing.

The pure charge and u_h have anticommutator −1/2 times b(h) in these normalized units. The replay obtains this scalar directly on a physical three-form wave. Dividing by the physical channel slope 2b(h) gives −1/4. Thus

\[
 \boxed{\xi=(-8)(-1/4)=2.}
\tag{16}
\]

The public binary already includes the tree-propagator minus: its open-leg sign is −(−1)^r times the external unshuffle, where r counts odd left external legs. It must not be inserted a second time in (16). The six-charge ordering, the internal complementary volume, and the pure-ghost charge are the same in (11)–(16).

Combining (14)–(16),

\[
 \mu=\frac{2(1/2)^3}{-1/8}=-2.
\]

### 9. Numerical cancellation equation and exact signed source

CPY give α=ℓ₁₁⁶/384, and ℓ₁₁⁶=4π²ℓ_P⁶ in the Polchinski Planck convention. See [CPY, eqs. (1.1)–(1.3) and footnote 9](https://arxiv.org/html/1804.00949v3). Thus α=π²ℓ_P⁶/96 and

\[
 \Lambda(P_{\rm classical})=-2\alpha^3 A,
 \qquad q_2+\Lambda(P_{\rm classical})=0,
\]

which gives (1). If ℓ_P⁹=2ℏκ₁₁²/(2π)⁸ is used to restore loop counting, the equivalent equation is

\[
 q_2=\frac{\hbar^2\kappa_{11}^4}{7247757312\,\pi^{10}}\,A.
\tag{17}
\]

A is the negative 1328-digit public integer, not a modular surrogate. Its signed decimal SHA256 is

`c406634df10698e96a124fabbbd43597836eec2ec05fb922325782b814a839b1`.

The exact integer and −2A are in `A2-EXACT-RECEIPT.json`. A mod 1009 is 950. The new replay reads A directly from the public nested D2 archive; the earlier report's receipt is not used as its source.

## Certificates and replay

Run, with bytecode disabled:

```powershell
& '<home>\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe' -X utf8 -B `
  '<workspace>/two-loop\gateA\REPLAY-GATE-A2.py'
```

Only Python's standard library is needed. An optional `--output` argument writes the receipt, restricted by the script to this gateA directory. The replay checks 3,872 Clifford anticommutators, 80 top-charge maps, exterior signs, both cubic constructions, three physical cubic calibrations, the four-point pole normalization, the characteristic orientation, the quintic read, both edge blocks and the slope factor, the exact filtered countermodel and the public source digest. It reads individual archive members in memory. The existing characteristic-zero 430 annihilations and ordinary residue reconstruction remain documented in the first Gate A replay; no public numerical certificate was modified.

`A2-clifford-lab.py` retains the explicit component calculation. `REPLAY-GATE-A2.py` supplies the assertions and reads the archived unit formulas independently. `A2-EXACT-RECEIPT.json` contains exact rational results, the complete source integer and input/code hashes. Handoffs are under `handoffs/A2-*`. `A2-MANIFEST.json` records the final deliverable hashes and the public inputs used in this attempt.

The outcome of A′1 is the precise obstruction (3), (8), (9), with a counterexample showing why the proposed reduced-domain shortcut cannot decide it. The outcome of A′2 is the evaluated number μ=−2 and equations (1), (17). These conclusions do not certify an unconditional two-loop cancellation detector.
