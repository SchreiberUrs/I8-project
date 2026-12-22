# THEORY-D1: a plane-Gram regulator with exact eleven-dimensional algebra, and the pure two-loop anomaly as a plane primitive

Track D, INSTR-D-0001, Route 1. Claude worker, 20 Nov 2026. Single agent, unaudited.

**Attribution (added 09:30Z).** The regulator below is, in substance, the theorist's *two-normal plane prescription* and C4 is S3's unmarked identity f_9(r_9 A_2) = (f_9 s_9)(B_perp), B_perp = 2 d/dnu W_nu|_{nu=2} on the overall residue (TWO-LOOP-PROOFS, "An unmarked two-loop measurement on the guaranteed nine-plane row"; used by A13–A22 as "the S3 matched primitive"). C1/C2 correspond to the memo's "pure nine-plane graph lemma". What this file adds: the realization as a genuine weighted integral with a proof of the plane Ward identity from manifest invariances (Theorem A, under P_int), exact calibrations on a known anomaly (4D ABJ) and on a two-loop odd-dimensional Ward identity (QED_3, §6b), an independent check of S3's normal-Wick multiplier, and the explicit N = 1 obstruction (§6c).

Status labels: **proved** (complete argument here, no premise beyond those named in the statement), **conditional** (proved from the named premises P_int, P_cmp, which are not established here), **checked** (exact computation in a toy model, with replay script and hash), **heuristic**.

## 0. Summary

Fix a nondegenerate momentum plane H of dimension m <= 9 and its normal space W = H^perp of dimension N = 11 - m >= 2. For every two-loop amplitude whose external momenta lie in H, regulate the *strict eleven-dimensional* Feynman integrand by the weight [det Gram(P_W l_1, P_W l_2)]^(-eps) on a genuine integral over R^11 x R^11 ("GR_H"). The weight is invariant under all loop relabellings and all shifts by external momenta, and all numerator algebra (Clifford, Fierz, Schouten, epsilon_11) is exactly eleven-dimensional. Consequences:

1. (conditional on P_int) GR_H preserves every on-shell rigid supersymmetry and BRST Ward identity **exactly**, for every eps.
2. (conditional on P_int, P_cmp) The matched pure two-loop anomaly restricted to H has an **explicit plane primitive**: A|_H = -s(L + R_H), with L an ambient (eleven-dimensional, local, covariant) functional and R_H a plane-only functional built solely from two-loop overall-pole residues of ordinary ghost-zero 1PI functions, with transverse index pairs contracted with the normal projector h_W.
3. Hence the absolute class of the pure anomaly vanishes on every nondegenerate plane of dimension <= 9, at all multiplicities (string-free and compactification-free counterpart of the audited torus implication P5).
4. Hence cancellation requires the absolute class of O to vanish on every such plane (the B9.2 prediction becomes a *necessary condition* for cancellation under these premises).
5. GR_H does not exist for N = 1 at two loops (ten-planes) and does not apply to degenerate planes. These are exactly the places where O is known to be absolutely nonzero (P3 ten-plane; degenerate H_R). An anomaly that cancels O must be read there.
6. The guaranteed nine-plane detector reads f(A_2) = -(f s_9 R) D_0 R_H, where D_0 takes the t^-1 Laurent coefficients of R_H along B9.3's null degeneration H(t). Cancellation therefore requires (f s_9 R) D_0 R_H = b^3 in A12 units. This is S3's unmarked residue measurement (R_H = -B_perp up to sign conventions), already the object priced by A19–A22; it is not a new cost reduction.
7. (checked) In the 4D massive VVA triangle, GR keeps both vector Ward identities and the anomaly-free axial identity q.T = -2M T_P exactly; the ABJ anomaly (-8 pi^2 eps^{mu nu k1 k2} in our normalization = 1/(2 pi^2) after the (2 pi)^4) sits entirely in the plane remnant and is recovered from residues alone by the S3 recipe.
8. (checked) In two-loop QED_3 (odd D, no one-loop poles, simple overall two-loop pole) the plane prescription with N = 2 keeps the gauge Ward identity identically in eps (self-energy and vertex graphs cancel), the N = 1 continuation breaks it, and the strict covariant (S3 "ambient") prescription breaks it by a local photon-mass term.

## 1. Setting

- Strict ordinary gauge-fixed CJS BV Feynman rules, with all tensor and spinor algebra in exactly eleven dimensions; on-shell n-wave amplitudes M_n with LSZ amputation; rigid supersymmetry Ward operator W = sum_i delta_xi^(i) (constant commuting ghost xi) and BRST decoupling of longitudinal states.
- A momentum plane H: the complexification of a real m-dimensional subspace H_R of Euclidean R^11 (after Wick rotation of the loop momenta), m <= 9; W = H_R^perp real Euclidean of dimension N = 11 - m. External momenta are complex vectors in H (on-shell complex null momenta exist for m >= 2). All identities below are polynomial or rational in the external data and continue analytically in H away from det Gram(H) = 0.
- Two-loop graphs have three chains with loop momenta l_1, l_2, l_1 + l_2 up to external shifts; the transverse parts P_W of all propagator momenta in a chain coincide because external momenta have no W-component.

## 2. The regulator GR_H

**Definition.** For L = 1, 2 loops,

    M^GR_{n,L}(eps) = c_L(eps) * Integral_{(R^11)^L} prod_a dl_a  [det Gamma_W(l)]^(-eps)  I_{n,L}(l; p),
    Gamma_W(l)_{ab} = (P_W l_a).(P_W l_b),

where I_{n,L} is the sum of all L-loop Feynman integrands of the n-point amplitude (strict 11D rules), and c_L(eps) is the constant that makes scalar integrals equal to dimensional regularization at D = 11 - 2eps (L = 1: Gamma_W = |l_perp|^2). Trees are unregulated. The integral converges for eps in an open region and is continued meromorphically.

**Lemma 1 (invariances; proved).** (a) det Gamma_W is invariant under l -> l S for S in GL(L, Z) (|det S| = 1). (b) It is invariant under l_a -> l_a + p for p in H. (c) It is homogeneous of degree 2L in l jointly and of degree 2 in each l_a separately (L = 2: Gamma_W(lambda l_1, l_2) has determinant lambda^2 det Gamma_W). (d) Hence integrals homogeneous in all loop momenta jointly, or in one loop momentum at fixed others, vanish ("scaleless"), as in dimensional regularization. (e) The integrand is the eleven-dimensional one evaluated at genuine vectors l_a in R^11; every algebraic identity of the 11D rules holds pointwise.

**Lemma 2 (structure; proved).** (i) Decompose l_a = l_a^par + l_a^perp. The H-part is integrated exactly over H_R (dimension m). For the W-part write the frame (l_1^perp, l_2^perp) in terms of its Gram matrix G and a point of the Stiefel manifold; the measure is det G^((N-3)/2) dG dO and the weight turns this into det G^((r-3)/2) with r = N - 2eps. Therefore scalar integrals (depending on loop momenta only through Baikov variables) coincide with dimensional regularization, and tensor integrals are Wick contractions with the metric P_H + Q, averaged over a uniformly random rank-r projector Q in W:

    E[Q] = (r/N) h,   E[Q (x) Q] = alpha h(x)h + beta (h_ac h_bd + h_ad h_bc),
    beta = r(N-r)/(N(N-1)(N+2)),   alpha = (r^2/N - 2 beta)/N,

(and the analogous Weingarten polynomials at higher order), with h = h_W = g - P_H. This is DRED in which the "epsilon-scalar" directions are placed isotropically inside the normal space W, instead of being formal symbols; it is consistent (it is a genuine integral), so Siegel's inconsistency does not arise. Replay: `gr_identities.py` checks the moment formulas against exact sphere averages for (N, r) = (2,1), (3,1), (3,2).
(ii) **N = 1 at two loops.** l_1^perp, l_2^perp are collinear, det Gamma_W vanishes identically, and no genuine weighted integral exists. Any formal Baikov continuation needs an extra, non-canonical rule for the transverse tensor moments; the proof of Theorem A does not apply. The symptom in (i): the linearized moments of a random rank-rho projector (r = N - rho) have the Weingarten pole 1/(N - 1) (`gr_identities.py`: d beta/d rho = 1/(N(N-1)(N+2)), d alpha/d rho = -(N+1)/(N(N-1)(N+2)) at rho = 0). At one loop only the symmetric combination alpha + 2 beta = r(r+2)/(N(N+2)) enters and N = 1 is regular.

## 3. Theorem A: exact Ward identities on H

**Premise P_int.** For the strict eleven-dimensional gauge-fixed CJS rules, the sum over two-loop (and one-loop) Feynman integrands of an on-shell amplitude satisfies the rigid supersymmetry and BRST Ward identities *as an identity of integrands*, up to terms that are (i) differences of one integrand at relabelled or externally shifted loop momenta, or (ii) scaleless in the sense of Lemma 1(d) (including the BV measure terms Delta S, which are tadpoles of polynomials), or (iii) external-leg self-energies, which vanish on shell in a scaleless regularization. This is the standard 't Hooft–Veltman criterion: the formal Ward identity of the unregulated theory derived from (S,S) = 0, using only algebraic identities and loop-momentum relabelling. It is not verified here for CJS.

**Theorem A (conditional on P_int).** For every nondegenerate plane H of dimension <= 9, every n and every eps in the domain of meromorphy, W M^GR_{n,2}(eps) = 0 and the BRST decoupling identities hold, for on-shell external states with momenta in H. The same holds at one loop.

*Proof.* Multiply the integrand identity of P_int by the weight and integrate. Terms of type (i) cancel by Lemma 1(a,b); terms of type (ii) vanish by Lemma 1(d); (iii) vanish on shell. All algebraic identities used inside P_int hold pointwise by Lemma 1(e). The weight depends only on loop momenta and on the fixed plane, so supersymmetry generators, which act on external polarizations and spinors at fixed momenta, commute with the integration. QED.

*Remark.* The usual obstruction is not evaded but displaced. A Lorentz-covariant local regulator must contract loop tensors with a covariant metric; GR_H contracts the evanescent part with h_W, which depends on the plane. In the toy below this displacement is exactly where the ABJ anomaly goes.

## 4. Comparison lemma and the plane remnant

**Premise P_cmp.** The matched admissible BV scheme used by the project (e.g. the strict projected prescription S3) is a covariant dimensional scheme: its continued action differs from the strict 11D one by evanescent vertices, its loop tensor algebra uses covariant (formal or projected) metrics, and its O(eps) contractions with external tensors are evaluated by Lorentz-covariant rules. It is matched: trees and the (finite, odd-D) one-loop functional agree with GR_H at eps -> 0; there are no one-loop UV poles, no subdivergences and no IR poles in eleven dimensions.

**Lemma 3 (comparison; conditional on P_cmp).** Let M^GR_ren = lim (M^GR - Pole) and M^BV_ren be the minimally subtracted and matched renormalized S-matrices. On H, at two-loop order,

    M^GR_ren - M^BV_ren = S_H[ L + R_H ],

where S_H[.] is the tree S-matrix of a local deformation inserted once, L is an ambient eleven-dimensional local covariant functional, and

    R_H = 2 * sum_graphs sum_Wick-pairings pi  sum_{S subset pi, S nonempty} (-1)^{|S|}  Res_{graph,pi}[ Mlin_{|S|} on the pairs in S ; g on the others ]   (plane part).

Here Res_{graph,pi} is the 1/eps residue of the scalar (Schwinger or Baikov) integral that multiplies the pairing pi of the loop tensor, and Mlin_s = d/d rho E[Q'^{(x)s}] at rho = 0 for a uniformly random rank-rho projector Q' in W (Mlin_1 = h/N, Mlin_2 = alpha' h(x)h + beta'(h_ac h_bd + h_ad h_bc) with alpha' = -(N+1)/(N(N-1)(N+2)), beta' = 1/(N(N-1)(N+2)); higher s by Weingarten calculus). The analogous term with a covariant local evanescent metric is absorbed into L.

*Proof sketch.* Write P_H + Q = g - Q' (Q' = h - Q is uniformly random of rank rho = 2 eps in W). E[prod_pairs (g - Q')] = sum_S (-1)^{|S|} E[Q'^{(x)S}] g^{rest}; each E[Q'^{(x)s}] = rho Mlin_s + O(rho^2). Multiply by the scalar integral Res/eps + finite; the O(eps^0) cross term is 2 * Mlin * Res. The scalar integrals themselves agree with dimensional regularization (Lemma 2). In the BV scheme the corresponding O(eps) tensor and vertex terms multiply the same local residues with covariant tensors: local. Both renormalized amplitudes have the same discontinuities (the eps -> 0 cuts of the same 11D integrand with the same lower amplitudes), so their difference is a rational function whose only non-polynomial dependence is through h_W. QED (sketch).

**Properties of R_H (proved from the formula).** Covariant under Spin(H) x O(W); polynomial in the momenta on H; depends on the plane only through h_W = g - P_H (rational in the plane, with poles exactly at det Gram(H) = 0); built only from two-loop overall-pole residues of ordinary ghost-zero 1PI functions (k <= n legs) with transverse index pairs opened; vanishes for integrands without loop-tensor contractions to external tensors (e.g. the scalar-integral form of the two-loop four-point amplitude). epsilon_11 contractions always involve at least two normal indices (m <= 9), so the parity-odd sector contributes generically.

## 5. Consequences for the I8 question

Write A for the on-shell image of the matched pure anomaly (A = W M^BV_ren on H). Theorem A and Lemma 3 give, on H,

    A = -s( L + R_H ),      i.e.  P_A := -(L + R_H) is an explicit plane primitive of A.        (5.1)

**C1 (conditional on P_int, P_cmp).** The absolute class of the pure anomaly vanishes on every nondegenerate plane of dimension <= 9, at every multiplicity and polarization (R_H is a Spin(H) x O(W)-covariant regular plane functional, L is ambient). This reaches the conclusion of the audited torus implication P5 under different premises: no compactification, no KK Wilson matching, no modular integral.

**C2 (conditional).** Cancellation, A = -b^3 O - sB with B ambient, implies via (5.1) that O|_H = s((L + R_H - B)/b^3): the **absolute** class of O vanishes on every nondegenerate plane of dimension <= 9. An absolute nonzero witness of O on any such plane (B9's open string-independent question) therefore excludes cancellation without the torus premises. Conversely B9.2's conditional zero is consistent with cancellation and now necessary for it.

**C3 (proved, given C1).** An anomaly that cancels O can be detected absolutely only where GR_H does not exist: on nondegenerate ten-planes (N = 1) and on degenerate planes. These are exactly the places where O is known to be absolutely nonzero: the ten-plane separation (strategy audit P3, "[pi_11 O_H] != 0 even with all ten-dimensional counterterms") and the degenerate planes H_R = L_5 + Ann(R) with radical R (TWO-LOOP-PROOFS, "Degenerate momentum planes"; strategy audit P2 separator a_R). There is no contradiction with cancellation; the structure is consistent with the theorist's protected ten-plane prediction.

**C4 (conditional; = S3's unmarked measurement, not new): the decisive read from residues.** B9.3 and audit P2 define, for the null degeneration H(t) = e_8 + C(v + t u) (v, u null, v.u = 1, e the unit normal), the map D_0 (t^-1 Laurent coefficients of ghost-zero reads C(q; T_-2) at q in e_8, boost-weight -2 testers) and prove (f s_9 R) D_0 C = f(s_9 C) for the A12 calibrated row f and any rational inverse R of D_0 on its image; ambient functionals have D_0 = 0. Audit P2 notes that "a matched quantum primitive would give the degenerate quantum read". (5.1) supplies that primitive. Hence

    f(A_2) = (f s_9 R) D_0 P_A = -(f s_9 R) D_0 R_H,        and cancellation  =>  (f s_9 R) D_0 R_H = b^3   (A12 units).

Along H(t) the normal projector is (`gr_identities.py`, exact)

    h(t) = e e^T + (v u^T + u v^T)/2 - v v^T/(2t) - (t/2) u u^T,

so D_0 R_H only involves the polar part -v v^T/(2t): residues in which exactly one Mlin-factor carries the null pair v (x) v and the others carry h_0 = e e^T + (v u^T + u v^T)/2 (higher poles t^-k are read by N but not by the normalized boost -2 component). The quantum input is therefore: two-loop overall-pole residues of ordinary ghost-zero 1PI functions at e_8 momenta, contracted with boost-weight -2 testers, at the arities in the support of (f s_9 R). The classical part (f s_9 R) is specified by A12/B9. This is exactly the S3 matched primitive measured on B9.3's component, whose evaluation A19–A22 price (A21: 8.33e15 worker-s); Route 1 adds no cost reduction to it.

## 6. Calibration: 4D massive VVA triangle (checked, exact)

Euclidean 4D, explicit chiral gamma matrices, tr(g5 g1 g2 g3 g4) = 4, S(p) = (-i pslash + M)/(p^2 + M^2), vertices i g^mu, i g^nu, i g^lam g5; external momenta k1, k2 in V = span(e1, e2), N = 2. Heavy-mass Taylor expansion (all coefficients exact). GR: exact 2-dim parallel and exact 2-dim transverse angular averages, transverse radial dimension r = 2 - 2 eps. Reference 'iso': exact 4D isotropic angular averages with D-dim radial measure (a local covariant analytic scheme with fixed routing).

| Quantity at O(k) for T, O(k^2) for identities | GR | iso |
|---|---|---|
| T^(1) | nonzero, not Lorentz-covariant (plane structures) | -2 pi^2 eps^{mu nu lam sigma}(k1 - k2)_sigma (local) |
| k1_mu T^{mu nu lam} | **0** | 2 pi^2 (a1 b2 - a2 b1) on (nu,lam) = (3,4) |
| k2_nu T^{mu nu lam} | **0** | -2 pi^2 (a1 b2 - a2 b1) |
| q_lam T^{mu nu lam} + 2M T_P^{mu nu} | **0** (anomaly free) | -4 pi^2 (a1 b2 - a2 b1) |
| 2M T_P^(2) (scheme independent) | -8 pi^2 (a1 b2 - a2 b1) on (mu,nu) = (3,4) | same |

The vector-conserving local amplitude vanishes at O(k) (no covariant local structure satisfies both vector identities), so the ABJ anomaly is 2M T_P^(2) = -8 pi^2 eps^{mu nu k1 k2}, i.e. 1/(2 pi^2) after the (2 pi)^4: GR preserves all identities and the anomaly sits in the plane remnant. The remnant formula (linearized transverse moments times residues) reproduces T_GR - T_iso up to a covariant local term -(2 pi^2/3) eps(k1 - k2) (`vva_remnant2.py`). In this toy no transverse quartic monomial carries a residue, so it does not test Mlin_2; the two-loop moment formulas are tested separately in `gr_identities.py`.

Replays (sympy 1.14.0, Python 3.13; each about 20 s):

| Script | SHA-256 | Result hash printed |
|---|---|---|
| work/vva_gr.py | c726f15e8e455f3a7e197459f46f1ecaabe7d584942c7b572f316e9111d042db | edef2bda16762d0adabdcf247331001f2d4a6fc5cc1a260c95df9cf7e654f946 |
| work/vva_remnant2.py | 68d273a1258c261b59d487ab1cf227aeab77f451fcb98ac588a29723d611990a | a677bb82e4e652a6b021b7255df1a0a8a35b3ab51852ba510f2fd2f1183ffe4a |
| work/vva_detector.py (anomaly from residues alone, S3 recipe) | 473159f16a6f9c0b00ed2c1192bf895f1910ec2e5c87d5e99aa4d23a25d66a4c | 4261793293bc00dbb8979c43c43c13a6d5bf94de418147f63a60b33e3121f6df |
| work/gr_identities.py | 2147cfe5cef2f1f95257bc634e83941de9d04c9112fa8d9ff376e0ff7422c27e | b5f884c71fc1809bb57647ef439f78dd023f128dca466278d17e652c1a783998 |
| work/vva_remnant.py (superseded single-direction formula; agrees in this toy only) | 3086120fd8f66ff77d84e1f97dbc11794523a9df1157d341f515d37c11a31989 | ae6ced50676f60b5a51c573c2f583f28e6e7cca7ea92f88bfcc684472b58ac3b |

## 6b. Calibration: two-loop QED_3 vacuum polarization at zero momentum (checked, exact in eps)

Euclidean 3D, two-component Dirac fermion of mass M (Pauli matrices), Feynman-gauge photon; Pi^{mu nu}(0) = 2 self-energy insertions (Schwinger powers (3,1,1)) + vertex graph ((2,2,1)). Ward identity: q_mu Pi^{mu nu}(q) = 0 for q in H forces every H-component of Pi(0) to vanish. Masters with masses (M, M, 0) in closed form: Itilde(n1,n2,n3; d) = G(n3)G(d/2-n3)G(Sn-d)G(n1+n3-d/2)G(n2+n3-d/2)/(G(d/2)G(n1+n2+2n3-d)) M^(2(d-Sn)) (alpha_3 integral, then polar variables). Results are R(eps) x Itilde(1,1,1;D), with Itilde(1,1,1;D) = pi/eps + O(1) at M = 1.

| Prescription | Pi^{mu nu}(0) / Itilde(1,1,1;D) | eps -> 0 | Ward identity |
|---|---|---|---|
| strict covariant ("ambient": 3D Wick, D-dim scalar) | 2eps(8eps^4-22eps^3-11eps^2+34eps+3)/((eps+1)(2eps-5)(2eps-3)) delta^{mu nu} | (2 pi/5) delta^{mu nu} | broken by a local mass term |
| plane, H = span(e1), N = 2 | H-component **identically 0**; normal components 12 eps^2 | 0 | **exact for all eps** |
| plane, H = span(e1,e2), N = 1 | H-components 2eps(2eps-1)^2/(3(2eps-3)); normal 2eps(52eps^2-88eps-5)/(3(2eps-3)) | H: -2 pi/9, normal: 10 pi/9 | **broken** |

The N = 2 zero is a genuine cancellation between graphs: per-diagram R at eps = 1/1000 is +0.669781... and -0.669781... (each ~ 0.67 pi/eps), sum 0 (`qed3_diag.py`). Scripts: `qed3_twoloop.py` (sha256 979abc6c…, output 361f785f…, printed result 5475c063…), `qed3_diag.py` (bfda27b0…).

## 6c. S3 multiplier check and the N = 1 obstruction (checked)

`normal_wishart.py` (sha256 11d57600…, result 7305bb63…, replayed on the device): with E[exp tr(JG)] = det(1-2KJ)^(-nu/2) for the Gram matrix of two transverse loop vectors, the moment of every GL2 highest vector u^(l1-l2)(uv-w^2)^l2 is 2^h (nu/2)_{l1}((nu-1)/2)_{l2} K11^(l1-l2) det K^l2 and 2 d/dnu log at nu = 2 equals H_{l1} + 2 sum_{a<=l2} 1/(2a-1) for all types with h <= 6 (S3's multiplier, confirmed independently). For N = 1 the pointwise Gram relation uv = w^2 holds, but E[uv - w^2] = nu(nu-1) det K = -2eps(1-2eps) det K at nu = 1 - 2eps; with an overall 1/eps pole this is a finite violation of a pointwise identity. The component continuation (E[Q33] = nu, E[Q33^2] = nu(nu+2)/3) instead violates inverse-propagator consistency (E[l_perp^2 k_perp^2] differs from the Wishart value at O(eps)); §6b shows the resulting Ward violation in QED_3. Heuristic general no-go: any continuous, homogeneous weight on the two transverse components (x, y) in R^2 that is invariant under the chain relabellings of thetas and under both relative orientations of bouquets must satisfy F(q, r) = F(q - r, r) (subtractive Euclid), hence be constant.

## 7. What is not shown, and risks

- P_int is not verified for CJS (it is the same premise as S3's "strict edge-collapse Ward identity with source and coincident-measure terms"). The two toys verify the mechanism (one-loop chiral anomaly; two-loop odd-D gauge identity including cross-graph cancellations), not CJS. A direct CJS test: a one-loop five- or six-wave supersymmetry Ward identity with a tensor numerator in the plane prescription, then a two-loop four-wave BRST identity, using A5/A12's strict rules.
- P_cmp: the project's prescription S3 must be checked to evaluate its evanescent contractions covariantly. If S3 used plane-dependent rules, Lemma 3 would still hold with a different L, but L might fail to be ambient.
- Analytic continuation from Euclidean planes with real W to the complex null configurations used by B9.3 (Witt spaces, H(t) with W(t) indefinite) is assumed; all identities used are rational in the plane with poles only at det Gram(H) = 0.
- The pricing of D_0 R_H (support of f s_9 R, number of graphs per residue at e_8 momenta, selection rules from the v (x) v contraction and boost weight) is not done. Without it, C4 is a reformulation of the decisive measurement, not yet a cheaper one.
- No value of A_2, of R_H or of D_0 R_H has been computed in eleven dimensions.

---

## Erratum (20 Nov 2026, track D, after AUDIT-premises.md; INSTR-D-0004 D4.2). Original text above is kept unchanged.

**E1 (§2 Definition, Lemma 1(d), Lemma 2; also REPORT-D-0001 item 1).**
- The sentence "The integral converges for eps in an open region and is continued meromorphically" is **false** in the case that matters.
  - At N = 2 the Gram-zero angular integrability of [det Γ_W]^(−ε) needs Re ε < 1/2.
  - UV convergence of any two-loop graph with an overall pole of weight twenty needs Re ε > 5 (the weight scales as λ^(−4ε)).
  - These windows are disjoint (audit IP4).
- **Corrected definition:** the plane prescription GR_H is *defined* by:
  1. Schwinger parametrisation and exact Gaussian integration over H;
  2. the O(W) average of the normal part of the numerator, rewritten through the Gram invariants;
  3. two-vector Wishart moments, polynomial in ν, evaluated at ν = N − 2ε. Equivalently: the weighted integral with independent analytic propagator powers, continued meromorphically.
  4. Tadpoles without propagators are zero (flat measure).
- Lemma 1(a)–(c) and (e) and Theorem A remain valid in this definition: every identity used is an identity of honest Gaussian integrals at integer ν, and both sides are polynomial in ν. Lemma 1(d) (scaleless vanishing) holds as the flat-measure convention.

**E2 (§4, Lemma 3; and Lemma 2(i) "analogous Weingarten polynomials at higher order").**
- The two-pair coefficients α′ = −(N+1)/(N(N−1)(N+2)) and β′ = 1/(N(N−1)(N+2)) are wrong. They are the derivatives *minus* the rank-one sphere value, and they violate the linearised trace identities.
- Correct values: α′ = −2/(N(N−1)(N+2)), β′ = 1/((N−1)(N+2)), i.e. (−1/4, 1/4) at N = 2. This was first found in NOTE-B-0020-1 and confirmed by audit IP1.
- The random rank-ρ projector form of Lemma 2(i) is valid only through **two** projector factors. Beyond that it must be replaced by "O(W) average, then Wishart"; for example, e₃ of a 2×2 projector vanishes.
- Lemma 3 is superseded by B20's formula 𝓑_⊥ = Res Σ_G 𝒥_G[2∂_ν𝒲_ν|_N] and is not load-bearing.
- The QED₃ code (`qed3_twoloop.py`) uses at most two projector factors and remains valid.

**Scope note (C3′).** Item 8 / §6b: the QED₃ calibration has massive fermions. It exercises Lemma P steps 2–3 at two loops, not step 4 (scaleless subloops).
