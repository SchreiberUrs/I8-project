> Editorial note (release of 22 Nov 2026): copy of the audit report `work/audit-paper3-g3b/AUDIT-paper3-g3b.md` from the project workspace; the same file is at `two-loop/phase3/work/audit-paper3-g3b/AUDIT-paper3-g3b.md`. Paths in the report are relative to the workspace, which `two-loop/phase3/` mirrors; paths beginning with `I8/` refer to the release. Absolute local paths and passages about private correspondence are replaced by relative paths or bracketed markers (see `two-loop/phase3/README.md`). The report text is otherwise unchanged. The auditor was a single AI agent; no human expert has reviewed the report.

# Independent audit of paper 3, group G3b: the detector, its normalized eight-plane component, the price and the four-particle test

Auditor: Claude (fresh agent, not involved in the work under review), 20 Nov 2026, 06:36–07:25 UTC.
Brief: `work/audit-paper3-g3b/BRIEF-audit-paper3-g3b.md`. Everything outside `work/audit-paper3-g3b/` was read only.

## 0. Release impact (read first)

**I found no error that affects a released claim.** The only released result used here is the order-three Theorem I (\([O]\ne0\)), which I did not re-audit. All findings below concern loop reports and the paper-3 draft.

Three findings need action before paper 3 is circulated:

1. **The paper misdescribes the A12 row** (Computation `comp:B8A12`, §`sec:remains`): only the *upper* read of the A12 row is at one rank-five momentum point. The lower rows use a finite rational design of order \(10^{19}\) selected rows. "Constructed exactly" should read "specified exactly": the lower matrix, its minors and weights were never materialized (corrections C3, C7, C8, C12).
2. **The B9.3 factorization \(f s_9=(f s_9R)D_0\) holds on reflection-invariant plane cochains, not on all plane cochains.** NOTE-B-0009-34 states this scope correctly. REPORT-A-0013 §A13.3 ("unconditional factorization") and REPORT-B-0010 §B10.0 drop it. The zero-recoil read \(D_0\) does not see odd transverse spins, and these occur on cochains that are not reflection-invariant. The quantum read is unaffected: \(D_0\) is invariant under the combined tangent–normal reflection \(g\), \(g\in SO(11)\), and S3 identifies \(s_9\mathcal B_\perp\) with \(r_9\widehat{\mathcal A}_2\) modulo restricted ambient boundaries. A13's per-histogram mix of zero-recoil and direct evaluation additionally needs \(\mathcal B_\perp\) itself to be reflection-invariant. That holds in S3's two-normal prescription, because the normal averaging commutes with \(g\). The scope should be stated (§3.2; correction C10).
3. **The shortcut placeholder** in §`sec:shortcut` can be filled with verdict (b). My proposed text is in §4.1. It reports a forecast, not a bound. It says that the four-particle test is a consistency check only.

## 1. Verdicts

| Item | Verdict | Finding in one paragraph |
|---|---|---|
| **G3b.1** A12 detector row; B8's \(F\) | **(b) verified with corrections** | The determinantal formula is exact linear algebra: \(t_J D_{IJ}^{-1}D_I=t\) iff \(\ker D\subseteq\ker t\). The row then equals 1 on \(O\) and 0 on every column; it depends only on the row order, not on the column basis. Exact toy models confirm this, including failure when the inclusion fails. I reproduced the upper point from the released D9 hard centre: nondegenerate \(H_9\) (Gram det 2; last generator has square 2), all ten momenta null, conserved, in \(H_9\), rank 5, Gram rank 2, all 508 one-charge proper channels nonzero, mass histogram identical to A12's receipt. A12's row is P2's *transposed tree* construction, with A12's own stationary lower design in place of CHI9's map \(E\). B8's \(F\) is *exactly* P2's projector row in observation coordinates (\(w=h(0)Po\)), checked symbolically and on exact instances. The row kills the right quotient (all restricted ambient boundaries through 11 slots): ten-field and positive-antifield columns by arity and Euler blindness, the rest by the kernel inclusion. That inclusion rests on A12's restoration argument (completeness of the lower singleton design, NOTE-A-0012-22/-25; upper Euler screening, NOTE-A-0012-20/-21). I checked it for consistency with P1/P2 but did not rederive it. Corrections: paper wording (point 1 above). |
| **G3b.2** B9.3 normalized eight-plane component | **(b) verified with corrections** | The coset formula is Cramer/Schur-complement algebra. Its pivot-free variant gives the hierarchical minimum-norm representative, with \(h=2\dim P-\operatorname{rank}M-\operatorname{rank}[M;N]\) (Cauchy–Binet). Both are checked exactly. Consistency of the source rows needs B9.2, as B9 says. The zero-recoil read is checked: \(\mathrm{Spin}(2)_N\) invariance leaves integer spins only, and the reflection leaves even spins only. On every even \(\ell>0\) the perpendicular weight \(-2\) coefficient is \((-1)^{(\ell+2)/2}\binom{\ell}{(\ell+2)/2}\), checked in two independent models through \(\ell=22\) and \(\ell=12\), and matching B's receipt. **On odd \(\ell\) it is zero.** The descent argument is verified in outline: codimensions \(k-4\) and 3, normality, and the need for full normalizer invariance to transport between nine-planes. The factorization \((fs_9R)D_0=fs_9\) and the relative eight-plane nonzero are independent of B9.2. Correction: the scope statement (point 2 above). |
| **G3b.3** The price | **(b) verified with corrections** | *Ward screen:* correct for S3's \(\mathcal B_\perp\). Both prescriptions use the same strict CJS vertices, where external \(C\) enters only through \(F\) (CS Hessian after integration by parts, flux in the SUSY ghost cycle), and pure-gauge leaves dress to gauge transforms. *Gram filter:* I recounted all six rows of NOTE-A-0013-6 exactly (formal totals and 5,927 / 10,571 / 9,150 / 3,830 / 703 / 46). *Bounded-support row:* valid. Any row equal to 1 on \(O\) and 0 on restricted ambient boundaries gives the necessary condition \(-b^3\). It is a *different* necessary condition from A12's, as a toy model shows. Its ceiling \(612{,}163{,}396{,}093{,}896{,}615=\sum_k(a_k-w_k)+u_9\) is reproduced exactly. *Family sums:* the angular multiplier is rechecked exactly for \(j\le12\); the other benchmarks are single-track exact values with same-track replays, and I did not rerun them (the replays need python-flint, see §7). *B9.3:* it lowers the forecast by 0.35 %. Every price is classified in §3.3. All worker-second figures are **estimates under stated algorithms**; the hard bounds are the rank and memory figures for the *specified complete* calibrations only. Verdict "infeasible with the priced methods" is robust (margin \(\sim10^{21}\); dense memory \(\ge10^{35}\) bytes) and correctly worded in A12/A13. Corrections: "best quantum forecast" must say "with supplied classical duals"; "new bound" must not be used. |
| **G3b.4** Four-particle test (A15) | **(a) verified** | My own full 11D computation with real \(32\times32\) Majorana matrices covers the five A13 fixtures and Lorentz-rotated copies spread over all eight tangent directions. Each \(C\not p_i\) is symmetric of rank 16. The diagonal map has rank 32, and the image is isotropic, hence Lagrangian in the 64-dimensional space. Transverse Spin(3) commutes with every \(\not p_i\) and preserves \(C\). A collinear control fails injectivity. The Chevalley/Fock lemma (joint kernel of a Lagrangian is a line) is checked on random rational Lagrangians, \(n\le6\); a non-maximal isotropic subspace gives 2. So every Ward-closed four-particle tensor is a Spin(3) singlet and has zero weight \(-2\) component. The 1.15 CPU-day test is a consistency check only, conditional on full one-loop matching (G1), four-field Ward restoration (B4, four-field step verified by G2 under its premises) and S3. Minor: A's receipts *infer* "joint kernel dimension 1" from the ranks via the lemma. They do not compute it, and the "independent two-component" check is a reduced \(Cl(2,1)\) model with multiplicity 16. |
| **G3b.5** Paper wording | **(b) corrections needed** | Nothing in the draft claims cancellation is decided. Four places over-state ("constructed exactly", "no-go", "at a single rational rank-five momentum point", unqualified "priced out of reach"). The shortcut placeholder and the B9.3 interim note need final text. All 18 Old strings in §4 occur verbatim, exactly once, in the snapshot and in the live sources (`out/g3b-oldnew.json`). With all corrections and insertions applied, a copy of the draft compiles cleanly (38 pages, no undefined references; `out/patched-src/`). |

## 2. What I did independently

All scripts are mine, in `scripts/`, with outputs in `out/`. Exact rational arithmetic throughout (Python `fractions`, SymPy). Each run takes under 45 s on the project computer's Linux VM.

| Script | What it checks | Result |
|---|---|---|
| `g3b_point.py` | A12/B9 upper point from the released D9 hard centre (`D9-ordinary-ten-wave.zip`, SHA-256 `a4d3649c…dfac4be`): \(v\cdot h_8=v\cdot h_9=0\), \(v\cdot R=1\); null, conservation; membership in \(H_9\) (Witt normal \(n\), \(n^2=-2\)) and in \(e=H_9\cap s^\perp\) (\(s^2=2\)); A12's nine generators span \(H_9\), Gram determinant 2, last generator square 2; \(e\) nondegenerate; rank 5, Gram rank 2; 508 channels | all true; 508 nonzero masses; histogram **identical** to `A0012-onepoint-upper.json` |
| `g3b_linalg.py` | (a) A12 row \(f=(R-t_JD_{IJ}^{-1}L_I)/c\) on random exact instances with \(\dim\ker D=2\): \(f(sB)=0\), \(f(O)=1\); fails (\(f(B_4)=6/7\)) if \(\ker D\not\subseteq\ker t\). Reordered row selection: also 0/1 and **differs** on a random \(Z\). (b) B8 \(F\) equals P2's projector row, \(w=h(0)Po\). (c) B9 coset formula (Cramer), \(N C_*-NC_0\in N\ker M\); fails if \(o\notin\operatorname{im}M\); pivot-free \(G(t)\) variant equals the hierarchical minimum-norm solution, \(h\)-formula. (d) \(g=(gR)D_0\) iff \(\ker D_0\subseteq\ker g\) | all as claimed |
| `g3b_spin3.py` | zonal spin-\(\ell\) vector, weight \(-2\) for a perpendicular axis (binary forms to \(\ell=22\); harmonic polynomials to \(\ell=12\)); reflection action; angular multipliers \(\lambda_{2j}\) | even \(\ell\): nonzero, formula exact, matches `B9-zero-recoil.json`; **odd \(\ell\): zero**; \(g\) acts by \((-1)^\ell\) on zonal vectors, \(+1\) on weight \(-2\); \(\lambda_{2j}=2(-1)^{j+1}(2j-2)!!/(2j+1)!!\), \(j\le12\), \(\lambda_0=-2\) |
| `g3b_clifford.py` | §1, G3b.4 | all fixtures Lagrangian; Fock dims 1 (\(n=2..6\)), 2 for non-maximal |
| `g3b_gram_filter.py` | NOTE-A-0013-6 table | all 12 numbers reproduced |
| `g3b_arith.py` | 34 identities: design and rank counts of NOTES A-0012-24/-25, A-0013-2/-10, every quoted A13 forecast against `A0013-block-price.json` and `A0013-transfer-sensitivity.json`, allocation ratios, dense-memory figures, short-bubble sum, four-particle determinant, A15 compensation | all true |
| `g3b_oldnew_check.py` | every Old string in §4 occurs exactly once in the snapshot and in the live file; braces balanced; status macros defined | 18/18; live sources unchanged since the snapshot |
| `g3b_apply_patch.py` + `pdflatex` | applies C1–C17 and I1–I2 to a copy (`out/patched-src/`) and compiles it | 38 pages, no LaTeX errors, no undefined references or citations |
| `g3b_hashes.py` | SHA-256 of all consulted inputs and my outputs | `INPUTS-sha256.txt`, `OUTPUTS-sha256.txt` |

I also ran the producers' own replays where they run on Linux without writing files. `A0015_verify.py check` passes: 22 pinned hashes, B4 restriction rank 79/79, compensation coefficients. I hashed all 234 + 8 entries of `A0012-final-manifest.json`; the private externals are resolved to `archive/`, and all match. In the 187 entries of `A0013-final-manifest.json`, only `loop/PROTOCOL.md` has changed since filing, which is controller drift. `A0013_verify.py check` therefore stops at that file.

## 3. Findings

### 3.1 G3b.1 — the A12 row and B's relative functional

*Linear algebra.* Put \(D=[L(sB)\mid LO]\) and \(t=[R(sB)\mid RO-c]\). Let \(I\) be the first independent rows and \(J\) the first independent columns of \(D_I\). If \(\ker D\subseteq\ker t\), then \(t\) lies in the row space of \(D_I\). The solution \(y\) of \(yD_I=t\) is unique, so \(y=t_JD_{IJ}^{-1}\). Then \(f=(R-yL_I)/c\) gives \(f(sB)=0\) and \(f(O)=(RO-(RO-c))/c=1\). Because \(y\) is unique, the row depends on the order of the rows only. It does not depend on the choice of spanning columns \(B\). The lower weights are determinant ratios (Cramer), as claimed. The number of weights is \(|I|=\operatorname{rank}D\le 11{,}006{,}707{,}664{,}537{,}367{,}033\). That upper endpoint equals \(\sum_{k=4}^9V_k+11+737+1\), and I reproduced it.

*Upper point.* Reproduced in full (§2). The one-point normalization transfer rests on the boost-and-dilation weight count: eight negative forms at \(-3\), one positive form at \(+3\), \(E\psi\) at \(3/2\) and the SUSY ghost at \(-1/2\) give \(-20\), against momentum degree 20. This count is consistent with NOTES A-0012-20/-21, and the nonzero masses make the screened dressing well defined. The Euler-screening inequalities (\(19+2-3-2n\ge2\)) and the claim that the screened ten-field top read vanishes on every ambient \(B_{10}\) are single-agent arguments that I checked for consistency only.

*Right quotient.* The detector must kill \(r_9\pi_{11}s(C^0_{\rm amb})\) and normalize \(o\). The columns \(B\) cover ordinary stationary ambient actions through nine fields. Ambient actions with ten fields have zero lower reads by arity: one primary ghost plus at most eight waves is 9 slots, the rigid row has 10, while \(s\) of a ten-field action has at least 10 slots. For the rigid row the free inhomogeneous SUSY term vanishes for a constant spinor. Their upper read vanishes by the shear argument. Actions with eleven fields lie outside \(\pi_{11}\). Positive-antifield primitives produce Euler terms, killed by the Euler blindness of the dressed reads, and antifield slots, which no row reads. The row is therefore a functional on the correct relative quotient. It is a relative detector: it does not and need not kill plane-only boundaries, so it is compatible with an absolute nine-plane zero.

*The kernel inclusion.* Suppose \(L(sB+\lambda O)=0\). The proof first restores the cochain through nine slots: free gauge waves test the gauge image, null physical waves test the conserved kernel, and stationary Euler descent and the positive-antifield Koszul–Tate induction follow. At ten slots the rigid constant-spinor row, together with P1's audited free-BV comparison, Lorentz perfectness and translation normalization, supplies a free primitive. The released tree separation then gives \(RZ=\lambda c\). This is exactly the structure of P2's transposed criterion. The new ingredients are (i) completeness of A12's singleton design (NOTE-A-0012-25: graded filtration \(W\subset M\), simplex degrees \(63+6n\) and 264, regular rational boxes) and (ii) blindness of the one-point upper to all plane Euler columns. I found no gap, but I did not rederive them; they remain single-agent. The numerical transposes (787 + 419 + 11 columns, 1,394 soft coordinates, the executable minor circuit) have the smaller scope that A12 states.

*Relation to P2.* P2 proves that some normalized row exists, by the projector formula, the transposed tree system or one null degeneration. A12's row is an explicit instance of the transposed tree system, \(y[U\mid v]=[Rs\mid RO-c]\). B8's \(F(z)=w^tE(z)/w^to\) with \(w=h(MM^t)o\) equals P2's projector row: \(h(MM^t)\) is \(0\) on \(\operatorname{im}M\) and \(h(0)\ne0\) on \((\operatorname{im}M)^\perp\), so \(w=h(0)Po\). All three rows agree on \(O\) and on restricted ambient boundaries. They may differ on a general cochain, and each gives a valid necessary condition \(-b^3\).

### 3.2 G3b.2 — B9.3

*Coset formula and pivot-free variant.* These are verified as linear algebra (§2). The formula determines a primitive only if \(o\in\operatorname{im}M\), the consistency that B9.2 supplies (string-conditional). B9 states this correctly ("Existence in B9.2 supplies consistency of the first row family").

*Zero-recoil read \(D_0\).* For \(q\in e\), a cochain covariant under \(\mathrm{Spin}(9)\times\mathrm{Spin}(2)\) has an external tensor invariant under \(\mathrm{Spin}(2)_N\), which fixes \(s\). Hence it is axial with integer transverse spins. Half-integer spins have no weight-zero vector, and the \(2\pi\) rotation acts trivially on a Grassmann-even functional. Let \(g\) be the simultaneous reversal \(s\mapsto-s\), \(n_1\mapsto-n_1\). This is the rotation by \(\pi\) about the boost axis \(n_2\), it lies in \(SO(11)\), and it acts on zonal spin \(\ell\) by \((-1)^\ell\). Invariance under \(g\) therefore leaves even \(\ell\). The weight \(-2\) projection is injective on each even \(\ell>0\) and kills \(\ell=0\). So \(D_0C=0\) holds iff \(C\) is Spin(3)-invariant at every tuple in \(e\). **On odd \(\ell\) the weight \(-2\) projection of the axial vector is identically zero** (`g3b_spin3.py`), so \(D_0\) cannot see a non-invariant cochain's odd part.

*Descent.* This step needs the full normalizer: the elements of \(SO(11)\) taking a nine-plane \(H'\supset W\) to \(H_9\) form a coset of \(S(O(9)\times O(2))\), which has two components. Given that, the outline is sound. On the generic rank-8 span, Spin(3) invariance makes the transported value independent of the normal choice. Across the Gram-corank-one divisor a nondegenerate normal pair exists regularly. Rank below 8 has codimension \(k-4\), as I recomputed from \(\dim\{\operatorname{rank}\le r\}=r(11+k-r)\). Gram corank two has codimension 3. Normality of the determinantal variety then gives an ambient polynomial on all tuples of rank at most 8, and equivariant projection makes it covariant. Every row of \(f s_9\) is evaluated on tuples of rank at most 8: the upper has rank 5, which I verified, and the lower rows have rank at most 8 by construction. The antifield parts of \(C\) enter \(fs_9\) only through Euler terms, to which \(f\) is blind. Hence \(\ker D_0\cap P^{g}\subseteq\ker(fs_9)\), where \(P^g\) is the space of reflection-invariant cochains. This gives \((fs_9R)D_0C_O=1\) and \((fs_9R)D_0\ker s_9=0\) on \(P^g\), provided \(R\) maps into \(P^g\).

*Scope correction.* On arbitrary plane cochains \((fs_9R)D_0=fs_9\circ\mathrm{avg}_g\). It is not equal to \(fs_9\). A \(g\)-odd cochain has \(D_0=0\) but in general \(fs_9\ne0\); `g3b_linalg.py` (d) shows the mechanism. For the quantum primitive the read is still right. \(D_0\circ g=D_0\), because \(g\) fixes \(e\) pointwise and acts by \(+1\) on weight \(-2\) testers. Also \(s_9g=gs_9\), and \(g\) preserves \(r_9\widehat{\mathcal A}_2\) (ambient covariance) and the restricted ambient boundaries. With S3's \(s_9\mathcal B_\perp\equiv r_9\widehat{\mathcal A}_2\) modulo restricted ambient boundaries and closed adjustments, this gives \((fs_9R)D_0\mathcal B_\perp=f(r_9\widehat{\mathcal A}_2)\). A13's per-histogram mixture needs \(\mathcal B_\perp\) itself to be \(g\)-invariant. That holds in S3, because the normal averaging (over \(O(2)\), with invariants \(u,v,w\)) is normalized by \(g\) and the strict vertices are \(SO(11)\)-covariant. It should be written down.

*Independence from B9.2.* The factorization uses only the A12 row (calibrated against ambient columns), rank support and descent; no plane primitive is assumed. The relative eight-plane nonzero follows directly. If \(r_e(O-sB)=0\) for an ambient \(B\), then covariance and density give vanishing on all tuples of rank at most 8, hence \(f(o)=f(r_9sB)=0\), a contradiction. Both statements are independent of B9.2. Only the coset representative \(C_*\), and statements about \(NC_O\) for an actual \(C_O\), need B9.2. B9's restricted-block value \(491520A/y\equiv461\pmod{1009}\) was not rechecked; B states that it is not a calibrated read.

### 3.3 G3b.3 — the price

*Ward screen (NOTE-A-0013-2).* Correct for the object that is measured. \(\mathcal B_\perp\) is a difference of two continuations of the *same* strict CJS graphs, and the one-loop bracket and lower data cancel in that difference (S3). In those vertices external \(C\) occurs only through \(F\). The cubic CS Hessian \(\int C_{\rm bg}\,d\delta C\,d\delta C\) equals \(\pm\int F_{\rm bg}\,\delta C\,d\delta C\) at each vertex, by momentum conservation. The SUSY ghost cycle sees the flux. A pure-gauge leaf sources no merged current, since \(\int d\Lambda\wedge F\wedge F\) is a total derivative. A two-form parameter shifts \(C\) by an exact form. Caveat: a matched scheme that added a *bare-\(C\)* local finite term to only one prescription would violate the screen. S3 forbids that, because both prescriptions use the same lower data.

*Gram support filter (NOTE-A-0013-6).* The Gram formula \(p_J\cdot p_K=z(a_Jb_K+b_Ja_K)\) is immediate from \(h_i\in L\) (isotropic) and \(v\in L^*\) (isotropic), and the point is verified. The two necessary tests and the six table rows are reproduced exactly. The filter applies to the right-hand side \(Rs\). As A13 says, it does not reduce the lower support, because the rigid row couples all thirty nine-field histograms.

*Bounded-support row.* Selecting a maximal independent set of rows of \(D\) in a different order, with the quantum-zero rows first, gives another solution of \(yD=t\) on those rows. That row equals 1 on \(O\) and 0 on every restricted ambient boundary. The arity and Euler arguments for the remaining columns carry over, because the rows are a subset of A12's rows. It is a **valid detector for the cancellation test**: under cancellation \(f'(r_9\widehat{\mathcal A}_2)=-b^3\). S3's identification is at the cochain level modulo restricted ambient boundaries, so it holds for any such row. Disagreement on either row would exclude cancellation within the premises; agreement on one row does not imply agreement on the other. The ceiling identity \(612{,}163{,}396{,}093{,}896{,}615=611{,}543{,}860{,}075{,}747{,}722+619{,}536{,}018{,}148{,}893\) holds. The second term equals \(u_9=11+737+1+\sum_{k\le9}w_k\), and also equals the gap between A12's rank endpoints.

*Family sums.* The angular multiplier is verified exactly. Every nonconstant even mode passes, so angular summation cannot annihilate an unknown component. The summed self-energy, theta-path Fourier and SUSY-ghost two-path benchmarks are exact rationals with second routines written by the same track. I did not rerun them, because they import python-flint, which is not installable on this VM within the call limit, and the workspace copy is a Windows build. They enter the price only as kernel rates and identities.

*Use of B9.3 (A14).* B9.3 changes the reordered forecast from \(7.7276\times10^{29}\) to \(7.7008\times10^{29}\), which is 0.35 %. Its correctness for the quantum read is covered in §3.2.

*Classification of every price.*

| Figure (source) | Kind |
|---|---|
| Kernel timings 0.199–30.86 s; 223.57 s signed word; 5.97/3.75 s spin-rich numerator; 1,359.26 s classical upper; 454.71 s vacuum table (A12.3) | measured, single runs |
| 2,415 \(R_D\); 801,735 kernels; 1,848 products; 508 masses; 46 of 29,248,649,430 monomials | exact counts (508 and 46 reproduced) |
| \(9.459\times10^{19}+1.92\times10^{16}\) design rows; rank of A12's complete calibration in \([1.1006088,1.1006708]\times10^{19}\) | exact; the rank interval holds for the specified complete matrix (arithmetic reproduced) |
| \(3.198\times10^{18}\) live coordinates; \(6.1216\times10^{17}\) support ceiling | exact ceilings for those two designs |
| residual Ward rank \(\ge6.1154\times10^{17}\) | lower bound on the rank of the complete residual matrix; **not** a bound on target-specific support |
| \(1.9744\times10^{32}\) (A12 lower graphs); \(7.61\times10^{48}\), \(2.40\times10^{50}\) (A12 totals) | estimates under the stated algorithm (transferred rates; dense algebra transferred from 1024- and 128-square timings) |
| \(3.6035/3.6061\times10^{30}\); \(7.7008/7.7276\times10^{29}\); \(2.2952/2.2980/2.3060\times10^{30}\); \(2.3393\times10^{30}\) (A13) | estimates under stated algorithms, **with classical duals supplied**; placements charged at the most expensive types inside caps (overestimate *for that plan*, not a bound) |
| \(1.1041\times10^{43}\), \(3.4784\times10^{44}\), \(7.37\times10^{44}\) (dense calibration) | estimates under favorable basis assumptions |
| \(9.69\times10^{38}\) and \(1.020\times10^{35}\) bytes | exact memory of one dense eight-byte square at the stated rank: a hard bound **for the dense implementation only** |
| factor \(4.46\times10^{21}\) over a two-day \(10^3\)-core allocation; \(4.80\times10^{29}\) with FP and bubbles free | ratios and sensitivities of estimates |
| \(\ge4.406\times10^{18}\) values for pole tomography; "51 days at 1 ns per value" | count is exact for that method; the time is heuristic |
| 49,757 s and 99,513 s (1.15 CPU-days) four-particle | heuristic graph-cost forecast |

*Robustness and wording.* For the priced methods the verdict is robust. The graph estimate exceeds the allocation by \(\sim10^{21.6}\), more than any plausible error in the transferred rates or the caps, and the dense calibration is excluded by memory alone. It is not a statement about all methods. No lower bound on the cost of measuring this row exists, because the minimum target-specific support is open. A12 and A13 say exactly this. Two wording points. A13's headline "best quantum forecast" excludes the classical calibration, so it must be quoted as "with supplied classical duals". The instruction's phrase "with the new bound" must not be echoed: the figures are forecasts.

### 3.4 G3b.4 — the four-particle test

The kinematic proof is correct and complete. The single-leg pairing \(\bar\epsilon\,C\not p_i\,\epsilon'\) has radical \(\ker\not p_i\) and rank 16. The diagonal map is injective once one \(p_i\cdot p_j\ne0\), since \(\{\not p_i,\not p_j\}=2p_i\cdot p_j\). Its image is isotropic by conservation, has dimension 32 of 64, and is therefore Lagrangian. The four-leg graded tensor product (\(2^{32}\)) is the spin module of \(\bigoplus_iS/\ker\not p_i\), and the joint kernel of a Lagrangian is a line. Transverse Spin(3) fixes the momenta, preserves the pairings and therefore the line. Being connected and perfect, it acts trivially on the line. A Ward-closed tensor is then a Spin(3) singlet, with zero weight \(-2\) component for any Cartan of \(\mathrm{Spin}(3)_{\mathbb C}\). The argument does not require the regulator to be Spin(3)-covariant.

With S3, the ambient tensor has zero transverse pole by rotation invariance, and the restored plane tensor has zero pole by the Ward line. Hence \(P_4\) of the matched primitive vanishes for every higher anomaly. The four-particle measurement is a **consistency check**: a nonzero would signal a failed premise (matching, restoration, transfer) or an incomplete assembly. A15 withdraws the falsification reading of NOTES A-0013-12/-14 correctly. Track B's NOTE-B-0010-6, read only, reaches the same conclusion independently. Its five-particle extension (NOTE-B-0010-8) is outside this brief.

*Relation to B4 and G2.* A15 uses B4 only at four fields, in the SUSY-ghost-leading read, for the existence of the plane Ward restoration and the control of closed four-field ambiguities. G2 verified exactly that four-field step, modulo premises (i)–(iii): the CHI9 §4.1 stationary comparison, the CHI9 §4.2 tree elimination and the one-particle normalization. G2's remark that B4 classifies neither bosonic-ghost nor antifield components, and that its six-field lower bound is not replayable, does not affect A15. A15 states that no unrestricted or bosonic ghost-one vanishing is needed. The two results are consistent: B4 says a four-field anomaly can be removed, and A15 says any Ward-closed four-particle amplitude carries no weight \(-2\) information anyway.

### 3.5 G3b.5 — paper wording

- *Over-statements:* "constructed exactly" (abstract, §1 item 6, §1.4); "no-go" (status row 22); "at a single rational rank-five momentum point" (Comp. `comp:B8A12`); "constructed explicitly at one momentum point" (§`sec:remains`).
- *Missing qualifier:* §1.4 "priced out of reach" lacks "with the methods priced". The next sentence partly supplies it.
- *Matching:* §`sec:measure` should name G1's requirement that matching include equality of the full nonlocal one-loop functional.
- *Status labels:* rows 9, 22 and 23 and the B9.3 interim note need updated labels. The four-particle result is absent from the draft and should enter only as a consistency check.
- I found nothing that suggests the measurement is impossible in principle or that cancellation is decided. The Remark after Comp. `comp:price` is correctly worded.

## 4. Proposed text

Paths are relative to `work/paper3/src/`. Every Old string below was checked verbatim (exactly one occurrence) by `scripts/g3b_oldnew_check.py`, against the snapshot and against the live file at the time of the check. The status macro `\stAud{G3b}` follows the draft's vocabulary. If the editor prefers, `\stAud{G3b}` can name the audit file.

### 4.1 The shortcut section (§`sec:shortcut`)

**C13a** file: sec-tests.tex — replace the interim notes.

Old:
```latex
\paragraph{Interim notes.} \stL\ (interim, as of 19 Nov 16:00Z; to be superseded by REPORT-A-0013)
\begin{itemize}
\item On the zero-recoil pole rows of NOTE-B-0009-34, the two-loop normal-Wick derivative is a spherical convolution: at each positive even transverse spin \(l=2j\) it multiplies the axial component by the rational number \(2(-1)^{j+1}(2j-2)!!/(2j+1)!!\), and every spin-zero family drops out. All these multipliers are nonzero, so angular summation alone cannot annihilate an unknown nonzero component (NOTE-A-0013-1).
\item Every lower reading with a two-form gauge parameter or a free pure-gauge three-form leaf is exactly zero on the ordinary quantum primitive. This screen reduces the live lower coordinates of the fixed A12 design from about \(9.46\times10^{19}\) to at most \(3.20\times10^{18}\); a reordered detector, equivalent on \(O\) and on all ambient boundaries, has a support ceiling of about \(6.1\times10^{17}\) potentially measured lower coordinates (NOTE-A-0013-2). These are ceilings on support, not prices; whether further screens and family summation reach a feasible size is the subject of A-0013.
\end{itemize}
```
New:
```latex
\paragraph{Outcome.} Verdict (b) in the three-way form of the instruction: the attempt lowered the forecast for the quantum graphs by a factor of about 250, but the measurement remains out of reach with the priced methods (A13--A15). No full measurement was run, no anomaly value was obtained, and cancellation is neither established nor excluded. The structural steps below were independently checked \stAud{G3b}; the forecasts are single-agent extrapolations whose arithmetic was rechecked.
\begin{itemize}
\item \emph{Exact zeros.} In the strict CJS vertices used by both prescriptions of \S\ref{sec:measure}, an external three-form enters only through \(F=dC\) (the cubic Chern--Simons Hessian after integration by parts; the supersymmetry-ghost cycle through the flux). Hence every lower read with a two-form gauge parameter or a free pure-gauge three-form leaf vanishes on \(\mathcal B_\perp\) before any loop integral. This reduces the live lower coordinates of the A12 design from \(9.46\times10^{19}\) to at most \(3.20\times10^{18}\) (A13.1).
\item \emph{A second normalized row.} Selecting the independent rows of the classical calibration with these zero-cost rows first gives another row with value one on \(O\) and zero on every restricted ambient boundary. It is an equally valid necessary test, with required value \(-b^3\), but on a general cochain it can differ from the A12 row. At most \(6.12\times10^{17}\) of its lower coordinates need a quantum read. The residual Ward block of the complete calibration has rank at least \(6.115\times10^{17}\); this rank bound does not bound the support of a solution adapted to the particular target (A13.1).
\item \emph{Support of the right-hand side.} At the rank-five upper, the classical right-hand side vanishes on every ambient \(n\)-field monomial with more than \(10-n\) Gram factors or whose Gram graph cannot be covered by two slots. At nine fields 46 of 29,248,649,430 formal monomials survive. The rigid supersymmetry row still couples all thirty nine-field histograms, so the lower calibration does not shrink (A13.1).
\item \emph{Angular summation.} On the zero-recoil rows of B9.3 the two-loop normal-Wick derivative multiplies transverse spin \(2j>0\) by \(2(-1)^{j+1}(2j-2)!!/(2j+1)!!\neq0\), so angular summation cannot annihilate an unknown component (A13.2). Further exact family sums were benchmarked by track A \stL; none evaluates the complete measurement.
\item \emph{Forecast.} With the zero-recoil conversion of B9.3 and classical interpolation duals supplied, the cheapest graph forecast for the second row is \(7.70\times10^{29}\) worker-seconds (\(7.73\times10^{29}\) without B9.3; \(3.60\times10^{30}\) for the A12 row itself), about \(4.5\times10^{21}\) times a two-day allocation on \(10^3\) ideal cores. The classical calibration is priced separately: its largest ninth-valence block has rank \(1.13\times10^{17}\), one dense eight-byte square of which occupies \(1.0\times10^{35}\) bytes, and the best dense one-prime reference is \(1.10\times10^{43}\) worker-seconds. The worker-second figures are extrapolations of measured kernel rates under stated algorithms, not lower bounds; the memory figure is exact for the dense implementation \stL.
\item \emph{The four-particle test checks consistency only.} At a conserved four-particle point in the fixed eight-plane with at least one nonzero \(p_i\cdot p_j\), the 32 diagonal supercharges span a maximal isotropic subspace of the 64-dimensional four-leg Clifford space. The supersymmetric Ward identities therefore leave a single line of four-particle tensors, and the transverse \(\mathrm{Spin}(3)\), which fixes the momenta, acts trivially on it. Every Ward-closed four-particle tensor thus has zero boost-weight \(-2\) component \stAud{G3b}. Under complete one-loop matching (including equality of the full nonlocal one-loop functional), plane Ward restoration at four fields (\S\ref{sec:456}) and the S3 comparison, both coefficients of the complete four-particle test vanish for every higher anomaly. The forecast 1.15 CPU-day four-particle measurement would therefore only test consistency: a reproducible nonzero would signal a failed premise or an incomplete assembly, and would not decide cancellation (A15; track B reached the same conclusion).
\end{itemize}
What could still change the verdict is a lower calibration adapted to this target with far smaller support than the complete calibration, or an identity acting on the calibrated sum directly. Neither has been found, and neither has been excluded.
```

**C13b** file: sec-tests.tex — remove the placeholder.

Old:
```latex
\subsubsection*{Placeholder: outcome of A-0013.}
\noindent\fbox{\parbox{0.95\linewidth}{\small \textbf{[To be completed when REPORT-A-0013 is filed.]} Record the verdict in the three-way form of the instruction: (a) feasible within one to two CPU-days or within days on a \(10^3\)-core cluster, with the plan (no full run has been authorized); (b) improved but still infeasible, with the new bound; (c) no shortcut found, with the precise obstruction. Give the certified support bound or exact zeros for whole lower families (A13.1), the status of any family-summing identity (A13.2), and the measured benchmark and forecast (A13.3). Status: single agent until audited. If the verdict is (a), \S\ref{sec:remains} and the abstract must be revised; if (b) or (c), add the negative result to \S\ref{sec:price}.}}
```
New:
```latex
```
(empty: the outcome paragraph of C13a replaces it; C11 adds the negative result to §`sec:price` as the placeholder requests.)

### 4.2 Other corrections

**C1** file: main.tex
Old:
```latex
A complete measurement on the guaranteed detector was constructed and priced: with the specified methods it is out of reach by many orders of magnitude.
```
New:
```latex
A complete measurement on the guaranteed detector was specified by finite exact formulas and priced: with the specified methods it is out of reach by many orders of magnitude, also after a bounded search for structural shortcuts. An affordable four-particle test was identified; it checks consistency and cannot decide cancellation.
```

**C2** file: sec-intro.tex
Old:
```latex
The guaranteed eleven-dimensional measurement was constructed exactly and priced. With the specified methods it is out of reach. A bounded attempt at a structural shortcut is running.
```
New:
```latex
The guaranteed eleven-dimensional measurement was specified exactly and priced. With the specified methods it is out of reach. A bounded search for structural shortcuts lowered the forecast for the quantum graphs by a factor of about 250 but left it out of reach. The affordable four-particle test checks consistency and cannot decide cancellation.
```

**C3** file: sec-intro.tex (status row 9)
Old:
```latex
existence: strategy audit, P2; B8 and A12 rows: single agent
```
New:
```latex
existence: strategy audit, P2; B8 and A12 rows: audit G3b, verified with corrections (A12 lower-design completeness single agent)
```

**C4** file: sec-intro.tex (status row 22)
Old:
```latex
22 & Cost model; no-go for the direct measurement (\(\approx2\times10^{32}\) worker-seconds, extrapolated) & \ref{sec:price} & single agent (A6--A9, A12) & \ev{REPORT-A-0012.md}\\
```
New:
```latex
22 & Cost model; direct measurement out of reach with the priced methods (lower graphs \(\approx2\times10^{32}\) worker-seconds, extrapolated) & \ref{sec:price} & single agent (A6--A9, A12); structure and arithmetic: audit G3b & \ev{REPORT-A-0012.md}\\
```

**C5** file: sec-intro.tex (status row 23)
Old:
```latex
23 & Structural shortcut attempt (INSTR-A-0013) & \ref{sec:shortcut} & running (placeholder) & \ev{loop/two-loop-A/}\\
```
New:
```latex
23 & Structural shortcut attempt: verdict (b), graph forecast \(7.7\times10^{29}\) worker-seconds with supplied classical duals, still out of reach; the four-particle test is a consistency check only & \ref{sec:shortcut} & single agent (A13--A15); audit G3b: structure verified with corrections, four-particle argument verified & \ev{REPORT-A-0013.md}, \ev{-0015.md}\\
```

**C6** file: sec-intro.tex (§1.4)
Old:
```latex
The decisive eleven-dimensional measurement was constructed exactly and priced out of reach (\S\ref{sec:price}).
```
New:
```latex
The decisive eleven-dimensional measurement was specified exactly and, with the methods priced, is out of reach (\S\S\ref{sec:price},~\ref{sec:shortcut}); we claim neither a lower bound on the cost of measuring this row nor that it cannot be measured in principle.
```

**C7** file: sec-classical.tex (Computation `comp:B8A12`, item (i))
Old:
```latex
\stL\ (i) Track B constructed an explicit pivot-free rational functional on one fixed \(H_9\), with value one on \(O\) and zero on every admissible ambient boundary through eleven total slots, using the characteristic polynomial of \(M^tM\) and a complete simplex of observation points up to momentum degree 21 (B8).
```
New:
```latex
\stAud{G3b, verified with corrections} (i) Track B wrote the row of Theorem~\ref{thm:detector} in pivot-free form on one fixed \(H_9\) (B8). Let \(E\) be the observation map on a complete simplex of observation points up to momentum degree 21, \(M\) the matrix of restricted ambient boundaries in these coordinates, \(o=E(r_9\pi_{11}O)\), \(h\) the characteristic polynomial of \(M^tM\) with its factor \(X^a\) removed, and \(w=h(MM^t)o\). Then \(F(z)=w^tE(z)/w^to\). Since \(h(MM^t)\) vanishes on \(\operatorname{im}M\) and equals \(h(0)\ne0\) on its orthogonal complement, \(F\) is exactly the projector row of Theorem~\ref{thm:detector} in these coordinates, with value one on \(O\) and zero on every admissible ambient boundary through eleven total slots.
```

**C8** file: sec-classical.tex (item (ii))
Old:
```latex
(ii) Track A constructed a finite determinantal row \(f(Z)=\bigl(RZ-t_J(D_{IJ})^{-1}L_IZ\bigr)/c\) at a single rational rank-five momentum point of a fixed \(H_9\), with \(D=[L(sB)\mid LO]\), \(t=[R(sB)\mid RO-c]\).
```
New:
```latex
(ii) Track A specified a finite determinantal row \(f(Z)=\bigl(RZ-t_J(D_{IJ})^{-1}L_IZ\bigr)/c\) on a fixed \(H_9\), with \(D=[L(sB)\mid LO]\), \(t=[R(sB)\mid RO-c]\). Its upper read \(R\) uses a single rational momentum tuple of rank five; its lower rows \(L\) use a finite rational design from which at most \(1.1\times10^{19}\) independent rows are selected. This is the transposed construction of Theorem~\ref{thm:detector}, item~1, with A12's stationary singleton design in place of CHI9's map \(E\). The row depends only on the order in which rows are selected.
```

**C9** file: sec-classical.tex (same Computation, end)
Old:
```latex
A kernel argument gives \(\ker D\subseteq\ker t\), hence \(f(O)=1\) and \(f(sB)=0\) for all ambient counterterms (A12, \S A12.2).
```
New:
```latex
A kernel argument gives \(\ker D\subseteq\ker t\), hence \(f(O)=1\) and \(f(sB)=0\) for all ambient counterterms (A12, \S A12.2). The audit (G3b) checked the linear algebra and recomputed the upper momentum point; the completeness of the lower design and the Euler screening of the upper, on which the kernel argument rests, were checked for consistency but not rederived.
```

**C10** file: sec-classical.tex (interim note on B9.3)
Old:
```latex
\item The note reports that a calibrated detector of a plane primitive \(C_O\) is guaranteed using only the simple pole at external boost weight \(-2\) and zero transverse momentum; every observation is then an ordinary ghost-zero value with all momenta on a fixed nondegenerate eight-plane. The note argues that the relative ghost-one class is nonzero already on an eight-plane (NOTE-B-0009-34). The number of polarized configurations needed is unpriced.
```
New:
```latex
\item \stAud{G3b, verified with corrections} Every row of the A12 functional \(f\) evaluates a plane cochain only on momentum tuples of rank at most eight. Let \(e=H_9\cap s^\perp\), \(s^2=2\), be the nondegenerate eight-plane containing the A12 upper, and let \(D_0\) read ordinary ghost-zero values at momenta in \(e\) against external testers of transverse boost weight \(-2\) at zero recoil. For cochains invariant under the stabilizer of \(H_9\) and the simultaneous tangent--normal reflection, the external tensor at such momenta has only even transverse spins, the weight \(-2\) projection is injective on every nonzero even spin, and vanishing of \(D_0\) gives an ambient polynomial lift on all tuples of rank at most eight. Hence \((fs_9R)D_0C_O=f(o)=1\) and \((fs_9R)D_0\ker s_9=0\) on such cochains, for any rational right inverse \(R\) of \(D_0\) on its image. Odd transverse spins are invisible to \(D_0\), so the identity \((fs_9R)D_0=fs_9\) does not hold on arbitrary cochains. It does give the required value for the quantum primitive of \S\ref{sec:measure}, because \(D_0\) is unchanged by the reflection, which lies in \(SO(11)\). The same rank support shows that \(r_8O\) is not the restriction of an ambient boundary on a fixed eight-plane. Neither statement uses the string-conditional existence argument (B9.3; NOTE-B-0009-31, -34).
```

**C11** file: sec-tests.tex (Remark after Comp. `comp:price`)
Old:
```latex
The conclusion is limited to the methods priced: the measurement cannot be carried out by this route on a single machine or on a \(10^3\)-core cluster.
```
New:
```latex
The conclusion is limited to the methods priced: the measurement cannot be carried out by this route on a single machine or on a \(10^3\)-core cluster. The bounded shortcut search of \S\ref{sec:shortcut} lowered the forecast for the quantum graphs by a factor of about 250 and did not change this conclusion.
```

**C12** file: sec-remains.tex
Old:
```latex
The row exists (Theorem~\ref{thm:detector}) and has been constructed explicitly at one momentum point (Computation~\ref{comp:B8A12}). The direct measurement is priced out of reach (Computation~\ref{comp:price}). A target-specific sparse calibration or a family-summing identity might change this (\S\ref{sec:shortcut}).
```
New:
```latex
The row exists (Theorem~\ref{thm:detector}) and has been specified explicitly, with its upper read at one rational momentum point (Computation~\ref{comp:B8A12}). With the methods priced the direct measurement is out of reach (Computation~\ref{comp:price}); the bounded shortcut search lowered the graph forecast to \(7.7\times10^{29}\) worker-seconds with supplied classical duals, still about \(4\times10^{21}\) times a two-day allocation on \(10^3\) cores (\S\ref{sec:shortcut}). A lower calibration adapted to this target with far smaller support, or an identity acting on the calibrated sum, would be needed; neither has been found or excluded. The affordable four-particle test checks consistency only.
```

**C14** file: sec-tests.tex (§`sec:measure`, matching)
Old:
```latex
Under the source, measure and subtraction comparison stated in the memo (S3), the required equation is
```
New:
```latex
Under the source, measure and subtraction comparison stated in the memo (S3), with complete one-loop matching that includes equality of the full nonlocal one-loop functional (audit G1), the required equation is
```

**C15** file: sec-tests.tex (§`sec:measure`, any normalized row)
Old:
```latex
Track A built the second route on the explicit row of Computation~\ref{comp:B8A12} (A12, \S A12.3).
```
New:
```latex
Track A built the second route on the explicit row of Computation~\ref{comp:B8A12} (A12, \S A12.3). Any row with value one on \(O\) and zero on all restricted ambient boundaries can replace \(f\) here, because S3 identifies \(s_9\mathcal B_\perp\) with \(r_9\A\) modulo such boundaries and closed plane adjustments; different rows give different necessary conditions.
```

**C16** file: app-evidence.tex
Old:
```latex
Cost (\S\ref{sec:tests}) & \ev{REPORT-A-0006.md} to \ev{-0009.md}; \ev{REPORT-A-0012.md} \S A12.3 & \ev{A0012-price.json}, \ev{A0012-grouped-price.json}\\
```
New:
```latex
Cost (\S\ref{sec:tests}) & \ev{REPORT-A-0006.md} to \ev{-0009.md}; \ev{REPORT-A-0012.md} \S A12.3; \ev{REPORT-A-0013.md}, \ev{-0015.md}; audit \ev{work/audit-paper3-g3b/AUDIT-paper3-g3b.md} & \ev{A0012-price.json}, \ev{A0012-grouped-price.json}, \ev{A0013-block-price.json}, \ev{A0015-ward-line.json}; \ev{work/audit-paper3-g3b/scripts/}\\
```

**C17** file: app-audits.tex
Old:
```latex
Track B's explicit relative functional (B8), a single-agent result, is consistent with and makes explicit the existence statement of Theorem~\ref{thm:detector}.
```
New:
```latex
Track B's explicit relative functional (B8) coincides with the projector row of Theorem~\ref{thm:detector} in observation coordinates (audit G3b).
```

### 4.3 Insertions

**I1** (status table, insert after row 11; renumber as preferred):
```latex
11a & Normalized zero-recoil eight-plane component \((fs_9R)D_0\) of the detector; relative nonzero of \(r_8O\) & \ref{sec:absolute} & single agent (B9.3); audit G3b, verified with corrections (reflection-invariant cochains) & \ev{REPORT-B-0009.md} \S B9.3; \ev{NOTE-B-0009-31}, \ev{-34}, \ev{-38}\\
```

**I2** (app-audits.tex, a short subsection, to be merged with the other G-audits):
```latex
\subsection{Audit G3b: detector, eight-plane component, price, four-particle test}
A fresh auditor agent checked Theorem~\ref{thm:detector}'s explicit rows, the B9.3 component, the price and the four-particle test (\ev{work/audit-paper3-g3b/AUDIT-paper3-g3b.md}). Verdicts: explicit rows (b), verified with corrections; B9.3 (b), the factorization holds on reflection-invariant cochains; price (b), structural claims verified, every forecast an estimate under a stated algorithm; four-particle test (a), a consistency check only; wording (b). The audit recomputed the upper momentum point, the Gram-support table, the angular multipliers, the Clifford ranks and all quoted price arithmetic, and found no error affecting a released claim.
```

## 5. Replay

From `I8-workspace/work/audit-paper3-g3b/`, on the project computer or any Linux with Python 3.10, NumPy and SymPy (no flint needed):

```sh
D9="../../../I8/2-evidence/provenance/collab/certificates/order3-diagnostics/ordinary-transfer/D9-ordinary-ten-wave.zip"
python3 -B scripts/g3b_point.py "$D9" out/g3b-point.json
python3 -B scripts/g3b_linalg.py out/g3b-linalg.json            # ~40 s
python3 -B scripts/g3b_spin3.py out/g3b-spin3.json ../../loop/two-loop-B/work/B9-zero-recoil.json
python3 -B scripts/g3b_clifford.py ../../loop/two-loop-A/work/A0015-ward-line.json out/g3b-clifford-quartets.json quartets
python3 -B scripts/g3b_clifford.py ../../loop/two-loop-A/work/A0015-ward-line.json out/g3b-clifford-fock.json fock
python3 -B scripts/g3b_gram_filter.py out/g3b-gram-filter.json
python3 -B scripts/g3b_arith.py ../../loop/two-loop-A/work/A0013-block-price.json ../../loop/two-loop-A/work/A0013-transfer-sensitivity.json out/g3b-arith.json
python3 -B scripts/g3b_oldnew_check.py AUDIT-paper3-g3b.md snapshot/paper3-src ../paper3/src out/g3b-oldnew.json
python3 -B scripts/g3b_hashes.py .           # rewrites INPUTS-sha256.txt and OUTPUTS-sha256.txt
```
`replay_all.sh` runs these in sequence, then applies the corrections to a copy and compiles it with `pdflatex`. The producers' own replays used here are `python -X utf8 -B work/A0015_verify.py check` (from `loop/two-loop-A/`; passes) and `work/A0013_verify.py check`. The latter stops at the changed `loop/PROTOCOL.md`; the 186 other pinned hashes match.

## 6. Inputs and hashes

- Paper-3 snapshot: `snapshot/paper3-src/` (copied 20 Nov 2026 06:37Z; per-file SHA-256 in `snapshot/paper3-src.sha256`). The live files were identical at the time of the Old-string check. Sources quoted in §4:

| File | SHA-256 |
|---|---|
| `main.tex` | `f39134ea08e8bb3122f26628acd44bf4cfb48ab08f43c2addd26871895ba9773` |
| `sec-intro.tex` | `bce42ce3d7d98b73c12bc6bffaba3377d17798ad753f6cfb18a3866a5ca58171` |
| `sec-classical.tex` | `6547290faea83fa60a515841e732f16a51e625cb5bb487f9a68a189c7f4b840a` |
| `sec-tests.tex` | `8de77e84796880f8e3e3faeb19d08b67a5559ce83cf907bdce52b5da7e09a0cd` |
| `sec-remains.tex` | `cd19d5cbc744c606f28a4d5df439b64e5d3b0b3f2768d4c114312fd23cffc643` |
| `app-evidence.tex` | `48b19471b943560d582c66cb9486e79cdfaa089cdb542807d59c33a6914ae298` |
| `app-audits.tex` | `70c50999f2e8b3c9d09d3d88230a95f229ccd35b47cf28a0b169a945dcc8451e` |
| `main.pdf` (draft) | `2dbeea6097e870c5f92ff3507b68cfce4753c47f5c7833cf52eb1ff146c10ef1` |
- All loop reports, notes, receipts and scripts consulted, with SHA-256: `INPUTS-sha256.txt`. Key pins reproduced: `A0012-final-manifest.json ccfcc226…751a`, `A0015-manifest.json 8216055c…0e89`, `REPORT-A-0013.md de20eff1…b285` (amended), `A0013-final-manifest.json a82204df…d693`, `A0013-block-price.json 673f7574…6bc2`, `B9-zero-recoil.json a2fe3a62…71ae`, `B9-manifest.json 733b8961…533b`, `B8-manifest.json 8c5ddeee…ee23`, D9 archive `a4d3649c…dfac4be`.
- My outputs and scripts: `OUTPUTS-sha256.txt`.

## 7. Limits

- I did not rederive (a) the completeness of A12's lower singleton design and the upper Euler screening, (b) B9.2 (G4's), (c) the family-sum benchmark values and kernel timings, or (d) the S3 premises themselves (G1). I also did not re-evaluate any loop integral.
- Track-A replays that import python-flint did not run: the workspace copy is a Windows build, and `pip` timed out on this VM. No helper agents were used. Heavy computation was kept under 45 s per call.
- Timing: started 06:36Z; report completed 07:25Z on 20 Nov 2026, well inside the six-hour budget. Handoffs are in `handoffs/`.
