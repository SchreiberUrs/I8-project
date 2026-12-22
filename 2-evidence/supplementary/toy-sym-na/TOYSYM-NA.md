> **Editorial note (release, 18 November 2026).** Supplementary report by a Codex agent (task: `TASK.md`), preserved as written. Second method test, now with a cubic vertex: non-abelian 10D super-Yang–Mills with the supersymmetric F⁴ deformation, which exists to all orders. Order two: the Ward extraction reproduces all 19 Koerber–Sevrin coefficients exactly. Order three: the obstruction class of the pure F⁴ branch vanishes. The cubic-attachment complex is exact in the relevant sector (22+140=162), also after restriction to a totally isotropic five-plane (22+138=160). Scope: the order-three part works in a pure-spinor superspace presentation (Chang–Lin–Wang–Yin), importing their lower BV representative; it does not run the 11D component pipeline (430-dimensional upper domain, soft-root constraints, off-plane residue). Chang–Lin–Wang–Yin's own all-order argument gives the same conclusion. Not independently audited; see claim X-toy-sym-na in `../../CLAIMS.yaml`. Release edits: this note was added, and local paths in `inputs.json` were shortened; `SHA256SUMS` was updated for these two files.

# TOYSYM-NA

**Verdict: the non-abelian positive control passes.** The coefficient-blind six-point Ward solve determines all 19 coefficients in the Koerber–Sevrin bosonic order-\(\alpha'^4\) representative and reproduces them exactly. The order-three obstruction of the **pure supersymmetric single-trace \(F^4\) branch** vanishes in the formal classical BV problem. An exact cyclic-complex calculation gives \(22+140=162\); on a totally isotropic five-plane, after two dimension-specific identities are included, it gives **\(22+138=160\)**. A rational primitive map is supplied. No nonzero order-three obstruction was found.

The qualification about colour matters: the complete six-gluon contact is not a naive symmetrized-trace Born–Infeld contact. Nevertheless, the derivative-free \(F^6\) part **is** symmetrized trace in Koerber–Sevrin's derivative/commutator normal form. Both statements are compatible.

Status: proved by the producing agent, with named literature inputs; not independently audited. Work began 17 November 2026 UTC. Public I8 files were read only; no helper agents were used. The package contains no third-party PDFs.

## 1. Problem and conventions

Work with the formal single-trace algebra of \(U(N)\), with no finite-\(N\) trace identities. This is the colour sector of oriented open-string disk amplitudes. Normalize \(\mathrm{Tr}(T^aT^b)=\delta^{ab}\), absorb the connection coupling and factors of \(i\) into the complexified fields, and use
\[
 D_m=\partial_m+[A_m,\cdot],\qquad
 F_{mn}=\partial_mA_n-\partial_nA_m+[A_m,A_n].
\]
Every derivative in the replay is replaced by a real formal momentum, with momentum conservation imposed. The amputated transverse kinetic operator is \(tP^2\); a tree sewing therefore carries \(-1/(tP^2)\). This fixes the signs used below. Lorentz indices are contracted with the stated split metric, while Tr and STr denote colour traces.

Write
\[
 S=S_0+\beta S_1+\beta^2S_2+\beta^3S_3+\cdots,\quad
 S_0^{\rm bos}=-{t\over4}\int\mathrm{Tr}(F_{mn}F^{mn}),\quad
 S_1^{\rm bos}=a\int\mathrm{STr}B_4 ,
\]
\[
 B_4=F_{12}F_{23}F_{34}F_{41}
       -\tfrac14F_{12}F_{21}F_{34}F_{43}.
\]
Numerical labels in such formulas are summed Lorentz indices, not external legs. The spinor terms and antifields are those of the supersymmetric \(F^4\) deformation. We compute at \(a=t=1\) and restore \(a^2/t\) at second order. The engineering weights are \([D]=[A]=1,[F]=2,[\chi]=3/2,[\beta]=-4\). The densities at orders \(0,1,2,3\) have weights \(4,8,12,16\).

The precise BV equations, modulo total derivatives and local canonical transformations, are
\[
 s_0S_1=0,\qquad s_0S_2=-\tfrac12(S_1,S_1),\qquad
 s_0S_3=-(S_1,S_2),\quad s_0=(S_0,\cdot).
\]
“Forced” means forced in the stated colour sector and representative, modulo homogeneous supersymmetric additions and field redefinitions.

There are three relevant parameter qualifications.

* The first-order single-trace coefficient \(a\) is free. Double-trace deformations are different couplings and are excluded here. Removing the \(U(1)\) internal state while keeping these planar sewing rules would change the problem.
* Unlike the abelian test, an independent non-abelian single-trace \(D^4F^4\) invariant in ten dimensions is not available to adjust the order-two result. Its coefficient is induced by \(F^4\). This is explained explicitly in Bossard–Howe–Lindström–Stelle–Wulff, §2.4, especially printed p.13. Their discussion distinguishes the abelian and double-trace cases. Our numerical uniqueness statement is additionally bounded to the 19-dimensional KS representative; the computation alone is not a classification of all ten-dimensional local invariants.
* At order three, the chosen Born–Infeld sector is specified below by \(\Omega^3\Delta^9\Psi^6\). Its cubic-differential kernel is zero in our 22-dimensional upper space. Other homogeneous BV cocycles, including sectors of higher-derivative invariants outside this construction, may be added to a completion; their coefficients are set to zero for this test. No exhaustive classification of those other sectors is claimed.

The full string expansion also contains the independent order-\(\alpha'^3\) invariant constructed by Collinucci–de Roo–Eenink. It is not an integer power of \(\beta\propto\alpha'^2\). With \(\mathcal S_j\) denoting the coefficient of \(\alpha'^j\), the string order-six source is
\[
 (\mathcal S_2,\mathcal S_4)+\tfrac12(\mathcal S_3,\mathcal S_3).
\]
Our pure-\(\beta\) test sets the independent odd-order seed to zero. Thus string existence alone is not used to discard the second term or to prove existence of this truncation. The pure-\(F^4\) branch has its own non-abelian BV construction, used and tested here. We have not recomputed the additional \((\mathcal S_3,\mathcal S_3)\) string source.

## 2. Forced contact and colour structure

In the KS normal form, the derivative-free answer is
\[
 \boxed{\displaystyle
 S_{2,F^6}^{\rm bos}={a^2\over t}\int\mathrm{STr}
 \left({16\over3}F_{12}F_{23}F_{34}F_{45}F_{56}F_{61}
 -2F_{12}F_{23}F_{34}F_{41}F_{56}F_{65}
 +{1\over6}F_{12}F_{21}F_{34}F_{43}F_{56}F_{65}\right).}
\]
Its colour tensor is the fully symmetric
\[
 d^{a_1\ldots a_6}=\mathrm{Tr}(T^{(a_1}\cdots T^{a_6)}).
\]
This formula is not the whole local six-gluon vertex.

For a complete, unambiguous specification, scripts/basis.py lists the 19 **unweighted** operators in the order in KS equation (4.6): three \(F^6\) operators, eight operators in their \(\mathcal L_{4,2}\), and eight in \(\mathcal L_{4,4}\). Derivatives act on the immediately following field strength; the symmetrized trace permutes the listed whole entities, retaining the ordering inside each entity. Put
\[
 S_2^{\rm bos}={a^2\over t}\int\sum_{j=0}^{18}c_jO_j .
\]
The Ward-derived vectors are
\[
\begin{array}{c|l}
j&c_j\\ \hline
0,1,2&(16/3,\ -2,\ 1/6)\\
3,\ldots,10&(-8/3,\ -4/3,\ 8/3,\ 4,\ 8/3,\ 8/3,\ 8/3,\ 4/3)\\
11,\ldots,18&(2/45,\ 8/45,\ 4/45,\ 4/15,\ 8/45,\ 8/45,\ 8/45,\ 4/45).
\end{array}
\]
This is exactly 64 times KS's order-four coefficient vector, corresponding to changing the coefficient of \(B_4\) from \(1/8\) to 1 in the normalized comparison.

The script encodes the colour structure directly, using
\[
 [D_i,D_j]X=[F_{ij},X],\qquad
 [D_i,[D_j,D_k]]X=[D_iF_{jk},X].
\]
Consequently the additional six-field terms have commutator colour tensors, equivalently structure constants contracted into traces. Replacing these entities by commuting colour variables destroys required terms. Conversely, moving \([D,D]\) back into \(F\)'s changes which terms are called “\(F^6\)”; the isolated derivative-free coefficient is basis dependent.

An explicit exact colour-order witness is included. On the six-scalar fixture in scripts/controls.py, the bare local six-gluon contact has the following ordered-trace coefficients:
\[
\begin{array}{c|r|r|r|r}
\text{ordering}&F^6&\mathcal L_{4,2}&\mathcal L_{4,4}&\text{total}\\ \hline
123456&-28160/3&-531680/9&-13696/3&-657248/9\\
132456&-28160/3&422848/9&-820096/45&871744/45 .
\end{array}
\]
The \(F^6\) contribution is symmetric; the complete contact is not. These are contact coefficients in a fixed field representative, not separately gauge-invariant full amplitudes.

## 3. Ward derivation and checks

The calculation imports the **operator basis**, not its solution coefficients. The following operations are implemented independently of the KS coefficients.

1. Expand each covariant operator as noncommuting colour words and extract the coefficient of \(\mathrm{Tr}(T_1\cdots T_6)\), including cyclic rotations.
2. Substitute the classical Yang–Mills perturbiner into each order-two operator. It includes all order-two four- and five-point vertices joined to YM cubic and quartic vertices. The nonlinear field strength in the perturbiner automatically contains the quartic YM contribution.
3. Add the lower source from two order-one quartic vertices. At six external legs these are precisely the three planar \(3|3\) channels:
   \[
   E_6=-{a^2\over36t}\sum_{\text{3 planar cuts}}
       {J_4(I)\cdot J_4(I^c)\over P_I^2}.
   \]
   Here \(J_4\) is the fully polarized abelian \(B_4\) current. Its ordered single-trace vertex is \(J_4/6\). With bosonic external states these particular trees have only vector internal states.
4. Dimensionally reduce the external momenta to four dimensions, retaining all six internal vector polarizations as the scalars of \(\mathcal N=4\) SYM. Demand that the MHV components are proportional to \(\delta^8(Q)\), and that the NMHV components lie in the five-dimensional space \(\delta^8(Q)\operatorname{Sym}^4\langle m_0,m_1\rangle\). Grassmann reordering signs and scalar signs are retained.
5. Solve for 19 common action coefficients and six superamplitude-function values at each momentum frame.

For reproducibility the null momentum is
\(p_i=\lambda_i\otimes\widetilde\lambda_i\), with metric entries
\(G_{03}=1,G_{12}=-1,G_{45}=G_{67}=G_{89}=1\), and symmetric counterparts. Both full rational frames are recorded in the Ward receipts.

Each rational system has 40 equations and 25 unknowns and has rank 25. Two different conserving frames give exactly the same 19 action coefficients. The first exploratory finite-field solve used 100 rows modulo 1009; the final result is obtained again over \(\mathbb Q\), not by guessing rational coefficients from residues.

Additional checks:

* 168 four-point bosonic state normalizations for the first-order vertex and 168 four-point supersymmetry checks for the extracted second-order action.
* 114 rational gauge zeros: every one of the 19 dressed operators vanishes when each of the six external polarizations is replaced in turn by its momentum.
* A tracked exact second-order separating row annihilates the three \(F^6\)-only columns and all six Ward-function columns, but pairs with the lower source to give \(-4098669132800/3\). This rejects the naive STr-only **second-order truncation**. It is not an order-three obstruction.
* The colour-order witness above.

The necessary four-dimensional Ward equations uniquely determine this representative. They do not, by themselves, prove the full ten-dimensional fermionic completion or completeness of a general EFT ansatz. Those existence/identification inputs are supplied by KS and the superspace construction of Howe–Lindström–Wulff. The distinction is material: there is no claim that 80 component equations replace a full ten-dimensional cohomology classification.

## 4. Order three with the classical cubic vertex

To avoid confusing perturbation order with superfield valence, denote the pure-spinor functionals by \(V_n\):
\[
 V_2={1\over2}\int[dZ]\mathrm{Tr}(\Psi Q\Psi),\qquad
 V_3={1\over3}\int[dZ]\mathrm{Tr}\Psi^3,
\]
\[
 S=V_2+V_3+\beta V_4+\beta^2V_5+\beta^3V_6+\cdots.
\]
The field \(\Psi\) is odd and contains the SYM multiplet, ghosts, antifields and auxiliary variables. The subscript is its valence, not the number of physical gluons. In particular \(V_5\) is not a physical \(F^5\) replacement for the component \(F^6\) answer.

Use the non-minimal variables and operators of Chang–Lin–Wang–Yin (CLWY):
\[
 \Omega^{ijk}=(r\Gamma^{ijk}\bar\lambda),\qquad
 [\Delta_i,\Delta_j]=0,\quad
 [\Delta_i,\lambda\bar\lambda]=0,\quad \int[dZ]\Delta_i(\cdots)=0 .
\]
The quartic deformation has the form
\[
 V_4=-{1\over8}\int[dZ](\lambda\bar\lambda)^{-2}
       \Omega^{ijk}\mathrm{Tr}(\Psi\Delta_i\Psi\Delta_j\Psi\Delta_k\Psi)
\]
up to the overall choice of \(\beta\). CLWY equation (3.13) gives \(V_5\), with six \(\Delta\)'s and two \(\Omega\)'s, satisfying
\[
 (V_2,V_5)=0,\qquad (V_3,V_5)=-\tfrac12(V_4,V_4).
\]
This explicit lower BV representative is an imported input; the present scripts do not rederive its gamma-matrix identity.

Let \(\delta=(V_3,\cdot)\). This is the **classical non-abelian cubic attachment**, not the free differential. The target equation is
\[
 \delta V_6=-\mathcal O_3,\qquad \mathcal O_3=(V_4,V_5),\qquad (V_2,V_6)=0.
\]
Jacobi and the order-two equation imply \(\delta\mathcal O_3=0\). The source has seven \(\Psi\)'s, nine commuting \(\Delta\)'s and three odd \(\Omega\)'s, with scalar factor \((\lambda\bar\lambda)^{-6}\).

The admissible upper sector consists of cyclic \(\Omega^3\Delta^9\Psi^6\) functionals modulo integration by parts and pure-spinor identities. Its \(Q\)-closed realization is the space \(\mathcal V\) in CLWY (3.15)–(3.18): contract two \(\lambda\Gamma\widehat\chi\) operators with each \(\widehat F\), distributed over the indicated superfields. The descendant identities rewrite these as the \(\Omega\Delta\Delta\Delta\) contractions. They commute with the free BV differential in this contracted form. This is the named superspace input that makes a polynomial cubic primitive a supersymmetric BV primitive.

In the language of the 11D paper, the lower source is \(\mathcal O_3\), the unknown upper tensor is \(V_6\), and attachment is \(\delta\). A separator would annihilate every upper attachment and have a nonzero value on the lower source. It is enough for a positive result to exhibit a source-containing exact sector; an upper bound on every possible EFT counterterm is unnecessary.

## 5. Exact cyclic certificate

Introduce commuting momentum labels \(p_0,\ldots,p_{n-1}\) dual to the \(\Delta\)'s, with \(\sum p_i=0\). These are algebraic derivative symbols, not a prescription to replace the full superspace \(\Delta\) operator by its spacetime part. The coefficient of a cyclic word in \(n\) odd \(\Psi\)'s obeys
\[
 f(p_1,\ldots,p_{n-1},p_0)=(-1)^{n-1}f(p_0,\ldots,p_{n-1}).
\]
The cubic differential is
\[
 (df)(p_0,\ldots,p_n)=
 \sum_{i=0}^{n-1}(-1)^i
 f(p_0,\ldots,p_i+p_{i+1},\ldots,p_n)
 +(-1)^n f(p_n+p_0,p_1,\ldots,p_{n-1}).
\]
It is evaluated as an integer polynomial substitution, with all cyclic colour orderings retained. No propagator appears.

Eliminate one momentum by conservation. An unconstrained odd three-form has generators \(\Omega(p_i,p_j,p_k)\). Since these generators are odd, the degree-three part is
\[
 W_n=\Lambda^3\!\left(\Lambda^3\mathbb Q^{\,n-1}\right).
\]
The raw dimensions at \(n=6,7,8\) are \(120,1140,6545\). Signed cyclic projection gives dimensions \(22,162,813\). The character calculation is exact: for an operator \(g\),
\[
 \mathrm{tr}_{\Lambda^3}(g)=
 \frac{(\mathrm{tr}g)^3-3(\mathrm{tr}g)(\mathrm{tr}g^2)+2\mathrm{tr}g^3}{6},
\]
applied twice and averaged over the cyclic group with the sign above.

The actual integer matrices satisfy cyclic membership and \(d^2=0\). Their ranks are bounded below by 22 and 140 modulo 1009. Since the middle dimension is 162, these bounds saturate the complex:
\[
 \mathrm{im}(d:C_6\to C_7)=\ker(d:C_7\to C_8).
\]
The conclusion is over characteristic zero: an exact integer complex plus modular lower bounds whose sum equals the characteristic-zero middle dimension cannot have additional rational cohomology.

A 22-by-22 incoming minor has determinant \(-2160\). Its exact rational inverse gives a primitive for any closed source in this universal sector. The matrix and the coefficient-reading formula are in results/primitive-map.json. This proves exactness of the whole sector, rather than fitting a selected numerical value of \(\mathcal O_3\).

## 6. Five-plane identities and the physical restriction

It would be incorrect simply to use the universal 162-dimensional source space on a five-plane. The following additional calculation handles that issue.

At a nonzero pure-spinor patch choose \(\bar\lambda=1\) in the exterior-algebra spinor model on a five-dimensional space. The tangent condition leaves \(r_0+r_2\). The bilinear \(r\Gamma^{ijk}\bar\lambda\) depends only on \(r_2\); it is an arbitrary odd three-form supported on the associated isotropic five-plane. The signed complement map \(\Lambda^2\mathbb Q^5\to\Lambda^3\mathbb Q^5\) has rank 10. This map is checked in scripts/isotropic.py. Spin covariance transports the description to other pure-spinor patches.

For the seven-field source, set five independent derivative labels to a basis and the sixth to \(x=\sum_{i=0}^4x_ie_i\). This is a dense-chart method for proving polynomial identities, not a division by any physical channel mass. Each of the three \(\Omega\) factors contains \(x\) at most once. Thus the full restriction is an exact matrix into
\[
 \Lambda^3(\Lambda^3\mathbb Q^5)\otimes
 \mathbb Q[x_0,\ldots,x_4]_{\le3},
 \qquad 120\binom83=6720\text{ coefficient rows}.
\]
The restricted middle rank is exactly **160**. Two explicitly reconstructed rational relations are checked against every polynomial coefficient. A nonzero modular rank of 160 proves that these are all the relations. No floating-point interpolation is used.

The incoming attachment still has rank 22. For the outgoing attachment, fix five basis momenta and vary two further momenta; three exact integer frames give rank at least 138. Attachment preserves all polynomial identities, and \(d^2=0\) bounds that rank by \(160-22=138\). Hence
\[
 \boxed{H_{\text{five-plane},\,\Omega^3\Delta^9\Psi^7}=0,\qquad 22+138=160.}
\]
A separate 22-by-22 rational coefficient-reading inverse on this five-plane quotient is supplied in the primitive-map receipt; its selected minor has determinant -12960.

Why this suffices for the specified source: the lower antibracket lies in the stated \(\Omega^3\Delta^9\) sector and is closed by Jacobi. The calculation proves that every such closed source has a primitive in the covariant upper span. The pure-spinor descendant realization makes that primitive \(Q\)-closed. The expressions use commuting full \(\Delta\)'s and are polynomial in spacetime derivatives; inverse powers are only the specified non-minimal \(\lambda\bar\lambda\) factors. The formal pure-spinor measure and its regularization are understood as in CLWY. This is a formal classical BV existence statement, not a claim about convergence of the effective action or a new quantum regularization theorem.

For actual complexified spacetime momenta take a Witt decomposition
\(V_{10}=L\oplus L^*\) and \(p_i=(h_i,0)\), \(\sum h_i=0\). Then every \(p_i\cdot p_j\) vanishes. Restriction of a local polynomial BV identity to this locus commutes with the classical differential and with addition of momenta. Thus the primitive identity restricts to the physical plane without a \(1/P^2\) limit. The superspace \(\Delta\)'s retain their fermionic and pure-spinor parts; their commutativity, rather than identification with ordinary momenta, is what justifies the operator substitution.

The replay also tests the spacetime-symbol restriction directly: three conserving, rank-five integer frames give 66 exact commuting-square checks between restriction and cubic attachment, all with nonzero attachment values. The Yang–Mills cubic is not accidentally zero on this locus: with \(p_1=e_0,p_2=e_1,p_3=-e_0-e_1\) and polarizations \(f_1,f_0,e_0\), the conventional colour-stripped cubic evaluates to 2.

These numerical reads are nontrivial controls of restriction and colour attachment. The vanishing claim rests on the complete polynomial-sector rank argument and the superspace identification, not on declaring a sampled physical source to be zero. No explicit eight-gluon component action or full ten-dimensional gaugino amplitude table was generated.

As an independent analytical check, CLWY's invariant cyclic cohomology at seven superfields is represented by exterior degrees \(6,4,2,0\). None can carry nine derivatives. Their all-order argument therefore gives the same vanishing conclusion.

## 7. Relation to the I8 pipeline

This test exercises coefficient extraction from lower-order Ward identities, noncommutative colour bookkeeping, classical YM cubic/quartic dressing, exact upper-space dimensions, a complete cubic-attachment kernel/image calculation, dimension-specific isotropic identities, and a rational primitive.

It uses a different convenient presentation of the upper space from the 11D paper: cyclic pure-spinor functionals rather than its ordinary extremal component tensors. It does not reproduce the 11D 430-column upper-domain theorem, soft-root constraints, or the off-plane residue construction. In particular no massless-channel propagator is evaluated on the strict plane. A nonzero separator caused by dropping the derivative operators, the cubic attachment, the two five-plane relations, or the \(Q\)-closed realization would be a defect in the transferred test.

The result concerns existence for the selected \(F^4\) branch. It neither validates nor invalidates the separate 11D obstruction theorem.

## 8. Citation audit

All identifiers and the stated roles were checked against primary sources. PDF bytes were read in memory; research extracts and page images are excluded from the deliverable archive. Download digests and page counts are recorded in sources.json.

1. **P. Koerber and A. Sevrin**, *The non-abelian D-brane effective action through order \(\alpha'^4\)*, JHEP 10 (2002) 046. [hep-th/0208044](https://arxiv.org/abs/hep-th/0208044), [DOI](https://doi.org/10.1088/1126-6708/2002/10/046). Equations (4.3), (4.6) are the direct coefficient comparison. The paragraph after (4.6) explicitly identifies the zero-derivative part as symmetrized-trace BI and explains the need for the other terms.
2. **E. A. Bergshoeff, A. Bilal, M. de Roo and A. Sevrin**, *Supersymmetric non-abelian Born-Infeld revisited*, JHEP 07 (2001) 029. [hep-th/0105274](https://arxiv.org/abs/hep-th/0105274), [DOI](https://doi.org/10.1088/1126-6708/2001/07/029). Four-point tree amplitudes and the order-\(\alpha'^2\) action including fermions; after a field redefinition it is symmetrized trace at that order. This is not a direct \(F^6\) calculation.
3. **R. Medina, F. T. Brandt and F. R. Machado**, *The open superstring 5-point amplitude revisited*, JHEP 07 (2002) 071. [hep-th/0208121](https://arxiv.org/abs/hep-th/0208121), [DOI](https://doi.org/10.1088/1126-6708/2002/07/071). Complete five-gluon amplitude with the expansion through \(\alpha'^3\), testing competing actions at that order; not the order-\(\alpha'^4\) six-point contact.
4. **A. Collinucci, M. de Roo and M. G. C. Eenink**, *Supersymmetric Yang-Mills theory at order \(\alpha'^3\)*, JHEP 06 (2002) 024. [hep-th/0205150](https://arxiv.org/abs/hep-th/0205150), [DOI](https://doi.org/10.1088/1126-6708/2002/06/024). The independent odd-order invariant, expressible through structure constants and vanishing for abelian factors.
5. **P. S. Howe, U. Lindström and L. Wulff**, *D=10 supersymmetric Yang-Mills theory at \(\alpha'^4\)*, JHEP 07 (2010) 028. [1004.3466](https://arxiv.org/abs/1004.3466), [DOI](https://doi.org/10.1007/JHEP07%282010%29028). Superspace extension of the \(F^4\) deformation, with essential derivative and commutator terms in addition to the symmetrized-trace BI term.
6. **C.-M. Chang, Y.-H. Lin, Y. Wang and X. Yin**, *Deformations with Maximal Supersymmetries Part 2: Off-shell Formulation*, JHEP 04 (2016) 171. [1403.0709v2](https://arxiv.org/abs/1403.0709v2), [publisher](https://link.springer.com/article/10.1007/JHEP04%282016%29171). Equations (2.35), (3.13), (3.15)–(3.18), (3.20)–(3.35) specify the imported BV/descendant identities and the independent all-order proof. Equation numbers refer to the checked arXiv text.
7. **G. Bossard, P. S. Howe, U. Lindström, K. S. Stelle and L. Wulff**, *Integral invariants in maximally supersymmetric Yang-Mills theories*, JHEP 05 (2011) 021. [1012.3142](https://arxiv.org/abs/1012.3142), [DOI](https://doi.org/10.1007/JHEP05%282011%29021). Section 2.4 distinguishes induced single-trace \(D^4F^4\) terms from independent abelian/double-trace possibilities.

## 9. Replay and scope of the receipts

See README.md. The required rational and integer computations use Python's standard library; NumPy is used only by the optional exploratory finite-field Ward evaluator. No network access or paper download is needed for replay.

* scripts/basis.py and scripts/planar.py define and compile the colour-covariant ansatz.
* scripts/evaluate.py and scripts/ward.py generate the exact tree and Ward systems.
* scripts/controls.py performs the independent state, gauge, colour and omitted-term checks.
* scripts/cyclic9.py regenerates the universal cyclic complex and its integer identities.
* scripts/plane_complex.py constructs the exact five-plane quotient and certifies its ranks.
* scripts/isotropic.py checks the pure-spinor three-form patch and nonzero physical-plane attachments.
* scripts/primitive.py constructs the rational primitive maps.
* scripts/replay.py checks the package or regenerates the computations.

The finite evidence is in results/. SHA256SUMS covers the deliverable files; inputs.json records the local project inputs consulted. Research scratch files, extracted third-party text and page images are not part of the deliverable archive.

