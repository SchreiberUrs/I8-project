# The homogeneous degree-eleven calculation at weight three

**Proposition.** At total weight three, \(H^{11}(T_N,d)=0\) for every reduced tensor number \(N=6,\ldots,14\). Hence the nonlinear stationary group in filtration at least six vanishes in degree eleven. At fixed first-order representative, asymptotic multiplet and selected quartic, the admissible ordinary order-two actions are equivalent. The last conclusion uses the separate action-to-coefficient and ordinary antifield arguments below.

Work in the same global polynomial, Lorentz-invariant stationary tensor complex as in the order-two theorem. Write \(T_N=\operatorname{gr}^N_F T\) for the free fixed-factor complex. All vector spaces and vanishing statements are in characteristic zero. Use \(p\) for translation degree, \(i\) for stabilizer CE degree and \(j\) for coefficient position on the open orbit. In this section \(d\) on \(T_N\) is the full free differential. The stabilizer differential is denoted by \(d_{\rm CE}\).

### Finite inventory

A total-degree-eleven term with \(p\) translation ghosts has \(11-p\) spinor ghosts. Its physical coefficient weight is \(3+p+(11-p)/2=(17+p)/2\). Each tensor costs at least one. After taking translation-Koszul cohomology only \(p=0,1,2\) can occur by Brandt's eleven-dimensional calculation (I6b). The first spinor degree on row \(p\) is \(2N-6-p\), so the position is \(m=17-2N+p\). The global/open-orbit comparison used in I2–I4 is an isomorphism through position five and injective at six. We retain the localization sequence where the six-factor scalar row reaches position seven.

For reproducibility one can enumerate the stabilizer entries without constructing an ambient physical tensor product. The soft module has a scalar \(x\), a doublet of sevens \(Y\), and an adjoint \(z\), of boost \(0,1,2\). The horizontal radical is \(U\otimes{\bf7}\), its center is one-dimensional, and \(U\) is the doublet of \(\mathrm{SL}_2\). A fermion at level \(r\) contributes position \(1+2r\) and type \(\operatorname{Sym}^{3+r}U\); repeated fermions at a level are alternated. For occupations \(f_r\), put
\[
 j=\sum_r(1+2r)f_r,\qquad k=N-\sum_r f_r,\qquad
 T_b=2N-6-3p+j+\sum_r r f_r,\qquad i=m-j .
\]
Keep \(i,k\ge0\) and \(f_r\le4+r\). For the external type take each highest weight \(h\) of
\(\bigotimes_r\Lambda^{f_r}\operatorname{Sym}^{3+r}U\), also tensoring with \(U\) at \(p=1\). In the following tables a quadruple \((k,T_b,h,i)\) denotes the invariant CE group in that degree. To count its cochains, sum over central occupancy \(e=0,1\), horizontal occupancy \(i-e\), and monomials \(x^aY^bz^c\) with \(a+b+c=k,\ b+2c=T_b+i+e\). Take the type-\(h\), \(G_2\)-trivial multiplicity in
\[
 \Lambda^{i-e}(U\otimes{\bf7})\otimes\operatorname{Sym}^b(U\otimes{\bf7})
                   \otimes\operatorname{Sym}^c{\bf14}.
\]
Multiplication by the Weyl denominator and extraction of the indicated weight gives this multiplicity, including the central character. The independent integer character program is \(\mathtt{sizes.py}\). The following pairs give the number of nonempty branches and their total unreduced middle cochain dimension, including multiplicities. The last column gives the largest dimension occurring in the middle or either neighbor over all three rows.

| \(N\) | \(p=0\) | \(p=1\) | \(p=2\) | Largest |
|---|---:|---:|---:|---:|
| 6 | 1 / 60 | 4 / 855 | 7 / 1292 | 760 |
| 7 | 2 / 172 | 6 / 1207 | 9 / 1184 | 1379 |
| 8 | 1 / 51 | 5 / 270 | 5 / 280 | 780 |
| 9 | 0 | 1 / 5 | 2 / 23 | 111 |
| 10–14 | 0 | 0 | 0 | 0 |

This bounds the size of the arithmetic. Passing from cochains to the global group requires the differential and comparison arguments below.

### Six factors

The global rows \((p,m)=(0,5),(1,6)\) vanish by T3. In the former the scalar primitive dimension 30 is exhausted by adjacent ranks 21 and 9. In the latter the pure branch is exhausted by \(173+92=265\) and the outstanding type-two line has nonzero coherent cup. These are the complete diagonal exclusions, including the hard branches. On \((2,7)\) factor out the scalar \(\mu_4\) as in T4. The relevant part of the polynomial/orbit/support exact sequence is
\[
 H^0(K_6)\longrightarrow P_6^7\longrightarrow V_6^7
                     \xrightarrow{e_6} H^1(K_6).
\]
The last arrow is injective by M6 and T1, which give rank two and source dimension at most two.

It remains to check the **preceding** supported group. Dualize the support row with the same determinant twist and relative CE duality as in G3–G5. The total-degree-zero chains have the minimum six-factor physical weight. Only six soft factors and CE chain degree zero occur. In the defining five-dimensional \(L\) these factors give \(\operatorname{Sym}^6 E\), \(E=L\oplus\Lambda^2L\oplus\mathbb S_{21}L\). The target isotype is \(\det^3\), and the graded normal of order \(u\) is \(\mathbb S_{(u,u,u)}L\). Complement in the \(5\times3\) rectangle requires the multiplicity of \((3,3,3-u,3-u,3-u)\) in \(\operatorname{Sym}^6 E\) for \(0\le u\le3\); larger \(u\) cannot contribute. The multiplicities are \(4,8,0,0\). To check them, form the weights of \(\mathbb S_{21}L\) from \(L\otimes\Lambda^2L-\Lambda^3L\), expand the symmetric power in 55 weights, and take the alternating Weyl coefficient at each of the four shapes. Thus the minimum chains are exhausted by the first normal neighborhood.

The degree-one to degree-zero boundary in that neighborhood is the actual \(12\times48\) matrix reconstructed for G5. Its zero-based columns \(0,1,\ldots,10,13\), in the order of the independent batch-2 tableau export, have determinant
\[
 -16505803525652796382891979233/455676185900206297881398344244432530500000.
\]
In fact the two pole-diagonal CE boundaries already suffice. In the batch-2 convention the profile is (hard count, normal order, radical slot sizes, soft slot sizes). At order zero, rows 0–3 have soft source columns 0–26. Columns 0,1,3,4 give determinant \(535412629290643/323182329120\). At order one, rows 4–11 have soft source columns 31–47. Columns 31,32,33,34,35,36,37,39 give determinant \(-764232010145296000/43133267146675691\). These columns each have one CE chain slot and no hard factors. On the associated graded they act by the actual radical action on the six soft factors, identified in G3/G4. The degree-zero terms on both normal gradeds are boundaries before any first-normal extension is used. Higher normal orders have zero degree-zero multiplicity. Finite convergence in this isotype and duality give \(H^0(K_6)=0\). Exactness now gives \(P_6^7=0\), and all three translation pieces of \(H^{11}(T_6)\) vanish.

### Seven factors

The global \(p=0,m=3\) line has injective first attachment to the \(p=1,m=5\) line by I2a. The global \(p=1,m=4\) row vanishes by the complete p1-position4 row audit in I2. The global \(p=2,m=5\) row agrees with the open orbit. Its complete \(i+j=5\) inventory and disposition follow. Every listed multiplicity is one before the CE computation.

| \((k,T_b,h,i)\) | Reason its contribution vanishes |
|---|---|
| \((7,2,0,5)\) | Primitive middle 174 with adjacent ranks 45 and 129, proved below. |
| \((6,6,4,2)\) | Primitive middle 36 with adjacent ranks 7 and 29. |
| \((6,3,3,4)\) | Primitive middle 220 with adjacent ranks 62 and 158. |
| \((5,7,1,1),(5,7,3,1)\) | Fresh CE minors exhaust the two full middle spaces by \(2+5=7\) and \(0+4=4\). |
| \((5,4,0,3)\) | Primitive middle 39 with adjacent ranks 10 and 29. |
| \((5,4,4,3)\) | The adjacent ranks 10 and 28 leave a line. Its actual coherent \(d_2\) is nonzero into \(H^5(6,3,3)\). |
| \((4,8,0,0)\) | The scalar at \((i,j)=(0,5)\) has injective \(d_2\) in the \(1\to2\to1\) mixed segment. |
| \((4,5,3,2)\) | Primitive middle 3 with adjacent ranks 1 and 2. |

For the two surviving CE lines the filtered maps matter. On the quartic generator \(A_4\), the transvectant \((A_4,C)_2\) has nonzero coordinate
\(-10936288174414693432879960162282493418805920/2064967106237904270648424739677176202789\) in the accepted \(G\) line. The actual coherent recoupling has magnitude \(1/6\). For the scalar source the mixed-fermion coefficient map has rank one on its one-dimensional source at the same page. These are different branches and targets. The comparison of the lower primitive Heisenberg quotient with full CE cohomology is an isomorphism in all the CE degrees cited in this table. The coherent maps have bidegree \((r,1-r)\).

For the remaining scalar branch write a cochain as \(\alpha+\eta\beta\), \(d\eta=-\omega\), and below the middle quotient \(\alpha\) by \(\omega\wedge-\). The primitive dimensions in degrees \(4,5,6\) are \(60,174,301\). They are obtained by subtracting the preceding central space from the horizontal space using injectivity of symplectic wedge in these degrees. There is an existing positive 129-minor of \(D_5\); its determinant modulo \(8388593\) is \(1914888\). The archived independent insertion computation verifies all \(129^2\) entries. We checked the frozen matrix against that receipt and recomputed its determinant.

For \(D_4\) we recovered the earlier 45 retained invariant contraction networks and evaluated all 3,600 entries by the original CE differential, including its bracket terms. The sample has 80 functionals. Each lies on a rationally liftable isotropic graph, so it evaluates a well-defined functional on the primitive quotient. Indeed write its five horizontal vectors as \((A,B)\) in the two doublet components; \(A\) has row rank five and \(AB^t=BA^t\). Complete \(A\) to an invertible \(C\). Extend \(BC^t\) to a symmetric seven-by-seven matrix by filling the last two rows. Conjugation by \(C^{-1}\) gives a symmetric \(M\) with \(AM=B\). Lift \(A,M\) entrywise to integers, preserving the symmetry of \(M\), and use \((A,AM)\). The adjoint sample lifts by skew symmetry and the seven equations \(\phi_{abc}z_{bc}=0\), each with three disjoint skew entries and unit coefficients after dividing by two. These lifts were checked at every point. The retained \(45\times45\) minor has determinant \(5863084\) modulo \(8388593\). Evaluation of rationally defined integral tensors therefore proves a characteristic-zero lower rank. Since \(D_5D_4=0\) and \(45+129=174\), the middle cohomology is zero. Finite convergence of the coherent and translation filtrations gives \(H^{11}(T_7)=0\).

### Eight factors

Every translation position on this diagonal is at most three. Thus the global comparison is an isomorphism on all three rows. The table gives the complete orbit inventory and lower ranks of **actual neighboring full CE maps**. The rank sum equals the middle dimension in every entry.

| \(p,m\) | \((k,T_b,h,i)\) | Incoming rank | Middle dimension | Outgoing rank |
|---|---|---:|---:|---:|
| 0,1 | 8,10,0,1 | 0 | 51 | 51 |
| 1,2 | 8,7,1,2 | 29 | 208 | 179 |
| 1,2 | 7,8,2,1 | 1 | 43 | 42 |
| 1,2 | 7,8,4,1 | 3 | 15 | 12 |
| 1,2 | 6,9,1,0 | 0 | 2 | 2 |
| 1,2 | 6,9,3,0 | 0 | 2 | 2 |
| 2,3 | 8,4,0,3 | 23 | 173 | 150 |
| 2,3 | 7,8,4,0 | 0 | 3 | 3 |
| 2,3 | 7,5,3,2 | 7 | 76 | 69 |
| 2,3 | 6,6,0,1 | 0 | 19 | 19 |
| 2,3 | 6,6,4,1 | 0 | 9 | 9 |

For the three large outgoing minors of orders \(179,150,69\) we selected independent rows and columns, rebuilt every entry with the original CE evaluator and found determinants \(7585263,840976,7757910\bmod 8388593\). The matching incoming minors of orders \(29,23,7\) have determinants \(359297,2686799,5022731\). The extra rank-one incoming map on \((7,8,2,1)\) reads \(18982\). All the other positive ranks in the table also have explicit retained network and evaluation lists in the new packet. These calculations use no physical source insertions.

More precisely, a test cochain alternates invariant contractions of the \(U\) epsilon, the seven-dimensional metric, the \(G_2\) three-form and its dual, with adjoint slots \(z\in\mathfrak g_2\) and the correct powers of \(x,Y\). Central slots are included. On polynomial coefficients the horizontal action has vector field \(V_\xi x=\epsilon(\xi,Y)\), \(V_\xi Y=\xi z\), \(V_\xi z=0\). The central bracket is \([\xi,\xi']=\epsilon\otimes\delta(\xi,\xi')\,e_2\), and the center acts trivially on the coefficients. The symmetric bilinear tensor \(\epsilon\otimes z\) makes the displayed vector fields commute, as required by this representation. The physical identification of this complex is G3/G4 and the I3/I4 one-factor checks. Changes of graded units conjugate the maps.

For each positive minor one evaluates the CE differential of the displayed cochains on a common ordered set of coefficient values and radical arguments. We use the corrected physical module. No kernel vector from the historical column-rescaling helper enters this construction. Every finite-field adjoint admits an integral lift as in the seven-factor proof. All other inputs of a full CE functional lift entrywise. Each resulting matrix is the reduction of an evaluation of an actual characteristic-zero map. The lower bound needs only the displayed invariant networks. The independent upper bound is \(d_{\rm CE}^2=0\) and the Weyl-character middle dimension. For the newly generated small minors a second derivative routine interpolates the function on the line \((x+tV_\xi x,Y+tV_\xi Y)\), alternates all arguments and inserts the central bracket directly. In particular no numerical small-singular-value threshold, inferred saturation, or generic-rank equality is used. Since every branch is zero before higher coherent differentials, \(H^{11}(T_8)=0\).

### Nine to fourteen factors

At \(N=9\) the \(p=0\) position is negative. At \(p=1,m=0\) the only branch is \((9,9,1,0)\), of dimension five and outgoing rank five. At \(p=2,m=1\) the two branches are \((9,6,0,1)\) and \((8,7,3,0)\), of dimensions 22 and one, with outgoing ranks 22 and one. The three fresh determinant residues are \(4057461,2963108,6597539\), respectively. The physical model and projection are the independently checked I4 model. The new maps use contraction networks in that model, with no call to the disputed kernel helper. All positions are in the global isomorphism range, giving \(H^{11}(T_9)=0\).

For \(N=10,11,12,13,14\) perform the following argument separately at each factor number. The initial \(p\le2\) coefficient weight is at most \(19/2\), strictly less than \(N\). Equivalently the largest possible position is \(19-2N<0\). To see the global conclusion without any extrapolation of geometric comparison, take the lowest translation component of a free closed element. Its coefficient weight forces \(p\ge 2N-17\), hence at least three whenever the component exists. It is closed for the translation-Koszul differential \(\tau_0\). By I6b its cohomology in that translation degree is zero, with the physical coefficient a spectator. Choose a polynomial homogeneous primitive and subtract its full free differential. The other terms have strictly greater translation degree. Iterate in the finite exterior algebra. At \(p=11\) a closed lowest component must already be zero since the next exterior power vanishes. This proves the asserted vanishing at each \(N\), including the endpoint \(N=14\).

The arithmetic above concerns degree eleven only. In degree twelve the factor-six target remains a line, as required for coefficient selection.

### From homogeneous symbols to action equivalence

First consider the admissible stationary tensor complex. After transporting the first-order BV representative and the selected complete quartic data, the S7 alignment removes the five-factor difference. Write the remaining closed difference as \(a\in F^6T^{11}\). Its leading symbol \(a_N\) is \(d\)-closed. Vanishing of \(H^{11}(T_N,d)\) gives \(a_N=d b_N\) for a polynomial \(b_N\in T_N^{10}\). Subtract the **full** \(D b_N\), retaining the higher symbols it produces. This raises the minimum factor number. Spin invariants are exact in each finite characteristic-zero coefficient space, so a compatible invariant primitive can be taken. The weight floor excludes degree-eleven terms beyond fourteen factors. Finite induction therefore proves
\[
 H^{11}(F^6T,D)_{\mathrm{wt}\,3}=0.
\]
In particular there is no surviving image in the full stationary complex. The degree-twelve induction enters only the existence assertion.

Here are the additional steps for equivalence of ordinary component BV actions in the formal category of the theorem. They matter because the natural-to-ordinary comparison used to construct the selected solution is a forward map on the selected source. Use all 256 asymptotic states and the prescribed free Poincaré supersymmetry. Align charts by complete ordinary canonical transformations, and take the difference \(A\) of two second-order solutions with common \(f\). It obeys \(sA=0\bmod d_H\). It may be regarded as an infinitesimal deformation of the classical theory with a square-zero scalar coupling. Physical field changes below are implemented by a local canonical generator with physical-antifield-linear leading term, acting on the whole cocycle.

For clarity, at \(n\) labelled external fields let \(M_i\) be the cokernel of the one-leg kinetic Euler operator on polarization covectors over the independent momentum ring, and let \(W_i\subset M_i\) be its joint linearized gauge-Ward kernel. This includes pure-gauge gravitino polarizations. The coefficient of an arbitrary off-shell action density, modulo free Euler terms and currents, lies in
\[
 \bar M=(\mathop{\boxtimes}_i M_i)\big/(\textstyle\sum p_i).
\]
This follows by polarizing the density: each free Euler term imposes the kinetic image in that slot, and a divergence imposes a component of the total momentum. Invariants and graded permutation symmetry can be restored after taking a preimage. Denote by \(W_{\rm act}\) the joint Ward kernel in \(\bar M\). At coefficient weights \(>11\), the comparison of I1 and S5 identifies \(W_{\rm act}\) with \(\bar W=(\boxtimes W_i)/(\sum p_i)\) for \(n\ge4\). For \(n\ge7\) it holds at every weight. Free horizontal cohomology below eleven vanishes in the positive high-weight window. The horizontal-first spectral sequence thus identifies free degree-eleven cohomology with polynomial physical supersymmetry \(H^0\) in the Ward module at density weight fourteen. Ghost degree zero has no incoming spinor-ghost differential. These are global coefficient statements with the generated kinetic relations.

We spell out the passage from tree Ward to polynomial equality for \(n\ge6\). On nonzero null momenta each Ward factor is the locally free physical polarization module. The conserved complex null variety is generically smooth and integral here. To see this, choose the first \(n-2\) null momenta with sum \(K\). If \(K\ne0\), the last independent null momentum is on the hyperplane \(2K\cdot p=-K^2\); the fibre is an irreducible quadric of dimension nine, smooth for \(K^2\ne0\). Over \(K=0\) its dimension increases by one and the base locus has codimension at least ten since the last of the \(n-2\) momenta is then determined. Equivalently, after conservation one has the product of \(n-1\) null cones cut by the single nonzero equation \((\sum_{a<n}p_a)^2=0\). This hypersurface is Cohen–Macaulay and equidimensional. The dimension estimates exclude vertical components; generic smoothness and lack of embedded primes give reducedness.

There is also no invisible section of \(\bar W\) supported on soft legs. At a configuration with some nonzero leg, use a null chart on that leg to eliminate ten independent total-momentum coordinates. Before the one remaining conservation equation the module is, locally or after faithfully flat completion, the product of the remaining soft Ward modules, tensored with smooth nonsoft coordinate parameters and their locally free physical polarizations. One can see this by solving the ten independent coordinates on the chosen nonsoft cone on a chart with an invertible null component. For any specified soft leg the depth in its momentum ideal is at least two here by the one-leg depths. The last equation acts injectively on this module by regularity of the conservation sequence on the external Ward product for \(n\ge6\). Equivalently it is a nonzero function on the product domain, on which the external Ward factors are torsion-free. The exact sequence for quotient by that equation gives depth at least one in the specified soft-leg ideal. Thus no associated prime on this locus supports a section on the union of soft-leg loci. At the completely soft origin the depth of \(\bar W\) is \(2n-11>0\). It follows that a class in \(\bar W\) vanishing on a dense physical open vanishes globally. This applies also to its polynomial first supersymmetry variation, whose coefficient weight is \(29/2>11\). The necessary one-leg depths, regularity and comparison, including the six-leg endpoint, are proved in the records *global-coefficient-conservation-koszul-candidate.md*, *two-nonsoft-derived-coefficient-comparison.md* and *sixpoint-origin-ward-comparison-at-high-weight.md*. At four and five legs use the previously checked low-field alignment S5–S7.

Proceed now by ordinary local valence, counting each field, ghost and antifield once. Suppose the full cocycle has been aligned below valence \(n\), \(n\ge6\). Its \(n\)-field action body \(A_n\) is in \(W_{\rm act}\). Indeed the antighost-zero Noether equation of lowest valence inserts the linear gauge variation on an action leg, up to free Euler multiples from the characteristic. Independent local ghosts give the individual Ward equations, slot by slot after polarization. Nonlinear terms from lower BV components are absent by the alignment. At first order in the auxiliary coupling the \(n\)-wave difference is a contact, since its smaller action vertices have been removed. The genuine local tree Ward identity therefore says that the sum of the free one-particle supersymmetry actions on this contact is zero on generic physical momenta. The argument in W1 (amputation, the endpoint charge, cancellation on internal lines) holds for any number of external labels. Nonlinear endpoint insertions have no one-particle pole at generic momenta in the chosen asymptotic frame. The preceding detection and comparison show that \([A_n]\) is a polynomial physical supersymmetry \(H^0\) class.

For \(6\le n\le14\) the fixed-factor calculation gives zero for that entire class space. For \(n>14\) the Ward product has no coefficient of weight fourteen: every one-leg curvature module has minimum weight at least one, and the graded conservation quotient preserves this lower bound. Consequently the original coefficient of \(A_n\) vanishes in \(\bar M\). By the definition of this quotient it is a sum of free Euler multiples and a divergence with polynomial multipliers. This produces a physical field redefinition at that valence. Apply its full canonical transformation, which removes the action term at this order and can change higher orders in the valence filtration.

The remaining ghost-zero cocycle at this valence, for the *free* ordinary BV differential, has zero action body. To remove it, let \(a_k\) be its first nonzero antighost term, with \(k>0\). It has pure ghost number \(k\), and \(\delta a_k\) is a divergence. Euler differentiation with respect to each freely prolonged local ghost \(c^A\) kills this divergence; the strict free Koszul–Tate complex therefore supplies a primitive of \(\mathcal E_{c^A}a_k\) in antighost \(k+1\). Multiply those primitives by \(w_A(-1)^{|c^A|}c^A/k\), where \(w_A\) is the pure ghost number of that species, and sum. The strict differential commutes with the ghost Euler operator with the indicated parity. Graded integration by parts gives the weighted Euler count \(k\,a_k\); the resulting generator removes \(a_k\) modulo a current. Repeat in antighost degree, always subtracting the full coboundary. This is the homogeneous version of the ordinary I7 argument. It uses the free master with its reducible form tower. The strict free splitting is valence preserving, and antighost is at most \(4n\) at fixed valence. This aligns the full coefficient and justifies the induction hypothesis at \(n+1\). The same free-antighost removal supplies full alignment whenever the low-field action alignment S5–S7 has first removed the body at a lower valence. The underlying homogeneous ordinary lift statement is recorded in *ordinary-bv-uniqueness/ORDINARY-BV-LIFT-UNIQUENESS.md*.

Induction in completed field valence gives an odd ghost-number-minus-one ordinary local generator, coefficientwise finite in jets, for the original difference modulo \(d_H\). The formal series has the original engineering weight. At ghost number minus one the sum of intrinsic weights of physical fields, antifields and ghosts is bounded below by one, using the same ghost and antifield bounds as I7. Thus jet order stays uniformly bounded in the ordinary generator as well. This proves ordinary equivalence in the fixed asymptotic, flat-background, local formal category. It also proves uniqueness of the physical higher contact completions modulo field redefinitions. Choices of full superspace constitutive laws require a separate comparison.

### Verification layers

The factor/weight and Weyl character inventories, both six-factor normal-diagonal minors, the seven-factor 45-minor, every eight-factor row, and the nine-factor injections have been independently checked at the arithmetic level. At seven factors the adjacent 129-minor uses the archived separate full-entry differential replay and a new determinant check. The remaining coherent exclusions and attachments use the indicated previously verified I2 and edge records. The physical inputs are the earlier verified one-leg modules, comparison ranges, translation maps, coherent recoupling, classical BV complex and gauge-Ward comparison. The smaller CE calculations share the explicit invariant contraction tensors and also have a separately implemented total-alternation/interpolation derivative. The passage from stationary vanishing to ordinary action equivalence is an argument about the actual Euler quotient, all soft strata and freely prolonged ghosts. It does not use the rank-five all-order audit.

Use the [exact replay packet](replays/rigidity-exact.zip) and its REPLAY.md for all numerical claims, with the prior [order-two proof](ORDER2-PROOF.md) for the physical and geometric interfaces.
