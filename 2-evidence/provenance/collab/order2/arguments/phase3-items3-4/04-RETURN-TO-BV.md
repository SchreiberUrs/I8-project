# From the stationary primitive to the second-order master equation (I7)

Let $\mathcal S_0$ be the classical ordinary component master action, after the fixed Lorentz reduction, and set $s=\{\mathcal S_0,-\}$. Use freely prolonged local gauge ghosts, including all stages of the three-form gauge symmetry. Local functionals are top densities modulo horizontal divergences, with no explicit spacetime coordinates. Write $f$ for the full even ghost-zero first-order BV cocycle with action body $S_1$. Fix the source, field chart, characteristic and units as in the lower-factor initialization. The assertion is an implication for this particular cocycle:
$$
 z+D_{\rm red}Y=0
 \quad\Longrightarrow\quad
 s\mathcal S_2=-O_f\pmod {d_H},\qquad O_f=\tfrac12\{f,f\}.
$$
The hypothesis is the global stationary cochain equality after all tensor factors, including the chosen four- and five-factor lifts. The lowest residual at each step is filled in the global polynomial stationary complex and its **full** differential is subtracted. I6b supplies termination in the pair-reduced weight window. Completeness of the gauge problem and signs in this implication matter, even if the free obstruction space has already been computed.

## The particular source and its action top

The odd Jacobi identity and $sf=0$ give $sO_f=0$ on local functionals. Form the bracket in the full BV algebra before taking any projection. In the reference representative let $q_1=\{f,-\}$ on physical fields at antifields zero. In antighost zero the bracket can only pair the action with its physical-antifield-one characteristic; the two ordered copies cancel the factor $1/2$. Thus $(O_f)_0=q_1S_1$. Parameter-law terms and the open-algebra terms at positive antighost degree remain in $O_f$.

Use $T=s_{\rm tot}+d_H$ off shell and $D$ on the stationary quotient. For a horizontal $p$-form with forms on the left, $s_{\rm tot}(\omega_p a)=(-1)^p\omega_p sa$. Hence top-action projection $\pi$ satisfies $\pi T=-s\pi$ modulo divergence. Write $\rho$ for stationary projection and $I_{\rm act}$ for the compatible off-shell total descent of a functional. Thus $\pi I_{\rm act}=1$ and $T I_{\rm act}=-I_{\rm act}s$. In this last equality the action target is suspended by eleven. The section exists at positive valence by the off-shell horizontal Koszul contraction: polarize the local jets, use independent momenta $p_i$, set $P=\sum p_i$, and contract $P_\mu dx^\mu\wedge$ by $\sum_\mu\partial_{P_\mu}\iota_\mu/(m+11-p)$ on the piece of $P$-degree $m$ and form degree $p$. The exception $m=0,p=11$ is precisely the action quotient. Applying the finite horizontal perturbation $(1+h_{\rm hor}s_{\rm tot})^{-1}$ to the top section gives $I_{\rm act}$. There is no degree-twelve constant form or weight-three numerical eleven-form. This off-shell contraction is not required on stationary horizontal cohomology.

Let $Z_A$ be the selected unreduced natural stationary source, $z=PZ_A$, $P i=1$, $Dh+hD=1-iP$, and $J$ the forward inclusion into ordinary stationary forms. $D Z_A=0$. For the same first-order representative the source identity S8 is
$$
 \rho I_{\rm act}(O_f)=J Z_A+D\eta_f .
 \tag{1}
$$
In the reference action the top of $Z_A$ is the local $q_1 S_1$ density, including its characteristic transgression and parameter derivatives. A top current and the finite positive-local-ghost descent of the difference of the two stationary lifts supply $\eta_{\rm ref}$. The map is a cochain map on the actual stationary quotient; multiplicativity for the BV bracket after stationary projection is not a premise. For instance under $f=f_{\rm ref}+sG$ with $G$ odd of ghost number $-1$, Jacobi gives
$$
 O_f-O_{\rm ref}=s\big(\{G,f_{\rm ref}\}+\tfrac12\{G,sG\}\big)=sC_G .
$$
This changes $\eta_f$ by $-\rho I_{\rm act}(C_G)$ and transports the ordinary second-order correction by $-C_G$ at fixed first-order unit. A change in the first-order unit scales the particular obstruction quadratically.

Now $W=J(iY-hZ_A)-\eta_f$ obeys the literal identity
$$
 \rho I_{\rm act}(O_f)+D W=Ji(z+D_{\rm red}Y)=0 .
 \tag{2}
$$
Indeed $DhZ_A=Z_A-iPZ_A$, so the two lifts of $Z_A$ and the two copies of $D\eta_f$ cancel. After restoring all eliminated pairs, (2) holds for the full local ghosts and their derivatives, before restriction to any constant parameter. At horizontal degree eleven the top of $W$ has ghost number zero and gives the stationary action body. The top of its horizontal degree-ten part contributes only a current. With the suspension just fixed an off-shell action lift $a_0$ has stationary value **$-\pi W$**. Thus in the stationary quotient
$$
 (O_f)_0+q_0a_0=0\pmod {d_H},
 \tag{3}
$$
where $q_0$ denotes the classical gauge variation at zero antifields. Different choices of the stationary lift add terms in the generated Euler ideal or a current and can be carried through the same construction. For a positive raw homogeneous seed added to $Y$ in $+z+D Y$, this is also the origin of the minus sign between its raw coefficient and its contribution to the physical $+stu\,K_4$ action coefficient. The reference natural action and its finite tensor expression may be constructed first and then carried through the full ordinary transformation if $\eta_f$ includes a nonbasic chart correction.

## The local Noether equation

Write $E_i=\delta S_0/\delta\phi^i$ for the Euler expressions of the classical *physical* action. Its stationary algebra is the quotient by all $\partial_J E_i$ with the tensor and graded identities imposed. The undifferentiated ghosts and all their jets are independent over this quotient. Lift the stationary current in (3) along with its body. In off-shell jet coordinates, the residual density $\Delta_0=(O_f+sa_0)_0$ differs from a divergence by an element of the actual prolonged Euler ideal. This is ideal membership, including for nilpotent fermionic coefficients. It uses the forward classical stationary embedding and the generated-ideal version of the pair retract.

At antighost zero a ghost-number-one expression is linear in the local gauge ghosts of pure ghost number one and their derivatives. Apply left variational Euler differentiation $\mathcal E^L_{c^A}=\sum_J(-\partial)_J\partial^L/\partial c^A_J$ for every such species. It kills the divergence and commutes with the Euler ideal in this computation: the $E_i$ are ghost independent and total derivatives preserve the ideal. Write each result as $\mathcal E^L_{c^A}\Delta_0=\sum_{i,J}m_A^{i,J}\partial_J E_i$. Such a decomposition can equivalently be obtained by the strict antighost-one KT preimage of this coefficient. Euler reconstruction puts back the ghost on the left:
$$
 \Delta_0\equiv\sum_A c^A\mathcal E^L_{c^A}\Delta_0
        \equiv\sum_i B^i(c,\partial c,\ldots) E_i \pmod {d_H}.
$$
The second equality uses the graded formal adjoint of the finite operator on $E_i$. It allows derivatives of the gauge parameter to occur in the characteristic. Choosing its negative with the action-variation ordering gives a local $q_2$ and an antifield-one functional $a_1$ with $\delta a_1=-\Delta_0$, where $\delta$ is the strict Koszul–Tate differential on functionals. In the physical notation this is
$$
 q_0a_0+q_1S_1+q_2S_0=0\pmod {d_H}
$$
for arbitrary local parameters. One may equivalently choose $a_1$ directly by Euler reconstruction from the strict KT preimages, which fixes the signs for odd physical components without reordering an Euler factor. A Ward identity for rigid external waves would not supply the lift of the current or the coefficients $m_A^{i,J}$.

## Strict KT input and why it suffices modulo a divergence

Here the strict resolution uses physical antifields of antighost one, the gauge-ghost antifields of antighost two, and the one-form and terminal scalar reducibility-ghost antifields of antighost three and four. $\delta$ lowers antighost number by one, has pure ghost number zero, is independent of the ordinary ghost jets, and commutes with total derivatives. Its antighost-zero image is the generated differential Euler ideal. For clarity the local exactness needed in positive antighost degree follows in this category as follows.

1. In the linear jet complex over the polynomial ring in the derivative labels, the Einstein-symbol syzygies are the symmetric gradients. At generic non-null momentum the transverse Einstein equations separate and determine this kernel. For a polynomial symmetric tensor in that kernel, the unique rational gradient parameter has, on $p_i\ne0$, components obtained from $h_{ii}=2p_i u_i$ and $h_{ij}=p_i u_j+p_j u_i$. Regularity on all those principal opens puts the parameter in the polynomial ring by factoriality. There is no polynomial higher syzygy of the symmetric gradient. The Rarita–Schwinger symbol on the non-null transverse vector-spinors is invertible: its Clifford-trace and traceless summands both have nonzero eigenvalue factors after extracting the invertible longitudinal slash. Its polynomial kernel satisfies $p\wedge\psi=0$, hence $\psi=p\epsilon$ by polynomial Koszul exactness. The three-form Maxwell kernel similarly satisfies $p\wedge C=0$ at generic non-null $p$ and therefore identically. Its syzygies are the *full* sequence $C=p\wedge b_2$, $b_2=p\wedge b_1$, $b_1=p b_0$ with injective final map. These arguments apply to the KT adjoints by the nondegenerate pairings. Lorentz reduction of the classical master action has already removed its algebraic Lorentz block. No extra antifields of an arbitrary deformation are dropped by restriction.
2. At each engineering weight, split the exact positive-antighost linear-generator complex into pairs plus antighost-zero representatives. Extend the inverse-on-partners to the free graded algebra by the graded Leibniz rule and divide by the number of paired generators. Its anticommutator with the free $\delta_{\rm f}$ is the identity on positive pair count. Spectator ghost monomials can be carried along with their tensor-product signs. Numerical linear algebra at fixed weight gives these splittings; the proof of the polynomial syzygy statement did not introduce a propagator into a primitive.
3. Around the flat solution $\delta-\delta_{\rm f}$ raises local field/antifield valence. For a strict cycle, remove its lowest component using the free splitting and subtract the **entire** $\delta$-image. Repeating produces a strict right inverse on cycles in the separated ordinary completion, finite at any specified valence. This construction uses the proper classical gauge and reducibility identities, which give $\delta^2=0$. In the bosonically natural characteristic calculation one may normalize the resulting tensor coefficient in normal coordinates and radial three-form gauge. The physical geometric data used in normalizing are $\delta$-closed; normalization commutes with strict $\delta$ on the corresponding tensor antifield jets. The undifferentiated frame and potential then cease to be free weight-zero Taylor variables at the point, and the remaining positive-weight tensor jets make the natural expression finite. Spin-equivariant finite weight splittings restore its tensor type. No commutation of natural normalization with $s$ or $d_H$ is needed.

This gives strict coefficient acyclicity. It is not by itself a vanishing assertion for the KT cohomology of local functionals: conserved currents can obstruct exactly that inference. The next step uses positive *freely prolonged* ghost count in an essential way.

## The inhomogeneous antifield induction

Decompose the ordinary master differential by antighost shift,
$$
 s=\delta+\gamma+\sum_{j\ge1}s_{(j)} .
$$
Suppose all components of $O_f+s(a_0+\cdots+a_k)$ below antighost $k$ have been removed modulo $d_H$, with $k\ge1$. Denote its component in antighost $k$ by $R_k$. Since $sO_f=0$, $s^2=0$ and $s$ preserves divergences, the component in degree $k-1$ gives $\delta R_k=0$ modulo divergence. $R_k$ has ghost number one and pure ghost number $k+1$. Thus it has positive local ghost count, even if some of the ghosts are higher-stage ghosts. No assumption that the particular residual still contains a supersymmetry ghost is required.

Write $w_A$ for the positive **pure ghost number** of $c^A$, independently of its parity $|c^A|$. Since the Euler derivative kills every divergence and $\delta$ is graded-linear over the spectator ghosts,
$$
 \delta\mathcal E^L_{c^A}R_k=(-1)^{|c^A|}\mathcal E^L_{c^A}(\delta R_k)=0
$$
as a strict identity. Choose a local $V_A$ of antighost $k+1$ with $\delta V_A=\mathcal E^L_{c^A}R_k$. Then
$$
 a_{k+1}=-\frac{1}{k+1}\sum_A w_A(-1)^{|c^A|}
                  \int c^A V_A .
$$
Indeed the product sign from $\delta(c^A V_A)$ cancels the displayed parity sign; weighted Euler reconstruction integrates each differentiated ghost by parts and gives $\sum_A w_A c^A\mathcal E^L_{c^A}R_k\equiv(k+1)R_k$. Thus $\delta a_{k+1}=-R_k$ modulo divergence. Retaining $s a_{k+1}$ in all higher equations proves the induction for the *closed inhomogeneous residual*. The reducibility laws, open classical algebra and their corrected ghost terms are present in the actual $s$ and $O_f$ throughout. This proof takes place in ordinary component BV; it makes no claim that every intermediate higher-antifield primitive depends on a form ghost only through its derivatives.

## Locality, conclusion, and the coefficient convention

There is also a way to check the lift and its sign directly on total forms. Lift every horizontal component of $W$ to an antifield-free off-shell form $\widetilde W$. Then $\alpha=I_{\rm act}(O_f)+T\widetilde W$ is strictly $T$-closed. By (2) every component of its antighost-zero part belongs to the prolonged Euler ideal, without discarding a current. Use the strict resolution coefficientwise, with the forms-left sign, to find a total form $B_1$ of antighost one for which $\alpha+TB_1$ starts at antighost one. If a corrected residual starts at antighost $k>0$, applying $T$ shows that its lowest component is strictly $\delta_{\rm tot}$-closed, since $d_H$ preserves antighost number. Positive-degree strict acyclicity supplies $B_{k+1}$ removing that component. Thus $I_{\rm act}(O_f)+T(\widetilde W+\sum_{k\ge1}B_k)=0$. Projection to horizontal degree eleven gives the ordinary primitive with the overall minus sign and body $-\pi\widetilde W$. This argument uses all horizontal degrees of the stationary equality. The functional argument above exhibits the induced local Noether characteristic explicitly at the level of its defining equation.

In reduced tensor variables the positive weights and I6b give finite factor support for the primitive of the selected source. Its reference action body and characteristic can be chosen finite and natural with the allowed inverse frames. In ordinary off-shell variables the higher-antifield statement is in the same local formal jet category used for $f$. A term of local valence $N$ has antighost at most $4N$; the strict KT corrections preserve or raise valence, so only finitely many stages enter any coefficient. At fixed density weight 14 even the coarse bound of $14+3N$ on total jet order suffices. One can also see a uniform derivative bound for the ordinary action coefficients: a local ghost has intrinsic engineering weight at least minus its pure ghost number (diffeomorphism $-1$, SUSY $-1/2$, the form tower $-1,-2,-3$), every antifield has intrinsic weight at least its antighost number, and physical fields have nonnegative weight. At ghost number zero the sum of intrinsic weights is therefore nonnegative, and the total number of derivatives is at most fourteen. Positive-weight splittings preserve these bounds. Formal Taylor dependence of frame factors around an invertible frame is compatible with finite jet order. No inverse momentum or inverse curvature arises.

Taking $\mathcal S_2=\sum_{k\ge0}a_k$ gives $s\mathcal S_2=-\{f,f\}/2$ modulo $d_H$. Expanding the classical master equation for $\mathcal S_0+\beta f+\beta^2\mathcal S_2$ verifies it modulo $\beta^3$. Given the selected lower data and the finite global induction, this supplies the ordinary component/BV existence implication. It neither assumes a deformed superspace reconstruction nor needs one for the action.

For the eventual theorem use the original tag at the regular point $z=2$ as the primary physical selection. With W1/W2 and the proved contact annihilation, a genuine completion obeys
$$
 -\frac{517}{21797097154560}\lambda^2+
  \frac{517}{6539129146368}\,ct=0,\qquad 10ct=3\lambda^2 .
$$
For $\lambda\ne0$ this gives $ct/\lambda^2=3/10$. As a consistency check the changed-tag value and the original-tag derivative give the same ratio. **Remark.** To deduce each individual column's value or derivative at the frozen point from sewing, use its extending physical defect class and the six-wave degree bound as set out in item 2. This additional source-comparison assumption is unnecessary for the direct regular-point determination. Selection of a necessary coefficient here uses the actual solution provided by the other branch of the proof, not a converse to a single Ward test.

**What was verified.** I7 is an argument leaf. The stationary-to-action suspension, presence of all local parameter derivatives, strict Euler-ideal step, and positive-ghost inhomogeneous KT recursion have been checked as arguments. No new numerical certification or explicit component expansion of $\mathcal S_2$ is asserted. The source-specific identity S8, the classical stationary embedding and proper master action, and completion of the global obstruction induction with its chosen lower data are explicit premises. A missing identity in the generated Euler ideal, or a primitive supplied only in rigid-ghost cohomology, would leave a gap at (3); neither is the input used in this implication.

**Records.** The selected source and its transported sign are in *selected-order-two-source/SOURCE-IDENTITY-AND-N6-CONTRACT.md*, *stationary-source-embedding/ACTUAL-STATIONARY-SOURCE-EMBEDDING.md* and the audit packet note *selected-source-one-way.md*. The horizontal and antighost constructions are in *ordinary-total-descent/TOP-ACTION-AND-TOTAL-DESCENT.md*, *ordinary-total-descent/TOTALIZATION-AND-ORDER-TWO-COROLLARY.md* and *weight8-bv-pair-construction/BV-LIFT-AND-PAIR-GATES.md*, §2. The strict classical input and the finite return to tensors are proved in *agent-2-classical-inputs-weighted-kt-and-pairs.md*, A1–A5, and applied in *second-order-finite-obstruction-reduction.md*, step 6. These are local component statements in the declared formal category.
