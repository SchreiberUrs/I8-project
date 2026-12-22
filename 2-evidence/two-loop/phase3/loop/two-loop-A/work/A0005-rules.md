# Component rules for the projected CJS theta

Use all-incoming Fourier momenta, derivatives \(ip\), and left/right BV derivatives in the order of (4.6) of [Michishita](https://arxiv.org/html/1606.08171v2). Antisymmetrization has unit weight. Strip the common factor \(1/(2\kappa_{11}^2)\) from the action and use similarly rescaled sources. A Lorentz-signature vertex is \(i/(2\kappa_{11}^2)\) times the polarized action coefficient and a line is \(i\,2\kappa_{11}^2\) times the graded inverse of the quadratic coefficient. Delta functions enforce momentum conservation. Continuation of the scalar integrals and the overall amplitude phase use the pole convention in REPORT-A-0004. All identities below are at a finite jet about the flat vacuum.

## 1. Bare vertices and sources

Start in the original frame variables. Use independent fields \(e_\mu{}^a,\psi_\mu,A_{\mu\nu\rho}\), ghosts \(c^\mu,\lambda^{ab},w,c_2,c_1,c_0\), and one independent graded-dual source \(K_i\) for each. The form ghosts have form degrees 2,1,0 and ghost numbers 1,2,3. The local SUSY ghost \(w\) is commuting. The metric inside tensors is \(ee^T\) with the tangent metric inserted. The field metric \(g_0\) at the origin has trace eleven, the derivative metric has trace \(d=11-2\epsilon\); distinguish the two at every contraction. The action density has the following terms.

* Frame determinant times the curvature of the torsionful connection, the RS bilinear \(-i\bar\psi_\mu\Gamma^{\mu\nu\rho}D_\nu((\omega+\hat\omega)/2)\psi_\rho/2\), and \(-F^2/(2\cdot4!)\).
* The Pauli bilinear with coefficients \(-i/192\) and \(-12i/192\) on its rank-six and rank-two words respectively, multiplying the arithmetic mean of \(F,\hat F\) and the frame determinant. Keep the four-fermion contributions of this term, the RS term, and \(R(\omega)\).
* \(\sigma A\wedge F\wedge F/6\) contracted with the fixed barred coordinate orientation, with \(F=d_H A\). Use the projectors only as prescribed below. In particular the coordinate density receives no conversion into a full-space frame volume.

For all ordered tensor slots, the definition of the torsion, supercovariant connection and flux is (2.2) of the source above. Some useful implementation checks are the coefficients \(i/4,-i/8\) of the two torsion words, \(-i/16\) of \(\hat\omega-\omega\), and \(3i/2\) of \(\hat F-F\).

The following is an index-generator rule. Choose the full expressions by the numbered equations in the pinned primary source, *including the ordering and statistics factors in the action equations*. This fixes every derivative coupling even for spacetime-dependent antifields.

| Ordered source monomial (schematic ghost arguments) | Tensor to insert | Action coefficient convention |
|---|---|---|
| \(K_\phi R(\phi)u\) | SUSY (2.3–2.6), minus Lie derivative on coordinate fields, tangent Lorentz action, \(d_Hc_2\) | (4.9) |
| \(K_{c_2}d_Hc_1,\ K_{c_1}d_Hc_0\) | exterior derivative | (4.9) |
| \(K_u T(u,u)\) for each primary ghost | (3.16–3.19), including the flux Lorentz variation and the diffeomorphism-connection terms | (4.15), \(1/2\) before the indicated parity |
| \(K_\psi K_\psi E(w,w)\) | (3.21) | (4.16), \(1/4\) with graded order |
| \(K_{c_1}F_{\rm Jac}(u,u,u)\) | (B.7) | (4.19), \(1/2\) with graded order |
| \(K_\lambda K_\psi D(w,w,w)\) | full (B.8) | (4.20), \(1/2\) with graded order |
| \(K_{c_0}Y(u,u,u,u)\) | (C.4) | (4.31), \(1/2\) with graded order |
| \(K_\lambda K_\lambda V(w,w,w,w)\) | full (C.9) | (4.32), \(1/4\) with graded order |

Here \(u\) ranges over the four primary ghost types. The ending reference list in (5.1) repeats (4.32). The scalar-ghost term is (4.31). For example, with \(H_{\mu\nu\rho}=\partial_{[\mu}(c_2)_{\nu\rho]}\) and \(J_{\mu\nu}=(\bar w\Gamma^\rho w)A_{\mu\nu\rho}+\bar w\Gamma_{\mu\nu}w\), the contracted higher terms are \(F_{{\rm Jac},\mu}=3c^\nu c^\rho H_{\mu\nu\rho}-ic^\nu J_{\mu\nu}/4\) and \(Y=-c^\mu c^\nu c^\rho H_{\mu\nu\rho}+ic^\mu c^\nu J_{\mu\nu}/8\). Use the printed \(D,V\) before strict Fierz shortening. Executable polarizations of these long expressions and of \(E\) are in A0005_open_vertices.py and A0005_source_sewing.py. No structure functions beyond the table are required for this master representative.

Add \(K_{\bar u}b_u\) and \(K_{\eta}\pi\) for every nonminimal pair in §2 with the left/right convention giving \(s\bar u=b_u,\ s\eta=\pi\). Decompose the entire action as \(S_2+U_{\ge3}\) by *total* field, ghost and antifield degree. In \(U\) project every spinor argument by the physical \(P\), and every covector argument by its dual. Keep the full \(S_2\), including its gauge and trivial pairs. Write \(S_D=S_2+P_{\rm legs}U\). The continuation is exactly that in REPORT-B-0003. All contractions, including those in the curvature, run over the ambient field indices except explicit \(b,h\) tensors; only coordinate derivatives have support in \(H\). Expand the determinant as \(\exp(\mathrm{tr}\log e)\).

Make the following canonical change *after* projection. Write the frame as its formal symmetric square root times \(\exp(-a)\), with \(a\) antisymmetric and the physical metric exactly \(\eta+h\). With lower indices \(\delta e_{\mu a}=h_{\mu a}/2-a_{\mu a}\) at the origin. Use \(\rho_{\mu\nu}=\lambda_{\mu\nu}+\partial_{[\mu}c_{\nu]}\) as ghost coordinate. Then \(s_2h=-2\partial_{(\mu}c_{\nu)},\ s_2a=\rho\). If \(q_{\rm old}=f(q_{\rm new})\), transform sources by the formal adjoint of the inverse Fréchet derivative, \(K_{\rm old}=(Df)^{-*}K_{\rm new}\), keeping integrated derivative terms. A convenient implementation pairs \(K_{\rm old}\) with \(\delta f\) and solves coefficient by coefficient against \(K_{\rm new}\delta q_{\rm new}\). Finite series for \((1+h\eta^{-1})^{1/2}\), \(\exp(-a)\) and derivatives determine every conversion. This choice matters already for the two-graviton coefficient of the volume density on a form line.

## 2. Gauge fermion and complete free inverse

Use the flat divergence \(\delta v=\partial^\mu v_{\mu\ldots}\), the normalized form inner product \(1/r!\), and the full Majorana pairing for the spin block. The sharp gauge fermion is
\[
 \langle\bar c,\delta h\rangle+\langle\bar\lambda,a\rangle+
 \langle\bar w,\delta\psi\rangle_B+
 \sum_{r=0}^2\langle\bar r,\delta u_{r+1}\rangle+
 \langle\delta\bar2,\eta_1\rangle+\langle\delta\bar1,\eta_+\rangle+
 \langle\delta\eta_1,\eta_-\rangle,\quad (u_3,u_2,u_1)=(A,c_2,c_1).
\]
Perform the canonical source shift \(K\mapsto K+d\Psi\), with the ordered derivative giving \(S_{\rm gf,2}=S_2+s_2\Psi\) at zero sources. The translation is linear in fields and leaves sources available as external variables. In particular the differentiated antighost term in the open-algebra \(E\) vertex is present. The gauge condition uses a Lagrange multiplier; its measure has no differential averaging kernel.

Here are stripped free symbols, useful also for analytic continuation. For absolute signs and Fourier phases first form \(S_{\rm gf,2}\) above and take the right/left Hessian at momenta \((-p,p)\). The signed reciprocals below are given in the indicated ordered monomial, before moving a derivative across the pairing. Restore its \(i\)'s, the Majorana form, and momentum reversal on transposed entries. This prescription covers algebraic and mixed entries as well as propagating fields.

* Gravity. Set \(T=1-p\otimes p/p^2\), \(Fh=h p,\ Rc=p\otimes c+c\otimes p,\ M=FR\). The transverse block of the inverse is \(2(I_{\rm sym,T}-T\otimes T/9)/p^2\) in the formal \(\partial=p\) Ricci convention. \(M^{-1}=(1-p\otimes p/(2p^2))/p^2\). The mixed \(h,b_c\) inverse is \(RM^{-1}\) and its adjoint, \(b_c b_c=0\); the vector ghost inverse is the reciprocal of the ordered \(\bar c M c\). The Lorentz block has unit \(a,b_\lambda\) pairing and minus-unit \(\bar\lambda,\rho\) pairing in \(s_2\Psi\); their reverses follow graded transposition. There is no \(a a\) or \(b_\lambda b_\lambda\) propagator.
* Gravitino. For the geometric RS principal symbol \(\Gamma^{\mu\rho\nu}p_\rho\), write \(H^\mu=T^\mu{}_a\Gamma^a\). On transverse vector-spinors the symbol is \(\slashed p(T-HH)\); its inverse is \((T-HH/9)\slashed p/p^2\). Here the trace of \(T\) is ten even when \(p\in H\). The full Hessian uses the factor \(-iB\) of the real-spinor action. The gauge multiplier has crossed inverse \(p^\mu/p^2\) and its graded adjoint with the pairing restored; its self-inverse entry is zero. The commuting SUSY ghost and antighost pair has symbol \(p^2\) up to the indicated Fourier and charge-form factors. Each spin mode, including this multiplier and both ghosts, has both free volume blocks.
* Forms. \(s_2 A=d_Hc_2,\ s_2 c_2=d_H c_1,\ s_2c_1=d_H c_0\). The ranks/ghost numbers of \(\bar2,\bar1,\bar0\) are \((2,-1),(1,-2),(0,-3)\); those of \(\eta_1,\eta_+,\eta_-\) are \((1,0),(0,1),(0,-1)\). Their partners \(b,\pi\) have the same form ranks and one more ghost number. Split into transverse \(T\) and normalized \(p\wedge T/|p|\) longitudinal \(L\) modes. The ordered blocks below list the principal power of \(|p|\) and the coefficient from the written monomial of \(s_2\Psi\) (the transverse action is in the Euclidean positive-kinetic normalization). Invert each listed scalar and use the graded adjoint for its reverse. Unlisted entries vanish. The covariant form projector is \(1-p\wedge\iota_p/p^2\), so square roots need never enter a graph.

| row and mode | column and mode | power | sign |
|---|---|---:|---:|
| \(A_T\) | \(A_T\) | 2 | + |
| \(b2_T\) | \(A_L\) | 1 | + |
| \(\bar2_T\) | \(c2_T\) | 2 | − |
| \(b1_T\) | \(c2_L\) | 1 | + |
| \(\bar1_T\) | \(c1_T\) | 2 | + |
| \(b0_T\) | \(c1_L\) | 1 | + |
| \(\bar0_T\) | \(c0_T\) | 2 | − |
| \(b2_L\) | \(\eta1_T\) | 1 | + |
| \(\bar2_L\) | \(\pi1_T\) | 1 | − |
| \(b1_L\) | \(\eta_{+,T}\) | 1 | + |
| \(\bar1_L\) | \(\pi_{+,T}\) | 1 | + |
| \(\pi1_L\) | \(\eta_{-,T}\) | 1 | + |
| \(\eta1_L\) | \(\pi_{-,T}\) | 1 | + |

For cross-checks the determinant powers of \(|p|\) are \((-44,-84,+128)\) for frame, form and one physical gravitino block. These counts include the commuting SUSY ghost and the odd gauge multiplier. The extra free spin block has a field-independent normalization in the strict interacting theory.

## 3. Labelled vertices, the defect, and the two-loop signs

Let \(X\) be the action after both canonical transformations. For backgrounds \(\Phi_B=\sum_i t_i b_i\) (including source backgrounds) substitute \(\Phi_B+\sum_{j=1}^m u_j v_j\) in \(X\). Read \([t_Au_1\cdots u_m]\) with the displayed order, using square-free slots and the parity of each input. For odd field components use source tags of the matching Grassmann parity, so turns of a spinor bilinear or ghost are graded. This gives the ordinary \(m\)-quantum vertex \(X^{(m)}_A\), with no extra factorial. A differentiated subexpression of support \(A\) carries \(i\sum_{i\in A}p_i\), including quantum momenta. Matrix products are ordered subset convolutions, inverse coefficients solve \(e e^{-1}=1\) recursively, and determinant/logarithm follow truncated power series. Derivatives on sources are integrated by parts before taking Euler derivatives. These source-indexed rules determine all \(m=2,3,4\) vertices for every species and every background, including field-independent ghost or source zeros. They also specify the classical counterterm variation when applied to its full continued local lift.

Use the same extraction on
\[
 X_\Delta=(\partial_R X/\partial q^i)(\partial_L X/\partial K_i)
 =T_\Psi T_f\big[(S_D,S_D)/2\big].
\]
The Euler derivatives include transformations of all trivial pairs. The two second-derivative terms generated by the gauge-fermion translation cancel by graded symmetry. Equivalently, glue one canonical pair in the bare action with degrees \(j+k=N+2\) and project each interacting spin end separately. Then apply the canonical maps. For the eight-slot background the cubic vertices require degrees through 11; for eleven slots, through 14. A quartic endpoint for the product-of-one-loop topology needs one more degree; that topology is pole-free under the assumptions below. Quotienting by strict Fierz identities before any of these bracket operations changes the insertion.

For a practical marked theta set \(X\to X+\tau X_\Delta\) for an external odd \(\tau\). Invert the Hessian \(K\) at zero quantum fluctuation; \(G_A=-G_0\sum_{\emptyset\ne I\subseteq A}K_I G_{A-I}\) with routed momentum and Koszul sign. Join the two labelled cubics by three such propagators. Recover the marked result by the coefficient of \(\tau\), including terms marked on an edge, \(G'=-G K' G\), as well as both endpoints. In the Euclidean effective action the connected theta carries \(-1/12\) for fully symmetric graded cubic derivatives, the quartic double bubble \(+1/8\). With distinct species the labelled end permutations supply the appropriate multiplicities. Ordering and the closed-odd-line signs are those of the graded Gaussian; the commuting FP spin loop has the determinant sign opposite the anticommuting FP loop. Delete 1PR contractions for the Legendre effective action.

The result is a finite, indexed set of component Feynman rules even at high background valence. The replay implements individual vertices and contracted sectors. It does not enumerate the dense eight-slot off-shell amplitude.

### Explicit BRST coordinate signs

For \(s=(S,\cdot)\) acting from the left, a source term \(K_i A^i\) contributes \(s q^i=(-1)^{|q^i|}A^i\). Thus the nonminimal ordered monomial for \(s u=v\) is \((-1)^{|u|}K_u v\). In the free-symbol and gauge-fermion coordinates use \(c_2=C^{[\mu\nu]},\ c_1=-C^{[\mu]},\ c_0=-C,\ w=-C^{(\alpha)}\) relative to the original component source table. Transform the four duals by the same respective signs. This gives \(s_2\psi=+\partial w\) and the consecutive positive \(d_H\) maps in §2. Source reads stated in the original coordinate convention use the inverse signs. With \(I=\iota_c,\ X=d_Hc_2\), in the diffeomorphism/form subalgebra the successive nonlinear pieces of \(s c_2,s c_1,s c_0\) are \(-IX,-I^2X/2,-I^3X/6\). A0005_reducible_sources.py checks their second variation for nonconstant labelled ghosts, including all four-ghost scalar terms. A0005_form_inverse.py assembles the full 392-by-392 ordered Hessian from this gauge fermion and verifies both matrix inverses, including derivative reversal at the first endpoint.
