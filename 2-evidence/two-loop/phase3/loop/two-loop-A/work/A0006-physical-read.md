# Physical scalar-normal read on the seven-wave nonsoft chart

Let \(M\) have dimension four, \(S\) be the eight-dimensional spinor and \(V\) the seven-dimensional vector of \(\mathrm{Spin}(7)\). In the normalized physical frame, write \(d=d_x+d_v\), with
\[
 d_x=\sum_{i,\alpha}x_i c_\alpha\,\eta_{i\alpha}\wedge,\qquad
 d_v=\sum_i\iota_{\gamma(v_i)c}.
\]
All claims here apply to the regular relative physical normal complex after matching the lower interacting variations. Over the complex numbers a compact orthonormal frame with real octonionic Clifford matrices is sufficient for its rational tensor identities. A split CJS wave must first be transported to the same physical frame. The canonical-frame justification is the archived general-m physical normal form, including its quadratic coordinate and orthogonal shear.

At \(W=20,T=0\), ghost degree \(g\), write \(a,b,p\) for the scalar, vector and exterior degrees. They obey \(a+b=10+g,\ p=2a-g\). The target is \(\lambda=(3,3,2,2)\). The scalar variables transform dually to the \(v,\eta\) variables. Select the weight of \(\lambda\), then its highest component; apply the corresponding permutation of the flavours for the other five weights. An explicit characteristic-zero realization of the highest projection is the ordered product of extremal projectors in A0006_low_symbol.py, acting on every flavour index, including the dual scalar indices. Physical covariance supplies the simultaneous Spin(7) singlet for the complete restored source. An individual component diagram requires the projected testing functional, or its partners, to justify the same restriction.

## Physical dimensions and the scalar Koszul complex

For each flavour of weight \(w\), the character factor is the sum of \(\mathrm{Sym}^h V\otimes\Lambda^e S\) at power \(2h+e\) with \(h+e\ge w\). Take degree \(20+g\) in the four factors, multiply by \(\mathrm{Sym}^g S\), then use both Weyl alternants. The highest scalar multiplicities at \(g=0,1,2\) are \(2864,16491,45772\). Resolving the same calculation by \(e\) gives the arrays in A0006-grade-counts.json. For \(g=1,\ a=1,\ldots,8\) the entries are \(5,162,1410,4416,5943,3593,900,62\). At the opposite end of this filtration the five-dimensional first scalar-degree symbol has incoming/outgoing ranks 4 and 1, verified by actual Gram/Clifford covariants and rational highest projection. It supplies no cheap one-block detector.

Filter by \(b\), taking \(d_x\) first. For fixed \(b\) the term at \(g\) has scalar degree \(10-b+g\) and exterior degree \(20-2b+g\). Sheafify along \(x\in\mathbb P(M)\), with line \(L\) and quotient \(Q=M/L\). Locally the eight independent creators in \(S\otimes L\) make the Koszul differential of the eight independent commuting ghost coordinates. Positive-degree sheaf cohomology of this differential is zero. The joint sheaf at zero is
\[
 \mathcal J_b=\mathcal O(2-b)\otimes\Lambda^{12-2b}(S\otimes Q)
                         \otimes\mathrm{Sym}^b(V\otimes M).
\]
The top eight creators contribute \(L^8\). For the terms that can affect \(H^1\), the original term twists are at least \(-1\) and have no higher sheaf cohomology; the global complex computes \(H^\bullet(\mathcal J_b)\). At \(b>6\) the displayed joint sheaf is zero. At the potential end \(b=12\) for ghost two, the original twists start at \(-2\), also acyclic on \(\mathbb P^3\); for larger \(b\) there is no ghost-two term. The filtration is finite at each relevant degree.

For a Cauchy component indexed by \(\nu\), length at most three, the shifted Bott sequence is \((5-b,2-\nu_3,1-\nu_2,-\nu_1)\). Repetitions give zero. Sorting it gives degree one only at \(b=4,\ \nu=(3,1),(2,2)\). The contributing vector partitions are respectively \(211\) and \(22,1111\), with scalar multiplicities \(3,3,1\). The incoming \(b=3\) ghost-zero multiplicity is 7 and the outgoing \(b=5\) ghost-two multiplicity is 1. There are no ghost-zero cochains of the chosen type at \(b<3\), and no ghost-two Bott row at \(b\ge6\). Thus there are no later incoming or outgoing differentials at this middle position. A0006_flavour_edge.py implements the Bott, Littlewood-Richardson and Spin(7) counts. This proves that a full closed input has to be known only at \((a,b)=(8,3),(7,4)\).

## Removing the \(b=3\) component

In the isotype, \(d_x:C^0_3\to C^1_3\) has rank \(51-7=44\); the source \(Z_3\) is in its image. With the Fischer adjoint let \(H=d_x^*d_x\). On \(x^7\eta^{14}\),
\[
 H=74-\sum_{i,j}x_j\partial_{x_i}\sum_\alpha\eta_{j\alpha}\iota_{i\alpha}.
\]
Coupling \(\mathrm{Sym}^7 M^*\) to the exterior flavour type gives \(74+(C(\pi)-C(0,0,0,-7)-C(\nu))/2\), with \(C(\ell)=\sum_i\ell_i(\ell_i+5-2i)\) in one-based indexing. Dual Pieri, the remaining three vector slots and the Spin(7) scalar condition give eigenvalues \(0,1,2,4,5,7,11,14,16,22\) of multiplicities \(7,1,5,4,3,1,18,4,3,5\). For the positive eigenvalues \(j\), use
\[
 P(T)=(1-\prod_{j>0}(1-T/j))/T,\quad
 Y_3=P(H)d_x^*Z_3,\qquad Z'_4=Z_4-d_vY_3 .
\]
This is a regular degree-eight polynomial inverse on the image, with no normal denominator. The input is closed, so \(d_x Z'_4=0\). Changing \(Y_3\) by a joint element is precisely the incoming edge action. All coefficients are in A0006-line-residue.json. The ordinary-monomial transpose for a term of this calculation is in A0006_dual_stencil.py. The 862493 nonzero raw source entries for that term include 135 distinct scalar monomials. A basis of 44 isotypically adapted observations could avoid enumerating this stencil. The stencil count is specific to the displayed implementation; contributions of different terms can cancel.

## The line residue

Take the line on flavours \(A=2,B=3\), coordinates \(t_A,t_B\). With \(y_s=t_A\eta_{As}+t_B\eta_{Bs}\), project the remaining quotient flavours to 0 and 1. Choose four spectator exterior slots and four transverse-vector slots. The coordinate records store each slot as (flavour, component), spin indices from 0 and Cartesian vector axes from 1. Order the eight spin positions; at step \(k=0,\ldots,7\), occupy the first \(k\) spin positions on B, the later positions on A, and occupy both A and B at spin \(k\), with external ghost \(c_k\). Reorder the exterior variables into this order, including the sign from moving the leading wedge to position \(k\). Write \(z_k\) for the signed coefficient, so that on a boundary it equals \(t_A h_{k+1}-t_B h_k\), with total scalar degree seven. The line functional is
\[
 \mathcal R=\sum_{k=0}^7[t_A^{7-k}t_B^k]z_k .
\]
The recurrence telescopes. The Čech generator \(\prod_s y_s/(t_A t_B)\) has unit read, as follows by splitting off \(-t_A^7\prod_s\eta_{As}/t_B\) on one chart with the chosen orientation. All 40320 spin orders agree, including after adding generic regular boundaries. Only the four spectator slots outside the chosen plane survive. This is the Bott simple-root residue on its Schubert line. It can also be checked by the global representatives and full target minor below.

## The incoming map and the closure row

For a chart set \(I\) of size \(q+1\), use the signed product of \(\eta_{j,u}\) for \(j\notin I\), divided by \(\prod_{i\in I}x_i\), in the quotient \(Q\). Here \(u\) is one spinor and is polarized symmetrically across these slots. Its Čech differential vanishes by the tautological-line relation. Multiply by the remaining exterior and vector slots and the common eight-creator vacuum. At edge degrees \(q=0,1,2\) there are \(3-q\) determinant-column spins and \(3-q\) extra exterior slots. In the highest component a determinant of \(M\) has been extracted. Antisymmetrize four of the six remaining flavour labels and put the alternating highest pair 0,1 in the other two. This produces actual highest tensors. On a fixed coordinate \((q+1)\)-plane the full coordinate residue is read off by omitting all but the complementary exterior flavours.

For the connecting map, the local contraction bivector on chart \(j\) has symmetric flavour tensor
\[
 S_{il}=(\delta_{ij}v_l+\delta_{lj}v_i)/x_j
              -\delta_{ij}\delta_{lj}(\sum_k x_kv_k)/x_j^2 .
\]
Contraction with \(x\) gives \(v\). Contract the two spin indices with the antisymmetric Clifford matrices and use the sign of the charged exterior differential. The commutator of this bivector with \(d_x\) gives \(d_v\); it commutes with \(d_v\). On an overlap the difference of the two local bivectors is a joint operator. To take the next coordinate-plane residue, retain the coefficient with each plane variable once in the denominator. One of the determinant-column spins is removed; a contraction with a second determinant-column spin vanishes by spin symmetry. The other contraction consumes one extra exterior spin and inserts a transverse vector with its flavour. In the coincident-flavour case the \(x_j^{-2}\) term cancels one of the two copies. Moving the removed extra slot through its predecessors supplies its exterior sign. Thus the boundary contracts one symmetric-column spin and one extra spin with \(\gamma(v)\), in both edge degrees, up to the single orientation sign per map. A0006_checks.py verifies 2048 independent chart commutators in the smaller two-spin model.

The scripts construct actual tensor columns from products of octonionic Clifford bilinears. The seven-square target determinant is nonzero. Five independent image columns are annihilated by the independently constructed outgoing row, which four different plane probes return up to scale. The known dimension one, or the independent hook certificate, makes the incoming rank exactly five. In the coordinate order in A0006-detector.json, closure has row \((1,9,-3,4,2,-8,0)\), and \((1,-97,-15,-38,-28,0,4)\) measures the class. Both kill every incoming column. The closed target \((-9,1,0,0,0,0,0)\) reads \(-106\). Since the edge has no other relevant differential, this is a nonzero control in the normal cohomology.

The cheaper five probes in A0006-minimal.json use coefficients \((28,1,-4,38,2)\). Their row equals \(-1/4\) times the first detector on all closed sources. This identity is checked by the full seven target columns, not by the control alone. Two of these five vector assignments have one repeated axis; the other three use all distinct axes. Each probe uses eight scalar coefficients, giving 40 corrected coefficients at one highest weight. Every assignment kills the double-Gram part before evaluating the \((7,4)\) numerator. The \((8,3)\) correction still allows a single Gram. Only a sample of the all-distinct probes was tested; the 182 sampled nonzero rows see the same rank three on boundaries and on boundaries plus the control.

This physical functional and the fixed terminal Fischer read are both nonzero on the same multiplicity-one representation. Once vacuum and flavour signs are transported, they differ by one common nonzero unit. The numerical ratio between the scalar-line convention and the published pure-ghost/terminal convention has not been evaluated on a common lifted class. This causes no ambiguity in the zero/nonzero comparison with the initialized obstruction. The direct terminal replay separately tests the normalized reads on genuine collinear overlap columns.

