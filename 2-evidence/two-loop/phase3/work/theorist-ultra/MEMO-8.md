# Memo 8. A nontrivial physical class of open fluctuation jets

20 November 2026. The complete oriented jump, with derivatives allowed on both indices, defines a closed tensor on the full BV fluctuation complex above the ten-plane backgrounds. It is already non-exact on two on-shell gravitational waves. A pair of ordinary gauge-invariant four-form field strengths detects it. This rules out explaining a vanishing anomaly by making one whole open line a local BV boundary. The contracted, signed two-loop class is a different question.

## The closed tensor and its contraction

Use the collective field/antifield indices \(A,B\), the constant canonical BV kernel \(\omega\), the full Hamiltonian vector field \(Q=(S,\cdot)\), and its induced Lie differential \({\cal D}\) on fluctuation tensors. Define \(P\) by taking the odd separated constant of the gauge-fixed inverse on two **field** slots, stripping the factor \(i\sqrt{\pi}\). Set its components involving a fluctuating antifield to zero. Include every pair of coordinate derivatives applied at the two endpoints before taking their normal separation to zero. These values are compatible diagonal jets of a two-point kernel. Their common tangential derivative is the sum of the two endpoint derivatives. Normal background translation is zero. \(P\) is graded skew because transposition exchanges the two signs of separation. All its entries are local at fixed jet order by the symbol formula. It need not be a finite-order differential operator supported on a delta function.

In the field–field block \({\cal D}P=0\) follows from \(sG=R'G+G(R')^t\). Apply endpoint derivatives *before* taking the odd constant; this retains the even-symbol terms which appear if only the undifferentiated odd block is kept. In a mixed antifield–field block the additional term in the Lie derivative is the Euler linearization \(K\) at the antifield endpoint, applied to the field kernel. But \(KG=I\), and all derivatives of its delta kernel have zero read at nonzero normal separation. The other endpoint works by transposition. The antifield–antifield block is then zero. The proof works for differential vertices with normal derivatives because the external fields and their \(s\)-variations are independent of that coordinate. Here closure concerns the whole compatible jet array. It is stronger than assigning a tensor law to an individual coefficient of the numerator.

In the affine Darboux field coordinates put \(T_{ABC}=\delta^3 S/\delta U^A\delta U^B\delta U^C\) as a local tridifferential kernel. The threefold derivative of the classical master equation is \({\cal D}T=0\): the terms with one Hessian at each differentiated leg are exactly the three tensor-index terms of the Lie derivative. In a flat connection, \(\omega T\) is the second derivative of the homological vector field (the Atiyah tensor, up to the connection sign). Changing the connection changes its representative by a Lie differential. This is a statement on the BV space of fields; it is not an ordinary spacetime characteristic-class descent. For the general differential-geometric construction see [Lyakhovich, Mosman and Sharapov, arXiv:0906.0466](https://arxiv.org/abs/0906.0466) and [Kapranov, arXiv:alg-geom/9704009](https://arxiv.org/abs/alg-geom/9704009).

Place \(T\) at each of two vertices, join one pair of indices by the canonical kernel \(\omega\), and the two remaining pairs by \(P,P\). Use the BV right/left derivative on the canonical edge and the inherited Koszul order. Since \(P\) has field slots, the canonical edge couples one ordinary third derivative to one derivative having an antifield leg, namely \(R''\). An oriented assignment is exactly the crossed local tensor in the separated-normal calculation. The opposite assignment is its BV transpose; the two reversals of the skew \(P\) factors have positive combined sign. Contact derivatives of the local vertices act on the endpoint jets and backgrounds by the original Leibniz rules. This formulation makes the Wess–Zumino closure of the contracted graph visible. It does not fix a missing physical action normalization. In particular, a local tensor primitive for either \(P\) or \(T\), compatible with these contractions, would yield an ordinary local primitive for the graph. The calculations below exclude both simple explanations for the individual factors.

## A physical two-wave test

Work over two square-zero **commuting** parameters \(\alpha,\beta\), keeping their product. Take two complex null base coordinates \(u,v\) with metric \(2du\,dv\), two fibre coordinates \(a,b\), six flat coordinates \(w_A\) and flat normal \(y\). For waves \(f=e^{ipu},\ g=e^{ikv}\) pick \(p,k\ne0\), and let \(S=(p\,du+k\,dv)^2\ne0\). The metric
\[
 ds^2=2e^{2\rho}du\,dv+e^{2\sigma}da^2+e^{-2\sigma}db^2+
       \sum_{A=1}^6dw_A^2+dy^2,\qquad
 \sigma=\alpha f+\beta g,\quad \rho=-\alpha\beta fg
\]
is Ricci-flat in this coefficient ring. The fibre Ricci equations give \(\partial_u\partial_v\sigma=0\). The mixed base equation is \(-2\rho_{uv}-2\sigma_u\sigma_v=0\), and the pure-base squares vanish. The flux and gravitino are zero, as are all ghosts and antifields. This is an on-shell CJS background through the mixed two-wave order, including its gravitational return.

For three distinct flat spatial labels \(A,B,C\), pair \(F_{yABC}\) in the first slot with \(F_{\mu ABC}\) in the second, with \(\mu=u\) or \(v\). These are linearized gauge-invariant observables on this background. The Lorenz inverse for the three-form is the Hodge Laplacian inverse on three-forms. Components with three prescribed flat covectors reduce to the scalar Laplacian; components with different flat-form content, or different \(dy\)-content, are orthogonal. Consequently the only common propagating component is \(C_{ABC}\) with one normal derivative and one derivative at the second base point. The observable covariance \(dGd^*\) is unchanged by a pure-gauge longitudinal change of the form propagator. At zero flux there is no graviton or gravitino mixing into this quadratic block.

Write \(a_{2m}\) for the local scalar Laplace heat coefficient after removing the flat Gaussian prefactor in the Riemannian volume kernel. By symmetry of the scalar kernel either base endpoint derivative at coincidence is half the gradient of this scalar. Proper-time integration of the extra normal \(q\) therefore gives
\[
 c(F_{yABC},F_{\mu ABC})=\tfrac12\partial_\mu a_{10}.
\]
The convention strips \(i\) from the normal Fourier derivative. The displayed tangential differentiation is the ordinary coordinate derivative. With four distinct flat indices \(I\), a second physical read with an extra normal derivative on the first \(F_I\) gives \(c=2a_{12}\), because the four flat differentiated components contribute \(4/(2s)\).

For this metric all positive heat weights at mixed wave order are
\[
 [\alpha\beta]a_{2m} =
 \frac{4m(m-1)m!}{(2m+2)!}\,(-S)^m f g,\qquad m\ge1 .
\]
Indeed the linear perturbation is \(2(\alpha f+\beta g)(D_b^2-D_a^2)\). Two linear insertions contribute \(8(-S)^m m!/(2m+2)!\) after the two time orders and the flat Gaussian contraction. The quadratic insertion is \(fg(2D_{\rm base}^2+4D_a^2+4D_b^2)\), \(D_{\rm base}^2=2D_uD_v\). Its contribution is \((2m-4)(-S)^m m!/(2m+1)!\). The volume factor changes only \(a_0\) at this order. For \(m=2\) one obtains \(S^2fg/45\), consistent with the Ricci-flat coefficient \(|{\rm Riem}|^2/180\).

Thus the one-derivative-per-leg physical pair gives \((-S)^5\partial_\mu(fg)/99792\), and the second physical pair gives \(S^6fg/504504\), in unit kinetic normalization. These are nonzero with exactly two incoming physical gravitons. The independent local Gaussian recurrence in two_wave_jump.py verifies the complete result through \(a_{16}\). SHA-256 52d5d28819c0016bad9105b11a76547f62e4f6003c6ac5aa56883c8c140b80f7.

At this stationary ghost-free BV background \(Q\) vanishes, and the first variation of \(Q(F)\) also vanishes. Indeed \(d^2\Lambda=0\); variations of the diffeomorphism, Lorentz and supersymmetry terms here retain a zero flux, gravitino or ghost factor. Any term involving the open algebra has at least two ghosts or zero sources here. The same holds for the differentiated field strength. Hence the pairing of \({\cal D}H\) with these two test rows would vanish for *every* local compatible tensor \(H\). The measured values exclude \(P={\cal D}H\), already at the indicated on-shell coefficient. This is pointwise non-exactness in the local complex of marked pairs. A single integrated derivative of a scalar with constant test weight would be a different test; here the endpoint entries can subsequently be paired with arbitrary local source tensors.

## A separate nonperturbative-in-the-metric check

On \(ds^2=dx^2+\sum_{j=1}^3 U^{2p_j}dz_j^2+\sum_A dw_A^2+dy^2\), \(U=1+\epsilon x\), the Kasner exponents \((-1/3,2/3,2/3)\) obey both \(\sum p_j=\sum p_j^2=1\), so this is another Ricci-flat local solution. At \(x=0\) scalar heat transport gives
\[
 a_{10}=\frac{447022592}{1023023925}\epsilon^{10},\quad
 a_{12}=\frac{494953764736}{228506343975}\epsilon^{12}.
\]
At a general \(x\), replace \(\epsilon\) by \(\epsilon/U\) after rescaling the fibre coordinates. Thus both physical open tests above are nonzero. The script kasner_jump.py independently computes the scalar coefficients by one-dimensional off-diagonal heat transport at fixed fibre momentum and by the full plane-wave-conjugated heat exponential. It also verifies the flat Kasner family and \(a_4=16\epsilon^4/1215\). SHA-256 2ec687232eac8472a20ddfbe177c95b4398c5cf4c00d1442020978efbb15e93c.

Finally the individual \(T\) also has a nonzero evaluation on closed tangent legs at the flat stationary point. Take two three-form waves of momenta \(e_1,e_2\) with three-form polarizations \(e_3e_4e_5\) and \(f_3f_4f_5\) in the Witt basis. The graviton at \(-e_1-e_2\) has polarization \(v\otimes v\), \(v=f_1-f_2\). It is transverse and trace-free. The contraction of the two interior fluxes \(\iota_v F_1,\iota_v F_2\) in the cubic gravitational stress tensor is \(-1\) in unit exterior-pairing conventions. The trace term vanishes. A Lie-exact local trilinear kernel would vanish on these three free physical waves after momentum conservation. This is just the familiar nontriviality of a physical cubic interaction.

The two individual non-exactness results leave the contraction with the complete CJS field complex open. In particular the physical flux read is not a supersymmetry anomaly. The new target is the class of the **contracted graph**, for which a homotopy or representation-theoretic cancellation could still exist.
