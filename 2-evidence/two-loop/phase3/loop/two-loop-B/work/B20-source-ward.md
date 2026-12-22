# Source and measure in the finite plane identity

This argument concerns the graph prescription defined in [the comparison](B20-comparison.md). It takes as inputs the strict classical CJS BV master action, its canonical gauge fixing and nonminimal pairs, the strict free inverse, the flat Fourier measure with scaleless polynomial traces, and the common infrared-safe mass-independent matching. It addresses the extra step between the difference of two effective actions and an absolute identity for the plane prescription. A variation of the physical S-matrix with external antifields suppressed cannot on its own justify that step.

## The hard loop at a proper face

Write \(h=h_W\) and keep the outer loop \(l\) fixed. Except on a set of zero measure,
\[
 \det\operatorname{Gram}(hk,hl)=|hl|^2\,\big|P_{W\cap(hl)^\perp}k\big|^2.
\]
The normalization in the strict Gaussian measure is \(c_{1,N}=\Gamma(N/2)/\Gamma(N/2-\epsilon)\) and \(c_{2,N}=c_{1,N}c_{1,N-1}\). The hard one-loop plane is \(H_l=H\oplus\langle hl\rangle\); the soft remaining loop is integrated on the original \(H\). An external momentum of the hard subgraph can therefore include \(l\). For \(N=2\) this uses one normal for a **one-loop** integral. There is no two-loop one-normal continuation here. The relative angle causes an integrable singularity for \(\Re\epsilon<(N-1)/2\). Independent propagator exponents and, initially, positive masses give a domain for the integral identity even if UV power counting and angular convergence would give incompatible requirements on \(\epsilon\) alone. Continue the Schwinger coefficients meromorphically and isolate IR before taking the finite UV comparison. The conditional formula is also a change of variables between triangular Gaussian coordinates and the two-vector Wishart transform. [660 Gram and 1,485 open-index checks](B20-conditional.json)

Define \(K=A_{\rm Sch}^{-1}/2\), \(p_e=v_1 k+v_2 l+s_e\) with \(s_e\in H\), and let \(G_X[F]\) include the common Gaussian determinant, exponential and the normalized tensor numerator \(F\). For every polynomial numerator, including a coefficient with open BV indices, the plane rule obeys
\[
 G_P[p_e^2F]=-\partial_{\alpha_e}G_P[F].
\]
Indeed \(p_e^2\) is invariant under the simultaneous rotation of the true normal loop vectors. Its product with \(F\) can be taken after averaging. For integer normal dimension the identity differentiates the Gaussian; both sides after stripping the common scalar determinant are polynomials in the normal dimension, so it continues at fixed finite tensor degree. The Schwinger boundary is the collapsed graph, with unchanged routing and the same normalized rule. If a propagator carries higher powers use the differentiated Schwinger distribution. In the ambient rule the corresponding sum of left and derivative terms is \(+\epsilon(v_e^t A_{\rm Sch}^{-1}v_e)G_A[F]\). The marked two-CS computation measures the finite effect of these contacts. [10,080 tensor and shift identities](B20-edge-collapse.json) · [Actual CJS contact integral](B20-cs-contact.json)

A self-contraction of a local field derivative with a local transformation gives a coincident trace of derivatives of a delta function. Route its momentum \(k\) as a free loop in the resulting graph. Its numerator is polynomial in \(k\); all other propagators can be routed independently of \(k\). At two loops the conditional hard-loop formula makes its radial integral a sum of integrals of pure powers. Under the stipulated massless scaleless prescription each vanishes. More explicitly, split a homogeneous radial integral at an arbitrary \(R>0\), analytically continue the two ends and cancel their values. The remaining angular integrals are defined in the convergent band above. This covers a polynomial tadpole attached to a second nontrivial loop and local Jacobians of the specified coordinate changes. An independently chosen finite measure insertion would have to be transported with the scheme. The argument uses a common auxiliary mass only when extracting UV residues, never as a replacement in the strict classical master equation.

## The labelled Wick proof, with antifields retained

Take the gauge-fixed proper action \(S(\phi,K_{\rm BV})=\tfrac12\phi K_0\phi+I\), leaving all antifields external. The linear terms in antifields can be included in \(I\). Set \(R^i=\delta_L S/\delta K_{{\rm BV},i}\). Use ordinary graded left/right derivatives so \(S_{,i}R^i=(S,S)/2\). In the formal Gaussian expansion, distinguish one occurrence of the free field at an insertion. Its partner is either an external mean or one leg of the remaining word. Removing the pair gives the derivative of that word, with its Koszul crossing sign. This is the identity
\[
 {\mathsf W}[\phi^i F](v)=v^i{\mathsf W}[F](v)
       +\hbar(G_0)^{ij}{\mathsf W}[\partial_jF](v).
\]
For continuous Fourier fields the identity pairs labelled half-edges. A contracted leg carries its full Fourier delta and free numerator. Applying \(K_0\) cancels \(G_0\), including the coupled multiplier inverses. This construction uses arbitrary polynomial field and source vertices at a prescribed valence. Thus derivatives hitting an antifield-dependent transformation remain in the sum. Multiple antifields supply the open-algebra contact terms. Using the full \(S\) before differentiation is essential. [Rooted Wick signs and six reproduced CJS free/source fixtures](B20-wick-sources.json) · [Classical CJS solution](https://arxiv.org/abs/1606.08171v2)

Apply this labelled identity to \(R^i e^{-I/\hbar}\) at \(v=G_0J\). Passing to the graphs connected to the mark gives the coefficientwise connected Fourier-source Ward identity whose right side is the connected insertion of
\[
 S_{,i}R^i-\hbar\,\operatorname{Str}(\delta R/\delta\phi)
\]
and whose left side is \(J_i\langle R^i\rangle\). One may prove the connected statement by removing vacuum components in the formal disjoint-union algebra before any loop evaluation. The first term is zero by the strict classical master equation, also after its canonical gauge and source transformations. The second is the coincident trace above. At fixed loop order every relabelling of a basis of integral cycles is unimodular and every affine shift left over is an external momentum in \(H\). The Gram weight is invariant under these operations. A self-energy on an external off-shell leg is retained in this connected identity. The plane functional is linear on the rational kernels being equated and respects the required edge collapse. One does not assume multiplication of two independently **integrated** one-loop amplitudes in this step. Equivalently, a term and its collapsed image can first be integrated with independent analytic propagator powers on a common family. The equality after decreasing an exponent follows from the Schwinger derivative above. The scalar massless identities follow on the common IR-safe domain by continuation.

This is a flat-measure, finite-order Wick argument. Its mathematical input about CJS is the full classical master identity and proper propagators in the selected coordinates. A rigid Ward identity known only on transverse physical waves does not give the marked connected identity with arbitrary sources. If the labelled vertices, measure or sewing define a different path integral, the surviving connected insertion in the display is the specific additional term to test. The formal proof and the finite examples have different scopes.

## 1PI versus the Legendre transform

At tree level and one loop, connected tree assembly and the Legendre transform of the separately integrated 1PI graphs agree on \(H\). At two loops the only possible failure is a tree carrying two distinct one-loop blocks. Write their post-Gaussian open tensors as finite sums of monomials in the Schwinger covariances. With the two scalar blocks independent, covariance between the loop vectors is zero. Their simultaneous normal moment is a meromorphic angular coefficient, regular at \(\epsilon=0\), times a product of ordinary one-loop scalar moments with integer dimension shifts. At \(\epsilon=0\) the angular coefficient is precisely the one from independent integration. Each one-loop scalar moment has no pole after the stated UV/IR treatment. The joint-minus-product discrepancy is therefore \(O(\epsilon)\) at every finite valence, including the joined antifield and ghost slots.

For two open normal tensor bubbles in two true normals this discrepancy starts at \(\pm\epsilon\pi^3(p^2q^2)^{9/2}/120795955200\) for aligned or orthogonal axes. Thus a finite-order argument is necessary. The regulator-order correction can have nonlocal dependence. [Exact factorization calculation](B20-forest-bubbles.json)

The connected source identity consequently gives, in the usual Legendre and BV conventions,
\[
 (S_H,\Gamma^P_{1,H})=0 \ \text{at finite order},\qquad
 (S_H,\Gamma^P_{2,H})+\tfrac12(\Gamma^P_{1,H},\Gamma^P_{1,H})=O(\epsilon)
\]
for the Laurent comparison of 1PI graph coefficients. In the second expression the one-loop factors before taking the finite part have their complete regulator dependence. The common pole restricted to this fixed plane has an \(s_H\)-closed coefficient because the one-loop product is finite. Subtract this local pole coefficient in the physical source variables in \(P\) and \(A\). Choose the minimal weight-nine normalization, or transport its canonical equivalent through order two. The finite plane curvature then vanishes in this graph prescription. Together with the previously established relative identity, this yields
\[
 r_H\widehat{\cal A}_2^{M}=s_H{\cal B}_{\perp,H}+r_HsL_{\rm amb}.
\]
For on-shell observables thereafter, tree returns drop equations of motion only after sewing, and the common LSZ normalization is used. The project’s stationary transfer and choice of the calibrated row still enter a numerical detector reading. A change of \(M\) based purely on equal physical cuts has no demonstrated extension to this all-source statement.
