# MEMO-4 | Recovering an odd normal coefficient from ordinary on-shell cuts

20 November 2026, 11:07 UTC. The first normal derivative in the critical open-chain term can be recovered from nearby strict eleven-dimensional on-shell configurations. This works even when all point-valued cuts at the *fixed* external kinematics are blind to it. An exact calculation with five physical CJS fluxes and an open commuting ghost gives a nonzero check. The passage from an open BV tensor to a product sewn over only physical intermediate states is a separate question.

## The fixed-kinematics cut

Work in \(V=L\oplus\langle n\rangle\oplus L^*\), with \(\dim L=5,\ n^2=1\) and the standard dual pairing. Let \(h_1,\ldots,h_5\) be a basis of \(L\), \(Q_0=0,\ Q_j=\sum_{i\le j}h_i\). The six denominators of an open chain are \(D_j=(k+Q_j)^2\). Subtracting \(D_0\) from the others imposes \(k\cdot L=0\). Writing \(k=a+q n\) then leaves \(q^2=0\). The cut ring after these linear eliminations is exactly
\[
                  \mathbb Q[a_1,\ldots,a_5,q]/(q^2).
\]
All ordinary points have \(q=0\). The coefficient of \(q\) of a polynomial numerator is well-defined modulo the full denominator ideal, and can be nonzero even when all point values vanish. This is a limitation of cutting at this one external configuration. It does not require a continuation of the eleven-dimensional spin algebra.

In the earlier oriented-contact proposal, the critical term on a six-propagator chain is precisely this coefficient at \(a=-\sum u_jQ_j\) integrated over the unit five-simplex. The odd normal degree is one and there are zero tangent Wick pairs. On the strict null plane the second Symanzik polynomial vanishes. The other allowed Gaussian terms have positive powers of that polynomial at this denominator count. For shorter chains there can be powers of its first displacement in a tree-dressed leading term. This statement uses simple propagator powers in the chosen representation.

## Exact smoothing over the external kinematics

Put \(a_j=a+Q_j\). Seek dual covectors \(w_j\) with
\[
 w_j(a_j)=-\tfrac12,\qquad (w_j-w_{j-1})(h_j)=0,\qquad w_5=w_0 .
\]
Choose \(w_0\) with the prescribed value on \(a_0,a_5\). At \(j=1,2,3\) solve two linear equations on \(a_j,h_j\). At \(j=4\) add the equation \(w_4(h_5)=w_0(h_5)\). The required pairs and the last triple are independent on the generic chart. They are independent for basis \(h_j\) and every interior simplex point: in the \(h\)-basis the coefficients of \(a_0\) are minus the successive tail sums of the positive \(u_j\). They are distinct, strictly between \(-1\) and 0, and adding \(Q_j\) changes the first \(j\) entries by one. All choices can be rational at rational data.

The pair of exact curves is
\[
 k_j^\pm(t)=a_j\pm t n+t^2w_j,\qquad
 h_j(t)=h_j+t^2(w_j-w_{j-1}) .
\]
Each internal and external momentum is null, adjacent momentum differences equal \(h_j(t)\), and the net transfer through the chain stays fixed. All external momenta lie in the same ten-plane. Transport polarizations by an even null shear. For example if \(b(h_j)=1\) and \(\delta w(h_j)=0\), use the orthogonal shear taking \(x\in L\) to \(x+t^2[b(x)\delta w-\delta w(x)b]\) and fixing \(L^*\) and \(n\). Identical external data occur on the plus and minus cuts. For any numerator regular near the given point, the coefficient of \(t\) in half the signed difference is exactly its fixed-external normal derivative. All changes in the external waves and in the other internal components start at order \(t^2\). Polynomial continuation covers an endpoint if a pivot vanishes. Two open chains can be smoothed with independent parameters because each keeps its net transfer fixed. Their mixed derivative is accessible by the four sign choices.

If the shifts span an isotropic subspace of rank at most four and the mean lies in that span, the external momenta can even stay fixed. Choose \(b\) in the spare nondegenerate tangent complement with \(b^2=-1\) and orthogonal to the shifts. Both \(n+b\) and \(n-b\) are null and their mean is \(n\). Common displacements by \(t(n+b)\) or \(t(n-b)\) are honest simultaneous cuts at those fixed external data. Their derivative average gives the required coefficient.

Thus equality of two regular numerators on the full nearby cut family suffices at this first normal order. An arbitrary rational cut representative with a pole at the collision has to be combined into a regular numerator before the inference. This result addresses kinematics. Central source vertices, longitudinal propagator remainders, lower restorations, and nonsaturated tensor moments still matter for an anomaly calculation.

## A nonzero CJS component and a vanishing sector

Take \(\Gamma(e_i)\) to be exterior multiplication and \(\Gamma(f_i)=2\iota_i\) for \(i=0,\ldots,4\). The normal is exterior-degree parity. Choose \(h_i=e_i\), with zero-based labels in this fixture. Insert five Pauli slashes \(\not F_i=\not h_i\not A_i\) on one open commuting-SUSY-ghost line. Each external three-form is a transverse on-shell polarization. In the displayed order take their ordered triples of vectors as
\[
 (f_2,f_1,f_3),\ (f_4,f_2,f_0),\ (f_1,f_4,e_0),\
 (f_0,f_2,f_1),\ (f_2,e_0,e_1).
\]
Read the component from the basis spinor \(e_2\) to \(e_0\wedge e_1\). At simplex coordinates \((1,2,3,4,5,6)/21\) the direct dual-number derivative for ordering \(01234\) is \(-491520/16807\). Independent interpolation from 14 exact pairs of *on-shell* values on the two curves gives the same result. The degree of the transported polynomial in \(t\) is at most 28, so these 14 pairs determine its odd coefficient. The unnormalized simplex integral is \(-128/567\). Exactly one of the 120 orderings has a nonzero integrated value on this matrix entry, giving the same \(-128/567\) in the labelled sum. These numbers strip each \(1/12\) Pauli vertex, the common Fourier jump and propagator phase conventions. They describe one open kernel. The integral was checked by both rational cubature and exact coefficient differences against the Dirichlet moments.

A full sector vanishes before integration. If every \(A_i\) has all three vectors in \(L^*\), the five flux slashes lower exterior degree by ten in total. Replacing exactly one of the six propagator slashes by the degree-preserving normal leaves five degree-raising slashes. The ensuing map could only send the top exterior power to the vacuum. The rightmost propagator must be the normal to avoid killing the top. The leftmost must also be the normal to have a vacuum component. They are distinct. Hence the entire first normal coefficient is zero for every ordering, including arbitrary linear combinations of such polarizations. There is another zero for an all-\(L\) flux \(F=h\wedge A\) with \(A\in\Lambda^3L\): its neighbouring shifted momenta are \(a,a+h\). The flux commutes with both raising slashes and with the normal. Since \(F\not h=0\),
\[
    (\not a+qN)F(\not a+\not h+qN)=q^2 F .
\]
The two placements of a single normal cancel at that insertion. These statements apply to the open Dirac/Pauli line. The vector-spinor and coupled boson lines have additional free indices.

Run `python -B strict_cut.py` for input hashes, curves, all 120 labelled orderings, and the two integrations. SHA-256 `d6989aa3e5f9b3520f95cdc95feb04b430a49da669ed5552e0fcd70ee0429302`. The signed graph sum and its value on a boundary-annihilating functional remain unmeasured.

