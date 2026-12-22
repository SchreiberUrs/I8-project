# Two hard Clifford vacua can be fixed in the all-boson nine-field test

21 November 2026, 00:18 UTC. At generic nine-particle momentum one can fix **two complementary graviton Clifford vacua** and take every other particle bosonic in the classical linear Ward test. A second valid choice has six named gravitini on the remaining seven slots. Complementary three-form or gravitino vacua can be used as the hard pair with the appropriate physical parity labels. In particular the test can instead have two fixed hard gravitini and seven bosons, or two fixed hard gravitini, six further gravitini and one boson. The previous two-fixed theorem at nine points permitted four or six total gravitini with fixed gravitini and two or four with fixed bosons. Here the two missing extremal choices follow from a different momentum specialization. These are alternative injective classical dictionaries used on the first surviving homogeneous contact.

## The conditional kernel on seven slots

Use the rank-three spinor formulation of Memo 60. In a one-flavour exterior polynomial, prescribe the first hard slot occupied and the second empty. Take their momentum spinors proportional to \((1,0),(0,1)\). Projection on that coefficient maps \(K_L\) isomorphically to a one-line kernel on the seven residual coordinates. The surviving exterior generator has coefficients equal to the second components of their spinors, the surviving contraction to the first components. To see injectivity, first use the exterior equation with nonzero first hard component to determine all coefficients omitting that slot, then use the contraction equation with nonzero second hard component to recover coefficients containing the other. Equivalently the two pivot equations eliminate those hard variables. The remaining two equations are the stated wedge and contraction, with anticommutator zero. Both solution spaces have one-flavour dimension 32.

For a witness set the seven spinors to \((1,t_i)\) with \(t=(1,1,1,1,1,1,-6)\), and choose the two hard spinors \((i\sqrt7,0),(0,i\sqrt{42})\). Their nine symmetric squares sum to zero. Rescaling the residual exterior variables diagonally takes the wedge and contraction to the same null vector in the ordinary bilinear metric, proportional to \(z=e+i e_7\), \(e=(1,1,1,1,1,1,0)/\sqrt6\). This variable change preserves leg parity. Put \(W=\{u\in\mathbb R^6:\sum u_j=0\}\). The conditional one-flavour space is isometric to \(\Lambda W_\mathbb C\) by \(\alpha\mapsto z\wedge\alpha/\sqrt2\). The witness admits repeated collinear momenta. It certifies generic rank by persistence of a minor, and is not a quantum evaluation site. The complementary physical vacuum pair on the two different hard null lines is obtained from the common-line Clifford vacua by the three-plane spin rotations, which leave the 16-dimensional multiplicity space fixed. The generic continuation can retain the prescribed normal charges. [Physical hard Clifford pairs and their charge constructions](../../loop/two-loop-A/work/A0022_two_fixed.py).

## Exact parity projection on the simplex

Let \(S\) mark the sign flips on the first six residual coordinates; the seventh sign is fixed. Write \(J\) for their complement, \(s=|J|\), \(V_J\) for the real zero-sum vectors supported in \(J\), and \(R_S=2P_{V_J}-I\) on \(W\). In exterior degree \(r\) the compressed sign flip is
\[
                   C_S=(s/6)\,\Lambda^r R_S .
\]
For \(s=0\) it is zero. One proof splits \(W\) into the differences supported in \(S\), the differences supported in \(J\), and their one remaining mean-difference direction. The occupied \(e\)-component of the sign and its empty counterpart enter with equal weight. On the first subspace their common reflection is negative, on the second positive, and on the last negative. Their scalar mean is \(s/6\). Independently the replay compares the full exterior matrices in the nonorthogonal difference basis against this formula on all **384 sign and degree cases**.

Thus the unnormalized Gram of the all-positive parity mask on eight flavours is the representation of the finite signed sum
\[
                      \mu=\sum_{S\subsetneq[6]}(s/6)^8 R_S
\]
in \((\Lambda W)^{\otimes8}\). For the all-negative character on the same six slots multiply each summand by \((-1)^{|S|}=\det R_S\). The last residual particle parity follows from total physical parity and the hard pair. Cycling the convention for the underlying one-particle Clifford vacuum between bosonic and fermionic interchanges parity labels on every residual leg. Testing both six-sign characters and both determinant extensions covers the two extremal choices stated above for either hard-pair convention.

Every complex \(O(5)\) representation in these eight factors has an integral highest weight \((a,b)\) with \(0\le b\le a\le8\), together with a determinant extension. This follows by identifying high exterior powers with the determinant twist of the complementary power and adding eight copies of the vector or bivector weights. The Weyl dimension is
\[
 d_{ab}=(2a+3)(2b+1)(a-b+1)(a+b+2)/6 .
\]
I certified full rank on **all 90 possibilities**, including any not actually required. The largest dimension is 2,090.

For reproducibility, the matrix coefficient on a pair of isotropic two-flags \(v,w\) is the Cartan highest-weight coefficient
\[
 (v_1\cdot w_1)^{a-b}
 \det(v_i\cdot w_j)_{i,j=1,2}^{\,b}.
\]
It is obtained by taking \(a-b\) copies of a highest vector and \(b\) of a highest bivector; its orbit spans the irreducible Cartan component. Average the right flags with the six characters of the cyclic permutation of the simplex, which commutes with \(\mu\). At each character evaluate the matrix coefficient of \(\mu\) between sampled left and projected right flags, and compute its modular rank. The sum of these six ranks is bounded above by \(d_{ab}\) in characteristic zero. Equality certifies invertibility. The flags come from reflections of the two Fourier-mode isotropic vectors in the zero-sum six-space. The modular reflection vectors lift to integer zero-sum vectors, and the sixth root lifts in the cyclotomic field; all reflection denominators used are units at the chosen prime. Therefore each nonzero modular minor lifts to a genuine characteristic-zero minor. At 1009 only two determinant-twisted blocks were inconclusive. Both attained full rank at 2017. [Representation calculation](ward_simplex_representations.py), [main ranks](ward-simplex-irreps-1009.json), [two second-prime ranks](ward-simplex-exceptional-2017.json), [independent exterior calculation](ward_simplex_compression.py), [combined certificate](ward-simplex-two-fixed.json).

As in A22, a rank witness on the conserving null locus persists at generic regular momentum tuples at ranks three through seven. Full injectivity restricts to any prescribed normal weight; the primitive itself is only assumed supersymmetric at the classical homogeneous induction step. I tested the newly allowed fixed-gravitino choices with two or eight total gravitini using A22's archived compiled graph counts, keeping its existing lower-allocation ordering. Those two offers do not lower the existing portfolio maximum. The best priced complete measurement here remains approximately \(3.75253\times10^{15}\) worker-seconds, including the Memo 59 upper. The new all-boson/fixed-pair word classes have not yet all been priced. [Cost comparison](simplex_lower_price.py), [per-cell receipt](simplex-lower-price.json).

