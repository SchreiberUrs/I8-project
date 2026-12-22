# All-bosonic data determine a nine-particle supersymmetric contact at generic momentum

21 November 2026, 00:09 UTC. **At nine particles, one prescribed external fermion-parity mask determines the whole parity-even, linearly supersymmetric contact tensor.** In particular one can choose all nine particles bosonic. Each bosonic leg ranges over the physical graviton and three-form. The theorem holds generically on the rank-three momentum stratum and on the higher ranks used in the A22 calibration. The witness is a conserving rank-three tuple on which every proper two- through seven-particle mass is nonzero.

A22 obtained two masks at nine points, separating the even/even and odd/odd sectors of its two-line specialization, and proved the all-bosonic statement through seven. The new result allows a purely bosonic nine-field lower family in the stationary induction. Its use requires a new classical dual and a fresh price for the allowed polarizations. In particular the proof below lets each specified boson vary. It does not transfer a rate that requires two separately fixed hard Clifford vacua. The supersymmetry hypothesis is on the **first homogeneous classical Ward contact** in the induction. Individual quantum vertices need not obey it.

## Three-dimensional momentum and the Ward kernel

Work over the complexification of a nondegenerate three-plane and identify each massless momentum with a symmetric two-spinor \(p_i=\lambda_i\lambda_i^{\mathsf T}\). For nine conserved legs the two rows of \(\lambda\) span a totally isotropic two-plane \(L\subset V=\mathbb C^9\) for the ordinary bilinear dot product. In a three-plane the eleven-dimensional spinor restricts to the two-component momentum spinor times the 16-dimensional multiplicity space. The physical free Ward generators can thus be written as \(\sum_i\lambda_i^\alpha\gamma_{iI}\), \(I=1,\ldots,16\). Pairing these sixteen Clifford generators into eight creation-annihilation pairs gives, on each flavour, exterior multiplication by the two rows and contraction with both rows. Equivalently this follows by realizing each null-leg Clifford quotient by eight fermionic oscillators, with their graded tensor-product signs. Local fermion parity flips the sign of that leg's coordinate in every flavour. Any convention exchanging the two leg chiralities only relabels the masks.

For one flavour the common kernel is
\[
 K=\Lambda^2 L\wedge \Lambda(L^\perp/L).
\]
For the eight flavours it is \(K^{\otimes8}\). This description does not impose an extra transverse-rotation invariance. For an orthonormal real nine-frame \(U_0,\ldots,U_8\), use \(z_1=(U_0+iU_1)/\sqrt2,\ z_2=(U_2+iU_3)/\sqrt2\) and \(L=\langle z_1,z_2\rangle\). In the ordinary positive Hermitian inner product an orthonormal basis of the degree \(r+2\) part of \(K\) is \(z_1\wedge z_2\wedge U_J\), with \(J\subset\{4,\ldots,8\}\) of size \(r\). Its six block dimensions are \(1,5,10,10,5,1\). The Hermitian structure is an auxiliary norm for the finite rank proof.

## A strict inequality for all 256 parity characters

Let \(B\) be the isometric inclusion of \(K\) in \(\Lambda V\). For a coordinate sign matrix \(D\), write \(C_D=B^\dagger(\Lambda D)B\). Use the 256 sign choices on legs one through eight while fixing the ninth sign positive. For any character \(\chi\) the compression of its full physical parity projector is
\[
 (B^{\otimes8})^\dagger P_\chi B^{\otimes8}
   =2^{-8}\left(I+\sum_{D\ne1}\chi(D) C_D^{\otimes8}\right).
\]
Consequently \(\sum_{D\ne1}\|C_D\|^8<1\) proves injectivity for every character at once. The ninth leg's parity is determined on the prescribed total-parity sector.

The saved integer skew matrix \(A\) gives the rational orthogonal frame \(U=(20I+A)^{-1}(20I-A)\). Its first four columns give the two momentum spinors. Omitting both factors \(1/\sqrt2\) just rescales the physical momenta. The exact sums of the three symmetric momentum coordinates vanish. Direct Gaussian-integer determinants check all 492 proper subsets including both orientations of complementary channels. The two spinor rows are independent; the momenta span the three-plane since they are pairwise nonparallel.

For every sign, form all six compressed matrices from Gaussian-integer exterior minors with their exact common denominator. Bound each Hermitian block norm by testing positive definiteness at rational upper and lower endpoints. The replay first rounds the realified matrix to a rational grid of spacing \(10^{-7}\) and charges the full row-sum rounding error. Fraction-free exact Sylvester tests then certify both endpoints. The numerical eigensolver only proposes an endpoint; a bad one would fail the integer test. There are **3,060 positive definite tests**. With the conservative upper entry for each of the 255 signs the result is
\[
 \sum_{D\ne1}\|C_D\|^8
 \ \le\ \frac{96111163288132554120508762834535}
                  {100000000000000000000000000000000}
 \ <\ 1.
\]
The margin proves full column rank on every mask without forming a matrix with \(2^{40}\) columns. Nonvanishing of a minor gives the generic assertion over the complexified kinematics. The rank-three witness has two independent ordinary null directions, so the conserving null equations deform smoothly there to the higher supported ranks. Rational split generic sites are available by the usual rational null parametrization. Restriction to any of the commuting normal-weight sectors in the lower induction preserves injectivity.

[Exact nine-leg certificate](ward-all-boson-nine.json), SHA-256 7664d177cb1276a01a368b59544019df3fa81e8ae9c0ed6a2688eeca6d07228d. [Rational momentum and matrix replay](ward_all_boson_certificate.py), [earlier two-mask argument](../../loop/two-loop-A/outbox/NOTE-A-0022-7.md), [stationary use of parity dictionaries](../../loop/two-loop-A/outbox/NOTE-A-0022-8.md). This enlarges the available lower measurement choices. It gives no value for the matched breaking.

