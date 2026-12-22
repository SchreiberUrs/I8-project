# The neutral supersymmetry return and the classical detector on the strict plane

20 November 2026. The neutral pair return in the A12 hard lift has a closed form. Its coefficient is exactly the determinant that appears in *every* monomial of the classical eight-form source. This identifies why choosing neutral polarizations to remove the lower return also removes the source, even if arbitrary linear combinations of polarizations are allowed. On the existing 262 fixtures, the obstruction to this method is stronger still. These statements concern the released classical numerator and the lower classical CJS variation. The quantum class remains unmeasured.

## Field-level calculation

Write \(D=\langle e_0,\ldots,e_3\rangle\), \(\omega=f_0\wedge\cdots\wedge f_3\), and let \(\Omega=e_0\wedge\cdots\wedge e_4\) be the physical ghost. A neutral wave has \(u_i=h_i\wedge a_i\), \(B_i=\iota_{a_i}\iota_{h_i}\omega\), \(C_i=B_i\wedge f_4\), \(F_i=h_i\wedge C_i\). Amplitudes and phases multiply the fields in these equations. The flat metric and arbitrary superposition of these neutral waves solve the classical bosonic equations. In particular their mutual stress and \(F_i\wedge F_j\) vanish (Memo 24). Each initial rigid variation is pure gravitino gauge. Use the local supersymmetry parameter
\[
 \epsilon=\Omega+\sum_i\lambda_i e^{h_i x},\qquad
 \lambda_i=\tfrac14\gamma(C_i)\Omega=-2u_i .
\]
Then the entire gravitino variation on this flat neutral background is
\[
 {\cal D}_v\epsilon=2\sum_{i<j}
      d_{ij}\,(v\cdot f_4)\,(h_i+h_j)e^{(h_i+h_j)x},
 \qquad d_{ij}=\omega(h_i,a_i,h_j,a_j).
\]
Here a vector on the right denotes its exterior-degree-one spinor in the five-creation-operator realization.

For the proof, use \(T_v(F)=(\gamma(v)\gamma(F)-3\gamma(\iota_vF))/12\), with \(\gamma(e)\) exterior multiplication and \(\gamma(f)=2\iota_f\). Transversality gives \(\gamma(F_i)\Omega=0\). The term \(h_i\wedge\iota_v C_i\) in \(\iota_vF_i\) also kills \(\Omega\) after Clifford action, since the uncontracted exterior state still contains \(h_i\). Thus \(T_v(F_i)\Omega=-(v\cdot h_i)\lambda_i\), which cancels the single-wave derivative. On \(\lambda_j\in\Lambda^2D\), \(\gamma(C_i)\) and hence \(\gamma(F_i)\) vanish. Of the terms in \(\gamma(\iota_v C_i)\) only \((v\cdot f_4)\gamma(B_i)\) survives. Finally \(\gamma(B_i)u_j=-4d_{ij}\), giving \(T_v(F_i)\lambda_j=2d_{ij}(v\cdot f_4)h_i\). Adding the swapped term proves the result. The spin connection vanishes and the flux term is linear, so this chosen parameter has no higher-degree remainder on the neutral background.

When \(d_{ij}\ne0\), \(q=h_i+h_j\ne0\). The vector-spinor \(f_4\otimes q\) is transverse, annihilated by \(\not q\), and gamma-traceless. Its vector index \(f_4\) is independent of \(q\), so no momentum-\(q\) gravitino gauge parameter cancels it. Statements made pair by pair use independent wave amplitudes, including at coincident frequencies. The full-frame Clifford replay finds respectively 20, 17, 23, 15, 21 nonzero pairs on released fixtures 0, 1, 2, 30, 100. Track A had already established the component identity on all 6,468 supported pairs, with 4,407 nonzero, in NOTE-A-0012-14 and A0012_neutral_merger.py. The coefficient there is minus one eighth in its dual-spinor and charge units. The derivation here uses the exterior-spin normalization of Memos 17–25. All 96 of our independent sample have the predicted coefficient \(+2\).

## An exact condition on polarizations

For \(u_i\ne0\), \(d_{ij}=0\) says the lines \(\mathbb P\langle h_i,a_i\rangle\) and \(\mathbb P\langle h_j,a_j\rangle\) intersect in \(\mathbb P^3\). A set of pairwise-intersecting lines is coplanar or concurrent. Indeed, two distinct intersecting lines determine a plane and an intersection point. A third line outside that plane must go through that point, and any line in the plane that meets this third line must do likewise. All eight active momenta of this spectrum span \(D\), excluding the coplanar case. Thus these polarizations have a common line-intersection point. Taking \(a_i=u\) for the same \(u\in D\) gives such a family, including its polynomial limits. If any wave is zero, the multilinear source reading is already zero.

There is a corresponding linear statement. After quotienting \(a_i\) by \(h_i\) and polarizing the equal-momentum waves, the polarization-polynomial space has dimension \(6^2 3^4=2916\), of multidegree \((2,2,1,1,1,1)\). Let \(I\) in this multidegree consist of sums of Bose-polarized \(d_{ij}Q_{ij}\), with arbitrary multilinear spectator polynomials \(Q_{ij}\). The dimension of \(I\) over the rationals is 2763. Its 153-dimensional annihilator is spanned by evaluations on the common-\(u\) family above. To prove exactness, the sparse multiplication matrices have rank at least 2763 modulo 1009. Point evaluations on \(u=(1,a,b,c)\), with \(a,b,c\ge0\), \(a+b+c\le8\), have rank at least 153 at that same prime and annihilate the entire ideal in characteristic zero. The two lower bounds exhaust the 2916-dimensional space. Prime 1013 reproduces both bounds.

On the 262 released measurements, the combined pair-polynomial evaluation matrix has full row rank 262 at both primes. More sharply, let \(L\) be the released 42-dimensional left kernel of the 419 ordinary binary columns. For **each** of the 15 pairs of distinct momentum species, the evaluations of that one species-pair ideal already have rank 42 after multiplication by \(L\). So even killing all arbitrary spectator-polynomial reads for just one such pair type is incompatible with a nonzero combination of these 262 measurements that kills the 419 columns. The assertion deliberately quantifies over arbitrary spectator polynomials. Physical lower counterterms may be much more constrained.

## Factorization of the positive source

Put \(t_{s;ab}=\omega(h_s,a_s,h_a,h_b)\). The released fourteen lower graphs \(g\) have twelve endpoint labels each. With \(s=(0,1,3,4,5,6)\) and the released weights \(w_g=8z_{0g}-z_{1g}\), the normalized eight-form source is
\[
 80P=\sum_{g,\sigma\in S_8}w_g\,d_{\sigma(2),\sigma(7)}
 \prod_{m=0}^{5}t_{\sigma(s_m);\sigma(g_{2m}),\sigma(g_{2m+1})}.
\]
The sum runs separately over graphs and permutations. This is an identity of polarized polynomials. In particular \(P\in I\), hence *every* functional that annihilates \(I\) annihilates \(P\). The identity also holds for the graph expression with other four-dimensional neutral momenta. A detector can exploit restrictions on the actual lower nine-wave amplitude, but cannot preserve the classical normalization by removing arbitrary raw pair responses in this way.

I reconstructed the graphs from the original public sewn-replay archive, reevaluated all \(14\times262=3668\) individual graph entries against D2, and summed the pair-resolved readings against the released integer covector. Before dividing by 80, 26 of the 28 individual labelled pair sums remain nonzero. The two equal-momentum pairs vanish identically. The total reproduces the released 1,328-digit integer source value, residue 950 modulo 1009. The full integer contributions are in neutral-sewn-factor.json. The decomposition by pair here refers to the explicit displayed polynomial; other decompositions can differ by polynomial relations.

## Next distinction

The compensated lower gravitino carries only \(q=h_i+h_j\). The source graph formula still uses the two separate momenta in its spectator coefficient. The existing positive binary uses the second finite difference \(K(q)-K(h_i)-K(h_j)\) of a one-vector/six-form nine-wave polynomial. Its first term is a natural model for the coupled lower return with momentum \(q\). Determining which of these reduced polynomials can arise from a matched eleven-dimensional lower functional is the next issue. A pointwise factorization of \(P\) by \(d_{ij}\) alone does not settle it.

Replays: neutral_rigid_return.py, neutral_pair_space.py, neutral_pair_projection.py and neutral_sewn_factor.py. Run with Python -B from this folder. The last script takes --save only to regenerate the JSON. The three public input archives used for the polynomial and covector are pinned by SHA-256 in hard_centre.py and neutral_sewn_factor.py (centered-separation 32f7c291., D2 a8e33ba7., original sewn replay 6a1b4a72.). The Clifford replay also pins the geometry, charge implementation and A12 lifted modes. The two-loop class and the lower functional matching condition remain open.

