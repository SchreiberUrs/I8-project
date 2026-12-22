# Nine is the maximum uniform Killing count for the normalized Clebsch Fourier test

20 November 2026, UTC. In the finite nonzero-frequency Clebsch class, a strict normalized detector can be supported entirely on backgrounds admitting at least nine independent formal Killing seeds. It cannot be supported entirely on backgrounds admitting ten. Here independence is independence of the constant seed spinors in the common neutral-amplitude expansion. The spectra, the seeds and the kind of extra symmetry may vary from reading to reading. The proof uses **one and the same rational source-column relation** on every excluded family; separate failures of normalization would be insufficient. The statement concerns the released scalar projection and this class of neutral backgrounds.

## The complete first-order seed test

For a nonzero Fourier coefficient write \(V_h=h\wedge a\), \(U=\langle h,a\rangle\subset D\), \(J=\iota_a\iota_h\omega^*\). Split a seed as \(u+e_4\wedge v\), with both entries in \(\Lambda D\). Its vector-spinor flux must be a gradient at each \(h\) if it is to admit any formal completion. The necessary and sufficient first-order conditions are
\[
 h\wedge\iota_J u=0,\qquad
 h\wedge\iota_\alpha v=0\quad\hbox{for every }\alpha\in U^\perp .
\]
Here \(U^\perp\) means the annihilator in \(D^*\). Constancy at this order further requires \(\iota_Jv=0\). One derivation uses the spectator-vector component of the flux equation, which forces the Clifford-slash flux to vanish. The \(f_4\) vector component then gives the horizontal condition, while the remaining lower vector components give the second one. The upper vector component is a multiple of \(h\). An independent exact check suffices on \(h=e_0,a=e_1\), since \(SL_4\) acts transitively on linearly independent ordered pairs. There the unreduced constant test allows precisely 22 coordinate masks and the gradient test 24. The complete Clifford kernel of each equals the proposed coordinate subspace, including the absence of cancellations between forbidden masks. [Canonical Clifford replay](clebsch_seed_classification.py)

The eight universal seeds are \(u\) of degrees zero, one and four, and \(v\) of degrees zero and four. The other homogeneous components have the following consequences.

- A horizontal degree-two \(u\) requires \(J_h(u)=0\) on every mode. Two independent such seeds give the pencil of Memo 44.
- A horizontal \(u=\iota_\zeta\omega\) of degree three requires \(\zeta(h)=0\) on every nonzero mode, since \(\iota_Ju\) is proportional to \(\iota_\zeta(h\wedge a)\). A partner \(v=\iota_\zeta\omega\) of degree three requires exactly the same momentum condition by the second equation above.
- A nonzero degree-one \(v\) belongs to every \(U\). All Fourier two-forms then share a common factor, so their pairings in the raw binary and source vanish.
- For degree-two \(v\), project to \(D/\langle h\rangle\). Its contractions with the annihilator of \(U/\langle h\rangle\) vanish, so its projection belongs to the second exterior power of a line and is zero. Thus \(v\in h\wedge D\) for each mode. A fixed nonzero \(v\) forces all momenta into its two-plane.

It remains to control the entire locus of momentum rank at most three, including mixtures with the two-horizontal-spinor locus.

## A single relation on the translation-invariant locus

Choose a missing momentum direction, writing the coordinates as \((y_0,y_1,y_2,z)\). The neutral two-form is independent of \(z\). Its closed \(dz\) component is \(dF(y)\), up to sign. Decomposability makes the remaining horizontal two-form divisible by \(dF\). Its closure then gives, locally on regular level sets of \(F\),
\[
                  V=dF(y)\wedge(dz+dG(y)).
\]
If the \(dz\) component vanishes identically, the four-form pairings already vanish. The regular identity extends across singular points by formal translation.

The seven four-determinants of a nonzero term each require one \(z\) index. Hence there are eight \(F\) factors and a single \(G\) factor. At each of the six internal binary sites the neutral derivative has its dual indices contracted with horizontal momenta, forcing that site to use \(dF\wedge dz\). The only \(G\) is at the paired endpoint. For an order-\(r\) endpoint, zero derivatives on \(G\) cancel between its two terms; all \(r\) on \(G\) gives two copies of \(dF\) and vanishes. Enumerating the splits between the two differentiated factors leaves twelve possible derivative profiles for the binary. In the separately sewn cubic–quintic source, the mixed slot can be either of the two roots. Including its profiles gives seventeen in total after removing a linear part of \(G\) by an ambient determinant-one shear of \(z\).

On the dense open set with nondegenerate \(F''\) and nonisotropic \(dF\), choose complex horizontal coordinates in which the Hessian has only \(F_{01}=F_{10}=F_{22}=1\) and \(dF=dy_2\). One may scale \(F\) to set the gradient length after fixing the Hessian; all the polynomials are homogeneous of degree eight in \(F\). The residual torus gives opposite weights to the first two coordinates. Enumerating monomials in higher jets within the seventeen profiles, linear in the marked \(G\), leaves **2,162** torus-weight-zero monomials. The support-block Vandermonde construction of Memo 44 gives 2,162 unisolvent evaluations, all rational. The same 528 raw coefficients and source factor from Memo 44 satisfy the relation at *every* site with the independent cubic–quintic source. Polynomial continuation extends it to the whole horizontal jet locus. The previous 42 auxiliary row identities are unchanged.

[Profile and character calculation](rank_three_profile.py), [unisolvent construction](rank_three_unisolvent.py) and [full integer verification](rank_three_certificate.py). The [receipt](rank-three-unisolvent-certificate.json) has SHA-256 12a0125d2c8012ebba55d5c5d574ef5b552efb80a0d076a7cfaaef0da4c285c7. Its raw integer row stream is 76ccd768ae338f3c98bbcccad8e0e071e382577ba1a30d16710d3daf99b82c42. A separate 384-jet sample has raw rank 38 and projected comparison rank nine modulo 1009; the general proof uses the unisolvent calculation.

## Consequence

If ten independent seeds survive, then either the modes have momentum rank at most three, the raw pairings vanish, or at least two horizontal bivectors annihilate the field. All three satisfy the *same* relation expressing the source column by the comparison columns. It persists under rational linear combinations and marked Fourier coefficient extraction within these families. Thus the detector cannot gain a tenth uniform formal Killing parameter. Memos 42–43 attain nine. This establishes the symmetry limit for this detector construction without assuming any value for the quantum breaking.
