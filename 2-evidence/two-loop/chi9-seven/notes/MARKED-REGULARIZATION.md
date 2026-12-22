# A constructive regularization problem for the marked hook chart

The archived marked-minor construction supplies a different candidate from the zero-boundary Ward-line sum. It is Ward-closed off cut, Bose covariant, and has the correct physical pair residues in the (2,1,1) sector. Its only auxiliary divisor in the canonical equivariant presentation is the oriented six-volume V, to power two. The complete sector follows from the primitive extremal read by constant flavour operations. The other sourced sectors still need their own common presentation.

`REBUILD-MARKED-CHART.py` reconstructs this formula over Q. `CHECK-MARKED-SEWING.py` compares it with complete physical sextic Fock sewing on cuts 0 and 7, obtaining equality over Q. At a fresh conserved five-plane fixture, all 56 physical masses are units, its summed V^(-2) coefficient is nonzero, and the power-two Bose Ward line has a nonzero first volume derivative. Thus the chosen chart has a genuine double pole on the fixed-six-plane shell. This confirms a limitation of this chart, not a failure of the archived regular-lift existence theorem.

## The principal part is an explicit polynomial

On the five-plane choose common chiral little frames m=O^t p, with O=diag(J2,J2). Let M have rows given by the six independent components of the seven anti-momentum bivectors. For each leg i, the adjugate reference is

    r_i = adj(M_[0..5]) (7 e_i - 1).

At rank five its vector of skew coordinates is beta_i times O. The beta_i are polynomial cofactors; no momentum pairing is divided out. For a pair (i,j), write s_ij for its physical mass. The cleared endpoint matrix in the marked formula satisfies the exact identity

    K6_ij = s_ij diag(-beta_i J2, beta_j J2).

The marked numerator is quadratic in K6. Consequently its pair contribution divided by s_ij is still polynomial on this five-plane. If C_ij(K,K) denotes the marked quadratic polynomial, including its constant normalization, the complete leading coefficient is

    P0 = sum_(i<j) s_ij C_ij(Kred_ij,Kred_ij).

`REBUILD-MARKED-PRINCIPAL-POLYNOMIAL.py` gives this formula as executable exact arithmetic and checks all 21 endpoint identities. This is stronger than retaining a rational value at a generic point: the displayed expression has no physical channel denominators. It remains a five-plane restriction in common little frames, not an automatically enhanced six-plane contact.

For a conserving transverse curve, let a dot denote its derivative, including the transported tester rows. Holding Kred fixed when differentiating the other marked factors gives

    P1 = sum_(i<j) [s_ij dot(C_ij)(Kred,Kred)
                   + C_ij(Kred,dot(K6)) + C_ij(dot(K6),Kred)
                   - dot(s_ij) C_ij(Kred,Kred)].

This also has no physical mass division. `REBUILD-MARKED-REGULARIZATION-JETS.py` evaluates the two polynomial jet formulas with separate geometry and endpoint tangent labels and checks the result against direct differentiation of one full channel. The curve is a stated common trivialization. After matching P0 as a section, matching its derivative is the first normal-jet condition; a single evaluated curve is not a global matching certificate.

## What remains to turn this into the required lift

Write the local chart as F_chart=P32/V^2. Its physical poles are the required sewn poles. A regular fixed-six-plane homogeneous Ward contact H32 satisfying

    Q H32 = 0,       H32 = P32 mod V^2

would give F_reg=(P32-H32)/V^2, with the same physical residues and no volume pole. Here the congruence is in the physical polynomial coefficient module, using the two regular principal jets just described. This is a six-plane homogeneous contact-lifting problem at weight 32; it is not the eleven-dimensional K32 map of CHI9 (13). The archived existence theorem implies such a correction exists in the proper complete module, but does not serialize it or its contact/jet matrix.

Different permissible H32 corrections differ by V^2 times a homogeneous regular weight-20 six-plane contact. Hence the eventual regular source jet changes by the contact image J7, as it should. To compute that class one must actually lift the principal jets, or eliminate the H32 variables in a complete common presentation. Taking the finite part of the one-variable Laurent series does not supply this lift or establish locality, covariance, and compatibility on other charts.

The eight sextic changes must change P32 and its principal jets at the same time. Earlier compatible seeds and their intermediate fills remain in L6. Neither the nonzero chart pole nor the nonzero outer-polynomial relation is a separator for [J7 U7].

## Completed common-curve five-jet input

MARKED-TAYLOR-FOUR.json now contains the marked numerator coefficients P0,...,P4 on the same transverse curve. All 42 channelwise low-order comparisons with the separate tangent implementation pass. All five summed coefficients are nonzero. This supports the enlarged contact test in ENLARGED-JET-TEST.md; it does not remove the need for the global six-plane contact-jet map.
