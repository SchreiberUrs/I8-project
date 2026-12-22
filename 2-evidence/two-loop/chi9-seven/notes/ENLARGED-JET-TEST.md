# An enlarged linear test that avoids choosing a regular lift first

The marked hook chart has the form P32/V^2, with correct physical residues but a nonzero auxiliary principal part. The two low principal jets are polynomial sections on the five-plane. Instead of first finding a particular regularizing contact H32 and then computing a7, one can keep H32 as an unknown in a larger linear system. This is a possible reconstruction route, not a completed membership certificate.

Let C32^(6) be the complete polynomial, homogeneous, Bose- and disconnected-equivariant six-plane Ward contact module in this sector. Use one common jet trivialization of that module and the actual polar source. Require

    j_0(H32) = j_0(P32),
    j_1(H32) = j_1(P32).

Then F20=(P32-H32)/V^2 is regular along this divisor and has the original physical residues. The complete coefficient presentation must also ensure regularity on other charts and at the soft loci, using the scoped extension theorem. A finite collection of generic evaluations does not replace those obligations.

Write V(t)=v1*t+v2*t^2+v3*t^3+..., with v1 nonzero, and d_k=[t^k](P32-H32). After imposing d0=d1=0, the first three coefficients of F20 are

    f0 = d2/v1^2,
    f1 = d3/v1^2 - 2*v2*d2/v1^3,
    f2 = d4/v1^2 - 2*v2*d3/v1^3
         + (3*v2^2/v1^4 - 2*v3/v1^3)*d2.

These are linear in the unknown contact coefficients. Their forbidden angular components can therefore be appended to the first two matching equations. Keep the preliminary higher-angular corrections as variables too, or eliminate them by their certified right inverses in exactly the same coordinate system. The resulting equations are equivalent to the regular-lift/forbidden-jet test when the common module presentation, angular projections, and chart extension have been supplied. A free one-variable subtraction of d0+d1*t does not lie in C32^(6) in general and is not an admissible substitute.

All allowed lower changes must vary P32 and its five jets before this elimination. In particular the eight h6 directions and compatible earlier h4/h5 continuations remain variables. Two solutions of the regularization equations differ by V^2 times a regular weight-20 homogeneous Ward contact; this is exactly the ambiguity that the later contact-image test must retain.

REBUILD-MARKED-TAYLOR-FOUR.py reconstructs orders zero through four on the same explicit conserving transverse curve as MARKED-REGULARIZATION-JETS.json, using exact arithmetic in Q[t]/(t^5). Each determinant input is affine in t, so its polynomial is recovered from degree-plus-one exact determinant evaluations; separate held-out evaluations check the interpolation convention. The first two coefficients of each of the 21 physical channels are checked against the independent tangent calculation. MARKED-TAYLOR-FOUR.json now certifies all five coefficients. All 42 channelwise zeroth/first coefficient comparisons pass; all five summed coefficients are nonzero on this fixture.

The curve has a stated transported tester. Its coefficients alone do not give the full angular projection, the global principal-jet presentation, or a7. The outstanding constructive input is the complete contact-module jet map of C32^(6), together with the same construction in the other three sourced sectors. This enlarged formulation makes the missing linear algebra explicit but does not claim to have solved it.

