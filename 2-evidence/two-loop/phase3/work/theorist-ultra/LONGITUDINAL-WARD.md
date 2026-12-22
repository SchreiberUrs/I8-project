# The gauge channel on a mixed-frame Rarita line

For external polarizations that do not fit a common bottom frame, a pure physical spinor does not, in general, reconstruct the unprojected first-normal numerator. Here are an exact mixed-frame physical derivative and a separate explicit nonzero longitudinal source. The latter channel is completely controlled by the ordinary commuting-spinor ghost transfer on a flux background.

## A physical first derivative in different frames

On the unrestricted chart of Memo 16, independently shear any of the five three-form inputs upwards, and shear either upper endpoint triple downwards in its own screen. Use the null screen covectors \(f'_i=f_i-(a_i/a_0)f_0,\ i=1,\ldots,4\) at strict momentum \(a\). They pair to the identity with the four upper screen vectors and annihilate \(a\). At a regular cut transport the rotated external states by the even leaf shears, and the endpoints by the null rotations of Memo 16. The tangent vectors in the rotated endpoint triple lie in \(\ker f_0\cap a^\perp\), and are perpendicular to \(n\). Their first transport correction is zero, including for the added screen covectors. Thus for these testers the signed derivative is also the unprojected affine derivative at fixed data.

Write \(G\) for the Gaussian overlap in Memo 16, retaining the lower rotations on the two end slots as well. If the upper matrices are \(B_i\) and the lower ones are \(D_L,D_R\), the full cut reading along the smoothing is
\[
 t\,b(x)\,G(t^2B_i,t^{-2}D_L,t^{-2}D_R).
\]
The powers follow by conjugating the two kinds of shear by the longitudinal boost. The expression in \(z=t^2\) after dividing by \(t\) is a Laurent polynomial because the three-form polarizations are finite exterior products. The original conserved field numerator is analytic at zero; therefore its negative Laurent powers vanish. Its constant coefficient is the required slope. Its positive degree is at most three times the number of rotated leaves. Ordinary rational interpolation suffices.

At the Memo 11 interior point, with lower rotations on both end triples and three distinct nonzero leaf placements as in mixed_frame_normal.py, the unit-recoil reading is \(-124131851/28812\). Its actual first-normal coefficient is \(451961/108045\). A separate affine, dual-number evaluation of the ordinary \(C,h\) CJS vertices gives exactly the same slope and a vanishing strict constant. In a smaller mixed-frame example both methods give \(241/12005\). This computes the physical read outside the common-bottom hypothesis without assigning a normal derivative to a fixed-external point-valued cut.

## A nonphysical first derivative, and its closed form

Let \(L,R\) be the left and right null momenta of one ordinary Pauli cubic, \(F=(R-L)\wedge C\) its external on-shell flux, and \(\slashed R\eta=0\). In the gauges and signed units of Memo 11,
\[
 -\tfrac14 D(L)U(F)(R_\mu\eta)
       =\tfrac1{12}L_\mu\,\slashed L\gamma(F)\eta .
\]
Thus gauge waves propagate into gauge waves. The induced spinor transfer is precisely a Dirac numerator followed by the gamma-trace flux insertion.

For the derivation use the linearized SUSY gauge identity of the quadratic Rarita operator on the on-shell form background. In these momentum orientations it relates \(-U(F)(R\eta)/4\) to \(K_0(L)T(F)\eta\), where \(K_0\) is the ungauge-fixed free operator and \(T_\mu(F)\) the ordinary linear flux transformation. The possible mixed Euler term vanishes by the external field equation. If \(A=1-\gamma_\mu\gamma^\nu/2\), the gauge-fixed symbol is \(A\slashed L A=K_0(L)-9\gamma_\mu\slashed L\gamma^\nu/4\). On a null momentum its numerator \(D\) satisfies \(DK_0=-L_\mu\slashed L\gamma^\nu\). This follows from \(A^{-1}\gamma_\mu=-2\gamma_\mu/9\) and the Clifford anticommutator. Finally \(\gamma^\mu T_\mu=(11/12-4/4)\gamma(F)=-\gamma(F)/12\). Substitution gives the displayed sign and factor. For the incoming covariant source \(J_\mu=R_\mu\chi\), the first pole yields \(D(R)J=(7/9)R_\mu\slashed R\chi\). The one-step identity therefore iterates without any intermediate vector-spinor state sums.

Take the mixed flux fixture of Memo 4, the spinor \(\chi=e_2\), and read the \(e_0\)-vector component and \(e_0e_1\)-spinor coordinate at the left. Include the right momentum marking in \(J_\mu=p_{R,\mu}\chi\). The entire incoming field is pure gauge at every regular cut, so the physical transfer on this source is zero. Its *raw* marked first-normal coefficient at the rational interior point is nevertheless
\[
 \left(-{20\over21}\right){7\over9}\,{1\over12^5}
 \left(-{491520\over16807}\right)
 =\frac{3200}{36756909}.
\]
The first factor is the tangent \(e_0\) component of the left momentum. Its own normal derivative in this coordinate is zero. The last factor is the independently verified open ghost read of Memo 4. Direct differentiation of the six full vector-spinor propagators, including the marking on the input, gives the same fraction. The gauge-channel formula also passes 320 exact component tests using both signed smoothings, five placements and all 32 input spinors.

mixed_frame_normal.py has SHA-256 3ff5f828eb18f851a10a5798190ffc988862e953d621ed22d282a053c50a41da. longitudinal_rarita.py has SHA-256 16e3483a94fd6bc964e16816612ebe053053a1053b3e5d03fa438cb6ad3e021f. Run Python with bytecode caching disabled.

The example isolates a piece missed by sewing physical states alone and gives its much smaller exact ghost formula. Whether it cancels in the complete crossed source graph is a separate problem: a longitudinal external source here is an open tensor test, not a physical observable. The corresponding maps involving nonconserved incoming sources and the rest of the ghost/source complex remain to be computed.

