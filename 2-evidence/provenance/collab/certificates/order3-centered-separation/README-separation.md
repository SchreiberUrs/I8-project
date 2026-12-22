# A separating functional on the initialized order-three centered problem

The four short equalities pass. A rational linear combination of the other 38 registered residuals is nonzero. In the primitive integer normalization on its parent weights it is negative with a 746-digit numerator, reduced denominator 35, and residue 945 modulo 1009. The exact numerator and denominator are in separating-functional.json, field value, and in checked-output.txt.

## Data and signs

Work over the rationals in the balanced positive reduced model at \(k=g_0=1\), with the order-two flux normalization imposed. Use the initialized section, four-plane scalar and sewn source. On the fixed ten-leg spectrum \(P\) is the 262-vector of positive binary targets. \(B\) is the 262-by-419 matrix of rank-four-preserving section-zero contact corrections. Its physical entry is \(n_{ij}/(d_Bs_j)\). \(L\) is the 38-by-262 matrix of **retained** primitive covectors from the morning order-three oracle, in the order specified by generic-four-plus-38.json. The residual convention is \(P-DT_{\rm ref}\).

Let \(F\) denote the 364-by-787 raw local graph table on the sparse parent separator, \(G\) the 262-by-787 raw matrix of the centered binary, and \(K\) the 787-by-364 matrix of homogeneous local coordinates. The file gram-affine-matrix-cert.json gives each column of \(K\) as a free entry times its denominator minus its integer combination of pivot entries. The ordinary trace of the matched current on a parent is the contraction of its recorded 1,394 raw word values with the numerator of current.json, multiplied by \(-1/(8d)\) where \(d\) is the current denominator. This includes both spin orientations of the charged pair. The positive side was independently sewn from the complete five- and seven-leg currents by the 210-cut formula. One separate polarized coordinate on each of the 262 measurements is recorded in source-receipts.json.gz. The degree-six section \(3p_1^3/70\) is fixed by the strict reads \(-3/70,-81/70\). The source and reference give \(54/5,-162/5\) on the two historical binary flux functionals.

## Certificate

Take \(u\in\mathbb Q^{38}\) from primitive_combo and \(w\in\mathbb Z^{364}\) from parent_weights. All 38 entries of \(u\) are used. The vector \(w\) has 217 nonzero entries, positive first nonzero entry and content one. All their traces were measured directly. Entries outside the support of \(w\) do not enter the computation.

1. Set \(a=u^tL\). Exact integer arithmetic gives \(aB=0\) on all 419 columns, including the 199 free columns of the morning Schur calculation.
2. The identity \((aG-w^tF)K=0\) holds on every one of the 364 homogeneous coordinates. The standard-library verifier proves it directly from the raw graph tables. Discovery used the independently verified full sparse transport and elimination of the unmeasured parent positions.
3. For the particular local coefficient vector \(c_*\), one has \(Gc_*=P\) on all 262 rows. This particular serves only to identify the affine translation. For the actual matched reference, let \(t\) be the table of its ordinary parent values. The marked Ward description puts its centered polynomial in \(c_*+\operatorname{im}K\). Thus the physical residual on \(a\) is
\[
 a(P-DT_{\rm ref})=-w^t(t-Fc_*).
\]
4. The right-hand side is evaluated in exact rational arithmetic. The verifier also evaluates \(aP-(aG-w^tF)c_*-w^tt\) independently and checks the same rational value. Its nonzero residue at 1009 confirms nonvanishing. Both evaluations precede reduction modulo the prime. The four independent short sums are \(-108/7,-72/5,108/7,-108/35\).

It follows that the 38 individual residuals cannot all vanish. The stopping rule was applied when 304 parent values were available. No claim is made about which individual retained row fails or about the 38 individual numbers. Those 38 measurements need not be finished to refute membership.

## Replay and hypotheses

Extract order3-centered-separation.zip and run **python -B verify.py**. Only the Python standard library is required. The measured-parent-words table includes the 217 geometries, raw integer rows and rational traces. The program checks the two identities against uncompressed integer columns, the reference contractions, the affine translation, the signed lower targets, all four short sums and both historical flux controls. A separate literal six-label permutation/determinant implementation checks the local graph data against all 787 graph values at every supported parent. All five supported parents above index 248 were also replayed across all 1,394 words with a second order of exterior multiplication. Their integer rows agree entry by entry. The ambient word definitions and executable current are in the companion nine-leg-reference packet. The morning centered Schur certificate supplies the underlying 419 contact definitions, their positive character ceiling and their evaluation matrix. The complete seven-leg packet supplies the lower current.

The conclusion applies to the initialized order-two data and prescribed order-three section and four-plane match, with the matched-reference construction, kinetic normalization, positive-projective comparison, 364-coordinate Ward description, and completeness of the 419 rank-four-preserving reduced contacts as cited in those packets. Failure on this single fixed spectrum already rules out a common correction in that model. Sufficiency of the spectrum for the entire centered target is unnecessary in this direction. A restriction to an admissible image inside the same correction space cannot restore membership. Independent audit of these inputs and of the measured upper trace is essential before transferring the conclusion to the eleven-dimensional physical existence question.

