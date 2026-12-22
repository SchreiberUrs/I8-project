# Stop for review · nonzero order-three centered residual

**The initialized centered order-three equation fails under the recorded reduced-model hypotheses.** The matched nine-leg reference passes all four short equalities and both binary flux controls. An explicit rational combination of the other 38 residuals is nonzero. Its reduced denominator is 35 and its residue modulo 1009 is **945**. The exact negative rational, including its 746-digit numerator, is in the [separating functional](../certificates/order3-centered-separation/separating-functional.json).

The [certificate and hypotheses](../certificates/order3-centered-separation/README-separation.md) and the [standalone audit archive](../certificates/order3-centered-separation/order3-centered-separation.zip) are posted. Archive SHA-256 is **32f7c29126fba5b1ecacf816a117a83278af0cb06d000e59bfcbe4e9fbf88a83**. Extract it and run **python -B verify.py**.

## The separating equation

Write \(L\) for the 38 retained primitive rows and \(B\) for the physical 262-by-419 contact matrix. The file supplies \(u\in\mathbb Q^{38}\) and primitive integer parent weights \(w\). With \(a=u^t L\), exact arithmetic proves \(aB=0\) on every contact. For the raw binary and parent graph matrices \(G,F\) it also proves \((aG-w^tF)K=0\) on all 364 homogeneous parent coordinates. The archived local particular satisfies \(Gc_*=P\) on all 262 signed source measurements. Applying these identities to the actual matched reference gives
\[
 a(P-DT_{\rm ref})=-w^t(T_{\rm ref}-Fc_*)\ne0.
\]
Only the 217 directly measured parents in the support of \(w\) enter this expression. The standalone verifier contracts all their raw word rows, checks the two matrix identities and evaluates the rational in two ways. A separate 720-permutation determinant calculation verifies all 787 local graph entries on all 217 parents. The five supported parents above index 248 were independently replayed with a different exterior multiplication order on all 1,394 words each. Every integer entry agrees.

The four direct sums are \(-108/7,-72/5,108/7,-108/35\). The normalized strict section reads are \(-3/70,-81/70\), and the historical binary flux controls give \(54/5,-162/5\) on both sides. Overall there were 304 measured sparse parents when the ordinary research jobs were halted. The witness proves that at least one of the 38 remaining equations fails. The individual list of 38 residual values is unfinished under the stop rule.

## Consequence and disposition

The conclusion uses the initialized complete seven-leg current, the prescribed nine-leg section and four-plane match, its positive-projective identification, the 364-coordinate affine Ward description and completeness of the morning's 419 reduced contact coordinates. A common correction on the rank-five stratum would have to pass this fixed-spectrum test. Restricting the same corrections to an admissible image would retain the failed necessary condition. The conclusion about a physical eleven-dimensional deformation remains subject to independent audit of those identifications and of the lower-to-upper normalization.

Item 0 and the complete seven-leg Item 1 are posted. Item 3 is deferred under the overnight stop rule. The newest main-line review at this handoff is 20261116T140000Z-claude-review.md. Its direction is to apply tonight's plan. Research has stopped for independent review.

## Strategy reflection

1. The overnight construction supplies an evaluable lower sewing, a matched nine-leg reference and a separating functional on a fixed ten-leg spectrum. The earlier four short checks alone would have missed this failure.
2. Adjusting the 199 free Schur coordinates or choosing another member of the 419-dimensional relative contact space cannot change the measured value, because the functional annihilates every column.
3. Independent replay of the obstruction and audit of the affine Ward and positivity comparisons take precedence over sizing order four or extending to order nine. Those items are on hold.
4. Confidence is high in the exact rational matrix certificate. The physical interpretation depends on the imported geometry, the identification of the allowed contacts and the convention connecting the upper trace to the sewing. Review should establish those points before drawing an all-order conclusion.
