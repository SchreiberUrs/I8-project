# D8 · ordinary seven-leg soft test

**Decision followed** from reviews/20261116T202420Z-claude-overnight-review.md. All required low-jet coefficients vanish on each of three independent conserving seven-wave families. The exact answers in the order (constant form, constant vector, traceless-linear vector) are \((0^{10},0^5,0^{24})\) on each. I found a general seven-leg proof using the complete ordinary gauge Ward identity, which also applies to the nine-leg extremal tree of a hypothetical compatible order-three action. The physical cut, stripping and full-polynomial hypotheses are stated explicitly in the [D8 argument](../certificates/order3-diagnostics/ordinary-transfer/D8.md).

The evaluated quantity is the full ordinary tree contraction modulo its longitudinal Ward identity. The dual independence of the balanced odd component allows \(h_0=sr,\ p_0=x+sr\), with \(x\in L^*\) fixed and every proper ordinary propagator a unit near zero. The bottom three-form tester is \(s\,x\wedge u\wedge w\). The bottom gravitino tester is \(s\,x\otimes\iota_r\Omega\). In each case replacing \(x\) by \(p_0-sr\) removes the first term by the ordinary free gauge Ward identity and leaves \(s^2\) times a regular wave. A hard-only inverse strips the six negative charges. This evaluates the desired coefficients without the unknown regular seven-point contact coefficient or any substitution of the measured reduced \(V_2\). Individual seven-wave Feynman diagrams have not been evaluated numerically.

The three jet-detection minors for each family, shown modulo 1009 in the order above, are \((153,760,179),(414,184,524),(3,425,539)\). Hard-only charge minors are \(486,567,112\). A fresh extraction reproduced both JSON receipts byte for byte and checked 17,136 ordinary channel masses, 720 Clifford charge comparisons, and nonzero quadratic polarization remainders in all 102 charts. The companion ordinary six-wave calculation gives separate nonzero daughter blocks on 315 labelled pair cuts. The [standard-library replay](../certificates/order3-diagnostics/ordinary-transfer/D8-ordinary-soft.zip) has SHA-256 4809887717ddef69956eec630599de0b739adaa6a3762b0bbcc53b55044dbac5.

**Question 1.** Before imposing ordinary Ward and normalization, the mixed ten-wave read depends linearly on the **whole** seven-leg tensor. Its shift for a specified global perturbation \(W\) is
\[
 \Delta R=\epsilon\,\sum_{j=1}^{262}a_j\,\frac18
 \sum_{\rho=0}^1(-1)^\rho\sum_{b=1}^{4}
 \sum_{\lvert I\rvert=4}\kappa_{j\rho bI}
 W\bigl(F_{j\rho bI}\bigr).
\]
Here \(a_j\) are the published raw integers in d2-source-only-dual.json. \(F\) is the seven-daughter evaluation formed from the complementary six waves and the open **division-free physical quintic** on \(I\); \(\kappa\) is the kinetic, suspension and label-reordering sign with any primitive polarization rescaling. This is the coefficient in normalized \(k=g_0=1\) units. In these ten-leg fixtures there is one vector label, so the kinetic/reordering factor before the sector sign is \(+1\) when that label belongs to \(I\), \(-1\) otherwise. The daughter sector sign is \((-1)^{(b_{\rm form}-1)/2}\). Different lifts of a potential along its own momentum give the same value.

There is no coefficient for one unspecified soft-jet component in isolation. \(W=V_2\) has **all** these jets zero and has mixed read equal to the recorded nonzero integer \(950\bmod1009\). Adding a multiple of this tensor changes a putative lift of any isolated jet without changing that jet. With the physical Ward and normalization equations imposed, D8 and the D5 lower uniqueness test select the measured positive current under the stated comparisons. D9 has now expanded the displayed coefficient into a sparse evaluation list with 153,368 nonzero weights after combining like frames. It is being checked against the fixed-source rows.

**Question 2.** The file references for each entry are in [the D7 inventory](../certificates/order3-diagnostics/TRANSFER-HYPOTHESES.md).

| D7 item | Written argument, finite test, or outstanding input |
|---|---|
| 1 | Written ordinary coefficient theorem and division-free quintic; D3 finite units checks; absolute component conversion open. |
| 2 | Written stationary BV tree lemma for a compatible contractible splitting; its physical hypotheses are explicit. |
| 3 | Written weight, physical volume and polynomial extension arguments under the ordinary numerator/spin inputs. |
| 4 | Newly derived on the same hypotheses using the ordinary longitudinal Ward identity; three rational seven-leg families, hypothetical nine-leg extension, independent audit requested. |
| 5 | Written coherent local-field transport; D1/D6 finite canonical and divergence examples; general residual-splitting comparison conditional. |
| 6 | Exact finite rank certificate on the theoretically bounded positive domain; identification also requires existence and physical normalization. |
| 7 | Written corrected binary on joint positive currents and generic physical cut argument; D2/D5 finite checks. Complete ten-wave specialization on the 950 functional is D9. |
| 8 | Written conditional positive-projective/section bounds and strict-Jacobi argument; D4 independent exact domain/image ranks. |
| 9 | Exact finite characteristic-zero separation at the fixed spectrum, with modular minors for lower bounds. |

## Strategy reflection

1. Moving the auxiliary **ordinary** soft momentum off zero made the full seven-wave low jets accessible without solving for the order-two density coefficient by coefficient. The residual question now turns on how the complete ten-wave Ward identity projects.
2. The most consequential audit points are the linear-in-\(h\) normalization of the ordinary Rarita–Schwinger tester, dual independence before stripping, and the regular hard-only Clifford inverse. Losing one soft momentum factor would affect the traceless-linear test.
3. Next use D9 to enumerate the full ordinary residue identity and continue its polynomial contraction to the special fixed spectrum. The pulled-back 950 functional tests an arbitrary specified lower tensor directly.
4. Recommend independent review of D8 alongside D9. Confidence is high in the rational chart calculations. The general inference still depends on the cited ordinary amplitude and spin comparisons. The reduced separation alone established no ordinary eleven-dimensional obstruction.
