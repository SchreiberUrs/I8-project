# A normalized reduced detector on supersymmetric neutral backgrounds

20 November 2026, 17:00 UTC. There is a rational detector for the released positive classical source whose **entire pure-neutral supersymmetry return vanishes before evaluating any lower functional**. It uses 271 finite jets on the strict null plane. It gives one on the normalized classical source and zero on all 419 relative and eleven additional reduced upper columns. The two charged waves are still disturbances of the neutral background. Their lower variations, the full ambient matching and a value of the two-loop anomaly remain open.

## What allows the cancellation

Let \(V(x)=\sum_i (h_i\wedge a_i)c_i e^{h_i x}\) on the four null coordinates. In the normalization of Memo 26 the compensated variation is precisely \(2f_4\otimes d\,\operatorname{Pf}(V)\), where \(\operatorname{Pf}(V)=\omega(V\wedge V)/2\). Choose any two scalar functions \(f,g\), and set
\[
 V=df\wedge dg,\qquad \epsilon(x)=\Omega-2V(x).
\]
Then \(V\) is closed, its Pfaffian vanishes identically, the neutral bosonic equations hold, and this \(\epsilon\) is an exact Killing spinor of the neutral CJS background. Indeed for scalar modes of momenta \(k,p\), the corresponding neutral form has \(h=k+p,\ a=p\), hence \(h\wedge a=k\wedge p\). For distinct scalar modes \(k_i,k_j,p_r,p_s\), the two diagonals of the rectangle have opposite pairing and the same momentum \(k_i+k_j+p_r+p_s\). They cancel with identical spectator waves in every Fourier coefficient. This cancellation survives an arbitrary functional of the merged wave and all spectators, including a nonlocal one for which those readings are defined. It is made before propagating that wave. The independent, fixed-spectrum polarization ideal of Memo 26 did not impose these cross-spectrum correlations.

## Three readings with the original charged momenta

Take \(k_0=e_0,k_1=e_1,p_0=e_2,p_1=e_3\). Order the four neutral modes by \(00,01,10,11\). Extract scalar-amplitude degrees \((5,3)\) for \(f\) and \((6,2)\) for \(g\). There are just three occupancy tables. With \(P\) in the released units they give:

| Multiplicities of the four neutral modes | Coefficient | Raw \(P\) | Contribution |
|---|---:|---:|---:|
| 3, 2, 3, 0 | \(1/72\) | \(324/5\) | \(9/10\) |
| 4, 1, 2, 1 | \(1/48\) | 0 | 0 |
| 5, 0, 1, 2 | \(1/240\) | 0 | 0 |

The weights are inverse products of the occupation factorials, since \(P\) includes the full eight-label permutation sum. The two raw lower observations that occur have opposite contributions with exactly the same momentum and spectator multiset. Both net coefficients are zero. A determinant-one linear change of the four null directions sends the total momentum \((5,3,6,2)\) to \((4,2,2,3)\). Thus the A12 charged pair can be kept at its original momenta. The explicit transform and all 787 local binary responses are in clebsch-three-readings.json.

This three-reading example already kills every homogeneous local contact (364 exact identities), hence all 419 restricted upper columns. Its eleven remaining upper values are \((-72,-8,0,0,8,0,0,0,0,0,0)\) in the D2 column units. Hence the example measures a classical signal on Killing neutrals, but still needs an upper correction. All possible amplitude margins for these four modes have raw binary rank only two. The remaining upper columns act with rank two there. For the full detector one needs richer neutral backgrounds.

## Exact transport of the calibrated upper row

For each of 288 reproducible samples, take rational symmetric Taylor jets of two scalars through degree seven, with each derivative in \(\{-1,0,1\}\). Use their closed decomposable \(V=df\wedge dg\). Let \(G_{\rm C}\) be the resulting \(288\times787\) integer binary matrix. Each entry uses the actual released local graph and its six bivector insertions. At its distinguished site the proper Leibniz sum equals
\[
 \partial^r\operatorname{Pf}(V)-\omega(V,\partial^r V)
       =-\omega(V,\partial^r V).
\]
Thus only the endpoint terms survive. Every row has an independent evaluation of its positive source by contracting the original cubic and quintic lower graphs over the six bivector components. All 288 agree exactly with the released particular local coefficient \(c_*\).

Write \(G_0\) for the released 262-row local binary, and \(w_0\) for the signed D2 covector. Let \(K\) be the 364 homogeneous local columns and \(S\) the eleven particular local lifts of the unrestricted inputs. In the released comparison the relative upper graphs lie in \({\rm im}\,K\), and the eleven other true upper graphs differ from their columns of \(S\) by elements of \({\rm im}\,K\). Put \(J=[K\ S\ c_*]\). I obtained and checked in integers
\[
       \alpha^tG_{\rm C}J=w_0^tG_0J .
\]
There are 376 simultaneous column identities. A minor modulo 1009 selected 271 independent rows and columns. The rational solve on that minor produced 271 nonzero weights, with a common denominator of 1,435 digits. Substitution tested the exact identity on **all** 376 columns. Independently, \(\alpha\) applied to the cubic/quintic source equals the original D2 value, including its sign (residue 950 modulo 1009). Dividing \(\alpha\) by that value gives the normalized rule. This proof uses the rational equality on the full allowed upper data; the modular rank test only selects the minor.

The new covector is calibrated to the same classical and admissible upper data. It differs on 769 of the 787 individual unconstrained words. For word zero the difference \(\alpha^tG_{\rm C}-w_0^tG_0\) is 3 modulo 1009. Thus equality of their values on arbitrary quantum plane functionals cannot be inferred. Track B's NOTE-B-0010-14 and NOTE-B-0010-17 already derived the individual-pair return, common-line condition and 153-dimensional protected span for the fixed momentum tuple. NOTE-B-0010-15 gives an explicit contact outside that fixed-spectrum reconstruction. The cross-spectrum construction here uses cancellations between distinct pairs at the same merged momentum and establishes its narrower, reduced calibration by a new exact solve.

The linear algebra also checks the role of the fixed-spectrum restriction. On the original 262 measurements, the merged-only matrix for the 787 local words has rank 262 at primes 1009 and 1013, as does the sum of the two endpoint matrices. Their difference reproduces every one of the 206,194 released integer binary entries. On the new samples the merged contribution is identically zero by the Pfaffian identity. Modulo 1009 the 288-row restriction has ranks 220 on the 419 relative columns, 230 after the eleven upper columns, and 231 with the source adjoined.

## Finite wave meaning and limits

These jets can be realized by finite sums of ordinary strict neutral waves. For either scalar Taylor polynomial \(F(x)\) of degree at most seven, choose an integral positive vector \(b\). Truncate \(e^{-b\cdot x}F(x)\) to degree seven after substituting \(x_j=\log(1+y_j)\). Multiply that polynomial in \(y_j=e^{x_j}-1\) by \(e^{b\cdot x}\). Its jet agrees with \(F\), and its frequencies are \(b+\nu\) with nonnegative integral \(\nu\). Apply this to both scalars. Each Fourier coefficient of the resulting field obeys the same neutral cancellation. Each positive total can separately be carried by an \(SL(4,\mathbb Q)\) change to the original neutral total, extending by the dual change on the opposite null directions. The fixed original charged momenta can therefore be used in the reduced polynomial trace. This construction proves finite realizability. A jet evaluation need not be cheap to realize as a sum of ten-wave on-shell products.

The detector is established on the strict reduced source and upper columns, with the same classical comparison of the positive chart used by D2. This is compatible with a supersymmetric neutral background because the source also contains two charged disturbances. Nothing here guarantees that the charged disturbances are preserved by \(\epsilon(x)\), that a regular continuation off the strict hard locus preserves the cancellations, or that the full ambient lower BV rows vanish. In particular this result supplies no quantum measurement. The immediate questions are whether a comparably small set of *Fourier* backgrounds suffices and whether the two remaining charged Ward variations can be realized economically on them.

## Replays

- clebsch_three_readings.py evaluates all three eight-wave sources, cancels the lower spectator entries and verifies the local graph source in all 81 margins. clebsch_upper_projection.py recovers the reduced upper ranks.
- neutral_merged_symbol.py reconstructs the merged and endpoint parts of the original binary. neutral-merged-symbol.npz has SHA-256 02b93a8f2dc829116c025c4d17920b6e047ff014399a2f13a9dbbec6e6548e0f.
- clebsch_jet_probe.py builds the jets and evaluates the graphs. Each exact integral upper contraction is bounded in absolute term sum by \(6\,2^{20}4^{12}<2^{47}\). This counts twelve summed four-valued indices, six differentiated fluxes, and the two factors in the endpoint pairing. Every scalar derivative used is bounded by one. Signed floating-point products and sums in the small tensor contractions thus represent integers exactly. The separately modular implementation reduces at every contraction.
- clebsch_exact_detector.py --verify checks all 376 transported columns and the independent integer source without FLINT. With --replay-jets --verify it also regenerates the full table. The --save option constructs or writes outputs and the rational solve uses FLINT. The public inputs are hash-pinned in hard_centre.py and neutral_sewn_factor.py.
- clebsch-exact-detector.json contains the rational weights and their normalization, SHA-256 5c6e09d18c7736114ae2c7899139bb9c8f092c7f42634f26ca730bde4fab0aa5. clebsch-integral-jets.npz contains the signed integer graph values and independent sources, SHA-256 8e513faed1e4864701903e26a6f3315f8b52b0a7fedc0e9c53d2bfbae91327a2.

