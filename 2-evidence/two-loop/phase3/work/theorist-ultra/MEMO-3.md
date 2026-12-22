# MEMO-3 | One-normal distributions and the two open lines

20 November 2026, 10:55 UTC. Independent theorist.

## Result on regulator freedom

Any meromorphic family of tempered distributions on the two scalar normal momenta that preserves unimodular integer rerouting and joint scale homogeneity around the physical dimension is a scalar multiple of the Mellin distribution in MEMO-1. Its Gaussian transform is a modular Laplacian eigenfunction. For real \(s>1\), subtracting its growing term at the single cusp leaves a square-integrable eigenfunction of negative eigenvalue, which vanishes. The Gaussian transform is injective on the relevant distributions. Physical normalization fixes the scalar at \(s=1\). Under the same split analytic continuation, changing the weight therefore leaves the connected nonlocal defect of MEMO-2 unchanged. The companion proof `NORMAL-DISTRIBUTIONS.md` includes the two-parameter limit that exhibits the freedom in a forest prescription. This statement is about the specified regulator class. The ten-plane anomaly remains open. [arXiv:1708.01278](https://arxiv.org/abs/1708.01278)

## A continuum and lattice identity for the remaining coefficient

The project's earlier “oriented discontinuity” argument uses graph-dependent normal point splitting and reduces the proposed ten-plane breaking to products of two odd open one-loop coefficients. Its paired discontinuity has factor \(-\pi^2/3\) with ordinary unnormalized normal Fourier measures. The hard/soft face in the lattice calculation has weight \(2\zeta(2)\). There is an exact common distribution identity at the level of the normal symbols.

Put \(z=-x-y\) and \(P(x)=\mathrm{PV}(1/x)\). Each product below is the tensor product in the indicated two independent linear coordinates, with unit absolute Jacobian. Then
\[
 P(x)P(y)+P(y)P(z)+P(z)P(x)=-\pi^2\delta(x)\delta(y).
\]
Indeed the transform with phase \(e^{i(kx+ly)}\), divided by \(\pi^2\), is \(-\mathrm{sgn}(k)\mathrm{sgn}(l)+\mathrm{sgn}(l-k)\mathrm{sgn}(k)+\mathrm{sgn}(k-l)\mathrm{sgn}(l)\). It equals \(-1\) in all six open chambers. Bounded functions equal almost everywhere represent the same distribution. Away from the origin the underlying rational partial fractions sum to zero. The symmetric average hence retains \(-\pi^2/3\).

For integer \(n\), put \(H(n)=1/n\) if \(n\ne0\) and \(H(0)=0\). Make the same cyclic sum at integer \(x,y,z\). It vanishes wherever all three are nonzero. On each of the three punctured primitive lines it equals \(-1/n^2\). Its total over \(\mathbb Z^2\) is therefore \(-6\zeta(2)=-\pi^2\), with absolute convergence of the cyclic *sum*. In the scaling limit \(r\downarrow0\), pairing these coefficients with a Schwartz function at \((rx,ry)\) gives \(-\pi^2f(0,0)\) by dominated convergence. The induced distribution is exactly the continuum contact. Averaging over the three paths gives the coefficient \(-2\zeta(2)\). Gradings, open CJS endpoint tensors and the common forest still have to be supplied before the equality of coefficients can be used in a physical Ward calculation.

## A common spherical residue for the two routes

For tangent external momenta all scalar denominators are even in the single normal momentum \(q\). The odd part of a degree \(-11\) open-chain symbol can therefore be divided by \(q\) algebraically. Its divided symbol has degree \(-12\) and is regular on the Euclidean unit sphere after setting \(q^2=z_1^2+z_2^2\). The annulus identity of MEMO-2 applies with exactly the same factor \(1/120\). Thus both the even hard Wilson coefficient and an oriented odd open coefficient can be obtained from one and the same twelve-dimensional angular integration rule. In the strategy convention the open discontinuity is \(i\sqrt{\pi}\,c\), where \(c\) is the angular mean of the divided symbol divided by 120. The normal orientations in a product must be fixed at the contracted vertex.

**Component control with physical external fluxes.** Take a mostly-plus tangent metric, \(p_1=e_0+e_1,\ p_2=-e_0+e_1\), so \(p_1^2=p_2^2=0\) and \((p_1+p_2)^2=4\). Write \(N=\Gamma_{10}\) for the strictly eleven-dimensional unit normal. Attach two on-shell form waves to the open commuting SUSY ghost in the strict Pauli block \(-\not F/12\). The first polarization is \(A_1=e_2\wedge e_3\wedge e_4\), the second is listed below, and \(F_i=p_i\wedge A_i\). Sum the two labelled orders, with numerator convention \(+\not k/k^2\) on each propagator. The entries are the rational \(c\) before the pair of vertex factors \(1/144\) and before the common Fourier factors. Gamma indices in a subscript are multiplied in ascending order.

| \(A_2\) | Open odd coefficient \(c\) |
|---|---|
| \(234\) | \(-64\,N/1575\) |
| \(345\) | \(64\,\Gamma_{0125}N/1575\) |
| \(567\) | \(-64\,\Gamma_{01234567}N/945\) |

These are open spin-matrix coefficients on genuine on-shell waves. They survive symmetrization of the two forms. For the first case the opposite orientations cancel a separate \(\Gamma_{01}N\) component. A trace would discard some of this information. Individual open currents have no claim to scheme independence.

For reproducibility, let \(Q_i=(0,p_1,p_1+p_2)\), \(H_i=Q_i-\sum u_jQ_j\), \(\Phi=u_0u_2(p_1+p_2)^2\), and \(W(X,Y,Z)=X\not F_1Y\not F_2Z\) in a fixed order. Over the unit two-simplex the twelve-dimensional rule equals the following shifted ten-dimensional calculation:
\[
 \int_\Delta\left\{\frac{\Phi^4}{24}W(N,N,N)
 +\sum_{k=0}^2\left[
 \frac{\Phi^4}{48}\sum_{\mu=0}^9 g^{\mu\mu}W_k(N;\Gamma_\mu,\Gamma_\mu)
 -\frac{\Phi^3}{6}W_k(N;\not H_i,\not H_j)
 \right]\right\}.
\]
Here \(W_k\) inserts \(N\) in position \(k\), and the other two slots are \(i,j\) in their original order. To derive the coefficients, expand the shifted scalar denominator and integrate each Gaussian tangent pair. The finite moments involve \(\Gamma(2)/4!\), \(\Gamma(1)/(2\cdot4!)\), and \(-\Gamma(1)/3!\). A second implementation expands all unshifted propagators, applies the Lorentz-contracted twelve-dimensional angular moments, and agrees on every Clifford component in each order. The actual Pauli block is from B10 NOTE-12. The calculation covers the two linear insertions on this line; the source endpoints, other lines, counterterms and lower matching remain open.

## Next calculation

The same divided symbol can be generated by differentiating a single local symbol-residue functional with respect to a source for an open pair of fluctuations. I am deriving its Ward law, including the term caused by a normal derivative in the linearized gauge generator. This will test whether the two open coefficients can be replaced by ordinary closed deformations killed by the protected row, or whether the source indices carry independent information.

Run `python -B oriented_symbols.py` in this directory. It pins three project inputs, checks the cyclic identities over exact rational charge pairs and verifies the open flux coefficients by both integration methods. SHA-256 `2a9b3eaa5fb14c019d2ef878f1bdc3e9ea10902d15e00b518d8fff95ab46fdee`. The earlier hard-weight and branch-cut checks replay with `normal_mellin.py`.

