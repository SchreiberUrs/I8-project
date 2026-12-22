# MEMO-2 | The one-normal Mellin defect has a physical cut

20 November 2026, 10:41 UTC. Independent calculation. The uncorrected ten-plane prescription in MEMO-1 fails even on a connected, absolutely convergent graph. The missing term has a two-particle branch cut. At the four-graviton level the candidate hard subgraph gives the already known ten-dimensional \(D^4R^4\) insertion. The calculation below locates this insertion directly from the large-spacing endpoint of the uncompactified normal-momentum test. Matching the entire BV curvature is open.

## A connected example with its entire momentum dependence

Use Euclidean \(P\) tangent to the ten-plane. On two lines of a theta graph take powers 3,3 and mass \(a>0\), with momenta \(k,k+l\). Split the third line into propagators with momenta \(l,l+P\), powers 3,3 and mass \(b>0\). The original eleven-dimensional integral and every one-loop subintegral converge. Use unnormalized Lebesgue measures throughout this example. Write \(x,y\) for the normal components of \(k,l\), respectively. The integral of the first two propagators over the ten components of \(k\) is
\[
 H(x,y;l)=\frac{\pi^5}{4}\int_0^1
  \frac{u^2(1-u)^2\,du}
  {a^2+u x^2+(1-u)(x+y)^2+u(1-u)l^2},
\]
where \(l\) on the right is tangent. Set \(K=\pi^5/120\). On the axis \(y=0\), \(x^2 H\to K\) as \(|x|\to\infty\) at fixed \(l\). The integral of the two cold propagators at \(y=0\) is
\[
 J(P)=\frac{\pi^5}{4}\int_0^1
      \frac{v^2(1-v)^2\,dv}{b^2+v(1-v)P^2}.
\]
Thus the coefficient of \(r^{-2}\) from the lattice line \((m,0)\), summed over \(m\ne0\), is \(2\zeta(2)K J(P)\).

**No other line contributes to this coefficient.** Dropping \(l^2\) and bounding the two remaining quadratic terms below by \(\min(u,1-u)[x^2+(x+y)^2]\) gives \(H\le C/[a^2+x^2+(x+y)^2]\). The integral of the cold product is bounded by \(K/(b^2+y^2)\). The contribution from \(y=rn\ne0\) is therefore at most \(C'r^{-4}\sum_{n\ne0,m} [n^2(m^2+(m+n)^2)]^{-1}\). The inner sum without \(n^{-2}\) is \(O(1/|n|)\). On the axis the error is \(O(r^{-2-2\delta})\) for any \(0<\delta<1\), by the finite \(2\delta\)-moment of the cold loop and \(z/(1+z)\le z^\delta\). At small spacing the massive integrand and its normal derivatives are integrable. Poisson summation gives the physical four-propagator integral as the coefficient of \(r^{-2}\). Subtracting the omitted origin contributes only to \(r^0\). Applying the two-end Mellin prescription of MEMO-1 therefore shifts this graph by exactly
\[
             -\frac{\pi^7}{360}\,J(P).
\]
The sign follows from continuation at the upper endpoint of the Mellin integral. It is a scalar-scheme difference and carries no choice of Slavnov-curvature sign.

For \(S>4b^2\) define the discontinuity as \(J(-S-i0)-J(-S+i0)\). The two roots \(v(1-v)=b^2/S\) give
\[
  \operatorname{Disc}J=\frac{i\pi^6 b^4}{S^3\sqrt{1-4b^2/S}} .
\]
A finite local two-loop contact cannot repair this discrepancy. On this graph the repair is a local hard insertion inside a nonlocal ten-dimensional loop. This distinction is visible before imposing any Ward identity. The Taylor coefficients of \(J/J(0)\) are \(30(-1)^j B(3+j,3+j)\) in \(P^2/b^2\).

## Where the defect can enter physical cuts

Take a separating physical cut with positive intermediate energies in a finite timelike channel and external normal momenta zero. An on-shell massless particle with normal momentum \(nr\) has energy at least \(|n|r\). Once \(r\) exceeds the channel energy every cut line has zero normal charge. For the three-particle cut of a two-loop amplitude into two trees, the cut fixes two independent cycle charges. The prime on the lattice sum removes the sole remaining pair \((0,0)\). The large-spacing endpoint therefore has zero support on this cut. For a two-particle cut into a tree and a one-loop amplitude there remains one free charge. An even fixed-charge hard coefficient \(C/|m r|^2\) contributes \(2\zeta(2)\,C/r^2\) times the ten-dimensional two-body sewing. The same reasoning works in any unimodular routing adapted to the cut. This argument concerns ordinary physical cuts with energy support. Polynomial contacts, BV sources and exceptional forward singularities require separate treatment. A use of the endpoint formula on a UV divergent amplitude must specify its forest and lower subtractions.

At one loop the hard relative-weight-\(w\) mass expansion of the ten-dimensional two-derivative theory scales as \(|m r|^{8-w}\), with external fields in the project's normalized conventions. The endpoint selects \(w=10\). The hard input coincides at this level with the nonzero-charge insertion of the existing B13/B14 circle route. The four-graviton cut supplies an explicit nonzero test of this identification. It cannot decide a supersymmetry anomaly.

## An angular way to compute the hard input

For the even, log-homogeneous Taylor integrand \(F(k,q)\) after hard expansion, \(k\) has ten real components, \(q\) is the signed normal component, and the joint scaling degree is \(-12\). Assume the fixed-\(q=1\) integral exists and the angular integral below is integrable. Replace each \(q^{2j}\) in the evenized strict numerator by \((z_1^2+z_2^2)^j\) and replace \(q^2\) in denominators in the same way. Then
\[
  C=\pi^{-5}\int_{\mathbb R^{10}} F(k,1)\,d^{10}k
    =\frac{1}{120}\left\langle F(k,|z|)\right\rangle_{S^{11}} .
\]
To prove this, integrate \(F\) on a twelve-dimensional annulus. In coordinates \(k=|z|u\), the coefficient of its logarithmic scale interval is \(2\pi\int F(u,1)\,du\). In spherical coordinates it is \(|S^{11}|\langle F\rangle=\pi^6\langle F\rangle/60\). The annular upper and lower radial limits have the same ratio at every \(u\). The extra radial coordinate enters only in this integration identity. All field, Clifford, gauge and source indices retain their original ranges.

Using independent uniform \(S^{11}\) moments on the shifted scalar box propagators gives, for one orientation, \((4s^2+2st+4t^2)/(2\cdot7!)\) and for the sum of the three orientations \(\sigma_2/1440\). Restoring the KK circle normalization gives the known coefficient \(\kappa_{11}^2 R\zeta(2)/[1440\pi(4\pi)^5]\). Sewing this insertion to the Einstein tree with the complete physical state sum gives the B13 continuum shape \(87s^6+s^4(t-u)^2\). The replay checks its rational coefficient at \((100,-80,-20)\). This four-point identification uses the standard maximal-supergravity scalar-box state sum and the two-particle sewing relation. [arXiv:hep-th/9802162](https://arxiv.org/abs/hep-th/9802162), [arXiv:0801.0322](https://arxiv.org/abs/0801.0322)

As a sourced check, the two auxiliary radial axes each carry the physical normal numerator weight \(25/288\) for B14's \(\psi_y^*\epsilon\) projected graph. Ordinary twelve-dimensional sphere moments give \(-13/27371520\) for each of its three distinguished tangent directions and \(89/191600640\) for the other seven. The fixed tensor weights come from B14's receipt. This independently checks integration on that supplied numerator. The metric-source scalar moment gives \(1/15120\), hence B14's antisymmetrized block \(-53/2430\).

## Implication and next work

The exact connected counterexample closes the proposed shortcut based only on rerouting invariance. It motivates a narrower question. Can a graph-independent change in the arithmetic weights of the normal charge sum suppress this branch cut while preserving the continuum normalization? I am testing that question, and whether the single hard/soft face exhausts the ambiguity on physically cut amplitudes. A source-complete identification with \(\mathcal J(U_{10})\) or a signed value on a protected row would be a further result.

Replay from this directory with Python 3 and `python -B normal_mellin.py`. The script pins eight inputs with full SHA-256 hashes, runs in under a few seconds, and prints all rational checks. Its SHA-256 is `7045e2c9143fe6b488e250b99b7fc5bb8957332939d02f89c4fe842c0f19d54e`. The continuum bounds and the branch cut are proved above. The script checks their coefficients and the component examples.

Replay update, 12:24 UTC. Track D appended an erratum to THEORY-D1.md. Its first 22,891 bytes match the original source hash exactly. The replay now verifies those bytes, requires the erratum marker, and reports the current full-file hash alongside the original one. The arithmetic is unchanged. The revised normal_mellin.py has SHA-256 598ad254a3c48e4d644732bfbd0d39a7b1d860beed9144eee09b3a3bb056e3a9.
