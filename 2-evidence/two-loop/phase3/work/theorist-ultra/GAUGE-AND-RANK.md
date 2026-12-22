# Gauge transport and rank of the physical jump

## Choice of stationary section

The point test of Memo 8 is on the stationary **BV** section. In the minimal coordinates the physical solution has zero ghosts and antifields, with nonminimal fields and sources set to zero as well. In coordinates shifted by a gauge fermion \(\Psi\), pull this same point back: when \(U^*_{\rm old}=U^*_{\rm gf}+\Psi_{,U}\), use \(U^*_{\rm gf}=-\Psi_{,U}\). This matters if the coordinate representative of a curved metric fails the chosen flat-background gauge condition. Equivalently use a full harmonic coordinate condition for the displayed metrics. The two-wave metric already has \(\sqrt g\,g^{uv}=1\); each fibre coefficient is independent of its fibre coordinate. The Kasner radial coordinate \(r=\log(1+\epsilon x)/\epsilon\) is harmonic and \(dr/dx=1\) at the test point. One can set the form Lorenz condition independently. On \(F=\psi=0\) the measured block is the gauge-invariant linearized \(dC\) covariance. Inverting the coexact equation \(d^*d\,C=d^*j\) gives the same \(dC\) up to infrared homogeneous solutions in these gauges. The ultraviolet jump is insensitive to smooth solution changes.

There is also a transgression for two admissible fluctuation homotopies. Work on the same BV tangent complex after canonical transport. Extend the inverse-Hessian propagator to the degree \(-1\) map \(h\) from the antifield fluctuation to the field fluctuation using \(\omega\), with the overall sign chosen so \({\cal D}h=1\). The two diagonal blocks of this identity are \(GK=KG=1\), and the field–antifield block is exactly the inverse-Hessian Ward identity. If \(h'\) obeys the same equation then
\[
 h'-h={\cal D}(hh').
\]
Hence the relative propagator tensor is a Lie differential before taking the normal jump. Composing symbols and taking the odd constant gives a *local* transgression \(P'-P={\cal D}J((hh')\omega)/(i\sqrt{\pi})\) whenever these transported kernels have the common rational elliptic ultraviolet expansion and the chosen infrared prescription. Products here are operator compositions in one momentum, not products of diagonal densities. This statement does not permit a singular axial gauge to be substituted without checking its symbol domain. It explains why a genuine cohomologically nonzero physical pairing is an obstacle to a gauge in this class with all jump entries zero.

Strictly \(P\) is a section of the **ambient fluctuation jets restricted to** the zero-normal-momentum locus. It has transverse jet components. Closure and transgression use that \(Q\) is tangent to the locus. A Schouten bracket of two such sections would require additional normal extensions; closure alone does not define an ordinary Poisson bracket on the zero-mode configurations.

## Infinite rank already at two gravitons

Add arbitrary even normal derivatives at each end of either physical test in Memo 8. Let \(j\) be half their total additional number. The proper-time integral multiplies the local heat coefficient \(a_{2(b+j)}\) by \(j!\), with \(b=5\) for the first read and \(b=6\) for the second. The external wave factor, its possible base derivative, and the constant in front are common to each derivative assignment. After removing \((-S/4)^j\) and normalizing at \(j=0\), both cases have moments
\[
 M_j^{(b)}=
 \frac{(1)_j(b+1)_j^2}{(b-1)_j(b+3/2)_j(b+2)_j}\qquad (b=5,6).
\]
Here \((x)_j\) is the rising factorial. This follows by duplication of \((2b+2j+2)!\) in the closed two-wave heat formula.

It is a positive moment sequence on \((0,1)\). Take \(Z=X_1 X_2 X_3\) with independent beta variables of parameters
\[
 (1,b-2),\quad(b+1,1/2),\quad(b+1,1).
\]
Then \(M_j^{(b)}=\mathbb E Z^j\). Its support contains an interval, so \((M_{i+j})_{0\le i,j<n}\) is positive definite for every \(n\): its quadratic form is the integral of a real polynomial square. Dividing out the independent row and column powers of the nonzero transfer does not change rank. Thus the physical restriction of the two-wave tensor to the full normal jet array has infinite rank, even modulo local Lie-exact tensors. Every row and column used here is a differentiated field strength, which kills an exact tensor on the stationary test of Memo 8.

In particular this full array cannot be a finite sum of separated endpoint vectors modulo a local tensor boundary. Extracting the coefficient \(\alpha\beta\) in a product of two endpoint vectors gives at most four separated products per original term, still of bounded rank. Nor can a fixed finite list of ordinary normal-momentum values reproduce all marked moments. At a *fixed* jet cutoff the array is finite, and positive Gaussian quadrature through any prescribed finite order remains possible. The graph of interest uses only finitely many derivative marks in its local vertices. Infinite rank of the full object therefore does not decide whether its particular trivalent contraction vanishes.

Exact replay jet_rank.py verifies the beta moments through degree sixteen and the leading Hankel determinants through size seven. Its SHA-256 is bba7707af5d1fd421abe5596d8dd28977576449eefbd7c5a2a90eff89574aecb. The general rank assertion follows from positivity, not from the finite checks.
