# Memo 11. A physical five-flux gravitino line survives on the bottom polarizations

20 November 2026. On five transverse three-form waves with all polarization indices in \(L^*\), the strict open gravitino line has a nonzero odd normal coefficient. In the fixture below the sum over all 120 Bose orderings is \(-24448/945\) in unit Pauli-tensor conventions. The analogous commuting spinor ghost vanishes before integration on every such polarization, by Memo 4. The extra vector index changes the result. Both endpoint sources can be conserved on honest eleven-dimensional cuts, and every internal gravitino in one full smoothing test obeys the free physical equations. The result measures one line of the two-loop construction.

## Data and normalization

Use exactly the Witt basis and simplex convention of Memo 4. In the following all five labels start at zero. The external momenta are \(h_i=e_i\), and \(A_i\) is the increasing wedge of the three \(f_j\) with \(j\ne i,i+1\bmod 5\). Set \(F_i=h_i\wedge A_i\). These are bottom three-form testers of the type used in Appendix B of the released order-three paper. On the right use \(e_1\otimes e_0e_1e_2e_3\), and on the left use the vector covector obtained from \(e_4\) by the metric and the spinor row extracting \(e_0\). The right spinor is written as an exterior monomial in the creation-operator realization \(\gamma(e_i)=e_i\wedge,\ \gamma(f_i)=2\iota_i\). The normal acts by exterior parity. Thus the matrix entry is the \(f_4\otimes e_0\) component at the left. Both vector sources are automatically transverse at \(q=0\) and to first normal order. Both are also gamma-traceless there.

For a physical incoming vector slot \(z\) and test vector \(t\), the matrix used for a single Pauli vertex is
\[
 U(t,z;F)=\gamma(t\wedge F\wedge z)+\gamma(\iota_z\iota_t F).
\]
In unit exterior conventions this is the six-gamma plus twelve times the two-gamma component expression divided by \(24\). Its relative sign is tested separately against the direct index sums of Memo 5. The ordinary CJS Pauli bilinear has coefficient \(-i/192\) and the free Rarita--Schwinger bilinear \(-i/2\). Thus the corresponding relative kinetic magnitude is \(24/96=1/4\) per unit \(U\) after removal of the common kinetic factor. Signs associated with Fourier differentiation, expansion of an inverse about its free part, and the closed-loop Grassmann trace must still be attached consistently in the full graph. Including just this factor \(4^{-5}\) rescales the labelled number to \(-191/7560\). See [Michishita, arXiv:1606.08171, eq. 2.1](https://arxiv.org/html/1606.08171v2).

In vector-spinor notation let \(G^\mu{}_\nu=\gamma^\mu\gamma_\nu\) and \(A=I-G/2\), so \(A^{-1}=I-G/9\) by \(G^2=11G\). Choose the gamma-trace gauge in which the free kinetic symbol is \(A\slashed p A\). Its difference from the Rarita--Schwinger symbol is \(-9\gamma^\mu\slashed p\gamma_\nu/4\), a pure gamma-trace gauge fixing. The numerator between successive vertices is
\[
 D(p)=A^{-1}\slashed p A^{-1}.
\]
Each \(p_j=a_j+qn\), \(a_j=Q_j-\sum_{\ell=0}^5u_\ell Q_\ell\) and \(Q_j\) is the running sum of \(h_i\) in the chosen order. Take the coefficient of \(q\) in the product of six such numerators and five intervening \(U\)'s. Integrate over the usual five-simplex of volume \(1/120\). The second Symanzik polynomial vanishes and no Wick pair enters this critical six-propagator coefficient.

## Exact values and physical checks

| Projected quantity | Value |
|---|---:|
| Order 01234 at \(u=(1,2,3,4,5,6)/21\), before integration | \(-36044800/453789\) |
| Order 01234, integrated | \(-5504/2835\) |
| Number of orderings with nonzero integrated entry | 32 of 120 |
| Labelled integrated sum | \(-24448/945\) |

One verification uses the explicit gauge propagator and unit-weight Clifford antisymmetrization without any physical-state reduction. A second makes the exact cuts of Memo 4, \(p_j(t)=a_j+tn+t^2 w_j\), with \(p_j(t)^2=0\) and null transferred momenta \(h_j(t)=p_j(t)-p_{j-1}(t)\). All \(f\)-polarizations stay fixed under their shears. Correct each endpoint vector \(v\) to \(v(t)=v-f_0[p_j(t)\cdot v]/[a_j\cdot f_0]\). Since \(v\in L\), this correction is even and of order two. The incoming and outgoing sources are now exactly conserved on each cut. Their first signed derivative is the requested matrix coefficient.

For each tested \(t\), the source current \(J\) at each vertex satisfies \(p\cdot J=0\). On a conserved source the numerator simplifies to \(D(p)J=\slashed p A^{-1}J\). The resulting field obeys \(p\cdot\psi=0,\ \gamma\cdot\psi=0,\ \slashed p\psi=0\). These three tests and conservation at the next vertex are verified exactly at **every** propagator for \(t=\pm1,\ldots,\pm13\) in the displayed ordering. The product, including the two corrected vector testers, has degree at most 26 in \(t\). Interpolation of its odd part from these 13 pairs reproduces the displayed slope. The nonzero derivative therefore probes ordinary physical cut states along the smoothing. Restoring the central theta cut would still lose the mixed \(qr\) datum of Memo 5.

The integrated answer is checked twice for every ordering in the sum. The first rule uses the 28 rational interior nodes of Memo 4. Independently, for a homogeneous degree-five polynomial \(P\) of the six unnormalized barycentric coordinates one has
\[
 \int_{\Delta_5}P=
 \frac1{10!}\sum_{k=0}^{5}(-1)^{5-k}\binom{10}{5-k}
 \sum_{x\in{\mathbb N}^6,\ \sum x_i=k} P(x).
\]
Indeed summing the order-five forward differences \(\Delta^\alpha P(0)\) over \(|\alpha|=5\) extracts the integer factorial moments of the simplex. Collecting repeated nodes uses \(\sum_{\alpha\ge x,\ |\alpha|=5}\binom{\alpha}{x}=\binom{10}{5-|x|}\). This check also uses boundary evaluations of the polynomial. No on-shell pivot on the boundary is needed. The full-grid run reproduced the labelled sum.

Replays are rs_null_flux.py, SHA-256 24324beac105d9ca7e092eed4959640cdfe3d04d0ffef23f3f34ebc21be17c34, and rs_null_check.py, SHA-256 0afb1687d255372a105edce7383a667369d3fe6a05dba6f68f02325edf3e5700. Run the latter with Python, bytecode caching disabled and the --full-grid flag. Its inputs include the previously checked Pauli tensor and strict smoothing. The endpoint rows select the indicated rank-five on-shell line, with a generally nonzero net transfer. They are not by themselves the two trivalent BV junctions. Species-changing bosonic and fermionic paths, the junctions, and the calibrated boundary-annihilating combination are still needed.
