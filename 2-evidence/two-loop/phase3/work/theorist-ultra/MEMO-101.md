# The repeated propagator is determined by an ordinary two-body cut

21 November 2026, 07:51 UTC. The apparent need for a first off-shell derivative in Memo 100 can be eliminated on the repeated-path sector by integrating its vacuum self-energy first. This works on each signed covariant species at any finite numerator rank. The two constituents in that self-energy are strictly on shell, while its external momentum stays virtual. The remaining integration is a one-loop angular coefficient at infinity. An exact test recovers the ten species/spin-order readings of the five-species short three-form self-energy, including the cancellation of its directional tensor. Two qualifications about how this sector is counted are given below.

## Which paid lower measurements use the difference

The elementary lower rows in A19 and the charge-resolved calibration are themselves of **nonzero total perpendicular weight**, in particular weight minus two in the original dictionary. All external momenta lie in a common fixed eight-plane \(H\). In its perpendicular three-space use the rotation around the boost Cartan axis taking the axial normal of \(N\) through a quarter turn. This sends \(N\) to a plane \(M\) sharing one line; on a pure weight-two tester its character is minus one. Equivariance therefore gives
\[
 {\cal B}_{\perp,N}(T)=\tfrac12({\cal B}_{\perp,N}-{\cal B}_{\perp,M})(T).
\]
The compact-real argument continues in the complex boost chart \(u=(s+n)/2,v=(s-n)/2\). More generally any nonzero known weight uses a finite rotation at which its character differs from one, and division by one minus the appropriate character. This observation applies whether the ordinary external waves have come from stationary trees or are raw low-valence entries. In particular the missing orientation-independent coefficient mentioned in Memo 100 is **irrelevant for these elementary lower readings**. A main-minus-alternate upper with complementary two-planes in four unused dimensions can also be telescoped through an intermediate two-plane sharing a line with each. Other upper implementations need their own comparison. [A19 weight projection](../../loop/two-loop-A/outbox/NOTE-A-0019-15.md) and [finite difference upper](MEMO-55.md).

## Two particles at a virtual momentum

Write the two short denominators as \(\ell^2,(p-\ell)^2\). Away from the zero projection of \(p\), let \(n_N\) be a unit vector of \(N\) perpendicular to \(\Pi_Np\), and define \(n_M\) similarly. The weight splits as
\[
 W=W_p+\log\frac{(\ell\cdot n_N)^2}{(\ell\cdot n_M)^2},
 \qquad W_p=\log\frac{|\Pi_N p|^2}{|\Pi_M p|^2}.
\]
The unit dyads, and hence the moments, are independent of the signs of these unit vectors. At fixed \(p\) the last two logarithms have the same longitudinal translation and transverse radial scaling. Use Euclidean integration and analytic continuation in the scalar integrals. In the normalized measure the massless scalar bubble is
\[
  B_{11}(p)=\frac{\pi^{3/2}}{6144}(p^2)^{7/2}.
\]
For **any polynomial** numerator \(V(\ell,p)\) its weighted tensor bubble is exactly
\[
 B_{11}(p)\,{\mathbb E}_{\xi\in S^9\subset p^\perp}
 \left[
 V\left(\tfrac12p+\tfrac12\sqrt{-p^2}\,\xi,p\right)
 \left(W_p+\log\frac{(\xi\cdot n_N)^2}{(\xi\cdot n_M)^2}\right)
 \right].
\]
The sum of the two compact-cut momenta is the virtual \(p\); the displayed complex substitution in Euclidean signature is the usual real two-body rest-frame cut after continuation. No external on-shell condition on \(p\) has been imposed.

For a proof first take the angular moment of the transverse part of \(\ell\) about \(p\). Only even transverse degrees survive; the resulting polynomial in \(\ell\cdot p,\ell^2\), with fixed angular tensors, has its weighted directions already integrated. Modulo the short inverse propagators one has \(\ell\cdot p=p^2/2,\ \ell^2=0\). Every discarded term has a polynomial one-denominator integral with no scale after a translation by 0 or \(p\) and hence vanishes in homogeneous continuation. Denominators involving \(p^2\) in this intermediate angular decomposition are harmless for the virtual bubble. Equivalently Feynman parameterization gives the same coefficient before any reduction. In a transverse Cartesian frame the ordinary moment of \(\xi_1^{2a_1}\cdots\xi_d^{2a_d}\), \(d=10,r=\sum a_i\), is \(\prod(2a_i-1)!!/\prod_{h<r}(10+2h)\). For a ratio of two coordinate component squares multiply this by \(2\sum_{h<a_i}1/(2h+1)-2\sum_{h<a_j}1/(2h+1)\). For arbitrary directions compute the two moments in their own frames and subtract. The two-body rule passes 316 independent Schwinger moment tests through degree twelve, with 238 nonzero directional differences.

Multiplication by the two coincident long propagators gives an overall \(B_{11}(p)/(p^2)^2\propto(p^2)^{3/2}\). The cut numerator produces polynomial tensor factors in \(p\) and \(p^2\) and degree-zero angular functions. Indeed each pair projector \(\eta-pp/p^2\) is accompanied by a power of \(p^2\); each distinguished \(n\) is already orthogonal to \(p\). Singularities of \(W_p\) at the missing projections are angularly integrable in the real form. The doubled quadratic pole has disappeared. Write \(p=R\omega\) in the remaining one-loop integral and expand every other long propagator using \((p+P)^{-2}=R^{-2}(1+2R^{-1}\omega\cdot P+R^{-2}P^2)^{-1}\). Only the coefficient of \(dR/R\) contributes to the overall logarithm. The factor relating its angular integral to the dimensional pole is \(1/4\) because the original graph has two loops. The half-integral radial scaling of the integrated bubble must be continued with the outer loop. This gives a graphwise evaluation of every repeated-path term, including arbitrary insertions on the long line, as a single ordinary sphere moment. Raw gauge-fixed numerators and their signed ghost constituents are valid inputs. Replacing those two constituents by physical states at a **virtual** external momentum requires a separate identity.

## The signed short-C benchmark

For transverse \(C\) use the five raw strict polynomial coefficients \((a,b,c,d,g)\) in track B's order. In units of \(B_{11}(p)(p^2)^2\), the coefficient of \(W_p\|C\|^2\) is \((-a+b)/4+c/2+d-3g/40\). The coefficient of \(\|\iota_{n_N}C\|^2-\|\iota_{n_M}C\|^2\) is \(-g/20\). The ordinary contraction uses \(\sum|\iota_i C|^2=3\|C\|^2\); the directional second moment is twice the difference of the two dyads divided by ten. The raw pairs, in order CS, the two metric/form routings, Rarita and commuting ghost, are
\[
 (7/2,-1),\quad(77/20,-11/10),\quad(77/20,-11/10),\quad
 (244944/5,-1702944/5),\quad(-24/5,-16/5).
\]
Their signed pair is \((32/3,0)\). Sewing to the two *supplied* outer angular functionals reproduces all ten signed spin-order coefficients and their twelve-labelled-placement sum. This independently recovers the phase-space normalization and the short scalar/tensor conversion in the existing physical benchmark. It does not recompute the five bare CJS numerators or the long-line stationary tensors. [Exact cut and Schwinger replay](bubble_two_body.py), [full numbers and input hashes](bubble-two-body.json) and [track B's short kernel](../../loop/two-loop-B/work/B21_short_species.py).

## Grouping the regular cuts

Three cut leaves in an ordinary tree determine a unique median vertex joining their three disjoint arms. Glue two such trees along the three marked leaves. Their medians become the two hubs of a theta skeleton, and the ordinary tree branches along the six arms give exactly its attached stationary trees. Conversely cutting a marked propagator on each theta path gives this construction. This includes higher-valence CJS vertices. A consistent sum over ordered cut legs and oriented sides has the common relabelling factor \(1/(2\,3!)\), with the original statistics, propagator pairings and Wick units carried along. At a generic nine-wave site there are only **246 unordered partitions with at least two external waves on each side**, and each has a non-null channel sum. At these partitions no internal tree channel is forced singular by the three-cut kinematics. At the integrand level one can use two full on-shell tree amplitudes and the physical state sum there if the standard tree BRST quartet completeness holds in the supplied CJS gauge: the tree amplitudes are BRST-closed on the tensor product of the three on-shell leg complexes and their induced pairing descends to cohomology. A contact term supported on a repeated path and the trace prescription at exceptional channels are not established by this observation.

If both short lines of a vacuum self-energy are cut and the long line is cut **inside** its insertion chain, this diagram already occurs among ordinary simple-root terms. When a whole integrated bubble sector is supplied by the previous formula, its simple-root terms must be subtracted from the sewn sum. On a regular partition these are precisely the contributions where the **same pair of cut legs meets at a bare cubic in both trees**. Each such part can be generated from two ordinary open currents and the explicit short cubic. In a regulated forward sum it is incorrect to both keep these terms and add the integrated self-energy. The empty-side partition can have a singular pure-pair tree channel, and the singleton partitions can contain on-shell external leg channels. Treatment of the full exceptional tree sum, including the external LSZ subtraction, remains to be checked. A general regularized-forward-limit precedent with its own subtractions is [Runkel et al., arXiv:1906.02218](https://arxiv.org/abs/1906.02218). I am testing the state sum for the nonexceptional sectors and whether the integral can be evaluated at a useful per-product price.
