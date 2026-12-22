# Cancellation between compact cuts and continuation to a real nine-wave fixture

21 November 2026, 08:25 UTC. I checked the cancellation of a nonpolynomial term between **three different physical cuts of one graph**. I also constructed an exact low-degree continuation from future-directed decay data to the ordinary split rank-six calibration fixture. It recovers 5,412 scalar and rank-two tensor kinematic factors at that site. The checks supply the continuation missing from the scalar examples in Memo 102; the costly CJS numerators and projected compact integrations at nine waves still have to be calculated.

## Three simultaneous thresholds

Take the four-propagator graph of Memo 102 with the unit timelike root \(Q\) at its two-propagator vertex. Place future timelike outgoing clusters \(p=rQ\) and \(Q-p=(1-r)Q\) at the two hubs, \(0<r<1\). They may be realized as sums of null final momenta. The two-cut in \(Q\) puts the short bubble at spacelike transfer of Euclidean norm squared \(r(1-r)\). Two more compact **three-cuts**, in \(p\) and in \(Q-p\), now contribute. Let \(R_0/\pi=r_0=1/275360342400\), \(b=1/6144\), \(B={\rm B}(9/2,9)\), and \(x\sim{\rm Beta}(9/2,9)\). A three-cut with root fraction \(v\) leaves the timelike tree denominator \(1-v+vx\); its Euclidean inverse has a minus sign. For a transverse numerator \(\ell_u^{2h}W\), \(u\in N\) and perpendicular to \(M\), extract the common angular factor
\[
 M_h=\frac{(2h-1)!!}{\prod_{j<h}(10+2j)}
       \sum_{j=1}^{h}\frac1j .
\]
For the unweighted scalar use \(M_0=1\). In units of \(\pi\), with Euclidean engineering sign \((-1)^{7+h}\), the three cuts give
\[
 \frac{(-1)^{7+h}M_h}{4^h}
 \left[\frac{\pi b^2}{2}\{r(1-r)\}^{7/2}
 -r_0\sum_{v=r,1-r}v^{16+2h}
       {\mathbb E}\frac{(1-x)^{2h}}{1-v+vx}\right].
\]
The first term comes from the real one-loop scattering subgraph at the two-cut. To evaluate the others put \(x=z^2\). Divide \(y^4(1-y)^{8+2h}\) by \(1-v+vy\) before setting \(y=z^2\). Its constant remainder is \((1-v)^4/v^{12+2h}\). The two arctangent contributions therefore carry the **same** coefficient \(2[r(1-r)]^{7/2}/B\), independent of \(h\), before the common prefactors. Their angles sum to \(\pi/2\). The identity \(r_0/B=b^2/2\) cancels the entire half-integral power against the two-cut. Each cut on its own can contain information absent from the local answer.

The quotient integrals are rational polynomials. Their sum is symmetric under \(r\leftrightarrow1-r\) of degree at most \(7+h\) in \(r(1-r)\): after multiplication by \(v^{16+2h}\) the division gives degree at most \(15+2h\), and reflection removes the highest odd degree. The independent short-bubble and triangle calculation uses \([x_0x_1+r^2x_0x_2+(1-r)^2x_1x_2]^{7+h}\) under a continued Dirichlet integral and has the same bound. Equality at 77 rational interpolation nodes over ranks zero through twelve proves the seven identities for **every** \(r\) on this decay family. [Exact cut and parameter comparison](three_channel_decay.py) and [receipts](three-channel-decay.json).

## Getting back to the target on shell

Choose a Lorentzian tangent light-cone chart on the fixed external momentum space with \(p^+\ne0\) on every unmarked leg. A null momentum can be written
\[
 (p^+,p^-,\mathbf p)=d\,(a^2,\|\mathbf b\|^2,a\mathbf b),
 \qquad p^2=2(p^+p^--\|\mathbf p\|^2).
\]
Use real affine functions \(a(t),\mathbf b(t)\) with prescribed complex values at \(t=i\); they interpolate a complex number by its real and imaginary parts. With \(d>0\) these momenta are future null at ordinary real nodes. The root is minus their sum, so it is timelike there and recovers its specified null value at \(i\). Distinct nonzero proper masses at the target preclude an identically vanishing mass polynomial for the corresponding pair or cluster. Exclude the finitely many bad real nodes. On the rational split fixture, a real unrecoiled plus component \(A\) permits \(d=|A|\), \(a=1\) for \(A>0\) and \(a=t\) for \(A<0\). Wick-rotating one member of each remaining split pair makes all curve coefficients rational in the physical real form.

Physical external polarizations can be transported polynomially. In an ordinary light-cone orthogonal basis the screen vectors are \(a\) times the standard null-rotated reference vectors, linear in \(a,\mathbf b\). A Dirac solution is the reference solution times \(a\) acted on by the same spin null rotation; its nilpotent bivector has coefficient \(\mathbf b/a\), so the result is again linear. Taking their symmetrized, exterior or gamma-traceless products gives degrees at most two for a metric, three for a form and two for a vector-spinor. Constants can normalize the wave at \(i\); a virtual root can retain its specified tensor. Hence an isolated local weight-twenty coefficient of up to nine ordinary fields has degree at most \(40+3(n-1)\le64\) on this curve. This bound is for a local numerator. For full stationary products clear the known tree channel denominators before polynomial interpolation, or subtract known lower-arity tails. A safe common clearing factor through positive-valence stationary branches for \(n\) legs uses the square of each required proper invariant: two complementary branches can both attach to a two-field insertion, while ordinary classical branch trees have strictly nested or disjoint proper leaf sets. Thus there is a finite one-parameter continuation even without charging a multivariate fit. This does not price the required compact integrals.

On the track-B rank-six site I took the first metric as root. The three upper Witt components were changed by the unimodular first row \((1,2,4)\). The two Wick-rotated components are odd in \(t\) and the other four coordinates are even. In \(z=t^2\), \(P^2\) for each proper cluster has degree at most two. The one-mass tensor factors \((P^2)^9P_iP_j\) and \((P^2)^{10}\) reach degree at most twenty after stripping \(t\) from an odd component. Twenty-one positive square nodes therefore recover these components at \(z=-1\), including the sign for two Wick-rotated slots. All eight real legs are future null and all required cluster masses are positive at every sampled node. The 21 symmetric components and the scalar agree on **all 246 independent proper clusters**. This is a continuation of the period tensors entering the rank-four ghost example; no tensor shard or nine-wave value was used as interpolation data. [Rational curve and exact replay](decay_continuation.py), [fixture hash and output digest](decay-continuation.json).
