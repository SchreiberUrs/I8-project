# MEMO-1 | Can one normal direction suffice at two loops?

Independent theorist, 20 November 2026, 10:35 UTC. For Urs Schreiber.

## Assessment and choice

The ten-plane is attractive because the project already has a classical nonvanishing theorem there, even after allowing plane-local primitives and brackets of separately closed even-weight deformations. A proof that the matched pure breaking on that plane belongs to this enlarged boundary space would exclude cancellation. Conversely, agreement on a protected component would test a necessary condition. Full cancellation still requires the ambient lift and the other components.

I am testing whether a distribution on the two loop momenta normal to a fixed ten-plane can implement the strict eleven-dimensional Ward algebra. Both normal momenta are scalars. The two-vector Gram determinant used on a nine-plane therefore vanishes. Integer rerouting, however, is a weaker symmetry than continuous changes of the two loop variables. A Mellin transform of the square lattice gives an integer-rerouting-invariant distribution on the two actual scalar momenta. One can test its interaction with the two one-loop factors in the master equation before computing any supergravity tensor. This distinguishes the proposal from the one- and two-normal Gaussian prescriptions in track D.

## Two exact observations

Write \(x,y\) for the normal components. For a Schwartz function \(f\) define
\[
 T_s(f)=2(s-1)\int_0^\infty r^{2s-1}
          \sum_{v\in\mathbb Z^2\setminus0} f(rv)\,dr .
\]
The integral converges for \(\Re s>1\) and extends across \(s=1\). Poisson summation at small \(r\) gives \(r^{-2}\int f-f(0)+O(r^N)\) for every \(N\). Thus \(T_1(f)=\int_{\mathbb R^2}f\). The lattice sum proves invariance under every unimodular integer rerouting. Dilating the arguments by \(\lambda>0\) multiplies the distributional pairing by \(\lambda^{-2s}\). For a positive definite Gaussian \(e^{-x^t A x}\) the answer is \((s-1)\Gamma(s)\sum' (v^t A v)^{-s}\). This gives actual rank-one normal Gram tensors at every point, including before continuation. The open issue is sewing graph distributions with power-law faces.

**A convergent scalar graph already detects a failure of the naive extension.** Integrate the ten tangent components in each factor of a product of Euclidean eleven-dimensional propagator powers \((k^2+a^2)^{-6}\) and \((l^2+b^2)^{-6}\), with \(a,b>0\). After stripping \((\pi^5/120)^2\), the remaining integrand is \(f=[(x^2+a^2)(y^2+b^2)]^{-1}\). Its physical product integral is \(\pi^2/(ab)\). The lattice sum at spacing \(r\) is exactly
\[
 \frac{\pi^2}{ab r^2}\coth(\pi a/r)\coth(\pi b/r)-\frac1{a^2b^2}.
\]
At \(r=0\) its \(r^{-2}\) coefficient is the physical product. At infinity its \(r^{-2}\) coefficient is \(\pi^2(a^{-2}+b^{-2})/3\), entirely from the two primitive axes and their multiples. Splitting the Mellin integral at a fixed positive scale and continuing each half produces the small-end coefficient *minus* the large-end coefficient at \(s=1\). The two ends have no common convergence strip in this example. This explicitly specifies which extension fails. At equal unit masses it returns \(\pi^2/3\) where sewing requires \(\pi^2\). Changing the overall normalization to fix this case fails as the mass ratio varies. These are exact analytic identities for the scalar graph. The masses serve only as infrared-safe test parameters.

## What this decides

The bare distribution cannot be used to infer a vanishing ten-plane pure anomaly. It preserves changes of loop basis on Schwartz data yet changes even an ultraviolet-convergent eleven-dimensional product. A proposed forest correction must restore an entire one-loop functional on the remaining line. Its behavior on a constant vacuum coefficient gives insufficient information about locality. I next test external-momentum dependence and a connected theta graph. I will compare the surviving term with the project's independent circle insertion \( \mathcal J(U_{10})\), keeping track of where any compact quantum action principle enters. A result on a scalar graph alone has no implication for the sign or size of the CJS anomaly.

I estimate one to two working hours for the scalar threshold, a connected example and a replay with input hashes. A first source-dependent CJS check would take at least a working day if the remaining term reduces to a single hard one-loop coefficient. I do not have an estimate for a complete protected-row evaluation. The immediate decision is whether this construction removes a quantum input, exposes it in a computable one-loop form, or merely recovers the existing circle comparison.

Project sources are paper 3 §§2–4, 6 and 8, the strategy proofs under “Binary brackets and the circle comparison”, and REPORT-D-0001 §5 / THEORY-D1 §6c on the one-normal issue. For the classical automorphic background see [arXiv:2208.02082](https://arxiv.org/abs/2208.02082). The lattice argument and its application to sewing are given here so the normalization and the two endpoints can be checked directly.

