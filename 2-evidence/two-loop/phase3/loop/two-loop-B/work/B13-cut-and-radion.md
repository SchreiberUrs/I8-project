# Charged soft threshold and protected radion read

## 1. A finite-radius physical cut for every allowed scattering angle in the chosen geometry

Put the incoming beams along the long compact direction, at centre-of-mass energy \(2K\). Let the long radius be \(R_L\), \(M=KR_L\) a positive integer, and \(M c\) the integer projected outgoing momentum, \(|c|\le1\). Here \(s=4K^2\) and \(c^2=(t-u)^2/s^2\). Use the leading local \(U_{10}\) in the band of zero short-circle charge. The outgoing angle is relative to the incoming compact direction. On both sides of the cut the state sum is the full ten-dimensional maximal massless multiplet at its selected compact momentum. Take \(K_4\) in sewing normalization \(\sum K_L K_R=s^4K_4\), Einstein tree \(g_EK_4/(stu)\), contact \(g_U\sigma_2 K_4\). It suffices to use this physical tree identity. [Green, Russo and Vanhove, (4.6)](https://arxiv.org/abs/0801.0322)

Define \(H_M(c)\) as the angular average of \((3+y^2)/(1-x^2)+(3+x^2)/(1-y^2)\), where \(x,y\) are the projections of the intermediate direction onto the two beams. The actual conserved long component is \(x=m/M\). In the continuum \(x\) has density \(\rho(1-x^2)^3\), \(\rho=35/32\), and \(y=cx+\sqrt{(1-c^2)(1-x^2)}\,z\), where \(z\) is a coordinate on \(S^7\). At finite radius the \(x\)-integral is replaced by \(M^{-1}\sum_{m=-M}^M\), retaining its density. In the continuum each placement gives \((87+c^2)/24\). For example \(\langle(1-x^2)^{-1}\rangle=7/6\) and \(\langle y^2\mid x\rangle=c^2x^2+(1-c^2)(1-x^2)/8\).

For \(r=c^2<1\), the exact finite-charge result is
\[
 H_M(c)=\frac{87+r}{12}
 +\frac{7(21-2r+13r^2)}{384(1-r)M^4}
 -\frac{213-348r+230r^2-140r^3+45r^4}{768(1-r)^3M^6}.
\]
For \(|c|=1\), the breakpoints merge with the endpoints and direct evaluation gives \(22/3-7/(8M^4)+5/(48M^6)\). The nonforward fixture \(M=5N,\ |c|=3/5\) gives \(182/25+1001/(1000000N^4)-1421/(40000000N^6)\). These formulas concern the diagram with the matched leading local insertion at the radii in question. Other terms of the finite-radius compact theory have separate matching coefficients. [Finite-radius evaluator](B13_soft_cut.py) · [Independent 377 charge configurations](B13_independent.py)

To derive the piecewise polynomial sum, put \(b^2=(1-r)(1-x^2)\). The aligned-placement density divided by \(\rho\) is \((1-x^2)^2(3+rx^2+b^2/8)\). For the other placement use \((1-y^2)^{-1}=\frac12[(1-y)^{-1}+(1+y)^{-1}]\). Take \(a=1\pm c x\), \(d=a^2-b^2=(x\pm c)^2\). The \(z\)-average of \((a-bz)^{-1}\) equals
\[
 \frac{16}{5b^6}\left[-d^{5/2}+a(d^2-db^2/2+3b^4/8)\right].
\]
Indeed \(J_k=\int_0^\pi\sin^{2k}\theta\,d\theta/[\pi(a-b\cos\theta)]\) satisfies \(b^2J_k=-dJ_{k-1}+a{2k-2\choose k-1}/4^{k-1}\); \(J_0=d^{-1/2}\). Use the finite limit at \(d=0\). Multiplication by \((1-x^2)^3(3+x^2)\) removes \(b^6\) and leaves a piecewise polynomial of degree at most seven with knots at \(\pm|c|\). Both knots lie on the charge grid. Endpoint values and first derivatives vanish. The only nonsmooth term is proportional to \((3+x^2)(|x-c|^5+|x+c|^5)\). Applying Euler–Maclaurin on each interval therefore stops at the sixth power. In detail the total third derivative difference is
\[
 -12\rho\,\frac{21-2r+13r^2}{1-r}
\]
and the total fifth derivative difference, including both knots, is
\[
 36\rho\,\frac{-213+348r-230r^2+140r^3-45r^4}{(1-r)^3}.
\]
The Bernoulli factors are \(-1/720\) and \(1/30240\). Endpoints where a daughter pole coincides with zero transverse phase volume are evaluated by the continuous integrated limit. The second replay uses a different angular transform \(\sin^6\theta=(10-15\cos2\theta+6\cos4\theta-\cos6\theta)/32\) and direct lattice summation.

In the continuum the two-body phase volume in the convention \((2\pi)^{10}\delta^{10}(P-k_1-k_2)\prod_i d^9k_i/[(2\pi)^9\,2k_i^0]\) is \(s^3/(430080\pi^4)\). Include \(1/2\) for identical intermediate states. Both tree/contact placements together contribute \(2H_M/s\) before the \(s^4 K_4\) state sum. The real sewn cut, before multiplying by the convention for \(\operatorname{Disc}/i\), has continuum value
\[
 g_Eg_U K_4\,\frac{87s^6+s^4(t-u)^2}{5160960\pi^4}.
\]
This gives \(50\,781\,250/(3\pi^4)\) in stripped units at \((100,-80,-20)\). Green, Russo and Vanhove obtain the same continuum polynomial in string-amplitude units. Here its derivation uses only the tree state sum, the physical coefficient of the compact insertion and two-body kinematics. Positive-power finite-size corrections and the nonzero continuum threshold both enter the test of the charged cusp. [Continuum threshold, (4.12)](https://arxiv.org/abs/0801.0322)

## 2. Character of the ordinary one-loop insertion

Write the constant Einstein-frame scalar change as \(T_\delta\), with generator \(G\). The frame and the canonically normalized spin multiplets can be held fixed, \(\phi\mapsto\phi+\delta\), and the weights of \(B_2,C_1,C_3\) are \(1/2,-3/4,-1/4\). The weights make \(dC_3-C_1\wedge H_3\) homogeneous, preserve the kinetic terms and \(B_2\,dC_3\,dC_3\), and extend to the corresponding gauge ghosts and dual ordinary antifields. For example the \(C_3^*\Lambda_0 H_3\) source has total weight zero. This is a canonical graded derivation commuting with the two-derivative BV differential. In eleven-dimensional units it combines a length rescaling \(t=-\delta/12\) with the internal-coordinate Jacobian \(e^{3\delta/4}\). The two-derivative action density has exponent \(9t+3\delta/4=0\). A restricted homogeneous local ambient coefficient at relative weight \(w\) consequently has character \(w/12\), including source terms in the canonical reduction. Thus \(O_H\) has character \(3/2\). The one-loop KK Wilson coefficient of weight ten has the additional factor \(R_s^1\), and \(R_s\) has character \(2/3\); its character is also \(3/2\). The common sphere \(D^4R^4\) profile has character \(-5/2\). The full-source statements use the indicated homogeneous completions, or the project's comparison from the full four-wave flat-moduli profile to the ordinary class. [Classical and circle comparisons](../../../work/two-loop-strategy/TWO-LOOP-PROOFS.md) · [Exact source weights](B13_radion.py)

Take one matched ordinary, local-QAP ten-dimensional prescription with the pure one-loop identity restored and the weight-eight finite change included. For a closed \(V\) use \(J(V)=s\Gamma'_1[V]+(\Gamma_1,V)\). At separated configurations the transformed bare Hessian is conjugate to the original one. The inserted Hessian transforms by the same congruence with \(V\) pulled back; the alternating propagators and Hessians therefore give identical noncoincident kernels. Use an equivariantly transported gauge fixing, transport the source pairs and finite canonical coordinates, and impose common one-loop local subtractions. In that prescription the differences have local representatives
\[
 T_\delta^*\Gamma_1-\Gamma_1=C_\delta,\qquad
 T_\delta^*\Gamma_1'[V]-\Gamma_1'[T_\delta^*V]=F_{\delta,V}.
\]
These are locality/transport conditions on the ordinary source kernels. In particular the protected identity does not require \(C_\delta=0\). Restored \(s\Gamma_1=0\) gives \(s C_\delta=0\). It has relative weight eight. Hence
\[
 T_\delta^*J(V)-J(T_\delta^*V)
 =sF_{\delta,V}+(C_\delta,T_\delta^*V).
\]
The second term is one of the separately closed binary brackets killed by \(\Phi\). A local canonical change \(V\mapsto V+sB\) also leaves the class unchanged after the induced transport of \(\Gamma_1\): the \((\Gamma_1,B)\) contribution to \(\Gamma_1'[sB]\) has variation \(-(\Gamma_1,sB)\). The remainder is a local Ward boundary. Differentiating in \(\delta\) therefore gives \(GJ(V)\equiv J(GV)\) in the protected quotient. No string genus-one Ward identity or string quantum measure enters this implication. The classical sphere insertion still requires an admissible ordinary lift if it is used as the second input. [Protected ten-plane comparison](../../../work/audit-two-loop-strategy/AUDIT-two-loop-strategy.md) · [Hessian congruence and finite jets](B13_radion.py)

Choose a normalized protected \(\Phi\) through eleven total slots, with free data and allowed canonical normalizations transported across the constant-scalar family. \(G\) preserves local boundaries and the span of closed positive even binary brackets there. Thus the row
\[
 \Psi(X)=\tfrac14\Phi\,\pi_{11}(G+5/2)X
\]
kills the same two types of changes and reads \(1\) on \(O_H\). On \(U=U_{10}\) and \(V_0=V_{10,0}\) one obtains
\[
 \Psi J(V_0)=0,\qquad
 \Phi J(U)=\Psi J(U-cV_0).
\]
The constant \(c\) can match the complete quartic at a reference vacuum. The input may then be taken to start at five slots in the project’s common ordinary coordinates. \(G\) can lower field number by one through its affine scalar shift. A twelve-slot operand is sufficient for this replacement row, and a generic one-loop insertion with twelve external slots uses classical local vertices through fourteen slots. A directional soft derivative can be evaluated by differentiating the background family if the quartic, sources and lower restoration are differentiated together. The original protected row on \(J(V_0)\) or the absolute class of \(J(V_0)\) need not vanish for this argument. With \(m=12\) external slots and a three-external-leg minimum for the marked Hessian, the simple one-resolvent count is \(\sum_{j=1}^9{12\choose j}(2^j-1)=431168\). This excludes tensor payloads, the pole and lower matching, and the protected row itself.

On the physical continuum cut at the matched reference scalar the normalized difference has zero quartic and its one-soft background derivative is four times the common cut, namely \(203\,125\,000/(3\pi^4)\) in the same units. This also holds for the corresponding finite-radius \(H_M\) with common Einstein state and long-radius transport. Relating a background derivative to an S-matrix scalar emission requires the usual geometric soft theorem with external-state transport. A hypothetical eleven-dimensional local \(D^4R^4\) quartic would instead have radion slope \(5/6\). Its single-soft mismatch to \(U\) is \(2/3\) of their common normalized quartic. Even combining that hypothetical quartic and the sphere quartic with coefficients \(6/5,-1/5\) to match through one derivative leaves a two-derivative mismatch \(8/3\). This conclusion uses the constant background profiles and makes no assumption about the existence of the hypothetical ambient completion.

