# Memo 6. Generating both one-loop coefficients from a local heat coefficient

20 November 2026. There is a common generator for the oriented jump of every open line and the even large-normal coefficient of the closed one-loop action. It is the twelfth local heat coefficient of a doubled differential operator with flat twelve-dimensional free symbol. The doubled indices implement arithmetic on one scalar normal variable. All spinors, fields, transformations and Fierz identities retain their strict eleven-dimensional meaning. There is a simpler ten-dimensional heat equation in a first-order normal block. Exact two-flux and five-flux CJS ghost calculations check that version. The formula generates the graph tensors before applying the matching premises or the detector.

## The ten-dimensional calculation for a first-order normal block

In a Euclidean local expansion write the propagator as \(G(q)=(iq+H)^{-1}M^{-1}\), with \(H\) a tangential operator independent of \(q\), and first take \(M^{-1}\) of order zero. In standard Fourier measure \(dq/(2\pi)\), the half-difference of the kernels at \(y\) and \(-y\), for \(y>0\), is \(\tfrac12 e^{-y\sqrt{H^2}}M^{-1}\). This follows by Fourier transforming the odd numerator \(-iq\) of \((H-iq)/(H^2+q^2)\). Equivalently, the kernel is the integral of \(e^{-sH^2}M^{-1}\) with weight \(y e^{-y^2/(4s)}/(4\sqrt{\pi}s^{3/2})\). If the ordinary tangential heat expansion exists without a constant-order logarithm, its constant term is multiplied by \(1/2\). Infrared-safe contributions from any fixed large-\(s\) interval vanish with \(y\); one can first introduce an infrared regulator for this UV statement. For the local Laplace-type coefficients write \(K(s;x,x)\sim(4\pi s)^{-5}\sum_{j\ge0}s^j a_{2j}(x)\).

For \(D=\gamma(k)+qN-V,\ N^2=1,\ \{N,\gamma(k)\}=0\), \(G=D^{-1}\) has \(H=iN(\gamma(D_x)-V)\), \(M^{-1}=iN\). In project measure \(d^{11}k/\pi^{11/2}\) the oriented jump is exactly \(i\sqrt{\pi}\,a_{10}(x;H^2)N\). The coefficient called \(c\) in the strategy is \(a_{10}N\). This normalization follows from \((2\pi)^{11}\pi^{-11/2}(4\pi)^{-5}/2=\sqrt{\pi}\). General differential marks can also be inserted before taking the diagonal, with endpoint derivatives retained. The basic heat-kernel convention is as in [arXiv:hep-th/0306138](https://arxiv.org/abs/hep-th/0306138).

Set \(\bar V=NVN\). Then \(H^2=(\gamma(D_x)+\bar V)(\gamma(D_x)-V)\). For tangent four-form fluxes \(\bar V=V\). In the heat expansion a linear wave sends the internal momentum on its right to the momentum on its left, with insertion \(\gamma(k_L)V-V\gamma(k_R)\). The quadratic heat insertion is \(+\bar V V\). At two fluxes the answer has three contributions: two linear insertions with tangent means, two linear insertions with one Wick pair, and one quadratic insertion. At generic nonzero transfer the last term matters. The three contributions reproduce every Clifford component of both ordered sphere calculations in Memo 3. The coefficients on summing the two orders are \(-64/1575,\ 64/1575,\ -64/945\) on the respective blades specified in the replay.

On the strict null plane with five fluxes, only the five linear insertions with no Wick pair can enter \(a_{10}\). Fewer proper-time insertions and Gaussian contractions lower the heat power; the external Symanzik polynomial is zero. For a null transverse \(F_i=h_i\wedge A_i\), both \(F_i\) Clifford-multiplied by \(\gamma(h_i)\) and its reverse vanish. Writing the left mean as \(a\), the insertion therefore reduces to the single three-form \(2\gamma(\iota_aF_i)\). The product of five such operators times \(N\) gives the complete critical numerator. Algebraically, expand the five differences \(\gamma(a_{i-1})V_i-V_i\gamma(a_i)\). Any choice of a right term immediately followed by a left term contains \(\gamma(a_i)^2=0\). The six surviving sequences are the six placements of the single normal in the original six-propagator numerator.

An integer barycentric-polynomial multiplication and exact monomial integration, with no cut interpolation or cubature, give \(-128/567\) for the labelled sum in Memo 4. Only its displayed ordering contributes on that spinor entry. Replay with heat_current.py, SHA-256 709e3a7c267144b52c001fae0a3ed171948e1397348bbeb9e053e15fc66cb297. It pins the earlier fixtures and independently computes both tests.

## A generator for general polynomial fluctuation blocks

Work at finite background degree, with zero external normal momentum. Let \(K(q)\) be the actual graded gauge-fixed fluctuation matrix and suppose its flat inverse has a simple common scalar denominator,
\[
 K_0^{-1}=E(q,D_x)/(q^2+D_x^2),\qquad D_x=-i\partial_x,
\]
where \(E\) is a polynomial differential matrix. Keep all interactions, source components and formal coefficients in \(K\). This is a hypothesis on the free gauge presentation; repeated scalar poles must first be treated separately or linearized. Algebraic fields can be included if they admit the displayed free identity. Write a polynomial symbol or rational expression with even denominator as \(F=F_e(q^2)+qF_o(q^2)\), and apply the algebra homomorphism
\[
 {\cal C}(F)=\begin{pmatrix}F_e(u)&u F_o(u)\\F_o(u)&F_e(u)\end{pmatrix},
 \qquad u=-\partial_{z_1}^2-\partial_{z_2}^2 .
\]
The two auxiliary coordinates commute with all coefficient fields. The homomorphism respects differential products with tangentially variable coefficients and formal matrix inverses. Its lower-left entry is the odd part divided by the physical \(q\); its half matrix trace is the even part.

Put \({\cal P}={\cal C}(K){\cal C}(E)\); its free symbol is \(|\ell|^2 I\) in twelve dimensions. Define \(a_{12}({\cal P})\) perturbatively as the coefficient of \(s^6\) after factoring \((4\pi s)^{-6}\) out of its diagonal heat kernel. Use density per unit auxiliary area and test fields of compact tangent support, or formal momentum conservation. In particular a proof of ellipticity of a nonminimal interacting operator is unnecessary for this finite formal expansion. A direct definition with \(t=\sqrt{s}\) is
\[
 [t^{12}]\;{\mathbb E}_{\ell}\!
 \left[\exp\{-2t\ell\!\cdot\!D-t^2D^2
   -t^2({\cal P}-D^2)(D+\ell/t)\}\,{\bf 1}\right],
 \qquad {\mathbb E}_{\ell}=\pi^{-6}\int d^{12}\ell\,e^{-|\ell|^2}.
\]
Here replacement of \(D\) by \(D+\ell/t\) is conjugation of the differential operator, with its original ordering. At fixed insertion degree the expression is finite at the requested power. Each free transport factor has positive \(t\)-degree. The finitely many nonfree factors have bounded differential order. Gaussian moments are rational. One can use labelled nilpotent background parameters to perform the permutation sums by polynomial multiplication.

For an integrated matrix symbol let \(\tau(F)=\langle\operatorname{STr} F_{-12}\rangle_{S^{11}}/120\), using homogeneous large-momentum terms and the appropriate trace on the fibres. For even symbols this is the hard \(|q|^{-2}\) coefficient after tangential integration. On divided odd symbols it is the open \(c\) coefficient. Both identifications follow from radial integration of a degree \(-12\) function in ten tangent and two auxiliary coordinates, as in Memos 2–3. On subtracting the vacuum term, the perturbative log satisfies
\[
 \tau(\log{\cal P}-\log{\cal P}_0)
     =-\int \operatorname{STr} a_{12}({\cal P}).
\]
One verification couples a test variation and uses the heat representation of the free-expanded resolvent. The logarithmic radial integral is the \(s^6\) heat term, with \(s=|\ell|^{-2}\). Its constant is fixed by \(\log(|\ell|^2+b)\): the angular read is \(-b^6/(6\cdot120)\) and the heat coefficient is \(b^6/6!\). Equivalently this is the local residue trace of the logarithm in these measures. For the residue determinant and its logarithmic variation see Scott, [arXiv:math/0406268](https://arxiv.org/abs/math/0406268). The trace identity is integrated. Arbitrary test insertions below recover densities and endpoint jets.

Two consequences follow.

1. For one-loop normalization \(\tfrac12\operatorname{STr}\log K\), the hard even coefficient of the field-dependent trace is \(-\tfrac14\int\operatorname{STr}_{2} a_{12}({\cal P})\), including the trace on the doubled index. Cyclicity in the finite expansion around \(K_0\) justifies multiplying by \(E\); one never has to split two unrelated regulated determinants.
2. To read an open \(c\), vary \({\cal P}_\lambda=({\cal C}(K)+\lambda E_{12}j){\cal C}(E)\), where \(E_{12}\) is the auxiliary matrix unit and \(j\) is a test matrix in the actual field indices. Then
\[
  \int\operatorname{STr}(j c)=
  -\partial_\lambda\int\operatorname{STr}_{2}a_{12}({\cal P}_\lambda)\big|_{\lambda=0}.
\]
Indeed the traced inverse times the source selects \({\cal C}(G)_{21}=G_o\). Differential endpoint marks are included by placing their companion lifts on the corresponding sides of \(E_{12}j\), in cyclic order and with the physical transpose conventions. Additional test labels separate the relevant jets. This is an auxiliary source in a finite coefficient generator; it needs no interpretation as an extra physical field or BV degree of freedom.

This reformulates the candidate two-loop contact as products of source derivatives of one local polynomial, once the actual vertex signs and the separate graph/matching premises are supplied. It also preserves the open indices whose importance is demonstrated by Memo 5. It does not justify treating the resulting currents as separately closed ordinary deformations. The free representation, the mixed-field source blocks and an actual protected-row contraction still need checks. My next test implements the twelve-dimensional formula directly on mixed blocks and verifies a separate closed insertion.
