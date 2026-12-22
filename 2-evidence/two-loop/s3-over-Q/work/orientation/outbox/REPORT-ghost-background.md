# The SUSY-ghost background in the two-loop comparison

**Proved for the induced twist.** At fixed physical couplings and Planck constant, the cancellation ratio has weight zero on the nonzero pure-ghost ray: \(c(\lambda r)=c(r)\). The absolute coefficient needs a specified basis. On unit component ghosts in fixed Fourier coordinates, both the classical ten-leg coefficient and the two-loop ten-leg coefficient have weight \(-12\). In unit-action variables, \(b_{\rm tw}^3\) and \(\hbar_{\rm eff}^2\) both have weight \(-6\). Each description gives the same ratio. The geometric scalar heat trace has weight zero.

**Checked.** The signed reference inputs with the standard physical exponential still give **\(+9/512\)**. The imaginary background contributes no extra sign or magnitude to that target. The real-to-complex density conversion is already included in the identity-normalized heat trace. The numerical target remains conditional on the physical coefficient and marked-source matching in the preceding sealed report. [Physical pairing and sign](REPORT-pairing.md)

## 1. Varying the shift while keeping the free trace in its frame

**Proved.** Fix the Witt metric, the ordered coordinates \((\bar z_1,\ldots,\bar z_5,s)\), the holomorphic volume, and all Fourier momenta. Write \(r_0^2=-2\) for the release normalization and take \(r=\lambda r_0\), \(\lambda\in\mathbb C^\times\). Both roots of the release convention are covered. For other \(\lambda\), evaluate the shifted component theory in original physical variables. A passive inverse change in the units of \(Q\) keeping \(rQ\) fixed leaves every physical input unchanged. The singular point \(r=0\) has a different differential.

**Proved.** On each original field coordinate of ghost number \(g\) set \(A_\lambda y=\lambda^g y\). Physical fields have \(g=0\), the supersymmetry and diffeomorphism ghosts have \(g=1\), and the one-form reducibility ghost has \(g=2\). The antifield of a field of degree \(g\) has degree \(-1-g\). The master action has degree zero, its odd symplectic form has degree \(-1\), and its Hamiltonian vector field has degree \(+1\). Translating by the background before taking the derivative therefore gives
\[
 S_{\lambda r_0}(A_\lambda y)=S_{r_0}(y),\qquad
 D_{\lambda r_0}(p)=\lambda A_\lambda D_{r_0}(p)A_\lambda^{-1}.
\]
The entry from degree \(g\) to degree \(h\) picks up \(\lambda^{1+h-g}\). This gives weights 0 for ordinary gauge derivatives and kinetic Hessians, 1 for a rigid SUSY variation, and 2 for the pure-charge gravitino-antifield to gravitino term. In the code coordinates \(\psi=rP,\ w_{\rm SUSY}=ru\), the conversion back to \(P,u\) divides by the current \(r\); the Darboux sources transform inversely to their fields. Holding those code entries at their \(r_0\) values while replacing a few explicit factors of \(r\) would compute a different differential. [Michishita, (3.8)–(3.10), (4.3)–(4.9)](https://arxiv.org/html/1606.08171v2) · [π0 component coordinates and recursion](../../twisted/pi0/README-insertion-map.md)

**Proved.** For a bottom generator of degree \(g_0\), transport its normalized bottom lift by \(\lambda^{-g_0}A_\lambda\). For a spectator mask \(J\) of size \(k\), the exact lift becomes
\[
 I^{\lambda r_0}_J=\lambda^{k-g_0} A_\lambda I^{r_0}_J .
\]
Indeed, the recursion adds one momentum derivative \(D'_j\) per bit, with the same conjugation and scalar \(\lambda\) as \(D\). The remaining operations are signs and integrations of polynomials in a dimensionless parameter. On the transverse components the reduced differential is still \(\sum k_j E_j\) with unit exterior generators. The longitudinal arrows are consistent as well: the scalar bottom degrees for \(\beta,\nu\) are 3, 0 and the two holomorphic arrows reduce the bottom degree by one. The same reduced heat operator and unit-mass trace can thus be used at every nonzero \(r\). [Inclusion identity](../../twisted/pi0/README-insertion-map.md) · [Unit Fourier and heat conventions](../../twisted/pi0/outbox/REPORT-pi0-integral.md)

**Checked.** If the six Gate charges are also \(rQ_N\), their anticommutators with \(rQ_1\) get \(\lambda^2\). In the fixed coordinates \(C_0=+\lambda^2\partial_s/2\) and \(C_i=-\lambda^2\partial_{\bar z_i}/2\). The matrix with rows ordered \(0,1,\ldots,5\) and columns \(1,\ldots,5,s\) has determinant \(+\lambda^{12}/64\). Reversing six odd contractions to evaluate their action on the top form contributes \((-1)^{15}\), giving the signed restoration \(v=-\lambda^{12}/64\). The script evaluates the six creation/parity matrix elements and the determinant. Normalizing the complementary charges by \(1/\lambda\) instead keeps their brackets with the moving background at the reference speeds. Unit Fourier speed in the reduced differential and the speed of a stripping charge are separate measurements. [Stage 6, §2](../../twisted/pi0/outbox/REPORT-pi0-stage6.md) · [Exact replay](../check_ghost_background.py)

## 2. The two endpoints

**Proved from the component equations.** At momentum \(p=s_0e_1,\ s_0=\pm1\), write \(u_C\) for the physical three-form amplitude. The compensating SUSY ghost is \(r u_C e^{234}/4\); closure gives \(0=s_0\gamma+r^2u_C/16\). The opposite top three-form contributes \(-s_0\), hence the kinetic read is \(16\gamma/r^2\). A unit even-top read uses **\(s_\gamma=r^2/16=-\lambda^2/8\)**. For the transverse gravitino \(x=-4s_0\mu/r\). The unit released odd top is \(2r e_5\otimes1\); its contraction gives \(-4\mu\), hence **\(s_\mu=-1/4\)**. If the odd top is instead physically held at \(2r_0 e_5\otimes1\), the read is \(-4\mu/\lambda\) and \(s_\mu=-\lambda/4\). Both conventions agree at \(r_0\). Individual spinor amplitudes can have odd powers of \(r\). [Endpoint equations and opposite-momentum pairing](../../twisted/pi0/outbox/REPORT-pi0-stage6.md)

## 3. Kinetic, cubic, quintic and ten-leg coefficients

**Proved.** On unit bottom ghosts the spectator masks of a top action vertex sum to six. For \(n_\mu\) vector and \(n_\gamma\) form inputs this gives weight \(6-n_\mu-2n_\gamma\), because the classical action is invariant under \(A_\lambda\). In the kinetic action the explicit spectator derivative supplies one of the six, leaving five on input legs. Equivalently the free BV pairing has six on the legs and weight \(-1\) under \(A_\lambda\). Tree transfer respects the count: a homotopy can be carried to \(\lambda^{-1}A_\lambda h A_\lambda^{-1}\), canceling the \(\lambda\) on its paired vector-field vertex. This applies to the normalized seed with its lower attachments.

| Proved weight on component ghosts | \(W\) | \(G\) | \(U\) | \(K_5\) |
|---|---:|---:|---:|---:|
| Spectators on inputs | 5 | 6 | 6 | 6 |
| Sum of bottom ghost degrees | 3 | 4 | 6 | 6 |
| Power of \(\lambda\) | **2** | **2** | **0** | **0** |

**Checked against distinct packets.** In the stage-5 midpoint each of the two surviving transverse spinors contains one rigid SUSY variation. Their Hessian contraction is \(r^2/8\), which gives \(-1/4\) at \(r_0\). In the Einstein cubic the two degree-one vector shears have weight zero; the degree-four form representative of the third metric has weight \(4-2=2\) in the physical quotient. In \(CFF\) the three physical forms have spectator degrees \(2,2,2\). In \(CX_8\) the physical metrics have degree one each and the form has degree two. Both curvature and flux tests therefore carry weight zero. [Free midpoint, §4](../../twisted/pi0/outbox/REPORT-pi0-stage5.md) · [Einstein packet](../../twisted/pi0/outbox/REPORT-pi0-stage7.md) · [Characteristic packet and attachments](../../twisted/pi0/outbox/REPORT-pi0-stage8.md) · [Cubic packet](../../twisted/pi0/check_higher_stage9.py)

**Proved.** Set \(a=s_\mu(r)/s_\mu(r_0)\), \(b=s_\gamma(r)/s_\gamma(r_0)\). After the endpoint conversion the trace-frame multipliers on \((W,G,U,K_5)\) are
\[
 (\lambda^2ab,\ \lambda^2a^2b,\ b^3,\ a^4b).
\]
With the moving released top these have weights \((4,4,6,2)\). At the reference point \(W_{\rm trace}=(-1/4)(-1/4)(-1/8)=-1/128\); the Gate read is \(W_{\rm trace}/v=1/2\). For \(w=1/W\), the action and loop-parameter conversions are
\[
 b_{\rm tw}=K_5W^2/G^3\ \sim\lambda^{-2},\qquad
 \hbar_{\rm eff}^2=\hbar^2G^3U/W^6\ \sim\lambda^{-6}.
\]
Both expressions are independent of \(a,b\). The use of a Gate-stripped action \(S/v\) for the same exponential requires \(\hbar_{\rm Gate}=\hbar_{\rm trace}/v\). The \(v^2\) from \(G_{\rm Gate}^3U_{\rm Gate}/W_{\rm Gate}^6\) then cancels. Mixing a Gate action with the trace-frame value of \(\hbar\) would produce a spurious \(\lambda^{-24}\) in the target. [Project normalization identities](../../audit-units/AUDIT-units.md)

**Proved.** In the one-vector, nine-form comparison, the classical multiplier is proportional to \(K_5^3U^4/(G^5W)\); the two-loop multiplier to \(\hbar^2{\cal T}G_\theta^7U^5/W^{13}\), with the fixed species sign \(G_\theta=-G\) in the four-creator chart. Both transform by **\(\lambda^{-12}ab^9\)**. On moving released inputs this is \(\lambda^6\); on unit component ghosts it is \(\lambda^{-12}\). In the unit-action convention the loop parameter by itself varies. The ratio \(K_5^3 W^{12}/(\hbar^2 {\cal T}G^{12}U)\) has weight zero in all three comparisons. At \(\lambda=i\), for example, both \(b_{\rm tw}^3\) and \(\hbar_{\rm eff}^2\) reverse sign. At \(\lambda=-1\) the moving-top endpoint sign reversal on the odd wave cancels the one on the lower spinor. No factor of \((-2)^m\) or \(\pm i\) survives from this change of background.

## 4. The real density and the physical exponential

**Proved.** For \(z=x+iy\), \(d\bar z\wedge dz=2i\,dx\wedge dy\). Against the trace \(dz\), the heat form \(e^{-|z|^2/(2t)}d\bar z/(4\pi i t)\) integrates to one, since the real Gaussian integrates to \(2\pi t\). Five copies give \(d^5\bar z\wedge d^5z=(2i)^5d^{10}x\) with paired Cartesian order. In the project's full trace \(\tau=(d^5\bar z\wedge ds)\wedge d^5z\) the extra permutation gives \(\tau=-32i\,d^{10}x\,ds=-i\,dV_E\) for the unit-Witt metric \(2\sum(dx_i^2+dy_i^2)+ds^2\). The five tree normalizations are already in the edge kernels. In a graph with 13 edges and 11 independent vertex differences they leave precisely \((2\pi i)^{-10}\) in the complex pushforward. [Geometric trace calculation](../../twisted/pi0/outbox/REPORT-pi0-integral.md) · [Wang–Williams, §3.1](https://arxiv.org/html/2407.08667v1)

**Proved.** This also fixes the Lebesgue-stripping test in the audit. If \(\tau=q\,dm\), the unit scalar heat kernel in \(\tau\) is \(q^{-1}\) times the one in \(dm\). For a connected rooted graph this gives \({\cal T}_\tau/{\cal T}_m=q^{V-1-E}=q^{-\ell}\) for \(\ell\) loops. Writing the *same* physical action in \(dm\) multiplies each scalar action coefficient and the pairing by \(q\). The classical local coefficient picks up \(q\). At two loops the vertices and inverse pairings give \(q^{-1}\) and \({\cal T}_m/{\cal T}_\tau=q^2\), again giving \(q\). The common density cancels in the ratio. This calculation works for the Cartesian \(q=-32i\) and the metric-volume \(q=-i\). Thus the additional per-loop correction to the existing, consistently stripped target is **one**.

**Reported and checked.** The previously sealed bosonic packets establish the phase from \(e^{iS_L/\hbar}=e^{-S_E/\hbar}\) on the continued top forms. It survives with real physical \(\hbar\) even though those packets have ghost weight zero. In the common unweighted classical units this gives \({\cal T}_{\rm phys}=-{\cal T}_{\rm geom}\). Counting the Wick phase once, the four-creator reference values \((1/2,-1/8,-1/8,1/2)\) for \((W,G,U,K_5/\alpha)_{\rm Gate}\), \(v=-1/64\), the geometric joint trace \(+\pi^{-10}/(2^{10}243)\), and the external CPY \(\alpha\) give \(-C/L=+9/512\). The replay computes that quotient from the inputs. The result concerns the induced normalized comparison; it leaves the independent physical quantum pushforward and lower matching at their previously stated status. No measured residue or string-cancellation hypothesis entered the calculation. [Sealed physical weight](REPORT-pairing.md) · [Signed reference inputs](REPORT-normalization.md)

**Checked.** Reproduce in the orientation directory with `nice -n 19 taskset -c 0 python3 -IB check_ghost_background.py`. The run took seconds. It tests six exact complex rescalings, both odd-top conventions, signed charges, coefficient weights, density conversion and the signed reference arithmetic. [Replay](../check_ghost_background.py) · [Running notes](../NOTES-7.md)
