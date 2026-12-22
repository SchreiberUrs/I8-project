# Memo 22. Removing a doubled propagator at a rigid supersymmetry mark

20 November 2026. On the released one-gravitino centre, putting the constant SUSY ghost on an ordinary path can give seven propagators, including two with identical momentum. For a path with five three-form backgrounds, an incoming bosonic field and an outgoing first spin ghost, I find exact inverse-propagator factors at the mixing mark. They reduce its seven-propagator calculation to two six-propagator calculations whenever the form entering the preceding flux vertex is transverse. The result applies off shell. I also obtain the corresponding outgoing gauge-condition formulas and an exact divergence recursion when the matter side is a vector-spinor. These are identities in the flat linear gauges of Memo 15. None assumes that an individual BV junction decouples longitudinal states.

## The seven-denominator local read

Write \(P_j=k+Q_j,\ D_j=P_j^2\), with all \(Q_j\) in the fixed maximal isotropic five-space. At a Feynman simplex point \(u\), let \(a_j=Q_j-\sum u_iQ_i\), and write \(N_s(x)=[q^s]N(a_j+x+qn)\), translating all the momenta together. The normal-odd local functional, in the units in which the six-denominator answer is \(\int_{\Delta_5}N_1(0)\), is
\[
 {\cal I}_7[N]=\int_{\Delta_6}\left(N_3(0)+\tfrac14\Delta_x N_1(0)\right)\,du,\qquad
 \Delta_x=2\sum_{i=0}^4\partial_{e_i}\partial_{f_i}.
\]
The simplex measures are unnormalized. After division by the odd normal momentum, replace each \(q^{2j}\) by the radial power of the two auxiliary Gaussian coordinates of Memo 2. The external Symanzik polynomial vanishes. With seven denominators, a logarithmic coefficient requires exactly one inverse power of proper time from a tangent Gaussian pair or a radial square. Their coefficients are respectively \(\Delta_x/4\) and \(1\). In particular the cubic normal jet alone does not compute this read.

A constant ghost inserted at node \(d\) duplicates \(Q_d\). Replacing the two coordinates by their sum gives \(\int_{\Delta_6}=\int_{\Delta_5}u_d\) for an integrand depending only on the mean. Multiplying a numerator by \(D_j\) cancels that denominator before or after the read. For example with \(j=d\) the seven-point integrand becomes \(6M_1+a_d\cdot\partial_xM_1\). The vector \(v=e_d-u\) on the five-simplex changes the common mean in \(M_1\) by \(-a_d\). The vector field \(u_d v\) has zero outward boundary flux and divergence \(1-6u_d\). Integration by parts gives exactly the six-point integral of \(M_1\). When a different denominator cancels the remaining six points still include the duplicate. Their mean must be recomputed with those six entries.

## The spin-ghost mark

Use \(\chi\psi=\gamma^\mu\psi_\mu\), let \(\delta_H=Hp-p\,\mathrm{tr}(H)/2\), and write \(T_\mu(F)=(\gamma_\mu\gamma(F)-3\gamma(\iota_\mu F))/12\). The trace is \(-\gamma(F)/12\). For the incoming dynamical form use \(F_{\mathrm{in}}=-p\wedge C\), as in MIXED-BOTTOM-WARD.md. For the metric use its spin connection in bottom_susy.superh. With \(\xi\) constant, the marked numerator identities in those orientations are
\[
 \slashed p\,\chi R_C=\tfrac1{12}\{p^2\gamma(C)-\slashed p\gamma(\iota_p C)\}\xi,\qquad
 \slashed p\,\chi R_H=-\tfrac18p^2\,\mathrm{tr}(H)\xi+\tfrac14\slashed p\gamma(\delta_H)\xi .
\]
The first follows by Clifford multiplication of \(p\wedge C\). The second follows by contracting the symmetric metric fluctuation into the spin connection and anticommuting the two \(p\) slashes.

At an ordinary external flux \(F=h\wedge C_{\rm ext}\), let \(L=R-h\). For the coupled CJS Hessian, every outgoing three-form is exactly \(L\)-transverse, without imposing a pole condition. The metric-to-form output has an exterior contraction by \(L\); the Chern–Simons output is dual to a wedge containing both \(h\) and \(R\), hence also \(L\). For the metric sourced by an incoming \(C\),
\[
 [\delta_H]^i=-\langle\iota_{i^*}F,\iota_R(R\wedge C)\rangle.
\]
This follows by taking the de Donder divergence of the trace-reversed bilinear stress tensor, using the two free Maxwell identities on \(F\). For \(\iota_R C=0\), this is \(-R^2 V^i\), with \(V^i=\langle\iota_{i^*}F,C\rangle\). Thus the first part of the rigid mark cancels one copy of \(D_d\), leaving \(\gamma(C_d)/12-\mathrm{tr}(H_d)/8\) on \(\xi\). Its other part cancels \(D_{d+1}\), leaving \(-\slashed p_d\gamma(V)/4\) on \(\xi\). In this term \(V\) uses the field before the ordinary vertex \(F_{d+1}\). For an endpoint supplied by the Chern–Simons junction, the incoming form is a contraction \(\iota_{p_R}U_4\), so it is transverse even when there is no earlier ordinary vertex. If the rigid mark is next to that source with zero intervening vertices, only the first cancellation is needed.

## Reverse mixing and the Rarita divergence

Set \(\psi=D(p)J,\ t=\gamma\cdot J,\ b=p\cdot J\), in the simple first-order gauge. Write \(G_k(z)_{i_1\ldots i_k}=\beta(\xi,\gamma_{i_1\ldots i_k}z)\), with the exterior metric identification understood. Vary \(H\) and \(C\) linearly with \(\xi,\psi\). Substitution of the explicit pole numerator gives the following two off-shell identities:
\[
 4(\chi_H\delta H)^\mu=\beta\big(\xi,p^2(J^\mu-2\gamma^\mu t/9)+\gamma^\mu\slashed p b\big),
\]
\[
 4p\wedge\iota_p\delta C
 =p\wedge\left\{p^2\left[\sum_vG_1(J^v)\wedge e_v-G_2(t)/9\right]-G_2(\slashed p b)/3\right\}.
\]
The second formula reads the two-form ghost modulo its exact part. It can be used when the downstream tensor depends on that ghost via its exterior derivative, as in the classical form gauge algebra in Michishita, arXiv:1606.08171, eq. (3.16). With a conserved \(J\) both marks lose a propagator. A general nonconserved source requires the extra \(b\) terms.

At an ordinary external Pauli flux define \(J'=-U(F)D(R)J/4\). Directly from the transposed cubic gauge identity and \(K_{\mathrm{bare}}(R)D(R)J=R^2J-\gamma^\mu\slashed R(R\cdot J)\),
\[
  L\cdot J'=R^2 Z(F,J)+\gamma(F)\slashed R(R\cdot J)/12,\qquad
 Z(F,J)=\gamma(F)(\gamma\cdot J)/12+\sum_v\gamma(\iota_vF)J^v/4 .
\]
Iteration expresses the divergence as a sum of inverse shells and a homogeneous spin-ghost chain. Three consecutive neutral fluxes of A12 kill that homogeneous chain even with arbitrary off-shell intervening slashes (Memo 18). Otherwise the homogeneous term has to be followed to its actual source.

## Tests and scope

ghost_mark_reduction.py uses a positive incoming \(p\wedge C\) diagnostic convention, which negates the entire form mark relative to the formula above. It checks the two separate rigid identities on 32 spinors, and the stress identity on all 165 three-form columns at off-shell squared masses 27 and 35. ghost_rarita_reduction.py checks 2,112 independent Pauli divergence columns on three fluxes and two off-shell routings, plus the two reverse ghost numerators for 64 spin tests. On A12 fixture 0, orientation and axis 0, hard_bare_mark.py implements both the original seven-denominator tensor and the two pinches on an open line. For its diagnostic sign and source \(e_0f_0f_3\) (mask 289), order 02845 has spin-mask-15 value \(29/725760\). Its labelled sum is \(43/1935360\) on that mask. The fully oriented and sewn result is treated separately in Memo 23. Neither this open line nor its pinches remove the need to sum ghost placements and contacts in the complete BV tensor.

SHA-256 of replays (run Python with bytecode disabled):

- ghost_mark_reduction.py — 629202265b8be5ed58c5ea31f6140696add45501c5723b10a3f59e457648c5b7
- ghost_rarita_reduction.py — bc8fce000e4058cb1b64c649e0c66227fa5bf460d3e99d726307ecd5888e0bc9
- hard_bare_mark.py — a113aeeaae62b6859f922bd44305b7ee6f01ff3609e8ce9e5ef2222dcf66b00e
- hard_bare_label.py — 56256a6d399f34998d2f9e4d1f1157cb88da7a4330e45e3c0dc811461432bc62
