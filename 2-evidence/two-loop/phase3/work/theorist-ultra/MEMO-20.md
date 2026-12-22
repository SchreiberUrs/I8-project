# Memo 20. The full covariant neutral transfer splits into the physical matrix and short ghost-size blocks

20 November 2026. The unreduced neutral CJS cubic on the released hard-centre geometry has a simultaneous block decomposition for all eight external waves. On bosons two consecutive neutral vertices suffice to leave only the physical Clifford operator with fixed endpoint maps. On gravitini three consecutive neutral vertices suffice. For shorter segments the additional matrices are explicit, act on at most 16 spinor components or one vector/two-form pair, and require no state sum. In particular a dependence among the neutral momenta in any contiguous block annuls that block on *all covariant sources*. This conclusion holds before integrating and through the first normal derivative. It does not require a Ward identity for the nonlinear BV junction.

## A common reference momentum for raw fields

Denote \(e=e_4,\ f=f_4\). At a null momentum \(p\) with \(p^+=p\cdot f=k\ne0\), use the frame \(G_p=N(p_\perp/k)B_k\), where the boost sends \(e\) to \(ke\) and the null rotation fixes \(f\) and takes \(ke\) to \(p\). On spinors one can use the rational spin boost multiplying an \(e_4\)-occupied component by \(k\) and an unoccupied one by 1; its common scalar cancels on a neutral vertex. Write \(F=\Phi\wedge f,\ \Phi=h\wedge\iota_a\iota_h\Omega_4\). For the full ordinary transfer \(T\), with its outgoing covariant numerator, there is an identity on the incoming pole image
\[
       G_{p_L}^{-1} T(F;p_L,p_R)G_{p_R} = k\,T(F;e,e) .
\]
On the right the two fluctuating momenta in the ordinary component formulas can literally be set equal to \(e\), while retaining all of \(F\). This is an operator identity on these special neutral waves.

First apply the common \(f\)-fixing null rotation removing \(p_{R,\perp}\). It fixes \(h\) because \(h\cdot p_R=0\) and fixes the potential \(B\wedge f\); then extract \(k\) by the boost. This gives the unit-momentum matrix with incoming \(e\), outgoing \(e-h\), followed by the inverse outgoing null rotation. Equality of this matrix to the displayed forward formula follows by direct finite Clifford algebra: check \(h=e_0,\ a=e_1\) on the 231 bosonic sources and on all 352 Rarita sources after the incoming pole. This representative suffices by \(\mathrm{SL}(4)\) covariance and multilinearity in the polarization. The replay also changes the multiple of \(h\) in the outgoing shift while holding \(F\) fixed. All four nonzero tested multiples agree with the zero shift. A noncoordinate released wave gives the same identity. The Lorentz reduction works on dual-number internal momenta about nonzero \(k\). Singular coordinate choices at simplex faces do not affect the polynomial vanishing identities for the original raw numerators.

## Rarita decomposition

At \(p=e\), use the split of Memo 17 into a residual gauge \(e\otimes\eta\), a physical transverse vector-spinor \(U\), and the section \(S(\rho)=-9D(e)(f\otimes\rho)/4\) of the gamma trace. All upper triangular off-diagonal entries vanish in this particular reference frame. The three independent output coordinates of the forward matrix are exactly
\[
 \eta'={1\over12}\gamma(e)\gamma(F)\eta,\qquad
 U'=8Q_hQ_{h\wedge a}U,\qquad
 \rho'={1\over12}\gamma(F)\gamma(e)\rho .
\]
The gauge coordinate has 16 components. In the 32-dimensional trace coordinate only the 16 unoccupied components propagate; the other 16 are killed in one step. The two active small matrices are the transverse slash of \(\Phi\), with the fixed null slashes indicated above. Every product of three such transverse slashes vanishes by Memo 18. Thus at length three and higher the whole raw matrix consists of the physical block, embedded and projected by this *fixed* split at the two reference ends. These formulas use the CJS Pauli sign and \(D=A^{-1}\slashed pA^{-1}\) from Memos 11 and 17.

## Metric and three-form decomposition

Let \(E=D_4\oplus D_4^*\oplus\mathbb C n\) be the nine-dimensional vector screen, and use actual symmetric matrix entries for \(H\). Define a projection from arbitrary covariant bosons to the physical screen by
\[
       \pi(H,C)=\big(H_E+\tfrac12\tau\,n n-\tfrac16\tau\,g_E,\ C_E\big),
       \qquad \tau=\operatorname{tr}_E H_E .
\]
The resulting metric is traceless. Embed a physical input by keeping its screen entries and adding the symmetric metric component \(H^{ef}=H^{fe}=-H^{nn}/2\). This embedding \(\jmath\) has \(\pi\jmath=1\) and is a free physical representative. The extra \(ef\) component is a residual metric gauge.

Write \(u_+^i=H^{ei}\) and decompose the component of the three-form with a single \(f\) as \(f\wedge B_-\). In addition to \(\jmath (8Q_hQ_{h\wedge a})\pi\) there are exactly two raw entries:
\[
    C_{\rm out}^{(+)}=-e\wedge\iota_{u_+}\Phi,\qquad
    H_{\rm out}^{fi}=\langle\iota_{i^*}\Phi,B_-\rangle .
\]
Here \(i^*\) is the metric-dual test vector to the contravariant output component. All other extras vanish. To see the trace coefficient, an incoming screen metric \(g_E\) gives \(3\Phi/2\), whereas the traceless metric \(3nn-g_E/3\) gives \(\Phi\), since \(\Phi\) has no normal index. On an incoming screen form the outgoing \(ef\) metric entry is \(\langle\Phi,C_E\rangle/3\) and the \(nn\) entry is \(-2\langle\Phi,C_E\rangle/3\). The remaining two entries are the single-\(e\) and single-\(f\) contractions in the flux kinetic term. This also follows by testing every component at the canonical transverse pair. The extra outputs have zero \(\pi\), the extra operators kill \(\mathrm{im}\,\jmath\), and any extra operator kills the image of any other extra operator. Consequently every product of two or more neutral bosonic vertices is exactly \(\jmath\) times the physical Clifford product times \(\pi\), with the scalar \(k\) per vertex restored.

## Consequences on the actual split

A physical neutral block vanishes for linearly dependent \(h_i\) by the exterior factor of Memo 18. The bosonic extras drop out at length two, and the Rarita extras drop out at length three. For two proportional momenta the product of the two transverse slashes also vanishes: \(\gamma(h)\) commutes through the transverse two-form of the other flux and squares to zero. Thus the momentum dependence condition applies to full gauge-fixed neutral blocks of either field species. It also applies on the two sides of a charged insertion. In a fixed assignment of the two charged species to distinguished lines, imposing only this within-block condition leaves at most **468,480** of the **1,008,000** separated labelled ordering pairs. The stronger cross-charged physical count of 400,640 in Memo 19 still requires the physical projection there.

Every complete five-vertex field line in a surviving separated split also sends *arbitrary raw pole sources to free gauge-fixed fields* through first normal order, and kills incoming residual gauge. On the mixed line oriented from boson to spin, either at least two neutral boson vertices occur before the charged leg or at least three neutral spin vertices occur afterwards. Both of the resulting long neutral blocks send raw fields into the free subspace and kill residual gauges. Use ordinary cubic current conservation and pure-gauge propagation for the rest of the path. Reversal gives the other mixed orientation. On the all-flux bosonic line two flux vertices already suffice by Memo 17. On its Rarita line the diagonal gauge channel is killed to first order by the upper flux on shell, because \(\slashed p_L\gamma(F_H)\slashed p_R=O(q^2)\) and an on-shell gauge parameter is in the right slash image. On the diagonal trace channel the next ordinary vertex on the left supplies the missing \(\slashed p_L\). If the upper flux is leftmost there are four neutral predecessors, enough to kill that channel. Together these observations put the open tensor on the free subspace at both ends. A residual pure-gauge representative at its outlet can still couple to the central nonlinear source, as in Memo 5.

At fixture zero, for neutral words applied in the listed order, the exact ranks after each insertion are

| Neutral labels | Bosonic ranks | Rarita ranks |
|---|---|---|
| 0, 2, 4, 5 | 38, 16, 4, 2 | 36, 18, 4, 2 |
| 1, 6, 3, 7 | 38, 16, 8, 4 | 36, 18, 8, 4 |
| 2, 3, 6, 7 | 38, 0, 0, 0 | 36, 0, 0, 0 |

## Replays

Use Python with bytecode generation disabled. raw_neutral_chart.py (d8f795d5a7aa45c4d7b0fb13d2c1e17409ed8a533686f5a30b32707244b10d16) tests the moving frames on dense nonconserved field tensors and computes the ranks by rational elimination. raw_spin_diagonal.py (648d5c807732698087256b2ac10035fb9b0513dd9bfff2cdfbe7b388dc1bb602) verifies the full Rarita split and the forward-matrix identity. raw_bos_diagonal.py (418d4d3f6165dafcd0306749c99ba57b573aafc55ed9d23f3ad04a4114b4f1e2) verifies the entire bosonic decomposition. hard_field_shell.py (71f93c8097cf3be9b7ac44c10878b80f7ce5339cf7728c2479b76952c776b842) checks the full free constraints at both orders on all sources for five placements of each charged leg. These are local numerator statements on the released strict waves. No equality to the normalized anomaly detector enters them.

