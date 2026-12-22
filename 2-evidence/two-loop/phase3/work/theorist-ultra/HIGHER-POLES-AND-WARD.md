# Higher free poles and the source Ward law

The local generator of Memo 6 also covers the sharp gauge with transverse projectors. Here is an implementation that does not require changing the BV gauge or proving equivalence of two gauge choices.

## Linearizing repeated scalar denominators

Let the genuine free inverse matrix, with its existing signs and numerator projections, be \(G_0=\sum_{a=1}^d E_a(q,D)/L^a\), \(L=q^2+D^2\). Absorb a polynomial algebraic propagator into \(E_1\) by multiplying it by \(L\). Use \(d\) copies of the index space, take \(U\) to be the subdiagonal shift with entries 1 and put
\[
 L_0=L I-U,\quad Q=(I,0,\ldots,0)^t,\quad P=(E_1,\ldots,E_d).
\]
Then \(P L_0^{-1}Q=G_0\) term by term. For the actual interaction Hessian \(V=K-K_0\), set \(L_V=L_0+Q V P\). As formal background series one has
\[
  G=P L_V^{-1}Q,\qquad
  \operatorname{STr}\log(1+G_0V)
  =\operatorname{STr}\log L_V-\operatorname{STr}\log L_0
\]
under the integrated cyclic trace. The first equality is the Neumann series and the second follows by cyclically matching each word. The auxiliary indices carry the parity of the field they copy. These are algebraic realizations of the given inverse and its marked words. They add no physical fields, Jacobians or quantum assumptions. Apply the companion map of Memo 6 to each entry. The constant \(U\) contributes \(+t^2 U\) in the rescaled heat exponential. Its powers terminate between consecutive interaction labels. Thus the same finite polynomial recurrence applies, including the measure and free trace subtraction conventions specified separately in the graph prescription. The sharp propagator expressions are in loop/two-loop-A/work/A0005-rules.md.

## A real mixed source and a test of third-order poles

The projected \(\psi_y^*\epsilon\) mark of B14 mixes graviton and three-form fluctuations. Rebuilding its antisymmetric form slots and its 66-component de Donder pairing yields the squared derivative weights \(1/16\) in each of three distinguished tangent directions, \(1/96\) in the other seven, and \(25/288\) in the normal. In the heat recursion put two labelled marks at transfers \(+P,-P\), \(P^2=1\). Extract the coefficient of \(t^{12}\) in the two-species fibre trace. Between marks the free transport is \(-2t\,\ell\cdot D-t^2 D^2\); a derivative mark acts on the three-form momentum on whichever side carries that field. The rational weights, including the effective-action sign, are \(-1/60480\) for a derivative along the transfer, \(1/665280\) for an orthogonal tangent derivative, and \(1/332640\) for a normal derivative. The resulting two source coefficients are \(-13/27371520\) and \(89/191600640\), agreeing with the independently obtained B14 numbers.

For a mixed-order test use a scalar propagator and an open Dirac propagator, with a constant odd polarization map and a spin projection retaining the normal numerator \(q\). Its coefficient of \((P^2)^4\) in the divided odd read is \(1/15120\). Replace the scalar by the actual sharp gravitational \(nn,nn\) component, \(G_{nn,nn}=(16/9)(1-q^2/L)^2/L\), in the sharp Ricci normalization. The other block remains the projected Dirac line. In this test the intervening odd map is a test source, not a claimed CJS interaction. The contributions before the three projector coefficients are
\[
  c_j=\frac{(j+4)!}{(j+9)!},\quad j=0,1,2,\qquad
  \frac{16}{9}(c_0-2c_1+c_2)=\frac1{31185}.
\]
Here \(c_j\) comes from \(q^{2j+1}/(L^{j+1}L')\). The heat recurrence inserts one transfer and \(j\) nilpotent shifts. Independently a Feynman parameter integral at fourth order gives \(c_j=(1/4!)\int_0^1u^{j+4}(1-u)^4\,du\). The first two weighted terms cancel; dropping the third-order pole would give zero. Replay with mixed_heat.py, SHA-256 089b6d72a8e16fceca5eb05d96ad3a18578102efa091a1f70473623f69107e1a.

## Why the odd currents need their source indices

On the zero-normal-momentum backgrounds of the strict Hessian identity, let \(A(q)=R_{,\phi}(q)=A_e(q^2)+q A_o(q^2)\); define the dagger on each coefficient by graded tangential formal transpose. The full formal transpose includes \(q\mapsto -q\). From \(sG=AG+GA(-q)^\dagger\), coefficientwise algebra therefore gives
\[
 sG_o=A_eG_o+G_o A_e^\dagger + A_oG_e-G_e A_o^\dagger .
\]
Here the multiplication is operator composition; if the coefficients depend on \(q^2\), retain that dependence inside the residue. In particular this is not, in general, a tensor law for an isolated odd coefficient. Even with a constant supersymmetry ghost, the linearized spin connection in \(\delta\psi_i\) contains \(\partial_y h_{ij}\Gamma^{jy}\xi\); the reverse linear coframe variation has no normal derivative. The terms involving \(A_o\) are consequently present in the CJS fluctuation algebra. Memo 5 exhibited an independent obstruction to deleting the local source corner.

For the closed even action there is a simpler check. Integrating the homogeneous residue of \(s\operatorname{STr}\log K=\operatorname{STr}(G sK)\) and using cyclicity gives the residue of minus the two traces of \(A\) and its transpose. They are differential operators, so the residue vanishes. This is a classical closure statement for the hard coefficient *under the stated Hessian identity*. It does not prove closure of the auxiliary-source derivative at a fixed marked matrix \(j\), and does not establish an absolute quantum comparison. The source Ward law can instead be tested by transforming \(j\) and retaining the complementary even block. The project Hessian identity and graph factors are in work/two-loop-strategy/TWO-LOOP-PROOFS.md, “Separation of one normal coordinate”.
