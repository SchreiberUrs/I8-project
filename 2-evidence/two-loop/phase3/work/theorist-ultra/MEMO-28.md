# Why a regular recoil generally breaks the neutral Killing spinor

20 November 2026. Memo 27 constructs a detector with an exact Killing spinor on its *strict* neutral background. Here is a local obstruction to preserving that property on the regular shear used to expose the physical tree propagators. It appears before either charged wave is added.

Take one nonzero neutral \(C=\iota_a\iota_h(f_0\cdots f_4)\), \(h,a\in D\), and keep the rigid top \(\Omega\) fixed. Recoil its momentum to \(h+t\rho\), \(\rho\in L^*\), \(h\cdot\rho=0\), as on the lower-null shear ray. The original compensator is \(\lambda=-2h\wedge a\). Evaluate the coefficient of \(t\) in the Killing equation on a test vector \(w\in L\), retaining exterior spin degree two. The result is
\[
 {\cal R}(w)=h\wedge\left(\tfrac23\rho(a)w-2\rho(w)a\right).
\]
The derivative of any further spinor compensator is multiplied by \(w\cdot h=0\) in this component. If \(\rho(a)\ne0\), take \(w\in\ker\rho\) independent of \(h\). If \(\rho(a)=0\) and \(\rho\ne0\), choose \(w\) with \(\rho(w)\ne0\). In either case the residual is nonzero. Thus no nonzero lower recoil on a single active wave preserves this fixed rigid spinor even modulo a local spinor gradient.

For the coefficient, \(\gamma(\rho\wedge C)\Omega=16\rho(a)h\) in this frame. For \(w\in L\), \(\gamma(w)\Omega=0\), and the even-blade Clifford commutator gives \(\gamma(\iota_w(\rho\wedge C))\Omega=\gamma(w)\gamma(\rho\wedge C)\Omega/2\). The flux part of the CJS variation is consequently \(-\gamma(w)\gamma(\rho\wedge C)\Omega/24\). The other contribution is \(\rho(w)\lambda\).

Allowing physical polarization corrections at the original null shell leaves this first-order obstruction intact. In a light-cone representative every transverse three-form has no dual component contracting \(h\). Both \(\gamma(h\wedge C)\Omega\) and \(\gamma(h\wedge\iota_v C)\Omega\) then vanish and its supersymmetry transformation is a pure \(h\)-gradient. A transverse metric perturbation has linear spin connection proportional, modulo frame gauge, to \(\gamma(h\wedge H(v))\Omega=0\). As \(\iota_\rho C=0\) for the initial all-lower form, the first polarization correction is transverse at \(h\) after passing to free gauge. The result also follows from trivial action of the null-shell supercharge in \(\ker\not h\) on the free physical multiplet.

**Varying the rigid seed.** The degree-two projection on \(w\in L\) can only see the exterior-degree-three part of the first rigid-spinor correction, by the Clifford grading. Every such spinor is the variation of \(\Omega\) under a unique infinitesimal lower null rotation \(B\in\Lambda^2L^*\). This rotation leaves \(C\) fixed and maps \(h\) to \(h+tBh\). Subtract it using Spin covariance. The fixed-seed result then forces \(\rho=Bh\) on each active wave. For a common seed the same skew \(B\) must work on *all* waves. Consequently the first derivative of every pair invariant vanishes,
\[
   h_i\cdot\rho_j+h_j\cdot\rho_i=0.
\]
Other degrees in the seed could impose more equations. They cannot evade this necessary condition. The common rigid rotation itself is sufficient to this order, with the rotated compensator. For the Fourier rectangles of Memo 27, a distinct pair of scalar amplitude labels already isolates a single neutral wave at bidegree \((1,1)\), so cancellation between rectangular pair returns at the next degree cannot fix a failed singleton equation.

The exact replay neutral_recoil_spinor.py tests 215 nonzero transverse recoils at the first five selected fixtures (indices 0, 1, 2, 30, 100). The projected formula gives 103 cases with \(\rho(a)=0\) and 112 with \(\rho(a)\ne0\). All 215 are nonzero, and the simultaneous spin and momentum rotation cancels the full vector-spinor in every case. The script pins the original wave and Clifford inputs.

This excludes the proposed gain from carrying the same neutral Killing identity along a shear with nonzero *linear* channel masses. It does not invalidate a local evaluation at strict momenta, a regular calculation with explicit compensator-breaking corrections, or a different finite comparison after lower matching. The exact reduced separation in Memo 27 and the difficulties of the regular ambient measurement concern different steps.

