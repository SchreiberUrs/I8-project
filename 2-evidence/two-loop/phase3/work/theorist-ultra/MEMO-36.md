# A fixed nine-plane that exchanges the charged orientations

20 November 2026. The two orientations of the charged Hessian in Memo 35 give the same signed value on every homogeneous degree-twenty scalar primitive covariant under the stabilizer of the following single nondegenerate nine-plane. This includes primitives formed with its tangent and oriented normal tensors. Both orientations still enter the definition of the normalized strict source. For this bosonic primitive evaluation one orientation, taken with twice its signed coefficient, suffices.

## The change of plane

Keep \(a=e_0/21\), the same \(H\), and all of the previous ordinary recoil momenta. Choose the normal two-plane
\[
 W=\langle e_4+H/2,\; f_4-a\rangle .
\]
Its two displayed null vectors have pairing one. All neutral upper momenta and both charged pairs are orthogonal to \(W\). Let \(P\) fix \(D\) and send \(e_4\) to \(-H-e_4\). Define \(T=P\) on the upper five-space, \(T=-P^{-t}\) on the lower five-space, and \(Tn=i n\) on the unit spectator. This is an anti-isometry with determinant \(-i\), so \(S=T/i\) is in \(SO(11,\mathbb C)\). The two normal generators are respectively minus and plus eigenvectors of \(T\). The restriction of \(S\) to \(W\) has determinant one. It also preserves the orientation of the tangent nine-space.

The map \(T\) fixes every neutral momentum and every neutral three-form. In particular, the dual three-forms all contain \(f_4\); on their residual two-form it suffices to restrict the lower action to \(D^*\) modulo \(f_4\). The two charged momenta are exchanged. Use the screen \(f_4/k_4\) on each charged seed, adding a gauge wave to the positive charged three-form if needed. In the notation of Memo 35, the positive three-form of orientation one is \(-256\Lambda^3T\) times its orientation-zero value. The negative three-form is \(\Lambda^3T\) times its orientation-zero value. The latter equality holds for arbitrary allowed changes of the sixth charge. These statements include the charged transport. They follow directly on the positive trace basis and from the exterior formula for the negative seed; orientation_exchange_plane.py checks all four normalized and four zero-volume pairs in both orientations.

On a three-form \(S\) acts as \(i\Lambda^3T\). There are ten external bosonic form seeds, including the eight neutrals, and the homogeneous degree in their momenta after the classical tree dressings is twenty. The combined scale and field factors give the ratio \(256\) between the two unsigned Hessian evaluations. Their original coefficients \(-2\) and \(-1/128\) therefore give equal signed readings. This reasoning applies to homogeneous local primitive vertices and their ordinary classical dressings. A scale-dependent loop functional requires its own homogeneity analysis.

## A regulator within the same plane

For the neutral momentum split \(h_i(x)=h_i+x d_i\) of Memo 30 choose skew maps \(B_i:D\to D^*\) obeying \(B_i a=0\) and put \(u_i=B_i h_i(x)\). Lift any such covector to \(\hat u_i=u_i-u_i(H) f_4/2\). The neutral momenta \(h_i(x)+\delta\hat u_i\) are null and tangent to the new plane. Write \(w=-\sum u_i/2,\ z=w(H)a/2\). Correct the two charged momenta by \(\delta(z+\hat w)\) and \(\delta(-z+\hat w)\). They stay null and conserve exactly for both recoils. For the neutral amplitude the exact vanishing of the nonlinear bosonic currents follows as in Memo 30. At a local mixed root, the two normal generators have only nonnegative \(D\)-weights, as do the plane invariant tensors. The degree estimate there retains its extra power of \(\delta\).

The script constructs a common integer choice, seed 33123, for all 247 labelled neutral subsets of size two through eight. Every leading coefficient in \(x\) of the \(\delta\)-mass slope is nonzero; the smallest absolute squared-mass coefficient is 8. These leading coefficients are independent of the initial eight labelled modes. The split followed by the stationary limit is available on the full family.

## Fixed-momentum polarization calibration

At each of the 214 ensembles, use the four normalized pairs from Memo 35 and one zero-volume sixth-charge shift for each pair. The 856 shift rows have rank 286 modulo 1013 on the joint 2,400 nine-form and 256 one-metric contractions. All 214 baseline rows belong to this span at that prime. A shift changes only the external spin polarization. Its covector annihilates \(H\) and the chosen \(v\), so adding it with any coefficient preserves both the strict upper normalization and the vanishing seed metric. The finite-field selection is in clebsch-pure-form-1013.npz, SHA-256 15855259e8aace417967ce2b8f9055eb5beb474f77cdb0d3278d423381b655fb. The characteristic-zero reconstruction is in pure_form_exact.py. A subsequent memo will report its complete check. This is independent of the orientation proof.

Replays use Python with bytecode caching disabled. Run orientation_exchange_plane.py for the normal-plane and regulator checks and pure_form_charged_chart.py 214 1013 for the modular rank. Input hard-geometry and Clifford hashes are pinned in hard_centre.py. The Fourier rule has SHA-256 da3cd93d9842a8134cb48a281bca176f28fa7501668e6f605aaae2ffcaa7776e.
